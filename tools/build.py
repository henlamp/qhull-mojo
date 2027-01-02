"""Build the pinned Qhull ABI for the native host."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path

from qhull_layout import check_layout
from project import (ROOT, REV, SOURCE_DIGEST, COMPILER, MOJO_EXPORTS, PRIVATE_PATH,
                     STATIC_LIBRARY, CALLBACK_LIBRARY, digest_files, library_names,
                     run, runtime_name)


def normalize_library(library, relative):
    if platform.system() == "Darwin":
        commands = subprocess.check_output(["otool", "-l", str(library)], text=True)
        for path in re.findall(r"cmd LC_RPATH\s+cmdsize \d+\s+path (.*?) \(offset", commands):
            if path.startswith("/"):
                run("install_name_tool", "-delete_rpath", path, library)
        run("codesign", "--force", "--sign", "-", library)
    else:
        current = subprocess.check_output(["patchelf", "--print-rpath", str(library)], text=True).strip()
        if current != relative:
            script = library.parent / "normalize-rpath.cmake"
            script.write_text('file(RPATH_CHANGE FILE "${LIBRARY}" OLD_RPATH "${OLD_RPATH}" NEW_RPATH "${NEW_RPATH}")\n')
            run("cmake", f"-DLIBRARY={library}", f"-DOLD_RPATH={current}", f"-DNEW_RPATH={relative}", "-P", script)
        if subprocess.check_output(["patchelf", "--print-rpath", str(library)], text=True).strip() != relative:
            raise ValueError("Non-relocatable library search path")
    if PRIVATE_PATH.search(library.read_bytes()):
        raise ValueError("Absolute build path remains in shared library")


def upstream(path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        run("git", "clone", "--no-checkout", "https://github.com/qhull/qhull.git", path)
        run("git", "-C", path, "checkout", "--detach", REV)
    if (path / ".git").exists():
        actual = subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
        if actual != REV or subprocess.check_output(["git", "-C", str(path), "status", "--porcelain"], text=True):
            raise ValueError("Qhull reference must be the clean pinned revision")
    files = sorted(p for p in (path / "src").rglob("*") if p.is_file()) + [path / "COPYING.txt"]
    if digest_files(path, files) != SOURCE_DIGEST:
        raise ValueError("Qhull reference files differ from the pinned source")
    return path


def compile_objects(output, mojo, mojo_flags, mojo_units, cc, c_flags, c_units):
    output.mkdir(exist_ok=True)
    def build_mojo(path):
        obj = output / (path.stem + ".o")
        # Mojo keeps the source path of a failed check's message as it is given.
        run(mojo, *mojo_flags, path.relative_to(ROOT), "-o", obj, cwd=ROOT)
        return obj
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    limit = int(os.environ.get("MAX_JOBS", available))
    if limit < 1:
        raise ValueError("MAX_JOBS must be positive")
    workers = max(1, min(len(mojo_units), available, limit))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        objects = list(pool.map(build_mojo, mojo_units))
    for path in c_units:
        obj = output / (path.stem + "_c.o")
        run(cc, *c_flags, "-c", path, "-o", obj)
        objects.append(obj)
    return objects


def archive_objects(path, objects, apple):
    path.unlink(missing_ok=True)
    # Deterministic member timestamps, UID/GID and archive symbol table.
    # Apple's cctools ar does not support D; the locked LLVM tools do.
    command = ["llvm-ar", "--format=darwin"] if apple else ["ar"]
    run(*command, "rcsD", path, *objects)


def build(output, source):
    apple = platform.system() == "Darwin"
    mojo = os.environ.get("MOJO", shutil.which("mojo"))
    if not mojo:
        raise RuntimeError("Activate the locked Pixi environment first")
    compiler = subprocess.check_output([mojo, "--version"], text=True).strip()
    if compiler != COMPILER:
        raise RuntimeError(f"Expected {COMPILER}, got {compiler}")
    prefix = Path(os.environ.get("MODULAR_LIB", str(Path(mojo).resolve().parent.parent / "lib")))
    runtime = prefix / runtime_name(apple)
    if not runtime.is_file():
        raise RuntimeError(f"Missing runtime: {runtime}")
    cc = os.environ.get("CC", "cc")
    output.mkdir(parents=True, exist_ok=True)
    headers = source / "src/libqhull_r"
    check_layout(headers)
    if apple:
        target_flags = ["--target-cpu=apple-m1", "--target-triple=arm64-apple-macosx15.0.0"]
    elif platform.machine() == "aarch64":
        target_flags = ["--target-cpu=generic"]
    else:
        target_flags = ["--target-cpu=sandybridge", "--target-features=+avx,-avx2,-fma"]
    flags = ["build", "--Werror", "--fp-mode=contract=off", "--num-threads", "1",
             "--optimization-level", "3", "-D", "ASSERT=none", "--emit", "object",
             "-I", "qhull", *target_flags]
    c_flags = ["-O2", "-ffp-contract=off", "-fPIC", "-I", headers, "-I", prefix.parent / "include"]
    if apple:
        c_flags.append("-mmacosx-version-min=15.0")
    elif platform.machine() == "aarch64":
        c_flags.append("-march=armv8-a")
    units = sorted((ROOT / "abi").glob("*.mojo"))
    variadic = ROOT / "abi/variadic.c"
    inputs = compile_objects(output / "objects", mojo, flags, units, cc, c_flags, [variadic])
    filename, aliasname = library_names(apple)
    library = output / filename
    alias = output / aliasname
    manifest = (ROOT / "abi/libqhull_r.map").read_text()
    symbols = set(re.findall(r"^\s+(\w+);$", manifest, re.M)) | MOJO_EXPORTS
    if apple:
        exports = output / "exports.txt"
        exports.write_text("".join("_" + name + "\n" for name in sorted(symbols)))
        run(cc, "-mmacosx-version-min=15.0", "-dynamiclib", "-Wl,-install_name,@rpath/" + filename, "-Wl,-exported_symbols_list," + str(exports), "-Wl,-rpath,@loader_path/..", "-o", library, *inputs, runtime)
    else:
        exports = output / "exports.map"
        exports.write_text(manifest.replace("  local:", "".join(f"    {name};\n" for name in sorted(MOJO_EXPORTS)) + "  local:"))
        run(cc, "-shared", "-fPIC", "-Wl,-z,defs", "-Wl,-Bsymbolic", "-Wl,-soname," + filename,
            "-Wl,--version-script," + str(exports), "-Wl,--disable-new-dtags", "-Wl,-rpath,$ORIGIN/..",
            "-o", library, *inputs, "-lm", runtime)
    normalize_library(library, "@loader_path/.." if apple else "$ORIGIN/..")
    alias.unlink(missing_ok=True)
    alias.symlink_to(library.name)
    archive = output / STATIC_LIBRARY
    archive_objects(archive, inputs, apple)
    # Separate static ABI for callers that replace upstream Qhull callbacks.
    # The normal shared/static library and pure Mojo core never use this mode.
    compat_units = [path for path in units if path.name not in {"consumer.mojo", "usermem_r.mojo"}]
    compat_units.append(ROOT / "compat/defaults.mojo")
    compat_inputs = compile_objects(
        output / "callback-objects", mojo, [*flags, "-D", "QHULL_CALLBACKS=true"], compat_units,
        cc, [*c_flags, "-DQHULL_CALLBACKS=1"], [variadic, ROOT / "compat/callbacks.c"],
    )
    compat_archive = output / CALLBACK_LIBRARY
    archive_objects(compat_archive, compat_inputs, apple)
    helper_flags = target_flags if apple else [*target_flags, "-Xlinker", "--disable-new-dtags"]
    helper = output / "qhull-mojo-build"
    env = os.environ.copy()
    if apple:
        env["MACOSX_DEPLOYMENT_TARGET"] = "15.0"
    run(mojo, "build", "--Werror", "-g0", "-D", "ASSERT=none", *helper_flags, "-Xlinker", "-rpath", "-Xlinker",
        "@loader_path/../lib" if apple else "$ORIGIN/../lib",
        "tools/qhull_mojo_build.mojo", "-o", helper, cwd=ROOT, env=env)
    if apple:
        load_commands = subprocess.check_output(["otool", "-l", helper], text=True)
        if re.findall(r"\bminos\s+(\S+)", load_commands) != ["15.0"]:
            raise RuntimeError("qhull-mojo-build must target macOS 15.0")
    print(f"Built {library}, {archive} and {compat_archive} with {compiler}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=ROOT / "build")
    parser.add_argument("--upstream", type=Path, default=ROOT / ".build/upstream")
    args = parser.parse_args()
    build(args.output.resolve(), upstream(args.upstream.resolve()))
