"""Install a native Qhull Mojo library without replacing the system Qhull."""
import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path

from build import build, normalize_library, upstream
from check import check
from dependency_lock import check_environment, LOCK
from project import ROOT, REV, VERSION, CALLBACK_LIBRARY, fingerprint, library_files, native_subdir


def resolved_environment(prefix):
    records = []
    for path in sorted((prefix / "conda-meta").glob("*.json")):
        info = json.loads(path.read_text())
        records.append({key: info[key] for key in ("name", "version", "build", "subdir", "sha256", "md5") if key in info})
    if not records:
        raise ValueError("Missing resolved Conda environment metadata")
    return records


def write_pkg_configs(directory):
    directory.mkdir(exist_ok=True)
    runtime = "-L${prefix}/lib -lKGENCompilerRTShared -lm -Wl,-rpath,${prefix}/lib"
    configs = (
        ("qhull-mojo", "Reentrant Qhull geometry in Mojo",
         "-L${libdir} -lqhull_mojo_r -Wl,-rpath,${libdir}", runtime),
        ("qhull-mojo-callbacks", "Qhull with replaceable C callbacks",
         f"${{libdir}}/{CALLBACK_LIBRARY} {runtime}", None),
    )
    for name, description, libs, private in configs:
        lines = [
            "prefix=${pcfiledir}/../..",
            "libdir=${prefix}/lib/qhull-mojo",
            "includedir=${prefix}/include/qhull-mojo", "",
            f"Name: {name}", f"Description: {description}", f"Version: {VERSION}",
            f"Libs: {libs}",
        ]
        if private:
            lines.append(f"Libs.private: {private}")
        lines.append("Cflags: -I${includedir}")
        (directory / f"{name}.pc").write_text("\n".join(lines) + "\n")


def install(prefix, source):
    environments = {"build": resolved_environment(Path(os.environ["BUILD_PREFIX"])),
                    "host": resolved_environment(prefix)}
    check_environment(native_subdir(), environments)
    output = ROOT / "build"
    build(output, source)
    report = check(output, source, ROOT / ".build/package-native-tests")
    # Keep wall-clock timings in the local test report/log, not the package.
    # Timing values cannot be reproduced from identical sources and toolchains.
    report["benchmark"] = [{k: v for k, v in row.items() if not k.endswith("_seconds")}
                           for row in report["benchmark"]]
    apple = native_subdir() == "osx-arm64"
    library = prefix / "lib/qhull-mojo"
    include = prefix / "include/qhull-mojo/libqhull_r"
    for directory in (library, include):
        directory.mkdir(parents=True, exist_ok=True)
    for name in library_files(apple):
        shutil.copy2(output / name, library / name, follow_symlinks=False)
    for header in (source / "src/libqhull_r").glob("*.h"):
        shutil.copy2(header, include / header.name)
    write_pkg_configs(prefix / "lib/pkgconfig")
    modules = prefix / "lib/mojo"
    modules.mkdir(parents=True, exist_ok=True)
    subprocess.run(["mojo", "precompile", "--Werror", "src/qhull_mojo", "-o", str(modules / "qhull_mojo.mojoc")], cwd=ROOT, check=True)
    entry = prefix / "bin/qhull-mojo-build"
    entry.parent.mkdir(exist_ok=True)
    shutil.copy2(output / "qhull-mojo-build", entry)
    normalize_library(entry, "@loader_path/../lib" if apple else "$ORIGIN/../lib")
    share = prefix / "share/qhull-mojo"
    share.mkdir(parents=True, exist_ok=True)
    for name in ("README.md", "COPYING.txt", "LICENSE-APACHE", "NOTICE", "pixi.lock", "pixi.toml"):
        shutil.copy2(ROOT / name, share)
    shutil.copy2(ROOT / "conda.recipe/recipe.yaml", share / "recipe.yaml")
    shutil.copy2(LOCK, share / "build-lock.json")
    shutil.copy2(ROOT / "examples/hull.mojo", share / "example.mojo")
    report.update(source_sha256=fingerprint(), upstream_revision=REV,
                  compiler=subprocess.check_output(["mojo", "--version"], text=True).strip(),
                  environments=environments)
    (share / "validation.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", required=True, type=Path)
    parser.add_argument("--upstream", required=True, type=Path)
    args = parser.parse_args()
    install(args.prefix.resolve(), upstream(args.upstream.resolve()))
