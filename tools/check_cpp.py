"""Link the pinned upstream C++ wrapper to the callback-compatible archive."""
import argparse
import os
import shutil
import subprocess
from pathlib import Path

from build import upstream
from project import ROOT, CALLBACK_LIBRARY, native_subdir, runtime_name


def check_cpp(library, source, output):
    apple = native_subdir() == "osx-arm64"
    cxx = os.environ.get("CXX", shutil.which("c++"))
    if not cxx:
        raise RuntimeError("C++ compiler not available")
    runtime = Path(os.environ.get("MODULAR_LIB", str(Path(shutil.which("mojo")).resolve().parent.parent / "lib")))
    # usermem_r-cpp.cpp is the optional custom exit/allocator unit. Its pinned
    # upstream version omits these standard declarations; supply them without
    # changing the upstream sources.
    sources = sorted(p for p in (source / "src/libqhullcpp").glob("*.cpp") if p.name != "qt-qhull.cpp")
    flags = ["-mmacosx-version-min=15.0"] if apple else ["-mavx"]
    output.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([cxx, "-std=c++11", "-O2", "-ffp-contract=off", *flags, "-include", "cstdio", "-include", "cstdarg",
                    "-I", str(source / "src"), str(ROOT / "tests/compat_cpp.cpp"),
                    *map(str, sources), str(library / CALLBACK_LIBRARY),
                    str(runtime / runtime_name(apple)), "-lm", "-ldl", "-Wl,-rpath," + str(runtime),
                    "-o", str(output)], check=True)
    subprocess.run([str(output)], check=True, timeout=30)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, default=ROOT / "build")
    parser.add_argument("--upstream", type=Path, default=ROOT / ".build/upstream")
    parser.add_argument("--output", type=Path, default=ROOT / ".build/cpp-consumer")
    args = parser.parse_args()
    check_cpp(args.library.resolve(), upstream(args.upstream.resolve()), args.output.resolve())
