"""Exercise the installed shared library, archive and Mojo module."""
# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
import os
import platform
import re
import shlex
import subprocess
import sys
from pathlib import Path


def run(*args, **kwargs):
    subprocess.run(list(map(str, args)), check=True, **kwargs)


def pkg_config(*args, package="qhull-mojo"):
    return shlex.split(subprocess.check_output(["pkg-config", *args, package], text=True))


def check(prefix):
    root = Path(__file__).resolve().parents[1]
    lib = prefix / "lib/qhull-mojo"
    apple = platform.system() == "Darwin"
    cc = shlex.split(os.environ.get("CC", "cc"))
    flags = [*cc, *(["-mmacosx-version-min=15.0"] if apple else []), *pkg_config("--cflags"), root / "tests/consumer.c"]
    run(*flags, *pkg_config("--libs"), "-lm", "-ldl", "-o", "consumer")
    suffix = ".dylib" if apple else ".so"
    env = dict(os.environ, QHULL_EXPECT_LIBRARY=str(lib / ("libqhull_mojo_r" + suffix)))
    run("./consumer", env=env)

    static = pkg_config("--static", "--libs")
    static[static.index("-lqhull_mojo_r")] = str(lib / "libqhull_mojo_r.a")
    run(*flags, *static, "-ldl", "-o", "static-consumer")
    symbols = subprocess.check_output(["nm", "-g", "static-consumer"], text=True)
    if not re.search(r"(?m)^\s*[0-9a-fA-F]+\s+T\s+_?qh_new_qhull$", symbols):
        raise ValueError("Static consumer does not define qh_new_qhull")
    env.pop("QHULL_EXPECT_LIBRARY", None)
    run("./static-consumer", env=env)
    callbacks = "qhull-mojo-callbacks"
    run(*cc, *(["-mmacosx-version-min=15.0"] if apple else []), *pkg_config("--cflags", package=callbacks),
        root / "tests/compat_callbacks.c", *pkg_config("--libs", package=callbacks),
        "-ldl", "-o", "callback-consumer")
    run("./callback-consumer")

    run("qhull-mojo-build", root / "examples/hull.mojo", "-o", "mojo-consumer")
    run("./mojo-consumer")
    run("qhull-mojo-build", root / "tests/mojo_api.mojo", "-o", "mojo-api")
    run("./mojo-api")
    readme = (prefix / "share/qhull-mojo/README.md").read_text()
    examples = re.findall(r"^```mojo\n(.*?)^```", readme, re.M | re.S)
    assert len(examples) == 1
    example = Path("readme example.mojo")
    example.write_text(examples[0])
    run("qhull-mojo-build", example, "-o", "readme consumer")
    vertices, volume = subprocess.check_output(["./readme consumer"], text=True).split()
    assert int(vertices) == 4 and abs(float(volume) - 1.0 / 6.0) < 1e-13
    rejected = subprocess.run(["qhull-mojo-build", str(example), "--unknown", "value"], capture_output=True)
    assert rejected.returncode == 2 and b"Unknown or repeated option" in rejected.stderr
    run("qhull-mojo-build", root / "tests/api_reference.mojo", "-o", "api-consumer")
    run(sys.executable, root / "tools/api_reference.py", "./api-consumer", prefix / "share/qhull-mojo/validation.json")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
