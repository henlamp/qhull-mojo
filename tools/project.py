"""Shared project metadata and native build helpers."""
import hashlib
import platform
import re
import subprocess
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RECIPE = ROOT / "conda.recipe/recipe.yaml"
CHANNEL = ROOT / ".build/packages"
MANIFEST = tomllib.loads((ROOT / "pixi.toml").read_text())
VERSION = MANIFEST["workspace"]["version"]
CHANNELS = MANIFEST["workspace"]["channels"]
REV = "d1c2fc0caa5f644f3a0f220290d4a868c68ed4f6"
SOURCE_DIGEST = "bb93e6f7b8e3a80621388feb3942239e08f6dce50ff4a261f4ac7fd7cc32cf99"
COMPILER = "Mojo 1.3.0 (421b1046)"
STATIC_LIBRARY = "libqhull_mojo_r.a"
CALLBACK_LIBRARY = "libqhull_mojo_callbacks_r.a"
MOJO_EXPORTS = {"qhm_compute", "qhm_free", "qhm_vertices", "qhm_facets", "qhm_area",
                "qhm_volume", "qhm_vertex", "qhm_facet_index", "qhm_copy_indices",
                "qhm_workspace_create", "qhm_workspace_free", "qhm_workspace_compute", "qhm_batch_compute",
                "qhm_halfspace_compute", "qhm_halfspace_free", "qhm_halfspace_count", "qhm_halfspace_copy",
                "qhm_inradius", "qhm_workspace_inradius"}
HOSTS = {"osx-arm64": ("Darwin", "arm64"), "linux-64": ("Linux", "x86_64")}
PRIVATE_PATH = re.compile(rb"/(?:Users|home)/[A-Za-z0-9_.-]+/")


def native_subdir():
    host = (platform.system(), platform.machine())
    for subdir, target in HOSTS.items():
        if host == target:
            return subdir
    raise ValueError(f"Unsupported native target: {host}")


def reference_target_flags():
    if platform.system() == "Darwin":
        return ["-mmacosx-version-min=15.0"]
    if platform.machine() == "aarch64":
        return ["-march=armv8-a"]
    return ["-mavx"]


def library_names(apple):
    return ("libqhull_mojo_r.8.0.dylib", "libqhull_mojo_r.dylib") if apple else (
        "libqhull_mojo_r.so.8.0", "libqhull_mojo_r.so")


def library_files(apple):
    return (*library_names(apple), STATIC_LIBRARY, CALLBACK_LIBRARY)


def runtime_name(apple):
    return "libKGENCompilerRTShared.dylib" if apple else "libKGENCompilerRTShared.so"


def run(*args, **kwargs):
    subprocess.run(list(map(str, args)), check=True, **kwargs)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def digest_files(root, paths):
    digest = hashlib.sha256()
    for path in paths:
        digest.update(path.relative_to(root).as_posix().encode() + b"\0" + bytes.fromhex(sha(path)))
    return digest.hexdigest()


def fingerprint(root=ROOT):
    paths = [root / name for name in ("README.md", "NOTICE", "COPYING.txt", "LICENSE-APACHE", "pixi.toml", "pixi.lock")]
    for name in ("abi", "compat", "qhull", "src", "tools", "tests", "examples", "conda.recipe"):
        paths.extend(p for p in (root / name).rglob("*") if p.is_file()
                     and "__pycache__" not in p.relative_to(root).parts)
    return digest_files(root, sorted(paths))
