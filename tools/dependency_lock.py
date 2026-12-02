"""Use the exact native build and host dependency closures."""
import copy
import json

from project import ROOT

LOCK = ROOT / "conda.recipe/build-lock.json"


def records(values):
    return [[v["name"], v["version"], v["build"], v["subdir"],
             "sha256:" + v["sha256"] if v.get("sha256") else "md5:" + v["md5"]]
            for v in sorted(values, key=lambda v: v["name"])]


def check_environment(subdir, environments):
    expected = json.loads(LOCK.read_text())[subdir]
    for kind in ("build", "host"):
        actual = records(environments[kind])
        if actual != expected[kind]:
            missing = sorted(set(map(tuple, expected[kind])) - set(map(tuple, actual)))
            extra = sorted(set(map(tuple, actual)) - set(map(tuple, expected[kind])))
            raise ValueError(f"{subdir} {kind} dependency lock drift: missing={missing}, extra={extra}")


def locked_recipe(recipe):
    result = copy.deepcopy(recipe)
    lock = json.loads(LOCK.read_text())
    req = result["requirements"]
    # Pin all resolved packages, not just direct requirements. Runtime exports
    # from newly explicit transitive packages must not become direct runtime
    # requirements of Qhull; preserve the original compiler-related exports.
    for kind in ("build", "host"):
        req[kind] = [
            {"if": condition, "then": [f"{name} =={version} {build}"
                                     for name, version, build, _, _ in lock[subdir][kind]]}
            for subdir, condition in (("osx-arm64", "osx and arm64"), ("linux-64", "linux and x86_64"))
        ]
    direct = {"mojo-compiler", "c-compiler", "sysroot_linux-64", "patchelf", "cmake"}
    extra = {row[0] for envs in lock.values() for rows in envs.values() for row in rows} - direct
    req["ignore_run_exports"] = {"from_package": sorted(extra)}
    return result
