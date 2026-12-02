"""Inspect packages, export the community recipe and assemble a qualified release."""
import argparse
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import yaml

from api_reference import validated_cases
from dependency_lock import locked_recipe, check_environment, LOCK
from cases import native_cases, case_identity
from project import (ROOT, RECIPE, CHANNEL, CHANNELS, VERSION, REV, COMPILER, HOSTS,
                     PRIVATE_PATH, fingerprint, library_files, native_subdir, run, sha)

RECIPE_DATA = yaml.safe_load(RECIPE.read_text())
if RECIPE_DATA["package"]["version"] != VERSION:
    raise ValueError("Recipe and Pixi versions differ")
BUILD_STRING = RECIPE_DATA["build"]["string"]
SUBDIRS = tuple(HOSTS)
FILENAME = f"qhull-mojo-{VERSION}-{BUILD_STRING}.conda"
PUBLISH_CHANNEL = "henlamp/mojo"
PUBLISH_URL = f"https://prefix.dev/{PUBLISH_CHANNEL}"
SECRET_MARKER = re.compile(rb"-----BEGIN [A-Z ]*PRIVATE KEY-----|gh[pousr]_[A-Za-z0-9]{20,}")
NATIVE_CHECKS = ("status", "reentrant_and_static", "abi_adapter", "mojo_consumer", "coexistence",
                 "sort_order", "native_core", "format_types", "native_layout", "cleanup_out_pointers",
                 "mesh_sequence", "replaceable_callbacks", "cpp_compatibility")


def index_channel(channel):
    run("rattler-index", "--force", "fs", channel)
    # Remove stale compressed repodata after a rebuild.
    for subdir in (*SUBDIRS, "noarch"):
        for name in ("repodata.json.zst", "repodata.json.bz2", "repodata_shards.msgpack.zst"):
            (channel / subdir / name).unlink(missing_ok=True)


def require_clean():
    if subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True):
        raise ValueError("Release requires clean committed sources")


def validate_request(tag, ref, publish, repository):
    if tag != f"v{VERSION}":
        raise ValueError(f"Expected release tag v{VERSION}")
    if publish not in {"true", "false"}:
        raise ValueError("Publishing must be explicitly enabled or disabled")
    if publish == "true" and (ref != f"refs/tags/{tag}" or repository != "henlamp/qhull-mojo"):
        raise ValueError("Publishing requires the matching henlamp version-tag workflow")


def check_tag(tag):
    if tag != f"v{VERSION}":
        raise ValueError(f"Expected release tag v{VERSION}")
    actual = subprocess.check_output(["git", "rev-parse", f"refs/tags/{tag}^{{commit}}"],
                                     cwd=ROOT, text=True).strip()
    if actual != head():
        raise ValueError("Release tag does not identify this checkout")


def package(output, tag=None):
    if tag is not None:
        check_tag(tag)
        require_clean()
    with tempfile.TemporaryDirectory(prefix="qhull-locked-recipe-") as directory:
        recipe = locked_recipe(RECIPE_DATA)
        recipe["source"][0] = {"path": str(ROOT)}
        path = Path(directory) / "recipe.yaml"
        path.write_text(yaml.safe_dump(recipe, sort_keys=False))
        run("rattler-build", "build", "--no-include-recipe", "--recipe", path,
            "--output-dir", output, *(arg for channel in CHANNELS for arg in ("-c", channel)), cwd=ROOT)
    index_channel(output)


def head():
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def require_native_acceptance(report, subdir):
    if report["host"] != list(HOSTS[subdir]) or report["compiler"] != COMPILER:
        raise ValueError("Native host or compiler identity mismatch")
    if (any(report.get(key) != "passed" for key in NATIVE_CHECKS)
            or report["source_sha256"] != fingerprint() or report["upstream_revision"] != REV):
        raise ValueError("Missing or stale native acceptance")


def inspect(artifact, subdir):
    with tempfile.TemporaryDirectory(prefix="package-inspection-", dir=ROOT / ".build") as temp:
        directory = Path(temp)
        run("rattler-build", "package", "extract", artifact, "--dest", directory)
        metadata = json.loads((directory / "info/index.json").read_text())
        if (metadata["name"], metadata["version"], metadata["build"], metadata["subdir"]) != ("qhull-mojo", VERSION, BUILD_STRING, subdir):
            raise ValueError("Unexpected package metadata")
        if ("mojo-compiler ==1.2.0" not in metadata["depends"]
                or any(p.split()[0] in {"python", "libffi"} for p in metadata["depends"])
                or metadata["license"] != RECIPE_DATA["about"]["license"]):
            raise ValueError("Unexpected package runtime dependencies or license")
        for name in ("COPYING.txt", "LICENSE-APACHE", "NOTICE"):
            if (directory / "info/licenses" / name).read_bytes() != (ROOT / name).read_bytes():
                raise ValueError(f"Missing or changed license: {name}")
            if (directory / "share/qhull-mojo" / name).read_bytes() != (ROOT / name).read_bytes():
                raise ValueError(f"Missing or changed documentation license: {name}")
        report = json.loads((directory / "share/qhull-mojo/validation.json").read_text())
        require_native_acceptance(report, subdir)
        expected = [dict(case_identity(*case), status="passed", reference_exit=case[3], mojo_exit=case[3]) for case in native_cases()]
        if report["exports"] != 486 or report["cases"] != expected:
            raise ValueError("Incomplete C reference comparisons")
        list(validated_cases(report))
        for kind in ("build", "host"):
            records = report["environments"][kind]
            if not records or any(not all(r.get(k) for k in ("name", "version", "build", "subdir")) or not (r.get("sha256") or r.get("md5")) for r in records):
                raise ValueError(f"Incomplete resolved {kind} dependency metadata")
        check_environment(subdir, report["environments"])
        if (directory / "share/qhull-mojo/build-lock.json").read_bytes() != LOCK.read_bytes():
            raise ValueError("Missing or changed build dependency lock")
        lib = directory / "lib/qhull-mojo"
        if {p.name for p in lib.iterdir()} != set(library_files(subdir == "osx-arm64")):
            raise ValueError("Unexpected installed library identities")
        for path in directory.rglob("*"):
            if path.is_file():
                data = path.read_bytes()
                if PRIVATE_PATH.search(data) or SECRET_MARKER.search(data):
                    raise ValueError(f"Local path or credential in package: {path.relative_to(directory)}")
        return report


def community(output):
    require_clean()
    recipe = locked_recipe(RECIPE_DATA)
    recipe["source"][0] = {"git": "https://github.com/henlamp/qhull-mojo.git", "rev": head()}
    output.mkdir(parents=True, exist_ok=True)
    (output / "recipe.yaml").write_text(json.dumps(recipe, indent=2) + "\n")


def installed_receipt(subdir, digest, report):
    return {"status": "passed", "subdir": subdir, "sha256": digest,
            "source_commit": head(), "recipe_sha256": sha(RECIPE), "fresh_environment": True,
            "source_sha256": report["source_sha256"], "c_consumer": "passed",
            "static_consumer": "passed", "callback_consumer": "passed",
            "mojo_consumer": "passed", "api_reference": "passed"}


def qualified_package(subdir):
    if subdir not in SUBDIRS:
        raise ValueError("Unsupported package platform")
    artifact = CHANNEL / subdir / FILENAME
    if not artifact.is_file() or artifact.is_symlink():
        raise ValueError(f"Missing regular package for {subdir}")
    receipt_path = ROOT / ".build" / f"verified-{subdir}.json"
    if not receipt_path.is_file() or receipt_path.is_symlink():
        raise ValueError(f"Missing regular installation receipt for {subdir}")
    receipt = json.loads(receipt_path.read_text())
    report = inspect(artifact, subdir)
    if receipt != installed_receipt(subdir, sha(artifact), report):
        raise ValueError(f"Missing fresh-installed acceptance for {subdir}")
    return artifact, receipt


def publish(tag):
    validate_request(tag, os.environ.get("GITHUB_REF", ""),
                     os.environ.get("REQUEST_PUBLISH", ""), os.environ.get("GITHUB_REPOSITORY", ""))
    if os.environ.get("REQUEST_PUBLISH") != "true":
        raise ValueError("Publishing must be explicitly enabled")
    check_tag(tag)
    require_clean()
    artifact, _ = qualified_package(native_subdir())
    run("rattler-build", "upload", "prefix", "--skip-existing", "--channel", PUBLISH_CHANNEL, artifact)


def assemble(output, tag=None):
    require_clean()
    if tag is not None:
        check_tag(tag)
    packages = []
    for subdir in SUBDIRS:
        artifact, receipt = qualified_package(subdir)
        packages.append((subdir, artifact, receipt))
    output.mkdir(parents=True, exist_ok=True)
    manifest = {"version": VERSION, "commit": head(), "source_sha256": fingerprint(), "packages": []}
    for subdir, artifact, receipt in packages:
        destination = output / f"{subdir}-{FILENAME}"
        shutil.copy2(artifact, destination)
        manifest["packages"].append({"path": destination.name, "sha256": sha(destination), "installed": receipt})
    source = output / f"qhull-mojo-{VERSION}-source.tar.gz"
    subprocess.run(["git", "archive", "--format=tar.gz", f"--prefix=qhull-mojo-{VERSION}/", f"--output={source}", "HEAD"], cwd=ROOT, check=True)
    manifest["source_archive"] = {"path": source.name, "sha256": sha(source)}
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    files = [source, output / "manifest.json", *(output / p["path"] for p in manifest["packages"])]
    (output / "SHA256SUMS").write_text("".join(f"{sha(p)}  {p.relative_to(output)}\n" for p in files))
    community(output / "community-recipe")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("request", "package", "community", "assemble", "publish"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--tag")
    args = parser.parse_args()
    if args.command == "request":
        validate_request(args.tag, os.environ.get("GITHUB_REF", ""),
                         os.environ.get("REQUEST_PUBLISH", ""), os.environ.get("GITHUB_REPOSITORY", ""))
        check_tag(args.tag)
    elif args.command == "publish":
        publish(args.tag)
    else:
        if args.output is None:
            parser.error(f"{args.command} requires --output")
        if args.command == "community":
            community(args.output.resolve())
        else:
            {"package": package, "assemble": assemble}[args.command](args.output.resolve(), args.tag)
