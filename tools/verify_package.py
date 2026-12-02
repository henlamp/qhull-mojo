"""Install an exact Conda package by name into a fresh Pixi workspace."""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

from project import ROOT, CHANNEL, CHANNELS, VERSION, native_subdir, sha, run
from release import (BUILD_STRING, FILENAME, PUBLISH_URL, check_tag, inspect,
                     index_channel, installed_receipt, qualified_package, require_clean)


def verify(channel, receipt_dir, published=None, tag=None):
    if tag is not None:
        check_tag(tag)
        require_clean()
    if published is not None and (published != PUBLISH_URL or tag is None):
        raise ValueError("Published verification requires the matching release tag and channel")
    with tempfile.TemporaryDirectory(prefix="qhull-consumer-", dir=ROOT / ".build") as work:
        directory = Path(work)
        project = directory / "project"
        project.mkdir()
        subdir = native_subdir()
        receipt_dir.mkdir(parents=True, exist_ok=True)
        receipt_path = receipt_dir / f"{'published' if published else 'verified'}-{subdir}.json"
        receipt_path.unlink(missing_ok=True)
        artifact = channel / subdir / FILENAME
        # Unique channel URL and freshly indexed bytes prevent stale repodata
        # or a prior build with the same development filename from being used.
        env = os.environ.copy()
        if published:
            expected, validation = qualified_package(subdir)
            if expected.resolve() != artifact.resolve():
                raise ValueError("Published verification requires the qualified release artifact")
            digest = validation["sha256"]
            channel_url = published
            env["PIXI_CACHE_DIR"] = str(directory / "cache/pixi")
            env["RATTLER_CACHE_DIR"] = str(directory / "cache/rattler")
        else:
            digest = sha(artifact)
            validation = inspect(artifact, subdir)
            isolated = directory / "channel"
            (isolated / subdir).mkdir(parents=True)
            shutil.copy2(artifact, isolated / subdir / artifact.name)
            index_channel(isolated)
            channel_url = isolated.as_uri()
        def pixi(*args):
            run("pixi", *args, cwd=project, env=env)
        # Declare the package's platform floor in the consumer manifest; Pixi's
        # default solve target can be older than the actual machine.
        target = '{ name = "apple-silicon", platform = "osx-arm64", macos = "15.0" }' if subdir == "osx-arm64" else '{ name = "linux-x86", platform = "linux-64", glibc = "2.34" }'
        (project / "pixi.toml").write_text(
            '[workspace]\nname = "qhull-consumer"\nchannels = ['
            + ", ".join(json.dumps(url) for url in (channel_url, *CHANNELS))
            + f"]\nplatforms = [{target}]\n"
        )
        packages = (f"qhull-mojo=={VERSION}={BUILD_STRING}", "c-compiler==2.0.0", "pkg-config==0.29.2", "python==3.12.13")
        attempts = 6 if published else 1
        for attempt in range(attempts):
            result = subprocess.run(["pixi", "add", *packages], cwd=project, env=env, check=False)
            if result.returncode == 0:
                break
            if attempt == attempts - 1:
                raise RuntimeError("Package could not be installed by name")
            pixi("clean", "cache", "--repodata", "--yes")
            time.sleep(min(20, 5 * (attempt + 1)))
        for name in ("tests/consumer.c", "tests/compat_callbacks.c", "tests/installed.py", "examples/hull.mojo", "tests/api_reference.mojo",
                     "tests/mojo_api.mojo", "tools/cases.py", "tools/api_reference.py"):
            destination = project / name
            destination.parent.mkdir(exist_ok=True)
            shutil.copy2(ROOT / name, destination)
        prefix = project / ".pixi/envs/default"
        pixi("run", "python", "tests/installed.py", prefix)
        metadata = list((prefix / "conda-meta").glob("qhull-mojo-*.json"))
        if len(metadata) != 1:
            raise RuntimeError("Expected exactly one installed qhull-mojo package")
        info = json.loads(metadata[0].read_text())
        if info["version"] != VERSION or info["build"] != BUILD_STRING:
            raise RuntimeError("Wrong installed package")
        if info.get("sha256") != digest:
            raise RuntimeError(f"Installed package hash {info.get('sha256')} differs from {digest}")
        print(f"PASS: fresh Pixi consumer, {info['name']} {info['version']} {info['build']}")
        receipt = installed_receipt(subdir, digest, validation)
        receipt_path.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("channel", type=Path, nargs="?", default=CHANNEL)
    parser.add_argument("--receipt-dir", type=Path, default=ROOT / ".build")
    parser.add_argument("--tag")
    parser.add_argument("--published-channel")
    args = parser.parse_args()
    verify(args.channel, args.receipt_dir, args.published_channel, args.tag)
