"""Exercise the release gate without uploading packages."""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import release
import verify_package
from dependency_lock import LOCK, locked_recipe, check_environment


class ReleaseContracts(unittest.TestCase):
    tag = f"v{release.VERSION}"
    repo = "henlamp/qhull-mojo"
    commit = "a" * 40

    def test_request(self):
        release.validate_request(self.tag, "refs/heads/main", "false", self.repo)
        release.validate_request(self.tag, f"refs/tags/{self.tag}", "true", self.repo)
        for tag, ref, publish, repository in (
            ("v0.0.0", "refs/heads/main", "false", self.repo),
            (self.tag, "refs/heads/main", "true", self.repo),
            (self.tag, f"refs/tags/{self.tag}", "true", "other/qhull-mojo"),
            (self.tag, f"refs/tags/{self.tag}", "", self.repo),
        ):
            with self.assertRaises(ValueError):
                release.validate_request(tag, ref, publish, repository)

    def test_tag_matches_checkout(self):
        with patch.object(release, "head", return_value=self.commit), patch.object(
            release.subprocess, "check_output", return_value="b" * 40
        ):
            with self.assertRaisesRegex(ValueError, "does not identify"):
                release.check_tag(self.tag)

    def test_receipt_requires_exact_package_commit_and_recipe(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            channel = root / ".build/packages"
            subdir = "osx-arm64"
            artifact = channel / subdir / release.FILENAME
            artifact.parent.mkdir(parents=True)
            artifact.write_bytes(b"checked package")
            report = {"source_sha256": "c" * 64}
            with patch.object(release, "ROOT", root), patch.object(release, "CHANNEL", channel), patch.object(
                release, "head", return_value=self.commit
            ), patch.object(release, "inspect", return_value=report):
                receipt = release.installed_receipt(subdir, release.sha(artifact), report)
                target = root / ".build" / f"verified-{subdir}.json"
                with self.assertRaisesRegex(ValueError, "installation receipt"):
                    release.qualified_package(subdir)
                target.write_text(json.dumps(receipt))
                self.assertEqual(release.qualified_package(subdir), (artifact, receipt))
                for key in ("source_commit", "recipe_sha256", "sha256"):
                    target.write_text(json.dumps(dict(receipt, **{key: "bad"})))
                    with self.assertRaisesRegex(ValueError, "fresh-installed acceptance"):
                        release.qualified_package(subdir)

    def test_assemble_requires_both_platforms_before_output(self):
        with tempfile.TemporaryDirectory() as temp, patch.object(release, "require_clean"), patch.object(
            release, "qualified_package", side_effect=[(Path("first.conda"), {}), ValueError("missing second")]
        ):
            output = Path(temp) / "release"
            with self.assertRaisesRegex(ValueError, "missing second"):
                release.assemble(output)
            self.assertFalse(output.exists())

    def test_native_acceptance_requires_cpp(self):
        subdir = "osx-arm64"
        report = dict.fromkeys(release.NATIVE_CHECKS, "passed")
        report.update(host=list(release.HOSTS[subdir]), compiler=release.COMPILER,
                      source_sha256="c" * 64, upstream_revision=release.REV)
        with patch.object(release, "fingerprint", return_value=report["source_sha256"]):
            release.require_native_acceptance(report, subdir)
            report.pop("cpp_compatibility")
            with self.assertRaisesRegex(ValueError, "native acceptance"):
                release.require_native_acceptance(report, subdir)

    def test_no_upload_without_explicit_matching_tag(self):
        with patch.object(release, "check_tag"), patch.object(release, "require_clean"), patch.object(
            release, "qualified_package", return_value=(Path("artifact.conda"), {})
        ), patch.object(release, "run") as run, patch.dict(os.environ, {
            "GITHUB_REF": f"refs/tags/{self.tag}", "GITHUB_REPOSITORY": self.repo, "REQUEST_PUBLISH": "false"
        }):
            with self.assertRaises(ValueError):
                release.publish(self.tag)
            run.assert_not_called()
            os.environ["REQUEST_PUBLISH"] = "true"
            release.publish(self.tag)
            run.assert_called_once_with("rattler-build", "upload", "prefix", "--skip-existing", "--channel",
                                        release.PUBLISH_CHANNEL, Path("artifact.conda"))

    def test_published_verification_requires_tag_and_channel(self):
        with self.assertRaises(ValueError):
            verify_package.verify(Path("unused"), Path("unused"), release.PUBLISH_URL)
        with patch.object(verify_package, "check_tag"), patch.object(verify_package, "require_clean"):
            with self.assertRaises(ValueError):
                verify_package.verify(Path("unused"), Path("unused"), "https://example.com", self.tag)

    def test_build_dependency_lock(self):
        lock = json.loads(LOCK.read_text())
        recipe = locked_recipe(release.RECIPE_DATA)
        for subdir, index in (("osx-arm64", 0), ("linux-64", 1)):
            environments = {}
            for kind in ("build", "host"):
                rows = lock[subdir][kind]
                self.assertEqual(recipe["requirements"][kind][index]["then"],
                                 [f"{n} =={v} {b}" for n, v, b, _, _ in rows])
                environments[kind] = [dict(name=n, version=v, build=b, subdir=s,
                                           **{h.split(":")[0]: h.split(":")[1]})
                                      for n, v, b, s, h in rows]
            check_environment(subdir, environments)
            environments["host"][0]["build"] = "wrong"
            with self.assertRaisesRegex(ValueError, "dependency lock drift"):
                check_environment(subdir, environments)


if __name__ == "__main__":
    unittest.main()
