"""The whole pipeline, re-executed on the public test set, against its frozen outputs.

Plan task 0.4. The older golden checks compared stored files with stored files, so they
stayed green whatever the code did. Here every dataset of tests/data/public is run from
the raw reads through every stage it covers, in a fresh folder, and each contracted table
must be byte-identical to golden/public_*; a single changed cell fails the test. A change
that is meant to alter results re-freezes with scripts/refreeze.py, in a pull request of
its own.
"""

from __future__ import annotations

import subprocess
import sys
import unittest
from pathlib import Path

import pytest

from conftest import public_run

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from refreeze import DATASETS  # noqa: E402


class PublicGoldenIsCompleteTests(unittest.TestCase):
    """Runs everywhere, without tools: a missing golden must not let the check pass by skipping."""

    def test_every_dataset_has_every_stage_frozen(self):
        for name, (_, stages, dataset) in DATASETS.items():
            for stage in stages:
                with self.subTest(dataset=name, stage=stage):
                    frozen = ROOT / "golden" / dataset / stage
                    self.assertTrue(frozen.is_dir(), f"golden/{dataset}/{stage} is missing: run scripts/refreeze.py")
                    contents = [p for p in frozen.rglob("*") if p.is_file() and p.name != "PROVENANCE.txt"]
                    self.assertTrue(contents, f"golden/{dataset}/{stage} holds no contracted file")

    def test_the_public_inputs_are_in_the_repository(self):
        manifest = ROOT / "tests" / "data" / "public" / "MANIFEST.json"
        self.assertTrue(manifest.is_file())
        import json

        for part in json.loads(manifest.read_text(encoding="utf-8"))["parts"].values():
            for relative in part["outputs"]:
                self.assertTrue((ROOT / relative).is_file(), relative)


@pytest.mark.tools
class PublicRegressionTests(unittest.TestCase):
    def _check(self, name: str):
        _, stages, dataset = DATASETS[name]
        # Run from the raw reads in this session (conftest.public_run), never a stored run.
        out = public_run(name)
        failures = []
        for stage in stages:
            completed = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "golden.py"), "check", stage, "--from", str(out), "--dataset", dataset],
                cwd=str(ROOT), capture_output=True, text=True,
            )
            if completed.returncode != 0 or "SKIP" in completed.stdout:
                failures.append(completed.stdout.strip())
        self.assertFalse(failures, "\n\n".join(failures))

    def test_18s_otu(self):
        self._check("18s_otu")

    def test_18s_asv(self):
        self._check("18s_asv")

    def test_coi_otu(self):
        self._check("coi_otu")


if __name__ == "__main__":
    unittest.main()
