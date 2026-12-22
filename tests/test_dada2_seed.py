"""DADA2's error model is fitted with a fixed, recorded seed (plan task 0.5).

learnErrors(randomize = TRUE) draws the reads it trains on from R's RNG. With no seed, two
runs on the same inputs fitted different error models, and the thesis measured the result:
the same ASVs with total read counts 0.5% apart (section 4.6). These tests pin the three
places the seed has to be: in the R script before every learnErrors() call, on the Rscript
command line, and in the run record.
"""

from __future__ import annotations

import re
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from analysis.dada2_runner import DEFAULT_DADA2_SEED, R_SCRIPT, dada2_seed, run_dada2
from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths


def _fastq(path: Path) -> Path:
    path.write_text("@r1\nACGT\n+\n!!!!\n@r2\nACGT\n+\n!!!!\n", encoding="utf-8")
    return path


class SeedInTheRScriptTests(unittest.TestCase):
    def test_every_learn_errors_call_is_preceded_by_set_seed(self):
        lines = [line.strip() for line in R_SCRIPT.splitlines() if line.strip()]
        calls = [index for index, line in enumerate(lines) if "learnErrors(" in line and not line.startswith("#")]
        self.assertGreaterEqual(len(calls), 3, "PE forward, PE reverse and SE: three error models")
        for index in calls:
            self.assertEqual(lines[index - 1], "set.seed(dada2_seed)", f"learnErrors() without a seed before it: {lines[index]}")

    def test_the_seed_is_read_from_the_command_line(self):
        self.assertRegex(R_SCRIPT, r"dada2_seed <- as\.integer\(args\[12\]\)")


class SeedOnTheCommandLineTests(unittest.TestCase):
    def _run(self, seed=None):
        captured = {}
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)
            sample = Sample(
                internal_id="sample_001",
                display_label="Sample 1",
                paths=SamplePaths(r1=_fastq(temp_path / "s_R1.fastq"), r2=_fastq(temp_path / "s_R2.fastq")),
                mode=AnalysisMode.PE,
                marker=Marker.COI,
            )
            config = RunConfig(run_id="seed", samples=[sample], branch=AnalysisBranch.DADA2, output_dir=temp_path / "out")
            if seed is not None:
                config.dada2_params["seed"] = seed

            def fake_run(command, capture_output, text, check):
                del capture_output, text, check
                captured["command"] = list(command)
                return subprocess.CompletedProcess(command, 1, stdout="", stderr="")

            with patch("core.preflight.dada2_memory_shortfall", lambda *a, **k: None), \
                    patch("analysis.dada2_runner.subprocess.run", side_effect=fake_run):
                run_dada2([sample], config)
        return captured["command"]

    def test_the_default_seed_is_passed_to_rscript(self):
        command = self._run()
        # argv: Rscript --vanilla script.R, then args[1..14] of the R script: the seed is
        # args[12], args[13] the join of unmerged pairs (plan 2.2), args[14] the pooling (2.6).
        self.assertEqual(len(command), 3 + 14)
        self.assertEqual(command[3 + 11], str(DEFAULT_DADA2_SEED))
        self.assertEqual(command[3 + 12], "true")
        self.assertEqual(command[3 + 13], "false")

    def test_a_configured_seed_is_passed_to_rscript(self):
        self.assertEqual(self._run(seed=7)[3 + 11], "7")

    def test_an_empty_or_invalid_seed_falls_back_to_the_default(self):
        config = RunConfig(run_id="x", samples=[], branch=AnalysisBranch.DADA2, output_dir=Path("/tmp"))
        for value in ("", None, "abc"):
            config.dada2_params["seed"] = value
            self.assertEqual(dada2_seed(config), DEFAULT_DADA2_SEED, value)


class SeedInTheRunRecordTests(unittest.TestCase):
    def test_the_default_config_carries_the_seed(self):
        config = RunConfig(run_id="x", samples=[], branch=AnalysisBranch.DADA2, output_dir=Path("/tmp"))
        self.assertEqual(config.dada2_params["seed"], DEFAULT_DADA2_SEED)

    def test_the_recorded_parameters_include_the_seed(self):
        import ui.callbacks_progress as progress

        config = RunConfig(run_id="x", samples=[], branch=AnalysisBranch.DADA2, output_dir=Path("/tmp"))
        recorded = progress._recorded_parameters(config, [], False)
        self.assertEqual(recorded["dada2"]["seed"], DEFAULT_DADA2_SEED)

    def test_the_default_is_the_same_in_the_model_and_the_runner(self):
        source = Path(__file__).resolve().parents[1].joinpath("core", "models.py").read_text(encoding="utf-8")
        match = re.search(r'"seed": (\d+),\s*\}\)\s*\n\s*mafft_params', source)
        self.assertIsNotNone(match)
        self.assertEqual(int(match.group(1)), DEFAULT_DADA2_SEED)


if __name__ == "__main__":
    unittest.main()
