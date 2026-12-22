"""Plan 2.6: what DADA2 denoises, truncation chosen from the read qualities, pseudo-pooling."""

from __future__ import annotations

import gzip
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from analysis.dada2_runner import (
    R_SCRIPT,
    TRUNC_OVERLAP,
    amplicon_length,
    dada2_input_of,
    dada2_pool_of,
    dada2_source,
    run_dada2,
    suggest_trunc_lengths,
)
from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths


def _q(*runs):
    """A quality string from (length, phred) runs."""
    return "".join(chr(33 + phred) * length for length, phred in runs)


class TruncationTests(unittest.TestCase):
    def test_lengths_stop_before_the_poor_tails_but_keep_the_overlap(self):
        # Forward good for 200 bases then Q2; reverse good for 150 then Q2. Amplicon 300.
        pairs = [(_q((200, 38), (50, 2)), _q((150, 38), (100, 2)))] * 50
        forward, reverse, passing = suggest_trunc_lengths(pairs, 2, 2, 300 + TRUNC_OVERLAP)
        self.assertGreaterEqual(forward + reverse, 320)
        # Up to three Q2 bases (0.63 expected errors each) still fit under maxEE 2, and of the
        # lengths that keep every pair the longest are chosen.
        self.assertLessEqual(forward, 203)
        self.assertLessEqual(reverse, 153)
        self.assertEqual(passing, 1.0)

    def test_no_length_spans_the_amplicon(self):
        pairs = [(_q((100, 38)), _q((100, 38)))] * 10
        self.assertIsNone(suggest_trunc_lengths(pairs, 2, 2, 400))

    def test_reads_shorter_than_a_length_are_lost_at_it(self):
        short = [(_q((150, 38)), _q((150, 38)))] * 40
        long = [(_q((250, 38)), _q((250, 38)))] * 60
        forward, reverse, passing = suggest_trunc_lengths(short + long, 2, 2, 280)
        # 150 + 150 = 300 spans 280 and keeps every pair; longer lengths would lose 40%.
        self.assertLessEqual(max(forward, reverse), 150 + 130)
        self.assertEqual(passing, 1.0)

    def test_the_amplicon_is_the_longest_length_with_support(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "lengths.csv"
            rows = ["sample,length,count", "a,388,999000", "a,440,200", "a,499,5"]
            path.write_text("\n".join(rows) + "\n")
            self.assertEqual(amplicon_length(path), 440)  # 200 of ~1e6 reads >= 0.01%; 499 is not
            self.assertIsNone(amplicon_length(Path(d) / "missing.csv"))


class InputTests(unittest.TestCase):
    def test_the_primer_file_is_read_when_it_exists(self):
        with tempfile.TemporaryDirectory() as d:
            trimmed = Path(d) / "s1_R1_trimmed.fastq.gz"
            primer = Path(d) / "s1_R1_primer.fastq.gz"
            trimmed.write_bytes(b"")
            self.assertEqual(dada2_source(trimmed, "primer_trimmed"), trimmed)  # no primer file: itself
            primer.write_bytes(b"")
            self.assertEqual(dada2_source(trimmed, "primer_trimmed"), primer)
            self.assertEqual(dada2_source(trimmed, "quality_trimmed"), trimmed)

    def test_defaults_and_unknown_values(self):
        config = RunConfig(run_id="x", samples=[], branch=AnalysisBranch.DADA2, output_dir=Path("."))
        self.assertEqual(dada2_input_of(config), "primer_trimmed")
        self.assertEqual(dada2_pool_of(config), "false")
        config.dada2_params.update({"input": "nonsense", "pool": "PSEUDO"})
        self.assertEqual(dada2_input_of(config), "primer_trimmed")
        self.assertEqual(dada2_pool_of(config), "pseudo")


class PseudoPoolingInTheScriptTests(unittest.TestCase):
    def test_the_pool_argument_and_the_priors(self):
        self.assertIn('pool_mode <- if (length(args) >= 14) tolower(args[14]) else "false"', R_SCRIPT)
        self.assertIn('getDadaOpt("PSEUDO_PREVALENCE")', R_SCRIPT)
        denoising = [line.strip() for line in R_SCRIPT.splitlines() if "<- dada(derep_" in line]
        self.assertEqual(len(denoising), 3)  # PE forward, PE reverse, SE
        self.assertTrue(all("priors = priors" in line for line in denoising), denoising)


def _fastq_gz(path: Path, n: int = 20, length: int = 250) -> Path:
    with gzip.open(path, "wt") as handle:
        for index in range(n):
            handle.write(f"@r{index}\n{'A' * length}\n+\n{'I' * (length - 50)}{'#' * 50}\n")
    return path


class CommandLineTests(unittest.TestCase):
    @patch("core.preflight.dada2_memory_shortfall", lambda *a, **k: None)
    def test_primer_files_are_copied_under_the_trimmed_names_and_lengths_chosen(self):
        captured = {}
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            sample_dir = root / "run" / "preprocess" / "s1"
            sample_dir.mkdir(parents=True)
            r1, r2 = (_fastq_gz(sample_dir / f"s1_{read}_trimmed.fastq.gz", length=200) for read in ("R1", "R2"))
            for read in ("R1", "R2"):
                _fastq_gz(sample_dir / f"s1_{read}_primer.fastq.gz")
            metrics = root / "run" / "preprocess" / "metrics"
            metrics.mkdir()
            (metrics / "assembled_length_distribution.csv").write_text("sample,length,count\ns1,300,100\n")
            sample = Sample("s1", "s1", SamplePaths(r1=r1, r2=r2), AnalysisMode.PE, Marker.COI)
            config = RunConfig(run_id="x", samples=[sample], branch=AnalysisBranch.DADA2, output_dir=root / "run")
            config.dada2_params["pool"] = "pseudo"
            out = root / "out"

            def fake_run(command, capture_output, text, check):
                captured["command"] = list(command)
                captured["copied"] = sorted(p.name for p in (out / "filtered_input").iterdir())
                captured["length"] = len(gzip.open(out / "filtered_input" / "s1_R1_trimmed.fastq.gz", "rt").read().splitlines()[1])
                return subprocess.CompletedProcess(command, 1, stdout="", stderr="")

            with patch("analysis.dada2_runner.subprocess.run", side_effect=fake_run):
                run_dada2([sample], config, out)
            choice = json.loads((out / "trunc_lengths.json").read_text())
            profile = (out / "quality_profile.csv").read_text().splitlines()
        self.assertEqual(captured["copied"], ["s1_R1_trimmed.fastq.gz", "s1_R2_trimmed.fastq.gz"])
        self.assertEqual(captured["length"], 250)  # the primer file, not the 200-base Trimmomatic one
        command = captured["command"]
        self.assertEqual(command[-1], "pseudo")
        self.assertEqual((int(command[7]), int(command[8])), (choice["truncLen_F"], choice["truncLen_R"]))
        self.assertGreaterEqual(choice["truncLen_F"] + choice["truncLen_R"], 300 + TRUNC_OVERLAP)
        self.assertEqual(profile[0], "read,position,q25,median,q75,mean,reads")

    @patch("core.preflight.dada2_memory_shortfall", lambda *a, **k: None)
    def test_explicit_lengths_are_kept(self):
        captured = {}
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            r1, r2 = (_fastq_gz(root / f"s1_{read}_trimmed.fastq.gz") for read in ("R1", "R2"))
            sample = Sample("s1", "s1", SamplePaths(r1=r1, r2=r2), AnalysisMode.PE, Marker.COI)
            config = RunConfig(run_id="x", samples=[sample], branch=AnalysisBranch.DADA2, output_dir=root)
            config.dada2_params.update({"truncLen_F": 180, "truncLen_R": 150})

            def fake_run(command, capture_output, text, check):
                captured["command"] = list(command)
                return subprocess.CompletedProcess(command, 1, stdout="", stderr="")

            with patch("analysis.dada2_runner.subprocess.run", side_effect=fake_run):
                run_dada2([sample], config, root / "out")
            self.assertFalse((root / "out" / "trunc_lengths.json").exists())
        self.assertEqual((captured["command"][7], captured["command"][8]), ("180", "150"))


if __name__ == "__main__":
    unittest.main()
