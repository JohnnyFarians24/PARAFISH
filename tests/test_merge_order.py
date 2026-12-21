"""The order of quality trimming and merging (plan task 2.3).

The thesis trimmed by quality (Trimmomatic) and then merged. On FishATL_Cocktail2 (about
420 bp, 2 x 300 bp) that kept 70.0% of the trimmed pairs against 83.7% in the original
study, which merged first. ``pear_params["order"] = "merge_first"`` merges the primer-trimmed
pairs and leaves the quality to the expected-error filter of the Analysis stage.
"""

from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path

import pytest

from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths
from preprocess.merge_runner import DEFAULT_MERGE_ORDER, merge_order_of, run_merge
from preprocess.preprocess_metrics import build_preprocess_metrics, parse_trim_skipped
from preprocess.trimmomatic_runner import quality_trim_skipped, run_trimmomatic
from tests.conftest import require_tools

ROOT = Path(__file__).resolve().parents[1]
READS = ROOT / "tests" / "data" / "public" / "reads"


def _config(tmp: Path, **params) -> RunConfig:
    config = RunConfig(run_id="t", samples=[], branch=AnalysisBranch.VSEARCH, output_dir=tmp)
    config.pear_params.update({"threads": 1, **params})
    return config


def _sample(mode=AnalysisMode.PE) -> Sample:
    r2 = READS / "SRR35620923_R2.fastq.gz" if mode == AnalysisMode.PE else None
    return Sample("s1", "S1", SamplePaths(READS / "SRR35620923_R1.fastq.gz", r2), mode, Marker.COI)


class OrderTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_the_default_and_unknown_values(self):
        self.assertEqual(merge_order_of(_config(self.tmp)), DEFAULT_MERGE_ORDER)
        self.assertEqual(merge_order_of(_config(self.tmp, order="Merge_First")), "merge_first")
        self.assertEqual(merge_order_of(_config(self.tmp, order="sideways")), DEFAULT_MERGE_ORDER)

    def test_only_paired_reads_merged_first_skip_trimming(self):
        config = _config(self.tmp, order="merge_first")
        self.assertTrue(quality_trim_skipped(_sample(), config))
        self.assertFalse(quality_trim_skipped(_sample(AnalysisMode.SE), config))
        self.assertFalse(quality_trim_skipped(_sample(), _config(self.tmp, order="trim_first")))
        for method in ("dada2", "both"):
            config = _config(self.tmp, order="merge_first")
            config.analysis_method = method
            self.assertFalse(quality_trim_skipped(_sample(), config), method)

    def test_merge_first_passes_the_pairs_through_and_says_so(self):
        result = run_trimmomatic(_sample(), _config(self.tmp, order="merge_first"))
        self.assertTrue(result.success)
        self.assertEqual(result.files["r1_trimmed"].name, "s1_R1_trimmed.fastq.gz")
        self.assertEqual(result.files["r1_trimmed"].resolve(), (READS / "SRR35620923_R1.fastq.gz").resolve())
        self.assertEqual(result.metrics["quality_trim_skipped"], 1.0)
        record = json.loads((self.tmp / "preprocess" / "s1" / "trim_skipped.json").read_text())
        self.assertEqual(record["input_reads"], record["trimmed_reads"])
        self.assertEqual(record["input_reads"], int(result.metrics["trimmed_reads"]))
        self.assertEqual(parse_trim_skipped(self.tmp / "preprocess" / "s1")["dropped_reads"], 0)


@pytest.mark.tools
class MergeFirstRunTests(unittest.TestCase):
    def test_the_read_tracking_counts_a_merged_first_sample(self):
        require_tools("vsearch")
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        config = _config(tmp, order="merge_first")
        trimmed = run_trimmomatic(_sample(), config)
        merged = run_merge(_sample(), config, trimmed)
        self.assertTrue(merged.success)
        files = build_preprocess_metrics(tmp / "preprocess")
        import csv

        with Path(files["read_tracking_csv"]).open(encoding="utf-8") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["trimmed_reads"], row["input_reads"])
        self.assertGreater(int(float(row["assembled_reads"])), 0)


if __name__ == "__main__":
    unittest.main()
