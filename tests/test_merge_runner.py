"""VSEARCH merging replaces PEAR by default (plan task 2.1).

PEAR's licence (CC BY-NC-SA 3.0) forbids commercial use and the image redistributed it.
VSEARCH merges behind the same step, with the same files and counts; PEAR stays available
on request, outside the image.
"""

from __future__ import annotations

import gzip
import shutil
import tempfile
import unittest
from pathlib import Path

import pytest

from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths, StepOutput
from preprocess.merge_runner import DEFAULT_MERGER, merger_of, parse_vsearch_merge_log, read_stats, run_merge
from tests.conftest import require_tools

ROOT = Path(__file__).resolve().parents[1]
READS = ROOT / "tests" / "data" / "public" / "reads"

VSEARCH_LOG = """vsearch v2.32.0_linux_x86_64
Merging reads 100%
      2325  Pairs
      1839  Merged (79.1%)
       486  Not merged (20.9%)

Pairs that failed merging due to various reasons:
        75  too few kmers found on same diagonal
       400  alignment score too low, or score drop too high
         4  overlap too short
         5  merged too short
         2  too many Ns

Statistics of all reads:
    226.13  Mean read length
"""


def _config(tmp: Path, **params) -> RunConfig:
    config = RunConfig(run_id="t", samples=[], branch=AnalysisBranch.VSEARCH, output_dir=tmp)
    config.pear_params.update({"threads": 1, **params})
    return config


def _sample() -> Sample:
    return Sample("s1", "S1", SamplePaths(READS / "SRR35620923_R1.fastq.gz", READS / "SRR35620923_R2.fastq.gz"), AnalysisMode.PE, Marker.COI)


def _trimmed(tmp: Path, r1_text: str, r2_text: str) -> StepOutput:
    r1, r2 = tmp / "r1.fastq", tmp / "r2.fastq"
    r1.write_text(r1_text)
    r2.write_text(r2_text)
    return StepOutput(step_name="trimmomatic", success=True, files={"r1_trimmed": r1, "r2_trimmed": r2})


class ParsingTests(unittest.TestCase):
    def test_the_summary_is_read(self):
        stats = parse_vsearch_merge_log(VSEARCH_LOG)
        self.assertEqual((stats["pairs"], stats["assembled_reads"], stats["not_assembled_reads"]), (2325, 1839, 486))
        # Pairs that overlapped but were rejected afterwards: PEAR's "discarded".
        self.assertEqual(stats["discarded_reads"], 7)
        self.assertEqual(stats["reasons"]["overlap too short"], 4)

    def test_no_summary_is_no_counts(self):
        self.assertEqual(parse_vsearch_merge_log("vsearch: fatal error"), {})

    def test_vsearch_is_the_default_merger(self):
        config = RunConfig(run_id="t", samples=[], branch=AnalysisBranch.VSEARCH)
        self.assertEqual((DEFAULT_MERGER, config.pear_params["merger"], merger_of(config)), ("vsearch", "vsearch", "vsearch"))
        config.pear_params["merger"] = "PEAR"
        self.assertEqual(merger_of(config), "pear")
        config.pear_params["merger"] = "flash"
        self.assertEqual(merger_of(config), "vsearch")

    def test_the_image_has_no_non_commercial_software(self):
        environment = (ROOT / "environment.yml").read_text(encoding="utf-8")
        lock = (ROOT / "conda-lock.yml").read_text(encoding="utf-8")
        self.assertNotIn("pear", environment.lower().replace("pearson", ""))
        self.assertNotIn("- name: pear\n", lock)

    def test_the_metrics_read_the_merge_folder(self):
        from preprocess.merge_runner import write_stats
        from preprocess.preprocess_metrics import build_preprocess_metrics

        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        sample_dir = tmp / "preprocess" / "s1"
        (sample_dir / "merge").mkdir(parents=True)
        (sample_dir / "trimlog.txt").write_text(
            "Input Read Pairs: 100 Both Surviving: 90 (90.00%) Forward Only Surviving: 5 (5.00%) Reverse Only Surviving: 3 (3.00%) Dropped: 2 (2.00%)\n"
        )
        write_stats(sample_dir / "merge", "vsearch", {"pairs": 90, "assembled_reads": 80, "not_assembled_reads": 10, "discarded_reads": 1})
        (sample_dir / "merge" / "s1.assembled.fastq").write_text("@r\nACGT\n+\nIIII\n")
        written = build_preprocess_metrics(tmp / "preprocess")
        import csv

        with Path(written["read_tracking_csv"]).open() as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual((row["assembled_reads"], row["not_assembled_reads"], row["surviving_reads"]), ("80", "10", "80"))


@pytest.mark.tools
class VsearchMergeTests(unittest.TestCase):
    def setUp(self):
        require_tools("vsearch")
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_merges_the_public_coi_pairs_into_the_leray_amplicon(self):
        with gzip.open(READS / "SRR35620923_R1.fastq.gz", "rt") as h1, gzip.open(READS / "SRR35620923_R2.fastq.gz", "rt") as h2:
            trimmed = _trimmed(self.tmp, h1.read(), h2.read())
        result = run_merge(_sample(), _config(self.tmp), trimmed)
        self.assertTrue(result.success, result.error_message)
        self.assertEqual(result.metrics["merger"], "vsearch")
        self.assertGreater(result.metrics["merge_rate"], 0.95)
        merge_dir = self.tmp / "preprocess" / "s1" / "merge"
        self.assertEqual(read_stats(merge_dir)["assembled_reads"], int(result.metrics["assembled_reads"]))
        # The pairs not merged are kept, for task 2.2.
        self.assertGreater(result.files["unassembled_fwd"].stat().st_size, 0)
        lengths = [len(line.strip()) for index, line in enumerate(result.files["assembled"].read_text().splitlines()) if index % 4 == 1]
        # Leray-XT amplicon with primers: the reads overrun each other, and the staggered
        # overhangs are cut back to the amplicon.
        self.assertGreater(sum(1 for length in lengths if 360 <= length <= 370) / len(lengths), 0.9)

    def test_a_pair_that_cannot_overlap_is_not_merged(self):
        """The synthetic Derogenes read: 227 + 106 bases of a 452 bp insert.

        PEAR "merged" it into 314 bp, and that misassembly was the only reason the public
        18S run named Derogenes varicus with PEAR. VSEARCH refuses it.
        """
        forward = "ACGTTGCAAGGCTTACCGATGCATGCCGTAAGCTTGCAATCGGATCCTAGGCATCGATTGCAAGCTTGGCATCCGATGCAATTGCCAGGTACTTGACCGGTAATCGCG" * 2
        reverse = "TTGACCGGTAATCGCGATTACGGATCATGCCAATGGTTACCGGATAGCTTAGCCGATCGATCGGCTAAGCTTAGGCTAGCTAACGTAGCATCGGATTACCGG"
        r1 = f"@d 1\n{forward}\n+\n{'I' * len(forward)}\n"
        r2 = f"@d 2\n{reverse}\n+\n{'I' * len(reverse)}\n"
        result = run_merge(_sample(), _config(self.tmp), _trimmed(self.tmp, r1, r2))
        self.assertFalse(result.success)
        self.assertEqual(read_stats(self.tmp / "preprocess" / "s1" / "merge")["assembled_reads"], 0)
        self.assertIn("merged no read pair", result.error_message)


if __name__ == "__main__":
    unittest.main()
