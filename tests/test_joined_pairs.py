"""A path for pairs whose reads do not overlap (plan task 2.2).

In the thesis positive control PEAR merged 1 of 1,012 digenean pairs (452 bp insert) and
no cestode pair (520 bp), although they passed primer removal and trimming like the
nematode's (Table 17). The OTU branch now joins the pairs the merger leaves (R1 + 10 N +
revcomp(R2), at one fixed length per run), sets aside those that belong to a merged OTU,
and clusters the rest into JOTU features; the ASV branch concatenates DADA2's pairs that did
not overlap (mergePairs justConcatenate) into JASV features. Joined features carry their J
in every table and are scored on the bases that were read.
"""

from __future__ import annotations

import csv
import shutil
import tempfile
import unittest
from pathlib import Path

import pytest

from analysis.vsearch_runner import JOIN_SPACER, join_unmerged_pairs
from core.utils import is_joined_feature
from databases.identity_floor import read_base_identity
from tests.conftest import require_tools

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "golden"


def _fastq(path: Path, reads):
    path.write_text("".join(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n" for name, seq in reads), encoding="utf-8")
    return path


def _consensus(dataset: str, feature_set: str) -> dict:
    with (GOLDEN / dataset / "taxonomy" / "databases" / feature_set / "taxonomy_consensus.csv").open(encoding="utf-8") as handle:
        return {row["feature_id"]: row for row in csv.DictReader(handle)}


class JoinTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_pairs_are_cut_to_one_length_and_joined_with_the_spacer(self):
        forward = [(f"r{i}", "A" * (100 + i)) for i in range(10)]
        reverse = [(f"r{i}", "C" * (80 + i)) for i in range(10)]
        reverse[0] = ("r0", "C" * 30)  # shorter than the run's reverse length: left out
        pairs = {"s1": (_fastq(self.tmp / "f.fq", forward), _fastq(self.tmp / "r.fq", reverse))}
        joined, info = join_unmerged_pairs(pairs, self.tmp / "out")
        self.assertEqual((info["forward_length"], info["reverse_length"]), (102, 82))  # 20th percentile
        self.assertEqual((info["pairs"], info["too_short"]), (10, 2))
        lines = joined["s1"].read_text().splitlines()
        sequences = lines[1::4]
        self.assertEqual(len(sequences), 8)
        self.assertTrue(all(sequence == "A" * 102 + JOIN_SPACER + "G" * 82 for sequence in sequences))
        # The spacer is Q40, so it does not count as expected errors in the quality filter.
        self.assertEqual(lines[3][102:112], "I" * 10)

    def test_with_perfect_qualities_the_error_rule_gives_the_percentile(self):
        forward = [(f"r{i}", "A" * (100 + i)) for i in range(10)]
        reverse = [(f"r{i}", "C" * (80 + i)) for i in range(10)]
        reverse[0] = ("r0", "C" * 30)
        pairs = {"s1": (_fastq(self.tmp / "f.fq", forward), _fastq(self.tmp / "r.fq", reverse))}
        _, info = join_unmerged_pairs(pairs, self.tmp / "out", max_ee=1.0)
        self.assertEqual((info["forward_length"], info["reverse_length"], info["lengths_by_expected_errors"]), (102, 82, 1))

    def test_bad_tails_are_cut_off_instead_of_failing_the_filter(self):
        # Reads merged before trimming (plan 2.3): full length, the last 60 bases at Q10.
        # The percentile rule joined them whole and the filter (maxee 1) dropped them all.
        good, bad = "I" * 170, "+" * 60
        lines_f = "".join(f"@r{i}\n{'A' * 230}\n+\n{good + bad}\n" for i in range(50))
        lines_r = "".join(f"@r{i}\n{'C' * 230}\n+\n{good + bad}\n" for i in range(50))
        (self.tmp / "f.fq").write_text(lines_f)
        (self.tmp / "r.fq").write_text(lines_r)
        pairs = {"s1": (self.tmp / "f.fq", self.tmp / "r.fq")}
        _, by_length = join_unmerged_pairs(pairs, self.tmp / "a")
        self.assertEqual((by_length["forward_length"], by_length["reverse_length"]), (230, 230))
        _, by_errors = join_unmerged_pairs(pairs, self.tmp / "b", max_ee=1.0)
        self.assertGreaterEqual(by_errors["forward_length"] + by_errors["reverse_length"], 250)
        self.assertLessEqual(max(by_errors["forward_length"], by_errors["reverse_length"]), 179)  # at most 9 Q10 bases

    def test_reads_too_short_to_join_give_nothing(self):
        pairs = {"s1": (_fastq(self.tmp / "f.fq", [("r", "A" * 30)]), _fastq(self.tmp / "r.fq", [("r", "C" * 30)]))}
        joined, info = join_unmerged_pairs(pairs, self.tmp / "out")
        self.assertEqual((joined, info["too_short"]), ({}, 1))


class ReadBaseIdentityTests(unittest.TestCase):
    def test_the_spacer_and_the_missing_middle_do_not_count(self):
        query = "ACGTACGT" + "NNNNNNNNNN" + "-" * 20 + "TTGCA"
        target = "ACGTACGA" + "GGGGGGGGGG" + "C" * 20 + "TTGCA"
        # 13 read bases compared, 12 match.
        self.assertEqual(read_base_identity(query, target), round(100 * 12 / 13, 1))

    def test_a_gap_in_the_target_is_left_out_too(self):
        self.assertEqual(read_base_identity("ACGTA", "AC-TA"), 100.0)
        self.assertEqual(read_base_identity("NNNN", "ACGT"), 0.0)

    def test_joined_ids(self):
        self.assertTrue(all(is_joined_feature(name) for name in ("JOTU1", "jasv12")))
        self.assertFalse(any(is_joined_feature(name) for name in ("OTU1", "ASV3", "", None)))


class TablesTests(unittest.TestCase):
    def test_the_consensus_row_says_joined(self):
        from databases.taxonomy_runner import _build_consensus_row

        records = [{"source": "SILVA", "genus": "Derogenes", "species": "Derogenes_varicus", "confidence": "1.00"}]
        self.assertEqual(_build_consensus_row("JOTU1", records, "lca", "OTU")["feature_type"], "OTU (joined)")
        self.assertEqual(_build_consensus_row("OTU1", records, "lca", "OTU")["feature_type"], "OTU")

    def test_tree_tips_keep_the_feature_ids(self):
        from phylo.fasta_utils import sanitize_fasta_for_phylo

        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        source = tmp / "in.fasta"
        source.write_text(">OTU1;size=10\n" + "ACGT" * 30 + "\n>JOTU1;size=3\n" + "ACGT" * 15 + "N" * 10 + "TTGA" * 15 + "\n>weird name\n" + "ACGT" * 30 + "\n")
        mapping = sanitize_fasta_for_phylo(source, tmp / "out.fasta", prefix="OTU")
        self.assertEqual(sorted(mapping), ["JOTU1", "OTU1", "OTU3"])

    def test_read_tracking_counts_joined_reads_apart(self):
        from preprocess.preprocess_metrics import mapped_reads_per_sample

        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        table = tmp / "otu_table.tsv"
        table.write_text("#OTU ID\ts1\ts2\nOTU1\t10\t5\nJOTU1\t3\t0\nJOTU2\t1\t2\n")
        self.assertEqual(mapped_reads_per_sample(table), {"s1": 10, "s2": 5})
        self.assertEqual(mapped_reads_per_sample(table, joined=True), {"s1": 4, "s2": 2})


class PublicSetTests(unittest.TestCase):
    """The criterion of the task, on the committed public golden."""

    def test_otu_branch_names_the_digenean_and_the_cestode(self):
        rows = _consensus("public_18s_otu", "otu")
        joined = {row["Consensus_Species"]: row for feature, row in rows.items() if is_joined_feature(feature)}
        self.assertEqual(sorted(joined), ["Bothriocephalus_scorpii", "Derogenes_varicus"])
        self.assertEqual(joined["Derogenes_varicus"]["Consensus_Class"], "Trematoda")
        self.assertEqual(joined["Bothriocephalus_scorpii"]["Consensus_Class"], "Cestoda")
        self.assertTrue(all(row["feature_type"] == "OTU (joined)" for row in joined.values()))
        # SINTAX named them through the spacer: SILVA and PR2 are among the sources.
        self.assertIn("SILVA", joined["Derogenes_varicus"]["Consensus_Sources"])

    def test_asv_branch_names_them_too(self):
        rows = _consensus("public_18s_asv", "asv")
        joined = {row["Consensus_Class"] for feature, row in rows.items() if is_joined_feature(feature)}
        self.assertEqual(joined, {"Trematoda", "Cestoda"})

    def test_no_new_detection_in_the_sample_without_spikes(self):
        path = GOLDEN / "public_18s_otu" / "taxonomy" / "databases" / "otu" / "metrics" / "detections.csv"
        with path.open(encoding="utf-8") as handle:
            blank = [row for row in csv.DictReader(handle) if row["sample"] == "syn18s_blank_01" and row["detected"] == "yes"]
        self.assertEqual([row["feature"] for row in blank], ["OTU1"])


@pytest.mark.tools
class ReferenceRescueTests(unittest.TestCase):
    def setUp(self):
        require_tools("cutadapt")

    def test_a_parasite_with_a_divergent_primer_site_stays_in_the_cut_reference(self):
        from databases.reference_filter import _extract_amplicon, reverse_complement

        forward, reverse = "CCAGCASCYGCGGTAATTCC", "ACTTTCGTTCTTGATYRA"
        insert = ("ACGTTGCAAGGCTTACCGATGCATGCCGTAAGCTTGCAATCGGATCCTAGGCATCGATTGC" * 6)[:320]
        site_f, site_r = "CCAGCAGCCGCGGTAATTCC", reverse_complement("ACTTTCGTTCTTGATCGA")
        # Four mismatches in the 18-mer reverse site, as SILVA's Bothriocephalus scorpii.
        divergent_r = reverse_complement("ACTATCGATCTAGATTGA")
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        source = tmp / "refs.fasta"
        flank = "T" * 300
        source.write_text(
            f">good\n{flank}{site_f}{insert}{site_r}{flank}\n>divergent\n{flank}{site_f}{insert}{divergent_r}{flank}\n>nothing\n{flank}{insert}{flank}\n"
        )
        dest = tmp / "cut.fasta"
        self.assertEqual(_extract_amplicon(source, dest, forward, reverse, threads=1), 2)
        names = [line[1:] for line in dest.read_text().splitlines() if line.startswith(">")]
        self.assertEqual(sorted(names), ["divergent", "good"])


if __name__ == "__main__":
    unittest.main()
