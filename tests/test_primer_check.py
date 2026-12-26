"""The reads must carry the run's primers before a run starts (plan task 2.5).

With the primers of another assay about 0% of the pairs pass primer removal; a COI run left
without primers kept them in every feature (run 20261019T155214Z of the thesis).
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths
from preprocess.primer_check import carries_primer, check_samples, primer_presence, run_problems

READS = Path(__file__).resolve().parents[1] / "tests" / "data" / "public" / "reads"
LERAY = ("GGWACWGGWTGAACWGTWTAYCCYCC", "TAAACYTCWGGRTGWCCRAARAAYCA")  # MiCOI: mlCOIintF / LoboR1
FISHATL = ("GCCCCCGAYATRGCNTTYCC", "TANACYTCNGGRTGNCCRAARAAYCA")  # FishATL_Cocktail2, degenerate pair
TAREUK = ("CCAGCASCYGCGGTAATTCC", "ACTTTCGTTCTTGATYRA")


def _config(samples, **params) -> RunConfig:
    config = RunConfig(run_id="t", samples=samples, branch=AnalysisBranch.VSEARCH)
    config.vsearch_params.update(params)
    return config


def _micoi() -> Sample:
    return Sample("srr35620923", "SRR35620923", SamplePaths(READS / "SRR35620923_R1.fastq.gz", READS / "SRR35620923_R2.fastq.gz"), AnalysisMode.PE, Marker.COI)


class MatchingTests(unittest.TestCase):
    def test_iupac_mismatches_and_offset(self):
        self.assertTrue(carries_primer("ACGTACGT" + "CCAGCAGCCGCGGTAATTCC" + "A" * 50, TAREUK[0]))  # 8 bp tag in front
        self.assertTrue(carries_primer("CCAGCAGCCGCGGTAATTGC" + "A" * 50, TAREUK[0]))  # one mismatch in 20
        self.assertFalse(carries_primer("CCTGCTGCCGCGGAAATTGC" + "A" * 50, TAREUK[0]))  # two in its beginning
        self.assertFalse(carries_primer("A" * 30 + "CCAGCAGCCGCGGTAATTCC" + "A" * 50, TAREUK[0]))  # too far in
        self.assertTrue(carries_primer("CCCGACATAGCATTCCC" + "A" * 50, FISHATL[0]))  # read starts inside the primer
        self.assertFalse(carries_primer("CATTCCC" + "A" * 50, FISHATL[0]))  # too little of it


    def test_the_beginning_is_enough(self):
        """Plan 2.7: reads of the Guadiana with the 16S and 12S primers whose last bases another organism's DNA changed."""
        fish16s, mifish_r = "GACCCTATGGAGCTTTAGAC", "CATAGTGGGGTATCTAATCCYAGTTTG"
        self.assertTrue(carries_primer("GACCCTATGGAGCTTTACTGTAACTTGAAAAAG", fish16s))
        self.assertTrue(carries_primer("CATAGTGGGGTATCTAATCCCATTCGCTACCCACG", mifish_r))
        self.assertFalse(carries_primer("GACCCTAACGAGAATTAGACAAAA", fish16s))


class RealReadsTests(unittest.TestCase):
    def test_the_micoi_reads_carry_their_primers_and_not_the_other_assays(self):
        own = primer_presence(READS / "SRR35620923_R1.fastq.gz", READS / "SRR35620923_R2.fastq.gz", *LERAY)
        other = primer_presence(READS / "SRR35620923_R1.fastq.gz", READS / "SRR35620923_R2.fastq.gz", *FISHATL)
        self.assertGreater(own["both_pct"], 80)
        self.assertLess(other["both_pct"], 5)

    def test_a_damaged_file_stops_the_run_and_is_named(self):
        """Reading it raised EOFError, which left Setup's Run button doing nothing."""
        with tempfile.TemporaryDirectory() as folder:
            cut = Path(folder) / "CUT_R1.fastq.gz"
            cut.write_bytes((READS / "SRR35620923_R1.fastq.gz").read_bytes()[:3000])
            sample = Sample("cut_01", "CUT", SamplePaths(cut, READS / "SRR35620923_R2.fastq.gz"), AnalysisMode.PE, Marker.COI)
            problems = run_problems(_config([_micoi(), sample], primer_fwd=LERAY[0], primer_rev=LERAY[1]))
        self.assertIn("damaged or incomplete", problems[0])
        self.assertEqual([line.split(":")[0] for line in problems[1:]], ["CUT"])

    def test_swapped_primers_stop_the_run(self):
        sample = _micoi()
        self.assertEqual(run_problems(_config([sample], primer_fwd=LERAY[0], primer_rev=LERAY[1])), [])
        problems = run_problems(_config([sample], primer_fwd=FISHATL[0], primer_rev=FISHATL[1]))
        self.assertTrue(problems)
        self.assertIn("do not carry the run's primers", problems[0])
        self.assertIn("SRR35620923", problems[1])
        # The threshold can be switched off.
        self.assertEqual(run_problems(_config([sample], primer_fwd=FISHATL[0], primer_rev=FISHATL[1], primer_check_min_pct=0)), [])

    def test_a_coi_run_without_primers_does_not_start(self):
        problems = run_problems(_config([_micoi()], primer_preset="auto"))
        self.assertEqual(len(problems), 1)
        self.assertIn("COI run and no primers are set", problems[0])
        # An explicit opt-out ("" preset, no primers) is obeyed.
        self.assertEqual(run_problems(_config([_micoi()], primer_preset="")), [])

    def test_the_public_18s_reads_pass_with_their_inline_tags(self):
        sample = {"internal_id": "s", "display_label": "SYN18S_SPIKED", "r1_path": str(READS / "SYN18S_SPIKED_R1.fastq.gz"), "r2_path": str(READS / "SYN18S_SPIKED_R2.fastq.gz")}
        problems, measures = check_samples([sample], *TAREUK)
        self.assertEqual(problems, [])
        self.assertGreater(measures["SYN18S_SPIKED"]["both_pct"], 90)


if __name__ == "__main__":
    unittest.main()
