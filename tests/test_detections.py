"""Detections are separated from abundances, with thresholds (plan task 1.7, part 1).

58 of the 167 parasite detections of the 141 survey samples rested on 1 or 2 reads, and
impossible names were among them (thesis 5.2.3, 5.4.4). The detections table counts a
taxon in a sample only with at least ``min_reads`` reads and ``min_relative_abundance`` of
the sample's reads; the abundance table is never changed.
"""

from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from databases.database_metrics import (
    DEFAULT_DETECTION_MIN_READS,
    DEFAULT_DETECTION_MIN_RELATIVE_ABUNDANCE,
    build_database_metrics,
    detection_table,
    detection_thresholds,
)

ROOT = Path(__file__).resolve().parents[1]


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _inputs(root: Path):
    matrix = _write(root / "otu_matrix.csv", "#OTU ID,fish1,fish2,blank\nOTU1,990,500,0\nOTU2,8,0,0\nOTU3,2,1,4\n")
    consensus = _write(
        root / "consensus.csv",
        "feature_id,Consensus_Kingdom,Consensus_Phylum,Consensus_Class,Consensus_Order,Consensus_Family,Consensus_Genus,Consensus_Species\n"
        "OTU1,Eukaryota,Chordata,,,,Gadus,Gadus_morhua\n"
        "OTU2,Eukaryota,Nematoda,,,,Hysterothylacium,\n"
        "OTU3,Eukaryota,Nematoda,,,,Trichinella,Trichinella_pseudospiralis\n",
    )
    return matrix, consensus


class DetectionTableTests(unittest.TestCase):
    def test_one_or_two_reads_are_not_a_detection_by_default(self):
        with tempfile.TemporaryDirectory() as d:
            matrix, consensus = _inputs(Path(d))
            rows = {(r["feature"], r["sample"]): r for r in detection_table(matrix, consensus, control_samples=["blank"])}
        self.assertEqual(rows[("OTU2", "fish1")]["detected"], "yes")  # 8 reads, the 0.01% spike-in case
        self.assertEqual(rows[("OTU3", "fish1")]["detected"], "no")
        self.assertEqual(rows[("OTU3", "fish1")]["reason"], "fewer than 3 reads")
        self.assertEqual(rows[("OTU3", "fish2")]["detected"], "no")
        self.assertEqual(rows[("OTU3", "blank")]["is_control"], "yes")
        self.assertEqual(rows[("OTU2", "fish1")]["consensus_rank"], "genus")
        self.assertEqual(rows[("OTU2", "fish1")]["consensus_taxon"], "Hysterothylacium")

    def test_zero_cells_are_not_listed(self):
        with tempfile.TemporaryDirectory() as d:
            matrix, consensus = _inputs(Path(d))
            pairs = {(r["feature"], r["sample"]) for r in detection_table(matrix, consensus)}
        self.assertNotIn(("OTU2", "fish2"), pairs)
        self.assertEqual(len(pairs), 6)

    def test_the_relative_floor_is_configurable(self):
        with tempfile.TemporaryDirectory() as d:
            matrix, consensus = _inputs(Path(d))
            rows = {(r["feature"], r["sample"]): r for r in detection_table(matrix, consensus, min_reads=1, min_relative_abundance=0.01)}
        self.assertEqual(rows[("OTU2", "fish1")]["detected"], "no")  # 8 / 1000 = 0.008
        self.assertIn("under 0.01", rows[("OTU2", "fish1")]["reason"])
        self.assertEqual(rows[("OTU3", "blank")]["detected"], "yes")  # 4 / 4

    def test_defaults_and_empty_values(self):
        self.assertEqual(detection_thresholds(), (DEFAULT_DETECTION_MIN_READS, DEFAULT_DETECTION_MIN_RELATIVE_ABUNDANCE))
        self.assertEqual(detection_thresholds("", ""), (3, 0.0))
        self.assertEqual(detection_thresholds(5, 0.001), (5, 0.001))

    def test_the_abundance_table_is_not_touched_and_detections_are_persisted(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            matrix, consensus = _inputs(root)
            before = matrix.read_bytes()
            written = build_database_metrics(root / "databases", consensus, matrix, detection_min_reads=3)
            self.assertEqual(matrix.read_bytes(), before)
            with written["detections_csv"].open(encoding="utf-8") as handle:
                detected = [row for row in csv.DictReader(handle) if row["detected"] == "yes"]
        self.assertEqual({(row["feature"], row["sample"]) for row in detected}, {("OTU1", "fish1"), ("OTU1", "fish2"), ("OTU2", "fish1"), ("OTU3", "blank")})

    def test_the_run_config_carries_the_defaults(self):
        from core.models import AnalysisBranch, RunConfig

        config = RunConfig(run_id="x", samples=[], branch=AnalysisBranch.VSEARCH, output_dir=Path("/tmp"))
        self.assertEqual(config.vsearch_params["detection_min_reads"], DEFAULT_DETECTION_MIN_READS)
        self.assertEqual(config.vsearch_params["detection_min_relative_abundance"], DEFAULT_DETECTION_MIN_RELATIVE_ABUNDANCE)


class PublicRunDetectionTests(unittest.TestCase):
    def test_the_public_detections_are_the_spiked_taxa(self):
        table = ROOT / "golden" / "public_18s_otu" / "taxonomy" / "databases" / "otu" / "metrics" / "detections.csv"
        with table.open(encoding="utf-8") as handle:
            rows = {row["feature"]: row for row in csv.DictReader(handle) if row["sample"] == "syn18s_spiked_02"}
        self.assertEqual(rows["OTU2"]["detected"], "yes")
        # The single-read digenean OTU this test used to check (below 3 reads, not a
        # detection) was a PEAR misassembly: 227 + 106 bases of a 452 bp insert. VSEARCH
        # does not merge that pair (plan 2.1), so the OTU no longer exists; the threshold
        # itself is tested on constructed tables above.
        self.assertNotIn("OTU4", rows)


class SetupTests(unittest.TestCase):
    def test_the_run_callback_reads_the_two_fields(self):
        from app import create_app

        deps = create_app().server.test_client().get("/_dash-dependencies").get_json()
        states = {state["id"] for cb in deps for state in cb.get("state", [])}
        self.assertIn("setup-detection-min-reads", states)
        self.assertIn("setup-detection-min-relative", states)


if __name__ == "__main__":
    unittest.main()
