"""Plan 1.7: the contamination screen is decontam's prevalence method, and sample types.

``databases.database_metrics.prevalence_score`` is a port of decontam 1.30.0's
isContaminantPrevalence (method "auto"). The reference file holds the scores decontam itself
gave (scripts/decontam_reference.R) for 5,246 presence tables: 1-12 blanks against 3-141
samples, every split, covering prop.test, the Fisher mid-p fallback, a feature present in
every sample (0.5) and one present in fewer than two (not scored).
"""

import csv
import gzip
import tempfile
import unittest
from pathlib import Path

from core.models import (
    EXTRACTION_BLANK,
    NEGATIVE_CONTROL,
    PCR_BLANK,
    POSITIVE_CONTROL,
    SAMPLE,
    AnalysisMode,
    Marker,
    Sample,
    SamplePaths,
    control_sample_ids,
    negative_control_ids,
    sample_type_of,
)
from databases.database_metrics import (
    DEFAULT_CONTAMINANT_THRESHOLD,
    build_database_metrics,
    decontam_prevalence,
    prevalence_score,
)

REFERENCE = Path(__file__).parent / "data" / "decontam_1.30.0_prevalence.csv.gz"


def _write_matrix(path: Path, samples: list[str], table: dict[str, list[int]]) -> Path:
    """Feature x sample, the layout of the run's abundance table."""
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["feature", *samples])
        for feature, counts in table.items():
            writer.writerow([feature, *counts])
    return path


def _consensus(path: Path, features: list[str]) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["feature_id", "Consensus_Kingdom", "Consensus_Genus"])
        for feature in features:
            writer.writerow([feature, "Eukaryota", feature.capitalize()])
    return path


class DecontamReferenceTests(unittest.TestCase):
    def test_scores_match_decontam_itself(self):
        with gzip.open(REFERENCE, "rt", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 5246)
        tests_used = set()
        for row in rows:
            n_controls, n_samples = int(row["n_controls"]), int(row["n_samples"])
            a, b = int(row["present_controls"]), int(row["present_samples"])
            score, test = prevalence_score(a, n_controls, b, n_samples)
            tests_used.add(test)
            with self.subTest(n_controls=n_controls, n_samples=n_samples, a=a, b=b):
                if row["p_prev"] == "":
                    self.assertIsNone(score)
                    continue
                expected = float(row["p_prev"])
                self.assertAlmostEqual(score, expected, places=12)
                if abs(expected - DEFAULT_CONTAMINANT_THRESHOLD) > 1e-9:
                    self.assertEqual(int(score < DEFAULT_CONTAMINANT_THRESHOLD), int(row["contaminant"]))
        self.assertEqual(tests_used, {"prop.test", "Fisher mid-p", "present in every sample", "present in fewer than 2 samples"})


class SyntheticBlankTests(unittest.TestCase):
    """The plan's test: a contaminant put in the blanks is flagged; host and parasite are not."""

    samples = ["blank1", "blank2", "blank3", *(f"s{index:02d}" for index in range(1, 21)), "mock", "empty"]

    def _table(self):
        n = len(self.samples)
        host = [0, 0, 1] + [900] * 20 + [50, 0]
        reagent = [40, 25, 60] + [2, 3] + [0] * 18 + [30, 0]  # all blanks, 2 of 20 samples
        parasite = [0, 0, 0] + [12] * 5 + [0] * 15 + [200, 0]
        rare = [0, 0, 0] + [0] * 19 + [4] + [0, 0]
        self.assertTrue(all(len(column) == n for column in (host, reagent, parasite, rare)))
        return {"host": host, "reagent": reagent, "parasite": parasite, "rare": rare}

    def test_the_planted_contaminant_is_flagged_and_nothing_else(self):
        with tempfile.TemporaryDirectory() as d:
            matrix = _write_matrix(Path(d) / "m.csv", self.samples, self._table())
            rows = {row["feature"]: row for row in decontam_prevalence(matrix, ["blank1", "blank2", "blank3"], exclude_samples=["mock"])}
        self.assertEqual(rows["reagent"]["is_contaminant"], 1)
        self.assertEqual(rows["reagent"]["prevalence_controls"], 1.0)
        self.assertEqual(rows["reagent"]["prevalence_samples"], 0.1)
        for feature in ("host", "parasite"):
            self.assertEqual(rows[feature]["is_contaminant"], 0, feature)
        self.assertEqual(rows["rare"]["score"], "")  # in one sample: decontam does not score it
        self.assertEqual(rows["rare"]["test"], "present in fewer than 2 samples")

    def test_samples_without_reads_and_positive_controls_take_no_part(self):
        with tempfile.TemporaryDirectory() as d:
            matrix = _write_matrix(Path(d) / "m.csv", self.samples, self._table())
            rows = {row["feature"]: row for row in decontam_prevalence(matrix, ["blank1", "blank2", "blank3"], exclude_samples=["mock"])}
        # 20 samples: neither the mock (positive control) nor the empty sample is counted.
        self.assertEqual(rows["parasite"]["prevalence_samples"], 0.25)
        self.assertEqual(rows["parasite"]["reads_samples"], 60)

    def test_contaminants_are_not_detections_and_types_are_recorded(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            table = self._table()
            matrix = _write_matrix(root / "m.csv", self.samples, table)
            consensus = _consensus(root / "c.csv", list(table))
            written = build_database_metrics(
                root / "databases",
                consensus,
                matrix,
                control_samples=["blank1", "blank2", "blank3", "mock"],
                negative_samples=["blank1", "blank2", "blank3"],
                sample_types={"blank1": EXTRACTION_BLANK, "blank2": EXTRACTION_BLANK, "blank3": PCR_BLANK, "mock": POSITIVE_CONTROL},
            )
            with open(written["detections_csv"], newline="") as handle:
                detections = {(row["feature"], row["sample"]): row for row in csv.DictReader(handle)}
            with open(written["contaminants_csv"], newline="") as handle:
                flagged = {row["feature"] for row in csv.DictReader(handle) if row["is_contaminant"] == "1"}
            with open(written["phyloseq_sample_data"], newline="") as handle:
                sample_data = {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(flagged, {"reagent"})
        self.assertEqual(detections[("reagent", "s02")]["detected"], "no")
        self.assertIn("contaminant (decontam", detections[("reagent", "s02")]["reason"])
        self.assertEqual(detections[("parasite", "s01")]["detected"], "yes")
        self.assertEqual(detections[("reagent", "blank3")]["sample_type"], PCR_BLANK)
        self.assertEqual(detections[("parasite", "mock")]["sample_type"], POSITIVE_CONTROL)
        self.assertEqual(detections[("parasite", "mock")]["is_control"], "yes")
        self.assertEqual(detections[("host", "s01")]["sample_type"], SAMPLE)
        self.assertEqual(sample_data["blank1"]["sample_type"], EXTRACTION_BLANK)
        self.assertEqual(sample_data["s01"]["sample_type"], SAMPLE)

    def test_a_positive_control_is_not_a_blank(self):
        # Were the mock a blank, the parasite it carries would look like contamination.
        with tempfile.TemporaryDirectory() as d:
            matrix = _write_matrix(Path(d) / "m.csv", self.samples, self._table())
            as_blank = {row["feature"]: row for row in decontam_prevalence(matrix, ["blank1", "mock"])}
            as_mock = {row["feature"]: row for row in decontam_prevalence(matrix, ["blank1"], exclude_samples=["mock"])}
        self.assertGreater(as_blank["parasite"]["prevalence_controls"], 0)
        self.assertEqual(as_mock["parasite"]["prevalence_controls"], 0)

    def test_the_threshold_is_applied(self):
        with tempfile.TemporaryDirectory() as d:
            matrix = _write_matrix(Path(d) / "m.csv", self.samples, self._table())
            strict = {row["feature"]: row for row in decontam_prevalence(matrix, ["blank1", "blank2", "blank3"], threshold=0.0)}
        self.assertEqual(strict["reagent"]["is_contaminant"], 0)


class SampleTypeTests(unittest.TestCase):
    def _sample(self, **kwargs):
        return Sample("x", "x", SamplePaths(r1=Path("x_R1.fastq.gz")), AnalysisMode.SE, Marker.COI, **kwargs)

    def test_a_ticked_control_box_from_an_older_run_is_a_blank(self):
        self.assertEqual(self._sample(is_control=True).sample_type, NEGATIVE_CONTROL)
        self.assertTrue(self._sample(is_control=True).is_negative_control)

    def test_the_type_decides_the_control_flag(self):
        self.assertTrue(self._sample(sample_type=POSITIVE_CONTROL).is_control)
        self.assertFalse(self._sample(sample_type=POSITIVE_CONTROL).is_negative_control)
        self.assertFalse(self._sample(sample_type=SAMPLE).is_control)
        self.assertEqual(self._sample(sample_type="PCR blank").sample_type, PCR_BLANK)

    def test_an_unknown_type_falls_back_on_the_flag(self):
        self.assertEqual(sample_type_of("mystery"), SAMPLE)
        self.assertEqual(sample_type_of("mystery", is_control=True), NEGATIVE_CONTROL)

    def test_controls_and_blanks(self):
        samples = [
            Sample(name, name, SamplePaths(r1=Path(f"{name}.fq")), AnalysisMode.SE, Marker.COI, sample_type=kind)
            for name, kind in (("a", SAMPLE), ("b", EXTRACTION_BLANK), ("c", POSITIVE_CONTROL))
        ]
        self.assertEqual(control_sample_ids(samples), ["b", "c"])
        self.assertEqual(negative_control_ids(samples), ["b"])


if __name__ == "__main__":
    unittest.main()
