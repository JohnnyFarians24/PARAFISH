"""Plan 5.3: what was found in each fish, by group (thesis Table 19), from the run's own tables."""

import csv
import io
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from databases.parasite_report import (
    ANY_GROUP,
    best_matches,
    feature_group,
    flat_group_rows,
    parasite_report,
    report_xlsx,
    write_report,
    write_sample_info,
)


def _csv(path: Path, header: list, rows: list) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    return path


CONSENSUS = ["feature_id", "Consensus_Kingdom", "Consensus_Phylum", "Consensus_Class", "Consensus_Order", "Consensus_Family", "Consensus_Genus", "Consensus_Species", "Best_Identity", "Reliability"]
DETECTIONS = ["feature", "sample", "is_control", "sample_type", "reads", "sample_reads", "relative_abundance", "consensus_rank", "consensus_taxon", "detected", "reason"]


class ReportTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.root = root
        self.consensus = _csv(
            root / "taxonomy_consensus.csv",
            CONSENSUS,
            [
                ["HOST", "Eukaryota", "Chordata", "Actinopteri", "Gadiformes", "Gadidae", "Trisopterus", "Trisopterus_luscus", "100", "high"],
                ["ANI", "Eukaryota", "Nematoda", "Chromadorea", "Rhabditida", "Anisakidae", "Anisakis", "Anisakis_simplex", "99.7", "high"],
                ["ANI2", "Eukaryota", "Nematoda", "Chromadorea", "Rhabditida", "", "", "", "", "high"],
                ["MYX", "Eukaryota", "Cnidaria", "Myxozoa", "Bivalvulida", "Kudoidae", "Kudoa", "", "96.8", "moderate"],
            ],
        )
        self.host = _csv(root / "host_features.csv", ["feature_id", "host", "reason", "consensus_taxon", "sequence_identity"], [["HOST", "Trisopterus luscus", "taxon", "", ""]])
        # Fish 64 of APTL: liver and gills; fish 21 of GBMM: liver; one blank; one sample without an individual.
        detections = [
            ["HOST", "a64f", 900], ["ANI", "a64f", 50], ["ANI", "a64b", 5], ["MYX", "a64b", 20],
            ["ANI2", "g21f", 7], ["ANI", "g21f", 3, "no"], ["MYX", "blank", 30], ["ANI", "loose", 4],
        ]
        rows = [[feature, sample, "no", "sample", reads, 1000, 0.1, "", "", *(rest or ["yes"]), ""] for feature, sample, reads, *rest in detections]
        self.detections = _csv(root / "detections.csv", DETECTIONS, rows)
        self.info = write_sample_info(
            root / "sample_info.csv",
            hosts={"a64f": "APTL", "a64b": "APTL", "g21f": "GBMM", "g21b": "GBMM", "loose": "APTL"},
            sample_types={"blank": "extraction_blank"},
            metadata={
                "a64f": {"individual": "64", "tissue": "liver"},
                "a64b": {"individual": "64", "tissue": "gills"},
                "g21f": {"individual": "21", "tissue": "liver", "Season": "Spring"},
                "g21b": {"individual": "21", "tissue": "gills", "Season": "Spring"},
            },
            samples=["a64f", "a64b", "g21f", "g21b", "blank", "loose"],
        )

    def tearDown(self):
        self.tmp.cleanup()

    def _report(self, **kwargs):
        return parasite_report(self.consensus, self.detections, self.info, self.host, **kwargs)

    def test_groups_fish_and_denominators(self):
        report = self._report(rank="family")
        groups = {row["group"]: row for row in report["groups"]}
        self.assertNotIn("Gadidae", groups)  # the host
        self.assertEqual(set(groups), {"Anisakidae", "Kudoidae", "Rhabditida (family unresolved)", ANY_GROUP})
        anisakids = groups["Anisakidae"]
        # Detections only: the 3 reads in g21f are not one; a64f and a64b are one fish.
        self.assertEqual((anisakids["features"], anisakids["reads"], anisakids["positive_fish"]), (1, 59, 2))
        self.assertEqual(anisakids["by_column"], {"APTL": 2, "GBMM": 0})
        self.assertEqual(anisakids["tissues"], "gills 1, liver 1")
        self.assertEqual(report["sampled"], {"APTL": 2, "GBMM": 1})  # fish 64, the loose sample; fish 21
        self.assertEqual(report["fish_without_individual"], 1)
        self.assertEqual(groups["Kudoidae"]["positive_fish"], 1)  # the blank is left out
        self.assertEqual(groups[ANY_GROUP]["positive_fish"], 3)
        self.assertEqual(groups["Kudoidae"]["consensus_ranks"], "1 G")

    def test_another_rank_and_column(self):
        report = self._report(rank="phylum", column="Season")
        groups = {row["group"]: row for row in report["groups"]}
        self.assertEqual(groups["Nematoda"]["features"], 2)
        self.assertEqual(report["columns"], ["Spring", "—"])
        self.assertEqual(groups["Nematoda"]["by_column"], {"Spring": 1, "—": 2})

    def test_unresolved_features_keep_their_deepest_name(self):
        self.assertEqual(feature_group({"Consensus_Order": "Rhabditida"}, "family"), "Rhabditida (family unresolved)")
        self.assertEqual(feature_group({}, "family"), "Unassigned (family unresolved)")

    def test_by_fish(self):
        fish = {(row["fish"], row["group"]): row for row in self._report()["fish"]}
        row = fish[("APTL 64", "Anisakidae")]
        self.assertEqual((row["samples"], row["tissues_sampled"], row["reads"], row["tissues_positive"]), (2, "gills, liver", 55, "gills, liver"))

    def test_files_and_excel(self):
        metrics = self.root / "metrics"
        metrics.mkdir()
        written = write_report(metrics, self.consensus, self.detections, self.info, self.host)
        with open(written["parasites_by_group_csv"], newline="") as handle:
            header = next(csv.reader(handle))
        self.assertIn("positive_fish /3", header)
        self.assertIn("APTL /2", header)
        workbook = pd.read_excel(io.BytesIO(report_xlsx(self._report())), sheet_name=None)
        self.assertEqual(list(workbook), ["By group", "By fish", "About"])
        self.assertEqual(workbook["By group"]["group"].iloc[-1], ANY_GROUP)

    def test_identity_from_the_alignments(self):
        source = self.root / "silva"
        source.mkdir()
        (source / "silva_identity_hits.tsv").write_text(
            "ANI;size=59\tX1;tax=d:Eukaryota,p:Nematoda,f:Anisakidae,g:Anisakis,s:Anisakis_simplex;\t99.2\n"
            "ANI;size=59\tX2;tax=d:Eukaryota,p:Nematoda,g:Pseudoterranova;\t97.0\n"
        )
        matches = best_matches(self.root)
        self.assertEqual(matches["ANI"], (99.2, "Anisakis simplex"))
        header, rows = flat_group_rows(self._report(matches=matches))
        anisakids = next(row for row in rows if row["group"] == "Anisakidae")
        self.assertEqual((anisakids["best_matches"], anisakids["identity_max"]), ("Anisakis simplex (99.2)", "99.2"))


if __name__ == "__main__":
    unittest.main()
