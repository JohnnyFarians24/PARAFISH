"""The declared host, marked and set apart (plan task 1.6).

In the tissue data one OTU held 95.6% of the reads, and the V4 consensus named the black
scabbardfish host *Labrus bergylta* (thesis 5.4.4). Each sample now declares its host; the
features whose consensus falls in it, or that match the user's host sequences, are marked,
the parasite views leave them out, and a dominant feature of another family than the
declared host's is a warning.
"""

from __future__ import annotations

import csv
import shutil
import tempfile
import unittest
from pathlib import Path

import pytest

from databases.database_metrics import build_database_metrics
from databases.host import (
    declared_hosts,
    falls_in_host,
    host_check,
    host_lineage,
    mark_host_features,
    read_host_features,
    read_host_warnings,
)
from tests.conftest import require_tools

TAXDUMP = Path(__file__).parent / "data" / "public" / "references" / "taxdump_mini"

# NCBI lineages of the thesis taxa (spine form: kingdom = domain).
LINEAGES = {
    "Trisopterus luscus": {
        "kingdom": "Eukaryota",
        "phylum": "Chordata",
        "class_": "Actinopteri",
        "order": "Gadiformes",
        "family": "Gadidae",
        "genus": "Trisopterus",
        "species": "Trisopterus luscus",
    },
    "Aphanopus carbo": {
        "kingdom": "Eukaryota",
        "phylum": "Chordata",
        "class_": "Actinopteri",
        "order": "Scombriformes",
        "family": "Trichiuridae",
        "genus": "Aphanopus",
        "species": "Aphanopus carbo",
    },
    "Labrus bergylta": {
        "kingdom": "Eukaryota",
        "phylum": "Chordata",
        "class_": "Actinopteri",
        "order": "Labriformes",
        "family": "Labridae",
        "genus": "Labrus",
        "species": "Labrus bergylta",
    },
}


class FakeSpine:
    """The two spine calls host.py makes, on fixed lineages."""

    def candidates(self, name):
        return [(name, "scientific name")] if name in LINEAGES else []

    def lineage(self, taxid):
        return dict(LINEAGES[taxid])


CONSENSUS_HEADER = "feature_id,Consensus_Kingdom,Consensus_Phylum,Consensus_Class,Consensus_Order,Consensus_Family,Consensus_Genus,Consensus_Species\n"


def _consensus_rows():
    return [
        # The host, named wrongly by the reference (thesis SAC samples).
        {
            "feature_id": "OTU1",
            "Consensus_Kingdom": "Eukaryota",
            "Consensus_Phylum": "Chordata",
            "Consensus_Class": "Actinopteri",
            "Consensus_Order": "Labriformes",
            "Consensus_Family": "Labridae",
            "Consensus_Genus": "Labrus",
            "Consensus_Species": "Labrus_bergylta",
        },
        # A fish only to class: in a fish's tissue, the host.
        {"feature_id": "OTU2", "Consensus_Kingdom": "Eukaryota", "Consensus_Phylum": "Chordata", "Consensus_Class": "Actinopteri"},
        # A parasite.
        {
            "feature_id": "OTU3",
            "Consensus_Kingdom": "Eukaryota",
            "Consensus_Phylum": "Nematoda",
            "Consensus_Family": "Anisakidae",
            "Consensus_Genus": "Anisakis",
        },
        # Only the domain: could be anything.
        {"feature_id": "OTU4", "Consensus_Kingdom": "Eukaryota"},
        # The host, named correctly.
        {
            "feature_id": "OTU5",
            "Consensus_Kingdom": "Eukaryota",
            "Consensus_Phylum": "Chordata",
            "Consensus_Class": "Actinopteri",
            "Consensus_Order": "Scombriformes",
            "Consensus_Family": "Trichiuridae",
            "Consensus_Genus": "Aphanopus",
            "Consensus_Species": "Aphanopus_carbo",
        },
    ]


class LineageRuleTests(unittest.TestCase):
    def test_a_consensus_inside_the_host_lineage_down_to_class_is_host(self):
        host = LINEAGES["Aphanopus carbo"]
        self.assertTrue(falls_in_host({"kingdom": "Eukaryota", "phylum": "Chordata", "class_": "Actinopteri"}, host))
        self.assertTrue(falls_in_host({"genus": "Aphanopus", "species": "Aphanopus_carbo"}, host))

    def test_a_parasite_a_prey_fish_or_a_bare_domain_is_not(self):
        host = LINEAGES["Aphanopus carbo"]
        self.assertFalse(falls_in_host({"kingdom": "Eukaryota", "phylum": "Nematoda", "genus": "Anisakis"}, host))
        self.assertFalse(falls_in_host(LINEAGES["Labrus bergylta"], host))
        self.assertFalse(falls_in_host({"kingdom": "Eukaryota", "phylum": "Chordata"}, host))  # above class
        self.assertFalse(falls_in_host({"kingdom": "Eukaryota"}, host))

    def test_a_confamilial_name_is_the_host_when_the_family_is_known(self):
        # Thesis survey: every pouting host OTU was named Gadus morhua by SILVA and PR2.
        host = LINEAGES["Trisopterus luscus"]
        cod = {
            "kingdom": "Eukaryota",
            "phylum": "Chordata",
            "class_": "Actinopteri",
            "order": "Gadiformes",
            "family": "Gadidae",
            "genus": "Gadus",
            "species": "Gadus_morhua",
        }
        self.assertTrue(falls_in_host(cod, host))
        # Another family of the same order is not.
        self.assertFalse(falls_in_host(dict(cod, family="Merlucciidae", genus="Merluccius", species="Merluccius_merluccius"), host))
        # Genus and species alone still have to be the host's.
        self.assertFalse(falls_in_host({"genus": "Gadus", "species": "Gadus_morhua"}, host))
        self.assertTrue(falls_in_host({"genus": "Trisopterus", "species": "Trisopterus_luscus"}, host))

    def test_without_a_taxonomy_the_binomial_still_decides_at_genus_and_species(self):
        host = host_lineage("Gadus morhua", None)
        self.assertEqual(host, {"genus": "Gadus", "species": "Gadus morhua"})
        self.assertTrue(falls_in_host({"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"}, host))
        self.assertFalse(falls_in_host({"kingdom": "Eukaryota", "class_": "Actinopteri", "family": "Gadidae"}, host))

    def test_the_real_spine_gives_the_cod_lineage(self):
        from databases.taxonomy_spine import Spine, spine_db_for

        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        spine = Spine(spine_db_for(TAXDUMP, cache_dir=tmp))
        self.addCleanup(spine.close)
        lineage = host_lineage("Gadus morhua", spine)
        self.assertEqual((lineage["family"], lineage["order"], lineage["class_"]), ("Gadidae", "Gadiformes", "Actinopteri"))


class MarkingTests(unittest.TestCase):
    def test_marks_by_lineage_and_by_sequence(self):
        rows = mark_host_features(_consensus_rows(), {"sac1": "Aphanopus carbo"}, FakeSpine(), {"OTU1": 99.6})
        marked = {row["feature_id"]: row for row in rows}
        self.assertEqual(sorted(marked), ["OTU1", "OTU2", "OTU5"])
        self.assertEqual(marked["OTU1"]["reason"], "sequence")
        self.assertEqual(marked["OTU1"]["sequence_identity"], "99.60")
        self.assertEqual(marked["OTU2"]["reason"], "lineage")
        self.assertEqual(marked["OTU5"]["host"], "Aphanopus carbo")

    def test_declared_hosts_from_store_records_and_samples(self):
        from core.models import AnalysisMode, Marker, Sample, SamplePaths

        sample = Sample("b", "B", SamplePaths(Path("r1.fq")), AnalysisMode.SE, Marker.OTHER, host="Gadus  morhua")
        self.assertEqual(
            declared_hosts([{"internal_id": "a", "host": "Aphanopus_carbo"}, {"internal_id": "c"}, sample]), {"a": "Aphanopus carbo", "b": "Gadus morhua"}
        )

    def test_host_survives_the_sample_store(self):
        from ui.runtime_state import build_sample_store_entry, sample_record_to_sample

        record = {"internal_id": "sac1", "display_label": "SAC1", "r1_path": "r1.fq", "mode": "SE", "marker": "18S", "host": "Aphanopus carbo"}
        sample = sample_record_to_sample(record)
        self.assertEqual(sample.host, "Aphanopus carbo")
        self.assertEqual(build_sample_store_entry(sample, Path("r1.fq"))["host"], "Aphanopus carbo")


class HostCheckTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.matrix = self.tmp / "otu_matrix.csv"
        # sac1: the host OTU (named Labrus) holds 95.6% of the reads; gm1: the real host dominates.
        self.matrix.write_text("#OTU ID,sac1,gm1,empty\nOTU1,956,0,0\nOTU3,44,10,0\nOTU5,0,990,0\n", encoding="utf-8")

    def test_the_sac_case_warns_that_the_dominant_family_is_not_the_hosts(self):
        rows = {
            row["sample_id"]: row
            for row in host_check(
                self.matrix, _consensus_rows(), {"sac1": "Aphanopus carbo", "gm1": "Aphanopus carbo", "empty": "Aphanopus carbo"}, set(), FakeSpine()
            )
        }
        sac = rows["sac1"]
        self.assertEqual(
            (sac["status"], sac["dominant_feature"], sac["dominant_pct_reads"], sac["dominant_family"], sac["declared_family"]),
            ("family differs", "OTU1", "95.60", "Labridae", "Trichiuridae"),
        )
        self.assertIn("not the declared host's family Trichiuridae", sac["warning"])
        self.assertEqual((rows["gm1"]["status"], rows["gm1"]["warning"]), ("ok", ""))
        self.assertEqual(rows["empty"]["status"], "no reads")

    def test_an_unknown_host_is_said_not_guessed(self):
        rows = host_check(self.matrix, _consensus_rows(), {"sac1": "Aphanopus carbo"}, set(), None)
        self.assertEqual(rows[0]["status"], "host family unknown")
        self.assertIn("DB_TAXDUMP_PATH", rows[0]["warning"])


class MetricsAndViewsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.databases = self.tmp / "run" / "databases" / "otu"
        self.databases.mkdir(parents=True)
        self.matrix = self.tmp / "run" / "analysis" / "otu_matrix.csv"
        self.matrix.parent.mkdir(parents=True)
        self.matrix.write_text("#OTU ID,gm1,gm2,gm3\nOTU1,900,800,700\nOTU2,30,20,10\nOTU3,5,6,7\nOTU4,9,9,9\n", encoding="utf-8")
        self.consensus = self.databases / "taxonomy_consensus.csv"
        self.consensus.write_text(
            CONSENSUS_HEADER
            + "OTU1,Eukaryota,Chordata,Actinopteri,Gadiformes,Gadidae,Gadus,Gadus_morhua\n"
            + "OTU2,Eukaryota,Nematoda,Chromadorea,Rhabditida,Raphidascarididae,Hysterothylacium,\n"
            + "OTU3,Eukaryota,Chordata,Mammalia,,,Sus,Sus_scrofa\n"
            + "OTU4,Eukaryota,Platyhelminthes,Trematoda,,,,\n",
            encoding="utf-8",
        )

    def test_nothing_is_written_without_a_declared_host(self):
        written = build_database_metrics(self.databases, self.consensus, self.matrix)
        self.assertNotIn("host_features_csv", written)
        self.assertIsNone(read_host_features(self.databases))

    def test_declared_host_writes_both_tables(self):
        written = build_database_metrics(
            self.databases, self.consensus, self.matrix, hosts={"gm1": "Gadus morhua", "gm2": "Gadus morhua"}, taxdump_path=TAXDUMP
        )
        self.assertIn("host_check_csv", written)
        self.assertEqual(read_host_features(self.databases), {"OTU1"})
        with Path(written["host_check_csv"]).open(encoding="utf-8") as handle:
            self.assertEqual([row["status"] for row in csv.DictReader(handle)], ["ok", "ok"])
        self.assertEqual(read_host_warnings(self.databases), [])

    def test_a_host_named_only_by_its_sources_at_a_superclass_is_marked(self):
        # Thesis survey, 141 samples: OTU1 is 100% FR874430, SILVA says Actinopterygii
        # (NCBI superclass 7898), PR2 only Eukaryota, and the consensus stops at Chordata.
        self.consensus.write_text(
            CONSENSUS_HEADER + "OTU1,Eukaryota,Chordata,,,,,\n" + "OTU2,Eukaryota,Chordata,,,,,\n"
            "OTU3,Eukaryota,Platyhelminthes,,,,,\n" + "OTU4,Eukaryota,,,,,,\n",
            encoding="utf-8",
        )
        (self.databases / "source_assignments.csv").write_text(
            "feature_id,source,rank,taxon,identity,coverage,confidence,reliability,spine_taxon,spine_rank,spine_taxid,spine_match\n"
            "OTU1,SILVA,class,Actinopterygii,,,1.00,high,Actinopterygii,superclass,7898,exact\n"
            "OTU1,PR2,kingdom,Eukaryota,,,1.00,high,Eukaryota,kingdom,2759,exact\n"
            # Chordata alone is the host's phylum, not below it: not enough.
            "OTU2,SILVA,phylum,Chordata,,,1.00,high,Chordata,phylum,7711,exact\n"
            "OTU3,SILVA,phylum,Platyhelminthes,,,1.00,high,Platyhelminthes,phylum,6157,exact\n"
            # One source off the host's path is enough to say no.
            "OTU4,SILVA,class,Actinopterygii,,,1.00,high,Actinopterygii,superclass,7898,exact\n"
            "OTU4,PR2,phylum,Platyhelminthes,,,1.00,high,Platyhelminthes,phylum,6157,exact\n",
            encoding="utf-8",
        )
        written = build_database_metrics(
            self.databases, self.consensus, self.matrix, hosts={"gm1": "Gadus morhua", "gm2": "Gadus morhua"}, taxdump_path=TAXDUMP
        )
        self.assertEqual(read_host_features(self.databases), {"OTU1"})
        with Path(written["host_features_csv"]).open(encoding="utf-8") as handle:
            self.assertEqual([row["reason"] for row in csv.DictReader(handle)], ["source taxa"])
        with Path(written["host_check_csv"]).open(encoding="utf-8") as handle:
            self.assertEqual([(row["dominant_feature"], row["status"]) for row in csv.DictReader(handle)], [("OTU1", "ok"), ("OTU1", "ok")])

    def test_views_leave_out_the_marked_host_not_every_vertebrate(self):
        from ui.callbacks_ordination import _host_features
        from ui.callbacks_results_summary import _composition_table

        run_dir = self.tmp / "run"
        # The old name list drops every chordate, the pig of the diet included (OTU4,
        # without a genus or family, is dropped as unclassified either way).
        self.assertEqual(_host_features(run_dir), {"OTU1", "OTU3", "OTU4"})
        build_database_metrics(self.databases, self.consensus, self.matrix, hosts={"gm1": "Gadus morhua"}, taxdump_path=TAXDUMP)
        self.assertEqual(_host_features(run_dir), {"OTU1", "OTU4"})
        frame = _composition_table(run_dir, "Consensus_Genus", True)
        self.assertEqual(sorted(frame["taxon"]), ["Hysterothylacium", "Sus"])
        frame = _composition_table(run_dir, "Consensus_Genus", False)
        self.assertIn("Gadus", set(frame["taxon"]))


@pytest.mark.tools
class HostSequencesTests(unittest.TestCase):
    def setUp(self):
        require_tools("vsearch")

    def test_a_feature_matching_the_host_sequences_is_marked_whatever_its_name(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        host_seq = "ACGTTGCAAGGCTTACCGATGCATGCCGTAAGCTTGCAATCGGATCCTAGGCATCGATTGCAAGCTTGGCATCCGATGCAATTGCCAGGTAC"
        other = "TTGACCGGTAATCGCGATTACGGATCATGCCAATGGTTACCGGATAGCTTAGCCGATCGATCGGCTAAGCTTAGGCTAGCTAACGTAGCAT"
        features = tmp / "otus.fasta"
        features.write_text(f">OTU1;size=956\n{host_seq[:-1]}A\n>OTU3;size=44\n{other}\n", encoding="utf-8")
        host_fasta = tmp / "host.fasta"
        host_fasta.write_text(f">Aphanopus_carbo_18S\n{host_seq}\n", encoding="utf-8")
        databases = tmp / "databases"
        consensus = databases / "taxonomy_consensus.csv"
        databases.mkdir()
        consensus.write_text(
            CONSENSUS_HEADER
            + "OTU1,Eukaryota,Chordata,Actinopteri,Labriformes,Labridae,Labrus,Labrus_bergylta\n"
            + "OTU3,Eukaryota,Nematoda,,,Anisakidae,Anisakis,\n",
            encoding="utf-8",
        )
        build_database_metrics(databases, consensus, None, host_fasta=host_fasta, features_fasta=features)
        with (databases / "metrics" / "host_features.csv").open(encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual([(row["feature_id"], row["reason"]) for row in rows], [("OTU1", "sequence")])
        self.assertGreaterEqual(float(rows[0]["sequence_identity"]), 97.0)


if __name__ == "__main__":
    unittest.main()
