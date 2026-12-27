"""Reference packages as first-class consensus sources (plan task 1.5).

The local BOLD agreed with the remote one on 93.9% of the species in 14.7 minutes instead
of 25 h 48 min, but entered as a user reference outside the consensus, so a COI run left
the composition empty (thesis 5.3, 5.4.1). A package (sequences, taxonomy table, manifest)
declares its markers, is BLASTed from a cached database keyed on its checksum, and its best
hit votes in the consensus like any alignment.
"""

from __future__ import annotations

import csv
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pytest

from databases.reference_package import (
    PackageError,
    blast_database,
    discover_packages,
    load_package,
    selected_packages,
    write_manifest,
)
from tests.conftest import require_tools

ROOT = Path(__file__).resolve().parents[1]
PUBLIC_REFS = ROOT / "tests" / "data" / "public" / "references"
TAXDUMP = PUBLIC_REFS / "taxdump_mini"

sys.path.insert(0, str(ROOT / "scripts"))
from build_reference_package import clean_bold_sequence, parse_midori2_header  # noqa: E402

HEADER = "id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\ttaxid\n"


def _package(root: Path, name="LAB", markers=("18S",), sequences=None, rows=None) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    sequences = sequences or {"REF1": "ACGT" * 50}
    with gzip.open(root / "sequences.fasta.gz", "wt") as handle:
        for identifier, sequence in sequences.items():
            handle.write(f">{identifier}\n{sequence}\n")
    with gzip.open(root / "taxonomy.tsv.gz", "wt") as handle:
        handle.write(HEADER)
        for row in rows or [["REF1", "Eukaryota", "Platyhelminthes", "Trematoda", "", "Derogenidae", "Derogenes", "Derogenes varicus", "73052"]]:
            handle.write("\t".join(row) + "\n")
    write_manifest(root, name=name, version="1", source="test", licence="CC0", markers=list(markers))
    return root


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_a_package_reads_back_with_its_checksums(self):
        package = load_package(_package(self.tmp / "lab"))
        self.assertEqual((package.name, package.label, package.markers), ("LAB", "LAB 1", ["18S"]))
        self.assertEqual(len(package.sha256["sequences.fasta.gz"]), 64)
        self.assertEqual(package.provenance()["licence"], "CC0")

    def test_marker_applicability(self):
        package = load_package(_package(self.tmp / "lab", markers=("COI", "12S")))
        self.assertTrue(package.applies_to("coi"))
        self.assertFalse(package.applies_to("18S"))
        self.assertTrue(package.applies_to(""))  # an unknown marker never rules a source out
        self.assertTrue(package.applies_to("OTHER"))

    def test_broken_packages_say_why(self):
        root = _package(self.tmp / "lab")
        manifest = json.loads((root / "manifest.json").read_text())
        cases = {
            "missing licence": {**manifest, "licence": ""},
            "used by a built-in source": {**manifest, "name": "silva"},
            "sequences file": {**manifest, "sequences": "absent.fasta"},
        }
        for message, broken in cases.items():
            (root / "manifest.json").write_text(json.dumps(broken))
            with self.assertRaises(PackageError) as caught:
                load_package(root)
            self.assertIn(message.split()[-1], str(caught.exception), message)
        (root / "manifest.json").write_text(json.dumps(manifest))
        with gzip.open(root / "taxonomy.tsv.gz", "wt") as handle:
            handle.write("id\tname\n")
        with self.assertRaises(PackageError) as caught:
            load_package(root)
        self.assertIn("header", str(caught.exception))

    def test_discovery_and_selection_ignore_case_and_broken_folders(self):
        _package(self.tmp / "all" / "lab", name="LAB-Parasites")
        _package(self.tmp / "all" / "midori", name="MIDORI2", markers=("COI",))
        (self.tmp / "all" / "broken").mkdir()
        (self.tmp / "all" / "broken" / "manifest.json").write_text("{")
        found = discover_packages([self.tmp / "all"])
        self.assertEqual(sorted(found), ["LAB-Parasites", "MIDORI2"])
        self.assertEqual(selected_packages(["silva", "pkg:lab-parasites"], [self.tmp / "all"]), [self.tmp / "all" / "lab"])
        self.assertEqual(selected_packages(["silva"], [self.tmp / "all"]), [])

    def test_the_public_package_is_valid(self):
        package = load_package(PUBLIC_REFS / "ncbi_ssu_mini")
        self.assertEqual((package.name, package.markers), ("NCBI-SSU-MINI", ["18S"]))


class BuilderTests(unittest.TestCase):
    def test_midori2_headers(self):
        identifier, lineage, taxid = parse_midori2_header(
            "MZ853040.1.<1.>627###root_1;Eukaryota_2759;Chordata_7711;Actinopteri_186623;Perciformes_8111;Percidae_8165;Perca_8166;Perca fluviatilis_8168"
        )
        self.assertEqual(identifier, "MZ853040.1.<1.>627")
        self.assertEqual(lineage["class"], "Actinopteri")
        self.assertEqual(lineage["species"], "Perca fluviatilis")
        self.assertEqual(taxid, "8168")

    def test_midori2_placeholder_ranks_are_left_empty(self):
        _, lineage, _ = parse_midori2_header(
            "X1###root_1;Eukaryota_2759;Nematoda_6231;class_Nematoda_6231;Ascaridida_6249;Anisakidae_6250;Anisakis_6268;Anisakis simplex_6269"
        )
        self.assertNotIn("class", lineage)
        self.assertEqual(lineage["order"], "Ascaridida")

    def test_from_tsv_builds_a_package_that_loads(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        (tmp / "refs.fasta").write_text(">A1 some text\nacgtacgt\n>A2\nGGGG\n>A3\nTTTT\n")
        (tmp / "refs.tsv").write_text(HEADER + "A1\tEukaryota\t\t\t\t\tGadus\tGadus morhua\t8049\nA2\tEukaryota\t\t\t\t\t\tuncultured eukaryote\t\n")
        result = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "build_reference_package.py"),
                "from-tsv",
                "--fasta",
                str(tmp / "refs.fasta"),
                "--taxonomy",
                str(tmp / "refs.tsv"),
                "--name",
                "LAB",
                "--version",
                "2027.1",
                "--source",
                "lab",
                "--licence",
                "internal",
                "--marker",
                "18s",
                "--out",
                str(tmp / "pkg"),
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("2 sequences", result.stdout)
        package = load_package(tmp / "pkg")
        self.assertEqual(package.markers, ["18S"])
        with gzip.open(package.taxonomy, "rt") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(row["id"], row["species"]) for row in rows], [("A1", "Gadus morhua"), ("A2", "")])  # placeholder dropped
        with gzip.open(package.sequences, "rt") as handle:
            self.assertEqual(handle.read().splitlines()[:2], [">A1", "ACGTACGT"])


COI = "ACTTTATATTTTATTTTTGGTGCATGAGCAGGAATAGTGGGAACTGCCCTAAGCCTTCTCATTCGAGCAGAACTAAGCCAACCAGGAGCCCTTCTTGGAGACGACCAGATTTATAATGTAATTGTTACAGCCCATGCC"


class BoldBuilderTests(unittest.TestCase):
    def _run(self, *arguments):
        return subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "build_reference_package.py"), "bold", "--version", "2026-10-06", "--marker", "COI", *arguments],
            capture_output=True,
            text=True,
            check=True,
        )

    def test_sequences_are_cleaned_like_the_thesis_export(self):
        self.assertEqual(clean_bold_sequence("nnacgu-ACGT" + "A" * 100 + "NN"), "ACGTACGT" + "A" * 100)
        self.assertEqual(clean_bold_sequence("ACGT" * 10), "")  # under 100 bp
        self.assertEqual(clean_bold_sequence("N" * 60 + "A" + "N" * 60 + "C"), "")  # mostly N

    def test_open_nomenclature_is_not_a_species(self):
        from core.utils import is_open_nomenclature

        for name in ("Gadus sp.", "Gadus_cf._morhua", "Apicomplexa sp.", "Eimeria sp. BOLD:AAA1234", "Lepeophtheirus 1XYZ", "Gadus"):
            self.assertTrue(is_open_nomenclature(name), name)
        for name in ("Gadus morhua", "Hysterothylacium_reliquens", ""):
            self.assertFalse(is_open_nomenclature(name), name)

    def test_a_data_package_tsv_keeps_coi_of_the_chosen_taxa_once(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        header = "processid\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tmarker_code\tnuc\n"
        rows = [
            "P1\tAnimalia\tChordata\tActinopterygii\tGadiformes\tGadidae\tGadus\tGadus morhua\tCOI-5P\t" + COI,
            "P2\tAnimalia\tChordata\tActinopterygii\tGadiformes\tGadidae\tGadus\tGadus morhua\tCOI-5P\t" + COI,  # same: collapsed
            "P3\tAnimalia\tChordata\tActinopterygii\tGadiformes\tGadidae\tGadus\tGadus sp.\tCOI-5P\t" + COI[::-1],
            "P4\tAnimalia\tArthropoda\tInsecta\tDiptera\tCulicidae\tAedes\tAedes aegypti\tCOI-5P\t" + COI,  # other taxon
            "P5\tAnimalia\tPlatyhelminthes\tTrematoda\t\tDerogenidae\tDerogenes\tDerogenes varicus\tCOI-3P\t" + COI,  # other marker
            "P6\tAnimalia\tPlatyhelminthes\tTrematoda\t\tDerogenidae\tDerogenes\tDerogenes varicus\tCOI-5P\tACGT",  # too short
        ]
        (tmp / "BOLD_Public.tsv").write_text(header + "\n".join(rows) + "\n")
        result = self._run("--tsv", str(tmp / "BOLD_Public.tsv"), "--taxon", "actinopterygii", "--taxon", "Platyhelminthes", "--out", str(tmp / "pkg"))
        self.assertIn("2 sequences", result.stdout)
        package = load_package(tmp / "pkg")
        self.assertEqual((package.name, package.markers), ("BOLD-COI", ["COI"]))
        self.assertIn("CC BY-SA 4.0", package.licence)
        with gzip.open(package.taxonomy, "rt") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(row["id"], row["family"], row["species"]) for row in rows], [("P1", "Gadidae", "Gadus morhua"), ("P3", "Gadidae", "")])

    def test_the_boldcurator_export_of_the_thesis_server_reads(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        (tmp / "bold_coi.fasta").write_text(f">ABC123-21 Gadus morhua\n{COI}\n>XYZ9-19 Aedes aegypti\n{COI[::-1]}\n")
        (tmp / "bold_coi_taxonomy.tsv").write_text(
            "id\tn_records\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tbins\n"
            "ABC123-21\t4\tAnimalia\tChordata\tActinopterygii\tGadiformes\tGadidae\tGadus\tGadus morhua\tBOLD:AAA1\n"
            "XYZ9-19\t1\tAnimalia\tArthropoda\tInsecta\tDiptera\tCulicidae\tAedes\tAedes aegypti\t\n"
        )
        result = self._run("--export", str(tmp / "bold_coi"), "--out", str(tmp / "pkg"))
        self.assertIn("2 sequences", result.stdout)
        with gzip.open(load_package(tmp / "pkg").sequences, "rt") as handle:
            self.assertEqual(handle.read().splitlines()[0], ">ABC123-21")


class SpineByTaxidTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from databases.taxonomy_spine import Spine, spine_db_for

        cls.tmp = Path(tempfile.mkdtemp())
        cls.spine = Spine(spine_db_for(TAXDUMP, cache_dir=cls.tmp))

    @classmethod
    def tearDownClass(cls):
        cls.spine.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_a_call_with_a_taxid_joins_the_spine_by_it(self):
        from databases.taxonomy_spine import translate_record

        translation = translate_record(self.spine, {"genus": "Derogenes", "species": "Derogenes varicus", "taxid": "73052"})
        self.assertEqual((translation.taxid, translation.method), (73052, "taxid"))
        self.assertEqual(translation.lineage["class_"], "Trematoda")

    def test_the_taxid_never_makes_a_call_deeper_than_its_names(self):
        from databases.taxonomy_spine import translate_record

        translation = translate_record(self.spine, {"genus": "Derogenes", "taxid": "73052"})
        self.assertEqual((translation.method, translation.rank), ("exact", "genus"))

    def test_an_unknown_taxid_falls_back_to_the_names(self):
        from databases.taxonomy_spine import translate_record

        translation = translate_record(self.spine, {"species": "Gadus morhua", "taxid": "999999999"})
        self.assertEqual((translation.taxid, translation.method), (8049, "exact"))


@pytest.mark.tools
class BlastTests(unittest.TestCase):
    def setUp(self):
        require_tools("blastn", "makeblastdb", "vsearch")
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_the_database_is_cached_by_checksum_and_a_changed_file_is_refused(self):
        root = _package(self.tmp / "lab")
        package = load_package(root)
        prefix = blast_database(package)
        built = (prefix.parent / "BUILT").stat().st_mtime_ns
        self.assertEqual(blast_database(load_package(root)), prefix)
        self.assertEqual((prefix.parent / "BUILT").stat().st_mtime_ns, built)  # not rebuilt
        # New sequences, new manifest: a new cache, the old one removed.
        _package(root, sequences={"REF1": "TTGA" * 50})
        new_prefix = blast_database(load_package(root))
        self.assertNotEqual(new_prefix, prefix)
        self.assertFalse(prefix.parent.exists())
        # A file changed behind the manifest's back.
        manifest = json.loads((root / "manifest.json").read_text())
        manifest["sha256"]["sequences.fasta.gz"] = "0" * 64
        (root / "manifest.json").write_text(json.dumps(manifest))
        with self.assertRaises(PackageError) as caught:
            blast_database(load_package(root))
        self.assertIn("changed after the package was built", str(caught.exception))

    def test_a_package_votes_in_the_consensus_and_is_skipped_on_another_marker(self):
        from databases.taxonomy_runner import run_taxonomy_pipeline

        with gzip.open(PUBLIC_REFS / "ncbi_ssu_mini" / "sequences.fasta.gz", "rt") as handle:
            records = handle.read().split(">")[1:]
        derogenes = next(record for record in records if record.startswith("AJ287511.1"))
        sequence = "".join(derogenes.splitlines()[1:])
        features = self.tmp / "otus.fasta"
        features.write_text(f">OTU1;size=10\n{sequence[300:750]}\n")
        package_root = self.tmp / "pkg"
        shutil.copytree(PUBLIC_REFS / "ncbi_ssu_mini", package_root)

        result = run_taxonomy_pipeline(features, self.tmp / "out", threads=1, marker="18S", reference_packages=[package_root], taxdump_path=TAXDUMP)
        self.assertTrue(result.success, result.error_message)
        with (self.tmp / "out" / "taxonomy_consensus.csv").open() as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual((row["Consensus_Species"], row["Consensus_Order"], row["Consensus_Sources"]), ("Derogenes_varicus", "Azygiida", "NCBI-SSU-MINI"))
        with (self.tmp / "out" / "source_assignments.csv").open() as handle:
            assignment = next(csv.DictReader(handle))
        self.assertEqual(assignment["spine_match"], "taxid")

        result = run_taxonomy_pipeline(features, self.tmp / "coi", threads=1, marker="COI", reference_packages=[package_root])
        with (self.tmp / "coi" / "source_status.csv").open() as handle:
            status = next(csv.DictReader(handle))
        self.assertEqual((status["source"], status["status"]), ("NCBI-SSU-MINI", "not_applicable"))


if __name__ == "__main__":
    unittest.main()
