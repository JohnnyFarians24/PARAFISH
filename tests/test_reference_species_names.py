"""Species names are cleaned before they reach a reference (plan task 1.4).

Two defects of the SILVA conversion, both seen on real data:

* An environmental record kept its species rank. FR874430, "uncultured marine
  picoeukaryote" on a lineage down to Teleostei, is the record that kept the host OTU at
  the domain in the thesis (5.4.4). The exclusion existed only for GenBank hits.
* SILVA's appended common names became part of the species:
  "Gadus_morhua_(Atlantic_cod)" in every table (found by the public regression, 0.4).

The same rule applies to PR2 and to SINTAX-format user references. The SILVA rank file
became a warning in the Setup preflight when it is missing.
"""

from __future__ import annotations

import gzip
import re
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]

FR874430 = (
    ">FR874430.1.1838 Eukaryota;Amorphea;Obazoa;Opisthokonta;Holozoa;Choanozoa;Metazoa;Animalia;BCP clade;"
    "Bilateria;Deuterostomia;Chordata;Vertebrata;Gnathostomata;Euteleostomi;Actinopterygii;Neopterygii;"
    "Teleostei;uncultured marine picoeukaryote\nACGTACGTAC\n"
)
COD = (
    ">AF518205.1.1570 Eukaryota;Amorphea;Obazoa;Opisthokonta;Holozoa;Choanozoa;Metazoa;Animalia;BCP clade;"
    "Bilateria;Deuterostomia;Chordata;Vertebrata;Gnathostomata;Euteleostomi;Actinopterygii;Neopterygii;"
    "Teleostei;Gadus morhua (Atlantic cod)\nACGTACGTAC\n"
)
ENVIRONMENTAL = re.compile(r"uncultured|environmental|metagenome|unidentified", re.IGNORECASE)


def _convert(fasta_text: str, rank_map=None) -> list[str]:
    from databases.silva_db import _convert_silva_to_sintax

    with tempfile.TemporaryDirectory() as d:
        src, dest = Path(d) / "silva.fasta", Path(d) / "silva.sintax.fasta"
        src.write_text(fasta_text, encoding="utf-8")
        _convert_silva_to_sintax(src, dest, rank_map=rank_map)
        return [line.strip() for line in dest.read_text(encoding="utf-8").splitlines() if line.startswith(">")]


class SilvaConversionTests(unittest.TestCase):
    def test_an_environmental_name_loses_the_species_rank_only(self):
        (header,) = _convert(FR874430)
        self.assertEqual(header, ">FR874430.1.1838;tax=d:Eukaryota;")

    def test_with_the_rank_file_the_lineage_above_is_kept(self):
        rank_map = {
            "Eukaryota;Amorphea;Obazoa;Opisthokonta;Holozoa;Choanozoa;Metazoa;Animalia;BCP clade;Bilateria;Deuterostomia;Chordata;": "phylum",
            "Eukaryota;Amorphea;Obazoa;Opisthokonta;Holozoa;Choanozoa;Metazoa;Animalia;BCP clade;Bilateria;Deuterostomia;Chordata;Vertebrata;Gnathostomata;Euteleostomi;Actinopterygii;": "class",
        }
        (header,) = _convert(FR874430, rank_map=rank_map)
        self.assertEqual(header, ">FR874430.1.1838;tax=d:Eukaryota,p:Chordata,c:Actinopterygii;")

    def test_the_common_name_is_removed_from_the_species(self):
        (header,) = _convert(COD)
        self.assertEqual(header, ">AF518205.1.1570;tax=d:Eukaryota,s:Gadus_morhua;")

    def test_strip_common_name_only_touches_a_trailing_parenthesis(self):
        from core.utils import strip_common_name

        self.assertEqual(strip_common_name("Bacillus sp. (in: Bacteria)"), "Bacillus sp.")
        self.assertEqual(strip_common_name("Plasmodium falciparum (malaria parasite P. falciparum)"), "Plasmodium falciparum")
        self.assertEqual(strip_common_name("Gadus morhua X-cell parasite"), "Gadus morhua X-cell parasite")

    def test_the_cache_name_changes_so_old_references_are_rebuilt(self):
        from core.utils import SINTAX_FORMAT_VERSION

        self.assertEqual(SINTAX_FORMAT_VERSION, "v5")


class Pr2ConversionTests(unittest.TestCase):
    def test_an_environmental_species_is_blanked(self):
        from databases.pr2_db import _normalize_pr2_mothur_db

        with tempfile.TemporaryDirectory() as d:
            fasta, tax, out = Path(d) / "pr2.fasta", Path(d) / "pr2.tax", Path(d) / "out.fasta"
            fasta.write_text(">AB1\nACGT\n>AB2\nACGT\n", encoding="utf-8")
            tax.write_text(
                "AB1\tEukaryota;Obazoa;Opisthokonta;Metazoa;Metazoa_X;Craniata;Craniata_X;Gadus;Gadus_morhua;\n"
                "AB2\tEukaryota;Obazoa;Opisthokonta;Metazoa;Metazoa_X;Craniata;Craniata_X;Craniata_XXX;uncultured_eukaryote;\n",
                encoding="utf-8",
            )
            _normalize_pr2_mothur_db(fasta, tax, out)
            headers = [line for line in out.read_text(encoding="utf-8").splitlines() if line.startswith(">")]
        self.assertTrue(headers[0].endswith("s:Gadus_morhua;"), headers[0])
        self.assertNotIn("s:", headers[1])
        self.assertIn("d:Eukaryota", headers[1])


class CustomSintaxReferenceTests(unittest.TestCase):
    def test_the_run_uses_a_cleaned_copy_and_the_users_file_is_untouched(self):
        from databases.custom_db import clean_sintax_reference

        original = (
            ">r1;tax=d:Eukaryota,g:Gadus,s:Gadus_morhua_(Atlantic_cod);\nACGT\n"
            ">r2;tax=d:Eukaryota,p:Chordata,s:uncultured_marine_eukaryote;\nACGT\n"
        )
        with tempfile.TemporaryDirectory() as d:
            user = Path(d) / "mine.fasta.gz"
            with gzip.open(user, "wt", encoding="utf-8") as handle:
                handle.write(original)
            cleaned = clean_sintax_reference(user, Path(d) / "run" / "custom")
            lines = cleaned.read_text(encoding="utf-8").splitlines()
            with gzip.open(user, "rt", encoding="utf-8") as handle:
                self.assertEqual(handle.read(), original)
        self.assertEqual(lines[0], ">r1;tax=d:Eukaryota,g:Gadus,s:Gadus_morhua;")
        self.assertEqual(lines[2], ">r2;tax=d:Eukaryota,p:Chordata;")


class SetupWarnsWithoutTheRankFileTests(unittest.TestCase):
    def _notes(self, silva_ranks):
        from core.preflight import preflight_notes

        with tempfile.TemporaryDirectory() as d:
            silva = Path(d) / "silva.fasta"
            silva.write_text(">a\nACGT\n", encoding="utf-8")
            ranks = None
            if silva_ranks == "present":
                ranks = Path(d) / "tax_slv_ssu_138.2.txt"
                ranks.write_text("Eukaryota;\t1\tdomain\t\t138\n", encoding="utf-8")
            elif silva_ranks == "missing":
                ranks = Path(d) / "nope.txt"
            paths = SimpleNamespace(silva=silva, silva_ranks=ranks, pr2=None, pr2_tax=None, blast=None)
            return [note for note in preflight_notes(["silva"], paths, 1) if "rank file" in note]

    def test_unset(self):
        (note,) = self._notes(None)
        self.assertIn("is not set", note)

    def test_set_to_a_missing_file(self):
        (note,) = self._notes("missing")
        self.assertIn("points to a missing file", note)

    def test_present(self):
        self.assertEqual(self._notes("present"), [])


class PublicRunSpeciesNamesTests(unittest.TestCase):
    """The committed public golden: no consensus species is environmental or carries a common name."""

    def test_no_consensus_species_is_environmental_or_has_a_common_name(self):
        import csv

        tables = sorted((ROOT / "golden").glob("public_*/taxonomy/databases/*/taxonomy_consensus.csv"))
        self.assertTrue(tables)
        for table in tables:
            with table.open(encoding="utf-8") as handle:
                for row in csv.DictReader(handle):
                    species = row.get("Consensus_Species", "")
                    with self.subTest(table=table.parent.name, feature=row.get("feature_id")):
                        self.assertNotRegex(species, ENVIRONMENTAL)
                        self.assertNotIn("(", species)


if __name__ == "__main__":
    unittest.main()
