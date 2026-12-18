"""The common taxonomic spine (plan task 1.3).

A hand-built taxdump holds the thesis cases: NCBI's kingdom Metazoa under the domain
Eukaryota (SILVA and PR2 say Eukaryota at the top), Nematoda where SILVA says Nematozoa,
a synonym pair (Nassarius reticulatus -> Tritia reticulata), a homonym genus in two
kingdoms (Morus), and a merged taxid.
"""

from __future__ import annotations

import shutil
import tempfile
import unittest
from pathlib import Path

from databases.taxonomy_spine import Spine, build_spine_db, spine_db_for, translate_record

# taxid, parent, rank
NODES = [
    (1, 1, "no rank"),
    (2759, 1, "domain"),
    (33208, 2759, "kingdom"),          # Metazoa
    (7711, 33208, "phylum"),           # Chordata
    (186623, 7711, "class"),           # Actinopteri
    (8043, 186623, "order"),           # Gadiformes
    (8045, 8043, "family"),            # Gadidae
    (8048, 8045, "genus"),             # Gadus
    (8049, 8048, "species"),           # Gadus morhua
    (6231, 33208, "phylum"),           # Nematoda
    (59255, 6231, "genus"),            # Hysterothylacium
    (59258, 59255, "species"),         # Hysterothylacium reliquens
    (6447, 33208, "phylum"),           # Mollusca
    (1934737, 6447, "genus"),          # Tritia
    (1934738, 1934737, "species"),     # Tritia reticulata
    (37577, 186623, "genus"),          # Morus (bird; parent simplified)
    (33090, 2759, "kingdom"),          # Viridiplantae
    (3497, 33090, "genus"),            # Morus (plant)
]
# taxid, name, class
NAMES = [
    (1, "root", "scientific name"),
    (2759, "Eukaryota", "scientific name"),
    (33208, "Metazoa", "scientific name"),
    (7711, "Chordata", "scientific name"),
    (186623, "Actinopteri", "scientific name"),
    (8043, "Gadiformes", "scientific name"),
    (8045, "Gadidae", "scientific name"),
    (8048, "Gadus", "scientific name"),
    (8049, "Gadus morhua", "scientific name"),
    (8049, "Atlantic cod", "common name"),
    (6231, "Nematoda", "scientific name"),
    (59255, "Hysterothylacium", "scientific name"),
    (59258, "Hysterothylacium reliquens", "scientific name"),
    (6447, "Mollusca", "scientific name"),
    (1934737, "Tritia", "scientific name"),
    (1934738, "Tritia reticulata", "scientific name"),
    (1934738, "Nassarius reticulatus", "synonym"),
    (37577, "Morus", "scientific name"),
    (33090, "Viridiplantae", "scientific name"),
    (3497, "Morus", "scientific name"),
]
MERGED = [(99999, 8049)]  # an old Gadus morhua taxid


def write_taxdump(folder: Path) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\n" for t, p, r in NODES), encoding="utf-8")
    (folder / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\t{c}\t|\n" for t, n, c in NAMES), encoding="utf-8")
    (folder / "merged.dmp").write_text("".join(f"{o}\t|\t{n}\t|\n" for o, n in MERGED), encoding="utf-8")
    return folder


class SpineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.spine = Spine(build_spine_db(write_taxdump(cls.tmp / "taxdump"), cls.tmp / "spine.sqlite"))

    @classmethod
    def tearDownClass(cls):
        cls.spine.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_the_kingdom_slot_holds_the_domain_not_metazoa(self):
        lineage = translate_record(self.spine, {"kingdom": "Eukaryota", "species": "Gadus_morhua"}).lineage
        self.assertEqual(lineage["kingdom"], "Eukaryota")
        self.assertEqual(lineage["phylum"], "Chordata")
        self.assertEqual(lineage["family"], "Gadidae")

    def test_silva_and_pr2_spellings_resolve_alike(self):
        silva = translate_record(self.spine, {"kingdom": "Eukaryota", "species": "Gadus morhua"})
        pr2 = translate_record(self.spine, {"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"})
        self.assertEqual((silva.taxid, silva.method), (8049, "exact"))
        self.assertEqual(pr2.taxid, 8049)

    def test_a_synonym_resolves_to_the_accepted_taxon(self):
        translation = translate_record(self.spine, {"kingdom": "Eukaryota", "species": "Nassarius_reticulatus"})
        self.assertEqual((translation.taxid, translation.name, translation.method), (1934738, "Tritia reticulata", "synonym"))

    def test_a_homonym_is_resolved_by_the_sources_lineage_or_left_ambiguous(self):
        self.assertEqual(translate_record(self.spine, {"kingdom": "Eukaryota", "phylum": "Chordata", "genus": "Morus"}).taxid, 37577)
        self.assertEqual(translate_record(self.spine, {"kingdom": "Eukaryota", "genus": "Morus"}).method, "ambiguous")

    def test_a_species_missing_from_ncbi_goes_through_its_genus(self):
        translation = translate_record(self.spine, {"kingdom": "Eukaryota", "genus": "Hysterothylacium", "species": "Hysterothylacium_novum"})
        self.assertEqual((translation.taxid, translation.method), (59255, "genus of binomial"))

    def test_a_name_not_in_ncbi_is_not_translated(self):
        translation = translate_record(self.spine, {"kingdom": "Eukaryota", "phylum": "Nematozoa"})
        self.assertIsNone(translation.taxid)
        self.assertEqual(translation.method, "not found")

    def test_a_merged_taxid_follows_its_replacement(self):
        connection = self.spine._connection
        self.assertEqual(self.spine._current(99999), 8049)
        self.assertIsNotNone(connection)


class ConflictsOnTheSpineTests(unittest.TestCase):
    """The conflict report compares the spine when every call of a feature was translated."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.spine = Spine(build_spine_db(write_taxdump(cls.tmp / "taxdump"), cls.tmp / "spine.sqlite"))

    @classmethod
    def tearDownClass(cls):
        cls.spine.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _conflicts(self, records, translate=True):
        from databases.taxonomy_runner import _annotate_spine, _build_conflict_report

        records_by_asv = {"OTU1": [dict(record, asv_id="OTU1") for record in records]}
        if translate:
            _annotate_spine(records_by_asv, self.spine)
        return _build_conflict_report(records_by_asv)

    def test_metazoa_against_eukaryota_is_not_a_conflict_on_the_spine(self):
        records = [
            {"source": "NCBI", "kingdom": "Metazoa", "phylum": "Chordata", "genus": "Gadus", "species": "Gadus morhua"},
            {"source": "SILVA", "kingdom": "Eukaryota", "species": "Gadus morhua"},
        ]
        self.assertEqual(self._conflicts(records, translate=False)[0]["conflict_levels"], "kingdom")
        self.assertEqual(self._conflicts(records), [])

    def test_synonyms_are_not_a_conflict(self):
        records = [
            {"source": "NCBI", "kingdom": "Eukaryota", "genus": "Nassarius", "species": "Nassarius reticulatus"},
            {"source": "BOLD", "kingdom": "Eukaryota", "genus": "Tritia", "species": "Tritia reticulata"},
        ]
        self.assertIn("genus", self._conflicts(records, translate=False)[0]["conflict_levels"])
        self.assertEqual(self._conflicts(records), [])

    def test_a_real_disagreement_remains_a_conflict(self):
        records = [
            {"source": "SILVA", "kingdom": "Eukaryota", "species": "Gadus morhua"},
            {"source": "PR2", "kingdom": "Eukaryota", "species": "Hysterothylacium reliquens"},
        ]
        self.assertIn("phylum", self._conflicts(records)[0]["conflict_levels"])

    def test_with_one_untranslated_call_names_are_compared_as_written(self):
        records = [
            {"source": "SILVA", "kingdom": "Eukaryota", "phylum": "Nematozoa"},
            {"source": "NCBI", "kingdom": "Eukaryota", "phylum": "Nematoda", "genus": "Hysterothylacium"},
        ]
        self.assertIn("phylum", self._conflicts(records)[0]["conflict_levels"])


class CacheTests(unittest.TestCase):
    def test_the_spine_is_built_once_beside_the_taxdump_or_in_the_fallback_folder(self):
        tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, tmp, True)
        folder = write_taxdump(tmp / "taxdump")
        first = spine_db_for(folder)
        self.assertEqual(first.parent, folder)
        mtime = first.stat().st_mtime_ns
        self.assertEqual(spine_db_for(folder), first)
        self.assertEqual(first.stat().st_mtime_ns, mtime)


class PipelineTests(unittest.TestCase):
    def test_a_missing_taxdump_is_said_and_names_are_compared_as_written(self):
        from databases.taxonomy_runner import _translate_to_spine

        log, metrics = [], {}
        records = {"OTU1": [{"asv_id": "OTU1", "source": "SILVA", "kingdom": "Eukaryota", "species": "Gadus morhua"}]}
        self.assertIsNone(_translate_to_spine(records, Path("/nonexistent/taxdump"), Path(tempfile.mkdtemp()), log, metrics))
        self.assertIn("missing path", log[0])
        self.assertNotIn("spine_lineage", records["OTU1"][0])

    def test_the_preflight_warns_without_a_taxdump(self):
        from types import SimpleNamespace

        from core.preflight import preflight_notes

        notes = preflight_notes(["silva", "pr2"], SimpleNamespace(silva=None, silva_ranks=None, taxdump=None), 1)
        self.assertTrue(any("No NCBI taxdump" in note for note in notes))
        with tempfile.TemporaryDirectory() as d:
            notes = preflight_notes(["silva", "pr2"], SimpleNamespace(silva=None, silva_ranks=None, taxdump=Path(d)), 1)
        self.assertFalse(any("No NCBI taxdump" in note for note in notes))


if __name__ == "__main__":
    unittest.main()
