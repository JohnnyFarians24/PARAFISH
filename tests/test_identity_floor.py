"""A SINTAX name is kept only where an alignment supports it (plan task 1.2).

The thesis case: a copy of the H. reliquens amplicon with 5% random substitutions was
named H. reliquens by SINTAX with confidence up to 1.00 (5.4.3). Its best identity to the
species is about 95%, under the 97% a species needs, so the call must stop at the genus.
"""

from __future__ import annotations

import random
import shutil
import tempfile
import unittest
from pathlib import Path

import pytest

from conftest import require_tools
from databases.identity_floor import (
    DEFAULT_IDENTITY_FLOOR,
    apply_identity_floor,
    best_identity,
    identity_floor,
    read_hits,
    reference_taxonomy,
    run_identity_search,
)

REL = {"kingdom": "Eukaryota", "phylum": "Nematozoa", "order": "Ascaridida", "genus": "Hysterothylacium", "species": "Hysterothylacium_reliquens"}


def _record(**ranks):
    base = {"asv_id": "OTU3", "source": "SILVA", "confidence": "1.00", "kingdom": "", "phylum": "", "class_": "", "order": "", "family": "", "genus": "", "species": ""}
    base.update(ranks)
    return base


def _hit(identity, **ranks):
    return (dict(ranks), identity)


class ReferenceTaxonomyTests(unittest.TestCase):
    def test_labels_are_read_and_the_genus_comes_from_the_species_when_absent(self):
        ranks = reference_taxonomy("U94376.1.1754_U;tax=d:Eukaryota,p:Nematozoa,s:Hysterothylacium_reliquens;")
        self.assertEqual(ranks["kingdom"], "Eukaryota")
        self.assertEqual(ranks["species"], "Hysterothylacium_reliquens")
        self.assertEqual(ranks["genus"], "Hysterothylacium")

    def test_best_identity_is_per_taxon_not_overall(self):
        hits = [_hit(99.0, species="Other_species", genus="Other"), _hit(95.2, species="Hysterothylacium_reliquens", genus="Hysterothylacium")]
        self.assertEqual(best_identity(hits, "species", "Hysterothylacium reliquens"), 95.2)
        self.assertIsNone(best_identity(hits, "species", "Gadus_morhua"))


class FloorTests(unittest.TestCase):
    def test_the_divergent_copy_stops_at_the_genus(self):
        record = _record(**REL)
        evidence = apply_identity_floor(record, [_hit(95.2, **REL)], DEFAULT_IDENTITY_FLOOR)
        self.assertEqual(record["species"], "")
        self.assertEqual(record["genus"], "Hysterothylacium")
        self.assertEqual(evidence["kept_rank"], "genus")
        self.assertEqual(evidence["decision"], "moved up from species")
        self.assertEqual(evidence["species_identity"], "95.2")

    def test_without_a_genus_label_the_binomial_supplies_it(self):
        """SILVA without its rank file names only the domain and the species."""
        record = _record(kingdom="Eukaryota", species="Hysterothylacium_reliquens")
        apply_identity_floor(record, [_hit(95.2, kingdom="Eukaryota", species="Hysterothylacium_reliquens", genus="Hysterothylacium")], DEFAULT_IDENTITY_FLOOR)
        self.assertEqual((record["genus"], record["species"]), ("Hysterothylacium", ""))

    def test_a_close_match_keeps_the_species(self):
        record = _record(**REL)
        evidence = apply_identity_floor(record, [_hit(99.5, **REL)], DEFAULT_IDENTITY_FLOOR)
        self.assertEqual(record["species"], "Hysterothylacium_reliquens")
        self.assertEqual(evidence["decision"], "kept")

    def test_a_name_no_reference_supports_moves_up_to_the_ranks_above_family(self):
        """The public-set case: a merged digenean read named Gadus morhua, no Gadus hit at all."""
        record = _record(kingdom="Eukaryota", phylum="Platyhelminthes", genus="Gadus", species="Gadus_morhua")
        evidence = apply_identity_floor(record, [_hit(80.0, phylum="Platyhelminthes", species="Derogenes_varicus", genus="Derogenes")], DEFAULT_IDENTITY_FLOOR)
        self.assertEqual((record["genus"], record["species"]), ("", ""))
        self.assertEqual(record["phylum"], "Platyhelminthes")
        self.assertEqual(evidence["kept_rank"], "phylum")
        self.assertEqual(evidence["decision"], "moved up from species, genus")

    def test_family_has_its_own_floor(self):
        record = _record(kingdom="Eukaryota", family="Anisakidae", genus="Anisakis")
        apply_identity_floor(record, [_hit(91.0, family="Anisakidae", genus="Contracaecum")], DEFAULT_IDENTITY_FLOOR)
        self.assertEqual((record["family"], record["genus"]), ("Anisakidae", ""))

    def test_floors_are_configurable_and_an_empty_dict_disables_them(self):
        self.assertEqual(identity_floor(None), DEFAULT_IDENTITY_FLOOR)
        self.assertEqual(identity_floor({"species": 99, "genus": 95, "family": 90})["species"], 99.0)
        self.assertEqual(identity_floor({}), {})
        record = _record(**REL)
        apply_identity_floor(record, [_hit(90.0, **REL)], identity_floor({}))
        self.assertEqual(record["species"], "Hysterothylacium_reliquens")

    def test_the_default_matches_the_reliability_grid(self):
        from databases.taxonomy_runner import RANK_IDENTITY_THRESHOLDS

        for rank, value in DEFAULT_IDENTITY_FLOOR.items():
            self.assertEqual(RANK_IDENTITY_THRESHOLDS[rank], value)

    def test_the_run_config_carries_the_floors(self):
        from core.models import AnalysisBranch, RunConfig

        config = RunConfig(run_id="x", samples=[], branch=AnalysisBranch.VSEARCH, output_dir=Path("/tmp"))
        self.assertEqual(config.vsearch_params["identity_floor"], DEFAULT_IDENTITY_FLOOR)


class SetupTests(unittest.TestCase):
    def test_the_three_fields_set_the_floors_and_an_empty_one_keeps_the_default(self):
        from ui.callbacks_setup import identity_floor_from_setup

        self.assertEqual(identity_floor_from_setup(DEFAULT_IDENTITY_FLOOR, 98, "", None), {"species": 98.0, "genus": 95.0, "family": 90.0})

    def test_the_run_callback_reads_the_three_fields(self):
        from app import create_app

        deps = create_app().server.test_client().get("/_dash-dependencies").get_json()
        states = {state["id"] for cb in deps for state in cb.get("state", [])}
        for field in ("setup-species-threshold", "setup-genus-threshold", "setup-family-threshold"):
            self.assertIn(field, states)


@pytest.mark.tools
class RealSearchTests(unittest.TestCase):
    def test_vsearch_measures_the_divergent_copy_at_about_95_percent(self):
        require_tools("vsearch")
        rng = random.Random(1)
        reference = "".join(rng.choice("ACGT") for _ in range(380))
        positions = rng.sample(range(380), 19)
        divergent = list(reference)
        for position in positions:
            divergent[position] = rng.choice([b for b in "ACGT" if b != divergent[position]])
        temp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, temp, True)
        db = temp / "ref.fasta"
        db.write_text(f">U94376;tax=d:Eukaryota,g:Hysterothylacium,s:Hysterothylacium_reliquens;\n{reference}\n", encoding="utf-8")
        query = temp / "q.fasta"
        query.write_text(f">OTU3;size=179\n{''.join(divergent)}\n", encoding="utf-8")
        hits = read_hits(run_identity_search(query, db, temp / "hits.tsv"))
        self.assertAlmostEqual(best_identity(hits["OTU3"], "species", "Hysterothylacium_reliquens"), 95.0, delta=0.1)

    def test_a_joined_feature_is_found_and_scored_on_its_read_bases(self):
        # Positive control of the thesis survey: the digenean JOTU (R1 + 10 N + R2, with the
        # middle of a 452 bp insert unread) got no hit at all under the default identity.
        require_tools("vsearch")
        rng = random.Random(2)
        reference = "".join(rng.choice("ACGT") for _ in range(452))
        joined = reference[:119] + "N" * 10 + reference[-119:]
        temp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, temp, True)
        db = temp / "ref.fasta"
        db.write_text(f">AJ287511;tax=d:Eukaryota,g:Derogenes,s:Derogenes_varicus;\n{reference}\n", encoding="utf-8")
        query = temp / "q.fasta"
        query.write_text(f">JOTU1;size=888\n{joined}\n>OTU1;size=5\n{reference}\n", encoding="utf-8")
        hits = read_hits(run_identity_search(query, db, temp / "hits.tsv"))
        self.assertEqual(best_identity(hits["JOTU1"], "species", "Derogenes_varicus"), 100.0)
        self.assertEqual(best_identity(hits["OTU1"], "species", "Derogenes_varicus"), 100.0)
        self.assertEqual(sorted(p.name for p in temp.iterdir()), ["hits.tsv", "q.fasta", "ref.fasta"])


if __name__ == "__main__":
    unittest.main()
