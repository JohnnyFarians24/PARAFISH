"""Plan 1.1: the consensus lineage is coherent, on the common NCBI spine.

The thesis cases (4.4.5) become tests, on the minimal public taxdump, and a property test
checks over many random combinations of real NCBI taxa that every consensus lineage exists
in the spine: no genus incompatible with its species, no rank from another lineage.
"""

import random
import shutil
import tempfile
import unittest
from pathlib import Path

from databases.consensus import coherent_consensus
from databases.taxonomy_runner import CONSENSUS_COLUMNS, _annotate_spine, _build_consensus_row

TAXDUMP = Path(__file__).parent / "data" / "public" / "references" / "taxdump_mini"
RANKS = ["kingdom", "phylum", "class_", "order", "family", "genus", "species"]


def _spaces(lineage):
    return {rank: name.replace("_", " ") for rank, name in lineage.items()}


class SpineCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from databases.taxonomy_spine import Spine, spine_db_for

        cls.tmp = Path(tempfile.mkdtemp())
        cls.spine = Spine(spine_db_for(TAXDUMP, cache_dir=cls.tmp))

    @classmethod
    def tearDownClass(cls):
        cls.spine.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def taxid(self, name):
        return self.spine.candidates(name)[0][0]

    def lineage(self, name):
        return self.spine.lineage(self.taxid(name))

    def record(self, source, lineage, **evidence):
        record = {"source": source, **{rank: name for rank, name in lineage.items()}}
        record.update(evidence)
        return record

    def translated(self, *records):
        records = [dict(record) for record in records]
        _annotate_spine({"OTU1": records}, self.spine)
        return records


class ThesisCasesTests(SpineCase):
    def test_host_cod_against_blue_whiting_gives_gadidae_with_its_ncbi_lineage(self):
        """SILVA and PR2 say Gadus morhua, GenBank's best hit is Micromesistius poutassou."""
        records = self.translated(
            self.record("SILVA", {"kingdom": "Eukaryota", "class_": "Actinopteri", "genus": "Gadus", "species": "Gadus_morhua"}, confidence="1.00"),
            self.record("PR2", {"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"}, confidence="1.00"),
            self.record("NCBI", {"species": "Micromesistius poutassou"}, similarity="99.5", coverage="100"),
        )
        result = coherent_consensus(records, "lca", {"species": 97, "genus": 95, "family": 90})
        self.assertTrue(result.on_spine)
        self.assertEqual(result.rank, "family")
        self.assertEqual(_spaces(result.lineage), {rank: name for rank, name in self.lineage("Gadidae").items()})
        self.assertEqual(result.lineage["order"], "Gadiformes")
        self.assertEqual(result.support_label, "3/3")
        # Strict agrees; majority keeps the species two of the three sources name.
        self.assertEqual(coherent_consensus(records, "strict").rank, "family")
        majority = coherent_consensus(records, "majority")
        self.assertEqual(majority.lineage["species"], "Gadus_morhua")
        self.assertEqual(majority.support_label, "2/3")

    def test_mammal_otu_does_not_take_a_genbank_only_genus_without_the_mark(self):
        records = self.translated(
            self.record("SILVA", {"kingdom": "Eukaryota", "class_": "Mammalia"}, confidence="0.95"),
            self.record("PR2", {"kingdom": "Eukaryota"}, confidence="1.00"),
            self.record("NCBI", {"species": "Sus scrofa"}, similarity="99.0", coverage="100"),
        )
        row = _build_consensus_row("OTU1", records, "lca", "OTU")
        self.assertEqual(row["Consensus_Genus"], "Sus")
        self.assertEqual(row["Consensus_Support"], "1/3")
        self.assertIn("single source (NCBI, 1/3)", row["Warnings"])
        # The rest of the lineage is NCBI's for Sus scrofa, not SILVA's.
        self.assertEqual(row["Consensus_Class"], "Mammalia")
        self.assertEqual(row["Consensus_Phylum"], self.lineage("Sus scrofa")["phylum"])

        strict = _build_consensus_row("OTU1", records, "strict", "OTU")
        self.assertEqual((strict["Consensus_Kingdom"], strict["Consensus_Phylum"], strict["Consensus_Support"]), ("Eukaryota", "", "3/3"))
        self.assertEqual(strict["Warnings"], "")
        majority = _build_consensus_row("OTU1", records, "majority", "OTU")
        self.assertEqual((majority["Consensus_Class"], majority["Consensus_Order"], majority["Consensus_Support"]), ("Mammalia", "", "2/3"))

    def test_public_otu4_never_puts_a_fish_genus_in_a_flatworm_class(self):
        """The public-set evidence of #19: Platyhelminthes;Trematoda;Azygiida;;Gadus;Gadus_morhua."""
        silva = self.record("SILVA", {"kingdom": "Eukaryota", "phylum": "Platyhelminthes", "class_": "Trematoda", "order": "Azygiida"}, confidence="0.88")
        pr2 = self.record("PR2", {"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"}, confidence="1.00")

        on_spine = coherent_consensus(self.translated(silva, pr2), "lca")
        self.assertEqual(on_spine.lineage, {"kingdom": "Eukaryota"})
        self.assertEqual(on_spine.support_label, "2/2")

        # Without a taxdump the upper names are not comparable; the result is still one
        # source's lineage, never a mix, and the single-source species is marked.
        row = _build_consensus_row("OTU1", [silva, pr2], "lca", "OTU")
        self.assertEqual((row["Consensus_Phylum"], row["Consensus_Order"], row["Consensus_Species"]), ("", "", "Gadus_morhua"))
        self.assertEqual(row["Consensus_Support"], "1/2")
        self.assertIn("single source (PR2", row["Warnings"])


class IdentityFloorTests(SpineCase):
    def test_an_alignment_votes_only_at_the_ranks_its_identity_supports(self):
        for identity, rank, name in (
            ("99.0", "species", "Gadus_morhua"),
            ("96.0", "genus", "Gadus"),
            ("92.0", "family", "Gadidae"),
        ):
            records = self.translated(self.record("NCBI", {"species": "Gadus morhua"}, similarity=identity, coverage="100"))
            result = coherent_consensus(records, "lca", {"species": 97, "genus": 95, "family": 90})
            self.assertEqual((result.rank, result.lineage[rank]), (rank, name), identity)

    def test_below_the_family_floor_an_alignment_does_not_vote(self):
        """The public set's cod OTU and a 78% hit to a digenean of the NCBI SSU package (plan 1.5)."""
        records = self.translated(
            self.record("SILVA", {"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"}, confidence="1.00"),
            self.record("PR2", {"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"}, confidence="1.00"),
            self.record("NCBI-SSU", {"species": "Derogenes varicus"}, similarity="77.97", coverage="58"),
        )
        result = coherent_consensus(records, "lca", {"species": 97, "genus": 95, "family": 90})
        self.assertEqual((result.lineage.get("species"), result.support_label), ("Gadus_morhua", "2/2"))
        alone = coherent_consensus(records[2:], "lca", {"species": 97, "genus": 95, "family": 90})
        self.assertEqual(alone.rank, "unassigned")

    def test_floors_disabled_keep_the_alignment_whole(self):
        records = self.translated(self.record("NCBI", {"species": "Gadus morhua"}, similarity="80.0"))
        self.assertEqual(coherent_consensus(records, "lca", {}).rank, "species")

    def test_a_weak_hit_does_not_veto_a_strong_agreement(self):
        """An 88% BLAST hit to another genus is below the family floor: it does not vote."""
        records = self.translated(
            self.record("SILVA", {"kingdom": "Eukaryota", "genus": "Gadus", "species": "Gadus_morhua"}, confidence="1.00"),
            self.record("NCBI", {"species": "Micromesistius poutassou"}, similarity="88.0"),
        )
        result = coherent_consensus(records, "lca", {"species": 97, "genus": 95, "family": 90})
        self.assertEqual(result.lineage.get("species"), "Gadus_morhua")
        self.assertEqual(result.support_label, "1/1")


class SpinePropertyTests(SpineCase):
    """Every consensus lineage, whatever the sources say, is the NCBI lineage of its deepest taxon."""

    def test_every_consensus_lineage_exists_in_the_spine(self):
        rows = self.spine._connection.execute("SELECT DISTINCT taxid FROM names WHERE class = 'scientific name' ORDER BY taxid").fetchall()
        taxa = [taxid for (taxid,) in rows if self.spine.lineage(taxid).get("genus") or self.spine.lineage(taxid).get("family")]
        generator = random.Random(1101)
        checked = 0
        for _ in range(400):
            records = []
            for source in generator.sample(["SILVA", "PR2", "NCBI", "BOLD"], generator.randint(1, 4)):
                lineage = self.spine.lineage(generator.choice(taxa))
                record = self.record(source, lineage)
                if source in {"NCBI", "BOLD"}:
                    record["similarity"] = f"{generator.uniform(80, 100):.1f}"
                else:
                    record["confidence"] = "1.00"
                records.append(record)
            records = self.translated(*records)
            for method in ("lca", "strict", "majority"):
                result = coherent_consensus(records, method, {"species": 97, "genus": 95, "family": 90})
                if result.rank == "unassigned":
                    continue
                deepest = result.lineage[result.rank].replace("_", " ")
                lineages = [self.spine.lineage(taxid) for taxid, _ in self.spine.candidates(deepest)]
                expected = [{rank: name for rank, name in lineage.items() if RANKS.index(rank) <= RANKS.index(result.rank)} for lineage in lineages]
                self.assertIn(_spaces(result.lineage), expected, (method, records))
                self.assertGreaterEqual(result.support, 1)
                if method == "strict":
                    self.assertEqual(result.support, result.total)
                checked += 1
        self.assertGreater(checked, 900)


class SourceNamePropertyTests(unittest.TestCase):
    """Without a spine the consensus lineage is always one source's own, never a patchwork."""

    def test_lineage_comes_whole_from_one_agreeing_source(self):
        pool = [
            {
                "kingdom": "Eukaryota",
                "phylum": "Chordata",
                "class_": "Actinopteri",
                "order": "Gadiformes",
                "family": "Gadidae",
                "genus": "Gadus",
                "species": "Gadus_morhua",
            },
            {"kingdom": "Eukaryota", "phylum": "Vertebrata", "class_": "Actinopterygii", "genus": "Gadus", "species": "Gadus_morhua"},
            {"kingdom": "Metazoa", "phylum": "Chordata", "family": "Gadidae", "genus": "Melanogrammus", "species": "Melanogrammus aeglefinus"},
            {"kingdom": "Eukaryota", "phylum": "Platyhelminthes", "class_": "Trematoda", "order": "Azygiida"},
            {"kingdom": "Eukaryota", "phylum": "Nematozoa", "class_": "Chromadorea", "order": "Ascaridida"},
            {"kingdom": "Eukaryota", "genus": "Hysterothylacium", "species": "Hysterothylacium_reliquens"},
            {"kingdom": "Eukaryota"},
        ]
        generator = random.Random(11)
        for _ in range(300):
            records = [dict(generator.choice(pool), source=source) for source in generator.sample(["SILVA", "PR2", "NCBI"], generator.randint(1, 3))]
            for method in ("lca", "strict", "majority"):
                result = coherent_consensus(records, method, {})
                if result.rank == "unassigned":
                    continue
                cut = RANKS.index(result.rank)
                prefixes = [{rank: record[rank] for rank in RANKS[: cut + 1] if record.get(rank)} for record in records]
                # A source that gave only the binomial also names its genus.
                for prefix, record in zip(prefixes, records):
                    if "species" in prefix and "genus" not in prefix:
                        prefix["genus"] = record["species"].replace("_", " ").split()[0]
                self.assertIn(result.lineage, prefixes, (method, records))


class ColumnTests(unittest.TestCase):
    def test_support_column_is_in_the_consensus_table(self):
        self.assertIn("Consensus_Support", CONSENSUS_COLUMNS)
        row = _build_consensus_row(
            "OTU1", [{"source": "SILVA", "species": "Gadus_morhua", "genus": "Gadus"}, {"source": "PR2", "genus": "Gadus"}], "lca", "OTU"
        )
        self.assertEqual((row["Consensus_Genus"], row["Consensus_Species"], row["Consensus_Support"]), ("Gadus", "Gadus_morhua", "1/2"))
        self.assertIn("species from a single source (SILVA, 1/2)", row["Warnings"])


if __name__ == "__main__":
    unittest.main()
