"""The host of many samples from the lab's sample sheet (plan tasks 1.6 / 5.2).

Every case below is a way the import could go wrong, taken from the thesis survey's own
``Samples.xlsx``: sheet names that differ from the file names (``154G`` / ``APTL154B``,
``G21B`` / ``GBMM21B``, ``SAC-9P`` / ``SAC9P``), non-breaking spaces, a TOTAL sheet that
repeats the per-host sheets, codes instead of species, and a typo in a species.
"""

from __future__ import annotations

import io
import shutil
import tempfile
import unittest
from pathlib import Path

from core import sample_sheet as sheet

TAXDUMP = Path(__file__).parent / "data" / "public" / "references" / "taxdump_mini"
DICTIONARY = "APTL = Trisopterus luscus\nGBMM = Merluccius merluccius\nSIMM = Merluccius merluccius\nSAC = Aphanopus carbo\n"


def _samples(*labels, **hosts):
    return [{"internal_id": label.lower(), "display_label": label, "host": hosts.get(label.split("_")[0])} for label in labels]


def _xlsx(sheets: dict) -> bytes:
    import pandas as pd

    buffer = io.BytesIO()
    with pd.ExcelWriter(buffer, engine="openpyxl") as writer:
        for name, rows in sheets.items():
            pd.DataFrame(rows[1:], columns=rows[0]).to_excel(writer, sheet_name=name, index=False)
    return buffer.getvalue()


def _plan(data: bytes, filename: str, samples, dictionary=DICTIONARY, **kwargs):
    reading = sheet.read_sample_sheet(data, filename)
    mapping, _ = sheet.parse_dictionary(dictionary)
    plan, notes = sheet.plan_import(reading, samples, mapping, **kwargs)
    return {row.sample_id: row for row in plan}, notes


class ReadingTests(unittest.TestCase):
    def test_every_sheet_numbers_as_text_and_non_breaking_spaces(self):
        data = _xlsx(
            {
                "TOTAL COI": [["", "Host", "Host.1", "Sample"], [None, "APTL", "APTL", "154F\xa0"], [None, "SAC", "SAC", "SAC-9P\xa0"]],
                "APTL": [["Host", "Sample", "Nº PEIXE"], ["APTL", 64, 64]],
                "notes": [["Comment"], ["no sample column here"]],
            }
        )
        reading = sheet.read_sample_sheet(data, "Samples.xlsx")
        self.assertEqual(
            [(row.sheet, row.sample, row.hosts) for row in reading.rows],
            [
                ("TOTAL COI", "154F", ["APTL", "APTL"]),
                ("TOTAL COI", "SAC-9P", ["SAC", "SAC"]),
                ("APTL", "64", ["APTL"]),  # not 64.0
            ],
        )
        self.assertIn("Sheet 'notes': no sample column", reading.notes[0])

    def test_csv_with_semicolons_bom_and_portuguese_headers(self):
        data = "\ufeffAmostra;Hospedeiro\nAPTL64B;Trisopterus luscus\n\n;\n".encode("utf-8")
        reading = sheet.read_sample_sheet(data, "folha.csv")
        self.assertEqual([(row.sample, row.hosts) for row in reading.rows], [("APTL64B", ["Trisopterus luscus"])])

    def test_latin1_tsv(self):
        data = "sample\thost\tnota\nSAC1V\tSAC\tpeixe-espada\xe7\n".encode("latin-1")
        self.assertEqual(sheet.read_sample_sheet(data, "s.tsv").rows[0].hosts, ["SAC"])

    def test_a_sheet_with_only_a_sample_column_is_reported(self):
        reading = sheet.read_sample_sheet(b"sample,r1\nA1,A1_R1.fastq.gz\n", "s.csv")
        self.assertEqual(reading.rows, [])
        self.assertTrue(any("only a sample column" in note for note in reading.notes))

    def test_a_sheet_without_a_host_column_still_gives_the_other_fields(self):
        reading = sheet.read_sample_sheet(b"sample,site\nA1,Porto\n", "s.csv")
        self.assertEqual(reading.rows[0].fields, {"site": "Porto"})
        self.assertEqual(reading.rows[0].hosts, [])


class DictionaryTests(unittest.TestCase):
    def test_separators_comments_and_problems(self):
        mapping, problems = sheet.parse_dictionary(
            "APTL = Trisopterus luscus  # faneca\nsac: Aphanopus_carbo\nMM\tMerluccius merluccius\nAPTL = Gadus morhua\nGBMM =\njust words\n"
        )
        self.assertEqual(mapping, {"APTL": "Trisopterus luscus", "SAC": "Aphanopus carbo", "MM": "Merluccius merluccius"})
        self.assertEqual(len(problems), 3)
        self.assertTrue(any("defined twice" in problem for problem in problems))
        self.assertTrue(any("GBMM: write its species" in problem for problem in problems))


class MatchingTests(unittest.TestCase):
    def test_the_survey_names_match_the_files(self):
        data = _xlsx(
            {
                "TOTAL": [
                    ["Host", "Host.1", "Sample"],
                    ["APTL", "APTL", "154G"],  # gills: G in the sheet, B in the file
                    ["GBMM", "MM", "G21B"],
                    ["SIMM", "MM", "I11F"],
                    ["SAC", "SAC", "SAC-9P"],
                    ["APTL", "APTL", "64M"],
                ]
            }
        )
        samples = _samples("APTL154B_COI", "GBMM21B_COI", "SIMM11F_COI", "SAC9P_COI", "APTL64M_COI")
        plan, notes = _plan(data, "s.xlsx", samples)
        self.assertEqual(
            {key: row.species for key, row in plan.items()},
            {
                "aptl154b_coi": "Trisopterus luscus",
                "gbmm21b_coi": "Merluccius merluccius",
                "simm11f_coi": "Merluccius merluccius",
                "sac9p_coi": "Aphanopus carbo",
                "aptl64m_coi": "Trisopterus luscus",
            },
        )
        self.assertTrue(all(row.status == sheet.OK for row in plan.values()))
        self.assertEqual(notes, [])

    def test_a_second_column_resolves_what_the_first_does_not(self):
        data = _xlsx({"T": [["Host", "Host.1", "Sample"], ["GBMM", "MM", "G21B"]]})
        plan, _ = _plan(data, "s.xlsx", _samples("GBMM21B"), dictionary="MM = Merluccius merluccius")
        self.assertEqual(plan["gbmm21b"].species, "Merluccius merluccius")

    def test_ambiguous_conflicting_missing_and_unmatched(self):
        data = _xlsx(
            {
                "T": [
                    ["Host", "Sample"],
                    ["APTL", "64"],  # no tissue letter: fits no loaded sample
                    ["APTL", "83B"],
                    ["SAC", "83B"],  # SAC83B is not loaded: this row fits nothing
                    ["APTL", "90F"],
                    ["SAC", "APTL90F"],  # exact name, other host: conflict
                    ["XYZ", "XYZ222F"],
                    ["", "APTL236M"],
                ]
            }
        )
        samples = _samples("APTL83B", "APTL90F", "XYZ222F", "APTL236M", "APTL999F", "BLANK_EXT1")
        plan, notes = _plan(data, "s.xlsx", samples)
        self.assertEqual(plan["aptl83b"].status, sheet.OK)
        self.assertEqual(plan["aptl90f"].status, sheet.CONFLICT)
        self.assertIn("Aphanopus carbo, Trisopterus luscus", plan["aptl90f"].message)
        self.assertEqual(plan["xyz222f"].status, sheet.UNKNOWN_CODE)
        self.assertEqual(plan["aptl236m"].status, sheet.NO_HOST)
        self.assertEqual(plan["aptl999f"].status, sheet.NO_ROW)
        self.assertEqual(plan["blank_ext1"].status, sheet.CONTROL)
        self.assertTrue(any("match no loaded sample" in note and "64" in note for note in notes))
        # Nothing but the OK row would be written.
        samples_copy = [dict(sample) for sample in samples]
        self.assertEqual(sheet.apply_plan(list(plan.values()), samples_copy), 1)

    def test_a_row_that_fits_two_samples_is_not_guessed(self):
        # Two loaded samples whose names normalize to the same (APTL64B and APTL-64-B).
        data = _xlsx({"T": [["Host", "Sample"], ["APTL", "APTL64B"]]})
        samples = [{"internal_id": "one", "display_label": "APTL64B"}, {"internal_id": "two", "display_label": "APTL-64-B"}]
        plan, _ = _plan(data, "s.xlsx", samples)
        self.assertEqual({row.status for row in plan.values()}, {sheet.AMBIGUOUS})

    def test_tissue_synonyms_can_be_turned_off(self):
        data = _xlsx({"T": [["Host", "Sample"], ["APTL", "154G"]]})
        plan, _ = _plan(data, "s.xlsx", _samples("APTL154B"), tissue_synonyms={})
        self.assertEqual(plan["aptl154b"].status, sheet.NO_ROW)


class ExistingHostTests(unittest.TestCase):
    def setUp(self):
        self.data = _xlsx({"T": [["Host", "Sample"], ["APTL", "64M"], ["APTL", "64B"]]})

    def test_a_typed_host_is_kept_unless_overwrite(self):
        samples = [
            {"internal_id": "m", "display_label": "APTL64M", "host": "Gadus morhua"},
            {"internal_id": "b", "display_label": "APTL64B", "host": "Trisopterus luscus"},
        ]
        plan, _ = _plan(self.data, "s.xlsx", samples)
        self.assertEqual((plan["m"].status, plan["b"].status), (sheet.KEEP_EXISTING, sheet.UNCHANGED))
        plan, _ = _plan(self.data, "s.xlsx", samples, overwrite=True)
        self.assertEqual(plan["m"].status, sheet.OVERWRITE)
        self.assertEqual(sheet.apply_plan(list(plan.values()), samples), 1)
        self.assertEqual(samples[0]["host"], "Trisopterus luscus")


class TaxonomyCheckTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from databases.taxonomy_spine import Spine, spine_db_for

        cls.tmp = Path(tempfile.mkdtemp())
        cls.spine = Spine(spine_db_for(TAXDUMP, cache_dir=cls.tmp))

    @classmethod
    def tearDownClass(cls):
        cls.spine.close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_a_species_must_exist_and_a_close_spelling_is_suggested(self):
        self.assertEqual(sheet.check_species("Gadus morhua", self.spine).status, sheet.OK)
        typo = sheet.check_species("Gadus morhuae", self.spine)
        self.assertEqual(typo.status, sheet.NOT_IN_TAXONOMY)
        self.assertIn("did you mean Gadus morhua?", typo.message)

    def test_a_typo_blocks_the_rows_that_use_it(self):
        data = _xlsx({"T": [["Host", "Sample"], ["GM", "1F"]]})
        samples = [{"internal_id": "gm1f", "display_label": "GM1F"}]
        plan, _ = _plan(data, "s.xlsx", samples, dictionary="GM = Gadus morhuae", spine=self.spine)
        self.assertEqual(plan["gm1f"].status, sheet.NOT_IN_TAXONOMY)
        self.assertEqual(sheet.apply_plan(list(plan.values()), samples), 0)


class CodesTests(unittest.TestCase):
    def test_codes_still_without_species(self):
        reading = sheet.read_sample_sheet(b"sample,host\nA1,APTL\nA2,SAC\nA3,Gadus morhua\nA4,APTL\n", "s.csv")
        mapping, _ = sheet.parse_dictionary("SAC = Aphanopus carbo")
        self.assertEqual(sheet.codes_without_species(reading, mapping), ["APTL"])


class InterfaceTests(unittest.TestCase):
    def test_the_samples_page_has_the_host_card_and_its_callbacks(self):
        import json

        import app as application

        dash_app = application.create_app()
        wiring = json.dumps(list(dash_app.callback_map.values()), default=str)
        for component in ("upload-sample-sheet", "host-dictionary", "btn-apply-hosts", "btn-host-selected", "host-import-preview"):
            self.assertIn(component, wiring)


if __name__ == "__main__":
    unittest.main()
