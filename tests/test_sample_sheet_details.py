"""Plan 5.2: the sample sheet gives the sample type, tissue, individual, site, date and any
other column (Season...) besides the host; a column becomes the group; a template to fill in."""

import csv
import io
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from core import sample_sheet as sheet
from core.models import AnalysisMode, Marker, Sample, SamplePaths
from databases.database_metrics import write_phyloseq_bundle
from ui.runtime_state import build_sample_store_entry, sample_record_to_sample


def _samples(*names):
    return [{"internal_id": name.lower(), "display_label": name} for name in names]


def _xlsx(sheets: dict) -> bytes:
    buffer = io.BytesIO()
    with pd.ExcelWriter(buffer, engine="openpyxl") as writer:
        for name, rows in sheets.items():
            pd.DataFrame(rows).to_excel(writer, sheet_name=name, header=False, index=False)
    return buffer.getvalue()


class ValueTests(unittest.TestCase):
    def test_sample_types_in_english_and_portuguese(self):
        cases = {
            "Sample": "sample",
            "amostra": "sample",
            "Extraction blank": "extraction_blank",
            "branco de extração": "extraction_blank",
            "Branco de PCR": "pcr_blank",
            "NTC": "pcr_blank",
            "field-blank": "field_blank",
            "Branco": "negative_control",
            "negative control": "negative_control",
            "Mock": "positive_control",
            "controlo positivo": "positive_control",
            "positive_control": "positive_control",
        }
        for text, kind in cases.items():
            with self.subTest(text=text):
                self.assertEqual(sheet.parse_sample_type(text), kind)
        self.assertIsNone(sheet.parse_sample_type("tissue"))
        self.assertIsNone(sheet.parse_sample_type(""))

    def test_dates(self):
        self.assertEqual(sheet.normalize_date("2023-05-04"), "2023-05-04")
        self.assertEqual(sheet.normalize_date("04/05/2023"), "2023-05-04")  # day first
        self.assertEqual(sheet.normalize_date("4-5-2023"), "2023-05-04")
        self.assertEqual(sheet.normalize_date("2023-05-04 00:00:00"), "2023-05-04")  # an Excel date cell
        self.assertEqual(sheet.normalize_date("2023-05"), "2023-05")
        self.assertEqual(sheet.normalize_date("2023"), "2023")
        self.assertIsNone(sheet.normalize_date("spring"))
        self.assertIsNone(sheet.normalize_date("31/02/2023"))


class ReadingTests(unittest.TestCase):
    def test_known_columns_other_columns_and_file_columns(self):
        data = (
            "Sample,Host,Tipo,Tecido,Nº peixe,Local,Data,Season,R1,Unnamed: 9\n"
            "A1,APTL,amostra,gills,64,Matosinhos,04/05/2023,Spring,A1_R1.fastq.gz,x\n"
        ).encode()
        row = sheet.read_sample_sheet(data, "s.csv").rows[0]
        self.assertEqual(row.hosts, ["APTL"])
        self.assertEqual(
            row.fields,
            {"sample_type": "amostra", "tissue": "gills", "individual": "64", "site": "Matosinhos", "date": "04/05/2023", "Season": "Spring"},
        )

    def test_the_template_reads_back(self):
        reading = sheet.read_sample_sheet(sheet.template_csv().encode(), "parafish_sample_sheet.csv")
        self.assertEqual([row.sample for row in reading.rows], ["APTL64B", "APTL64F", "BLANK_EXT1"])
        self.assertEqual(set(reading.rows[0].fields), {"sample_type", "tissue", "individual", "site", "date", "group"})
        self.assertEqual(reading.rows[0].hosts, ["Trisopterus luscus"])
        self.assertEqual(sheet.parse_sample_type(reading.rows[2].fields["sample_type"]), "extraction_blank")


class PlanTests(unittest.TestCase):
    """A workbook shaped like the thesis Samples.xlsx: a TOTAL sheet and a sheet per host."""

    def _reading(self, extra_rows=()):
        total = [[None, "Host", "Season", "Sample"], [None, "APTL", "Spring", "64F"], [None, "APTL", "Summer", "154B"], [None, "GBMM", "Spring", "G21B"]]
        aptl = [[None, "Host", "Season", "Sample", "Nº PEIXE"], [None, "APTL", "Spring", "64F", 64], [None, "APTL", "Summer", "154B", 154], *extra_rows]
        return sheet.read_sample_sheet(_xlsx({"TOTAL 18S": total, "APTL_17s": aptl}), "Samples.xlsx")

    def test_sheets_are_merged_per_sample(self):
        samples = _samples("APTL64F", "APTL154B", "GBMM21B", "BLANK1")
        plan, _ = sheet.plan_details(self._reading(), samples)
        by_label = {row.label: row for row in plan}
        self.assertEqual(by_label["APTL64F"].fields, {"Season": "Spring", "individual": "64"})
        self.assertEqual(by_label["GBMM21B"].fields, {"Season": "Spring"})
        self.assertNotIn("BLANK1", by_label)  # no row: nothing to say
        self.assertEqual(sheet.apply_details(plan, samples), 3)
        self.assertEqual(samples[0]["metadata"], {"Season": "Spring", "individual": "64"})
        self.assertEqual(sheet.field_names(samples), ["individual", "Season"])

    def test_rows_that_disagree_leave_that_field_out(self):
        samples = _samples("APTL64F")
        plan, _ = sheet.plan_details(self._reading([[None, "APTL", "Autumn", "64F", 64]]), samples)
        self.assertEqual(plan[0].fields, {"individual": "64"})
        self.assertTrue(any("Season: rows disagree (Spring / Autumn)" in problem for problem in plan[0].problems))

    def test_type_and_date_problems_are_per_field(self):
        reading = sheet.read_sample_sheet(b"sample,type,date,site\nA1,tissue,yesterday,Porto\nB1,branco de PCR,2023-05-04,Porto\n", "s.csv")
        samples = _samples("A1", "B1")
        plan, _ = sheet.plan_details(reading, samples)
        a1, b1 = plan
        self.assertEqual(a1.fields, {"site": "Porto"})
        self.assertEqual(len(a1.problems), 2)
        self.assertEqual(b1.sample_type, "pcr_blank")
        sheet.apply_details(plan, samples)
        self.assertEqual(samples[0].get("sample_type"), None)
        self.assertEqual((samples[1]["sample_type"], samples[1]["is_control"]), ("pcr_blank", True))
        self.assertEqual(samples[1]["metadata"], {"date": "2023-05-04", "site": "Porto"})

    def test_a_row_matching_two_samples_applies_to_none(self):
        reading = sheet.read_sample_sheet(b"sample,site\nA1,Porto\n", "s.csv")
        samples = [{"internal_id": "a1_x", "display_label": "A1"}, {"internal_id": "a1_y", "display_label": "A1"}]
        plan, _ = sheet.plan_details(reading, samples)
        self.assertTrue(all(row.problems and not row.fields for row in plan))
        self.assertEqual(sheet.apply_details(plan, samples), 0)

    def test_a_sample_the_sheet_calls_a_blank_gets_no_host(self):
        reading = sheet.read_sample_sheet(b"sample,host,type\nE1,APTL,extraction blank\nA1,APTL,sample\n", "s.csv")
        samples = _samples("E1", "A1")
        plan, _ = sheet.plan_import(reading, samples, {"APTL": "Trisopterus luscus"})
        statuses = {row.label: row.status for row in plan}
        self.assertEqual(statuses, {"E1": sheet.CONTROL, "A1": sheet.OK})

    def test_a_column_becomes_the_group(self):
        samples = _samples("A1", "A2", "A3")
        samples[0]["metadata"] = {"Season": "Spring"}
        samples[1]["metadata"] = {"Season": "Summer"}
        samples[2]["group"] = "typed"
        self.assertEqual(sheet.group_by(samples, "Season"), 2)
        self.assertEqual([sample["group"] for sample in samples], ["Spring", "Summer", None])


class CarriedThroughTests(unittest.TestCase):
    def test_the_fields_survive_the_sample_store(self):
        sample = Sample("a1", "A1", SamplePaths(r1=Path("a1_R1.fq")), AnalysisMode.SE, Marker.COI, metadata={"individual": "64", "Season": "Spring"})
        record = build_sample_store_entry(sample, Path("a1_R1.fq"))
        self.assertEqual(sample_record_to_sample(record).metadata, {"individual": "64", "Season": "Spring"})

    def test_the_fields_reach_the_phyloseq_sample_data(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            matrix = root / "m.csv"
            matrix.write_text("feature,A1,A2\nf1,5,0\n")
            consensus = root / "c.csv"
            consensus.write_text("feature_id,Consensus_Kingdom\nf1,Eukaryota\n")
            written = write_phyloseq_bundle(
                matrix,
                consensus,
                root / "out",
                sample_metadata={"A1": {"Season": "Spring", "individual": "64"}, "A2": {"site": "Porto"}},
            )
            with open(written["phyloseq_sample_data"], newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(list(rows[0])[5:], ["individual", "site", "Season"])
        self.assertEqual((rows[0]["Season"], rows[0]["individual"], rows[1]["site"]), ("Spring", "64", "Porto"))


if __name__ == "__main__":
    unittest.main()
