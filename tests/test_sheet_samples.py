"""Plan 5.2: the samples themselves from the lab's sheet (columns r1 and r2)."""

from __future__ import annotations

import base64
import gzip
import inspect
import io

import pandas as pd
import pytest

from core import sample_sheet as sheet
from core.run_file import RunFileError, parse
from core.sheet_samples import Files, plan_samples, problems_text, read_marker


def _read(text: str) -> sheet.SheetReading:
    return sheet.read_sample_sheet(text.encode(), "samples.csv")


def _files(*paths: str) -> Files:
    return Files([{"filename": path.rsplit("/", 1)[-1], "path": path} for path in paths])


def _plan(text, files, **more):
    return plan_samples(_read(text), files, **more)


class TestReading:
    def test_the_headers_of_other_programs(self):
        for one, two in (("r1", "r2"), ("fastq_1", "fastq_2"), ("forwardReads", "reverseReads"), ("forward-absolute-filepath", "reverse-absolute-filepath"), ("Ficheiro R1", "Ficheiro R2")):
            [row] = _read(f"sample_id,{one},{two},Marcador,Season\nA,a_1.fq,a_2.fq,18S,Spring\n").rows
            assert row.reads == {"r1": "a_1.fq", "r2": "a_2.fq", "marker": "18S"} and row.fields == {"Season": "Spring"}

    def test_markers_as_labs_write_them(self):
        cases = {"COI": "COI", "cox1": "COI", "CO1": "COI", "COI-5P": "COI", "18s V4": "18S", "12S MiFish": "12S", "MiFish": "12S", "its": "ITS", "rbcL": None, "": None}
        assert {text: read_marker(text) for text in cases} == cases


class TestFiles:
    def test_the_name_is_enough_wherever_the_path_was_written(self):
        files = _files("/data/reads/A_R1.fastq.gz")
        for written in ("A_R1.fastq.gz", " A_R1.fastq.gz ", r"C:\Users\me\reads\A_R1.fastq.gz", "/home/me/A_R1.fastq.gz", "./run1/A_R1.fastq.gz"):
            assert files.find(written) == ("/data/reads/A_R1.fastq.gz", "")

    def test_the_folder_tells_apart_two_files_of_one_name(self):
        files = _files("/data/run1/A_R1.fastq.gz", "/data/run2/A_R1.fastq.gz")
        assert files.find("run2/A_R1.fastq.gz")[0] == "/data/run2/A_R1.fastq.gz" == files.find(r"run2\A_R1.fastq.gz")[0]
        path, why = files.find("A_R1.fastq.gz")
        assert not path and "in more than one folder" in why and "/data/run1/" in why

    def test_what_is_not_there(self):
        files = _files("/data/APTL64B_R1.fastq.gz")
        assert files.find("APTL64_R1.fastq.gz")[1] == "APTL64_R1.fastq.gz was not found; the closest name is APTL64B_R1.fastq.gz"
        assert files.find("other.fastq.gz")[1] == "other.fastq.gz was not found"
        assert "is not a FASTQ file" in files.find("APTL64B_R1.txt")[1]

    def test_a_full_path_must_be_one_that_may_be_read(self, tmp_path, monkeypatch):
        from core.data_roots import resolve_within

        inside, outside = tmp_path / "data", tmp_path / "private"
        for folder in (inside, outside):
            folder.mkdir()
            (folder / "x_R1.fastq.gz").touch()
        monkeypatch.setenv("PARAFISH_DATA_ROOTS", str(inside))
        files = Files([], resolve_within)
        assert files.find(str(inside / "x_R1.fastq.gz")) == (str(inside / "x_R1.fastq.gz"), "")
        assert files.find(str(outside / "x_R1.fastq.gz")) == ("", "x_R1.fastq.gz was not found")
        assert files.find(f"{inside}/../private/x_R1.fastq.gz")[0] == ""


class TestPlan:
    def test_a_row_is_a_sample_with_all_it_says(self):
        [first, blank] = _plan(
            "sample_id,r1,r2,marker,Host,Tipo,Tecido,Data,Group\n"
            "Fish 1,lane7_x.fastq.gz,lane7_y.fastq.gz,18S,APTL,amostra,gills,04/05/2023,spring\n"
            "Blank 1,b.fastq.gz,,18S,,branco de PCR,,,\n",
            _files("/d/lane7_x.fastq.gz", "/d/lane7_y.fastq.gz", "/d/b.fastq.gz"), dictionary={"APTL": "Trisopterus luscus"},
        )
        sample = first.sample
        assert (sample["internal_id"], sample["display_label"], sample["mode"], sample["marker"]) == ("fish_1", "Fish 1", "PE", "18S")
        assert (sample["r1_path"], sample["r2_path"]) == ("/d/lane7_x.fastq.gz", "/d/lane7_y.fastq.gz")
        assert (sample["host"], sample["group"], sample["sample_type"], sample["is_control"]) == ("Trisopterus luscus", "spring", "sample", False)
        assert sample["metadata"]["tissue"] == "gills" and sample["metadata"]["date"] == "2023-05-04"
        assert (blank.sample["mode"], blank.sample["r2_path"], blank.sample["sample_type"], blank.sample["is_control"]) == ("SE", None, "pcr_blank", True)
        assert "host" not in blank.sample

    def test_each_mistake_is_told_with_its_row_and_stops_only_its_sample(self):
        results = _plan(
            "sample,r1,r2,marker\n"
            "A,a1.fastq.gz,a2.fastq.gz,COI\n"
            "B,b1.fastq.gz,missing.fastq.gz,COI\n"
            "C,,c2.fastq.gz,COI\n"
            "D,d1.fastq.gz,d1.fastq.gz,COI\n"
            "E,e1.fastq.gz,,rbcL\n"
            "F,,,COI\n"
            "G,g1.fastq.gz,,COI\n"
            "H,g1.fastq.gz,,COI\n"
            "I,i1.fastq.gz,,COI\n"
            "I,i2.fastq.gz,,COI\n",
            _files(*(f"/d/{name}.fastq.gz" for name in ("a1", "a2", "b1", "c2", "d1", "e1", "g1", "i1", "i2"))),
        )
        assert [result.label for result in results if result.sample] == ["A"]
        assert problems_text(results) == [
            "samples.csv:3 (B): missing.fastq.gz was not found",
            "samples.csv:4 (C): has r2 and no r1",
            "samples.csv:5 (D): r1 and r2 are the same file",
            "samples.csv:6 (E): marker 'rbcL' is not known (use COI, 18S, ITS, 28S, 12S, 16S)",
            "samples.csv:7 (F): no file in the r1 column",
            "samples.csv:8 (G): g1.fastq.gz is also the file of H (samples.csv:9)",
            "samples.csv:9 (H): g1.fastq.gz is also the file of G (samples.csv:8)",
            "samples.csv:10 (I): the same sample has other files in samples.csv:11; give each its own name, or join the files",
            "samples.csv:11 (I): the same sample has other files in samples.csv:10; give each its own name, or join the files",
        ]

    def test_a_field_that_is_wrong_does_not_stop_the_sample(self):
        [result] = _plan("sample,r1,date,Host\nA,a.fastq.gz,spring,XXXX\n", _files("/d/a.fastq.gz"))
        assert result.sample and "host" not in result.sample and "date" not in result.sample["metadata"]
        assert result.warnings == ["date 'spring' not understood (use 2023-05-04 or 04/05/2023)", "host code not in the dictionary: XXXX"]

    def test_one_sample_with_two_markers_and_names_that_become_equal(self):
        results = _plan(
            "sample,r1,marker\nA-1,x.fastq.gz,COI\nA-1,y.fastq.gz,18S\nB 1,z.fastq.gz,COI\nB+1,w.fastq.gz,COI\n",
            _files("/d/x.fastq.gz", "/d/y.fastq.gz", "/d/z.fastq.gz", "/d/w.fastq.gz"), taken_ids=["a_1_coi"],
        )
        names = [result.sample["internal_id"] for result in results]
        assert names[:2] == ["a_1_coi_2", "a_1_18s"] and len(set(names)) == 4

    def test_the_marker_from_the_file_or_the_default(self):
        files = _files("/d/A_18S_R1.fastq.gz", "/d/B_R1.fastq.gz")
        assert [result.sample["marker"] for result in _plan("sample,r1\nA,A_18S_R1.fastq.gz\nB,B_R1.fastq.gz\n", files)] == ["18S", "OTHER"]
        assert [result.sample["marker"] for result in _plan("sample,r1\nA,A_18S_R1.fastq.gz\n", files, marker="COI")] == ["COI"]

    def test_a_workbook_that_repeats_its_rows(self):
        """A TOTAL sheet and one per host, and a sheet without the files: 141 samples, not more."""
        def frame(numbers, files=True):
            rows = [["Sample", "Host", *(["r1", "r2"] if files else ["Season"])]]
            return pd.DataFrame(rows + [[f"APTL{n}B", "APTL", *([f"s{n}_1.fastq.gz", f"s{n}_2.fastq.gz"] if files else ["Spring"])] for n in numbers])

        buffer = io.BytesIO()
        with pd.ExcelWriter(buffer, engine="openpyxl") as writer:
            for name, table in {"TOTAL": frame(range(141)), "APTL": frame(range(90)), "seasons": frame(range(5), files=False)}.items():
                table.to_excel(writer, sheet_name=name, header=False, index=False)
        reading = sheet.read_sample_sheet(buffer.getvalue(), "Samples.xlsx")
        results = plan_samples(reading, _files(*(f"/d/s{n}_{mate}.fastq.gz" for n in range(141) for mate in (1, 2))), {"APTL": "Trisopterus luscus"})
        assert len(results) == 141 and all(result.sample and result.sample["host"] == "Trisopterus luscus" for result in results)
        assert results[0].where == "TOTAL:2; APTL:2"


def test_matching_later_tells_the_markers_of_one_sample_apart():
    samples = [{"internal_id": "a_coi", "display_label": "A", "marker": "COI"}, {"internal_id": "a_18s", "display_label": "A", "marker": "18S"}]
    rows = _read("sample,marker,tissue\nA,COI,gills\nA,18S,liver\n").rows
    assert [match.samples for match in sheet.match_rows(rows, samples)] == [["a_coi"], ["a_18s"]]


# ── the page ───────────────────────────────────────────────────────────────

@pytest.fixture
def page(tmp_path, monkeypatch):
    from app import create_app

    monkeypatch.setenv("PARAFISH_DATA_ROOTS", str(tmp_path / "data"))
    monkeypatch.setenv("RUNS_DIR", str(tmp_path / "runs"))
    folder = tmp_path / "data" / "study" / "plate1"
    folder.mkdir(parents=True)
    for name in ("one", "two", "three", "four"):
        with gzip.open(folder / f"{name}.fastq.gz", "wt") as handle:
            handle.write("@r\nACGT\n+\nIIII\n")
    callbacks = create_app().callback_map.items()

    def by_input(name, outputs):
        return next(inspect.unwrap(item["callback"]) for key, item in callbacks if item["inputs"][0]["id"] == name and outputs in key)

    return by_input, {"root": str(tmp_path / "data"), "path": str(tmp_path / "data")}, folder


def _stored(page, text):
    read = page[0]("upload-sample-sheet", "store-sample-sheet")
    return read("data:text/csv;base64," + base64.b64encode(text.encode()).decode(), "samples.csv", "")[0]


def test_the_page_shows_and_makes_the_samples(page):
    by_input, folder, where = page
    preview, make = by_input("store-sample-sheet", "sheet-samples-preview"), by_input("btn-sheet-samples", "sheet-samples-result")
    stored = _stored(page, "sample,r1,r2,marker\nA,one.fastq.gz,two.fastq.gz,COI\nB,three.fastq.gz,,COI\nC,five.fastq.gz,,COI\n")
    table, style, label, disabled = preview(stored, folder, None, "")
    assert (label, disabled) == ("Make the 2 sample(s), without the 1 with mistakes", False) and style.get("display") != "none"
    assert "five.fastq.gz was not found" in str(table) and "its sub-folders" in str(table)

    # Loaded before from the folder, by the names of the files: replaced, not doubled. Others stay.
    before = {"files": [], "samples": [
        {"internal_id": "one_01", "display_label": "one", "r1_path": str(where / "one.fastq.gz")},
        {"internal_id": "b", "display_label": "four", "r1_path": str(where / "four.fastq.gz")},
    ]}
    store, config, message = make(1, stored, folder, before, "", None)
    assert [(sample["internal_id"], sample["display_label"]) for sample in store["samples"]] == [("b", "four"), ("a", "A"), ("b_2", "B")]
    assert sorted(item["filename"] for item in store["files"]) == ["one.fastq.gz", "three.fastq.gz", "two.fastq.gz"]
    assert "2 sample(s) made" in str(message) and "1 with mistakes were not made" in str(message) and config["samples"]


def test_a_sheet_without_files_changes_nothing_on_the_page(page):
    preview = page[0]("store-sample-sheet", "sheet-samples-preview")
    assert preview(_stored(page, "sample,Host\nA,APTL\n"), page[1], None, "") == (None, {"display": "none"}, "Make the samples", True)


# ── run files ──────────────────────────────────────────────────────────────

class TestRunFile:
    def _write(self, tmp_path, text, name="samples.csv"):
        (tmp_path / "reads").mkdir()
        for file in ("a_1", "a_2", "b_1"):
            (tmp_path / "reads" / f"{file}.fastq.gz").touch()
        (tmp_path / name).write_text(text)

    def test_the_sheet_beside_the_file(self, tmp_path):
        self._write(tmp_path, "sample_id,r1,r2,marker,host,type,group,Season\nA,a_1.fastq.gz,a_2.fastq.gz,12S,APTL,,north,Spring\nB,b_1.fastq.gz,,12S,,NTC,,\n")
        config = parse('[reads]\nsheet = "samples.csv"\nhosts = { APTL = "Trisopterus luscus" }\n', tmp_path)
        first, second = config["samples_data"]["samples"]
        assert (first["internal_id"], first["display_label"], first["host"], first["group"], first["marker"]) == ("a", "A", "Trisopterus luscus", "north", "12S")
        assert first["metadata"]["Season"] == "Spring" and first["r2_path"] == str(tmp_path / "reads" / "a_2.fastq.gz")
        assert (second["sample_type"], second["mode"]) == ("pcr_blank", "SE")

    def test_every_mistake_is_told_and_nothing_runs(self, tmp_path):
        self._write(tmp_path, "sample_id,r1,r2,marker,host\nA,a_1.fastq.gz,x.fastq.gz,12S,\nB,b_1.fastq.gz,,12S,APTL\n")
        with pytest.raises(RunFileError, match=r"2 mistake\(s\)[\s\S]*samples.csv:2 \(A\): x.fastq.gz was not found[\s\S]*samples.csv:3 \(B\): host code not in the dictionary: APTL"):
            parse('[reads]\nsheet = "samples.csv"\n', tmp_path)

    def test_uses_that_make_no_sense(self, tmp_path):
        self._write(tmp_path, "sample_id,host\nA,APTL\n")
        for settings, message in (
            ('sheet = "samples.csv"', "has no files"), ('sheet = "other.csv"', "does not exist"), ('sheet = "samples.csv"\nr1 = "{id}_1.fastq.gz"', "r1 is not used with sheet"),
            ('sheet = "samples.csv"\nhosts = "x"', "table of codes"), ('folder = "reads"\nhosts = { A = "B c" }', "hosts needs sheet"), ('sheet = "samples.csv"\nfolder = "nope"', "is not a folder"),
        ):
            with pytest.raises(RunFileError, match=message):
                parse(f"[reads]\n{settings}\n", tmp_path)
