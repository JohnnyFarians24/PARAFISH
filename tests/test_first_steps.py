"""What a person meets between opening PARAFISH and having a run: the mistakes found by using it.

File names as the sequencer gives them, samples that stay with their project, a finished run that
is never written over, one way of running, and what is missing said before the run.
"""

import gzip
import inspect
import json
from pathlib import Path

import pytest
from dash import no_update

from analysis.sample_parsing import parse_fastq_name
from core import project_store, run_queue
from core.fastq_check import fastq_problem
from ui.callbacks_samples import parse_sample_names
from ui.runtime_state import run_sample_details, with_lost_details

ROOT = Path(__file__).resolve().parent.parent
READS = ROOT / "tests" / "data" / "public" / "reads"


@pytest.fixture(scope="module")
def app():
    from app import create_app

    return create_app()


@pytest.fixture(autouse=True)
def _folders(tmp_path, monkeypatch):
    monkeypatch.setenv("RUNS_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("PARAFISH_PROJECTS_DIR", str(tmp_path / "projects"))


def _callback(app, name):
    return next(
        function for item in app.callback_map.values() if "callback" in item
        and (function := inspect.unwrap(item["callback"])).__name__ == name
    )


def _shape(names):
    return [(sample["display_label"], sample["mode"], sample["r1"], sample["r2"]) for sample in parse_sample_names(names)]


# ── names ──────────────────────────────────────────────────────────────────

class TestNames:
    def test_the_names_illumina_gives_are_pairs(self):
        assert _shape(["F1_S1_L001_R2_001.fastq.gz", "F1_S1_L001_R1_001.fastq.gz", "F2_S2_R1_001.fastq.gz", "F2_S2_R2_001.fastq.gz"]) == [
            ("F1", "PE", "F1_S1_L001_R1_001.fastq.gz", "F1_S1_L001_R2_001.fastq.gz"),
            ("F2", "PE", "F2_S2_R1_001.fastq.gz", "F2_S2_R2_001.fastq.gz"),
        ]

    def test_two_lanes_are_two_pairs_and_say_which(self):
        names = [f"F1_S1_L00{lane}_R{mate}_001.fastq.gz" for lane in (1, 2) for mate in (1, 2)]
        assert _shape(names) == [("F1", "PE", names[0], names[1]), ("F1 L002", "PE", names[2], names[3])]

    def test_a_missing_file_does_not_shift_the_other_pairs(self):
        names = ["A_S1_L001_R1_001.fastq.gz", "A_S9_L001_R1_001.fastq.gz", "A_S9_L001_R2_001.fastq.gz"]
        assert _shape(names) == [("A", "PE", names[1], names[2]), ("A", "SE", names[0], None)]
        assert [sample["status"] for sample in parse_sample_names(names)] == ["ready", "no R2"]

    def test_the_other_names_are_read_as_before(self):
        assert _shape(["APTL64B_R1.fastq.gz", "APTL64B_R2.fastq.gz", "x.1.fq", "x.2.fq"]) == [
            ("APTL64B", "PE", "APTL64B_R1.fastq.gz", "APTL64B_R2.fastq.gz"), ("x", "PE", "x.1.fq", "x.2.fq"),
        ]

    @pytest.mark.parametrize(("name", "marker"), [
        ("Coimbra_03_R1", None), ("whitsand_R1", None), ("MiCOI_2_R1", "COI"), ("FishCOI1_R1", "COI"), ("x_cox1_R1", "COI"), ("a-ITS2_R1", "ITS"), ("b_its_R1", "ITS"),
    ])
    def test_a_place_is_not_a_marker(self, name, marker):
        assert parse_fastq_name(f"{name}.fastq.gz").marker == marker


# ── files ──────────────────────────────────────────────────────────────────

class TestFiles:
    def _write(self, tmp_path):
        good = READS / "SYN18S_BLANK_R1.fastq.gz"
        (tmp_path / "text_R1.fastq").write_text("not reads\n")
        (tmp_path / "cut_R1.fastq.gz").write_bytes(good.read_bytes()[:30])
        (tmp_path / "fasta_R1.fastq").write_text(">a\nACGT\n>b\nACGT\n")
        (tmp_path / "none_R1.fastq").write_text("")
        with gzip.open(tmp_path / "none_R2.fastq.gz", "wb"):
            pass
        return good

    def test_what_is_not_a_fastq_is_said(self, tmp_path):
        good = self._write(tmp_path)
        assert "not a FASTQ" in fastq_problem(tmp_path / "text_R1.fastq") and "not a FASTQ" in fastq_problem(tmp_path / "fasta_R1.fastq")
        assert "did not finish" in fastq_problem(tmp_path / "cut_R1.fastq.gz")
        assert [fastq_problem(path) for path in (good, tmp_path / "none_R1.fastq", tmp_path / "none_R2.fastq.gz")] == ["", "", ""]

    def test_it_is_left_out_and_the_rest_is_loaded(self, tmp_path):
        from ui.callbacks_samples import _samples_from_files

        self._write(tmp_path)
        files = [{"filename": path.name, "path": str(path)} for path in (tmp_path / "text_R1.fastq", READS / "SYN18S_BLANK_R1.fastq.gz", READS / "SYN18S_BLANK_R2.fastq.gz")]
        store, _, message = _samples_from_files(files, tmp_path, None, None, "Loaded")
        assert [sample["mode"] for sample in store["samples"]] == ["PE"]
        assert "text_R1.fastq is not a FASTQ" in str(message)
        store, _, message = _samples_from_files(files[:2], tmp_path, None, None, "Loaded")
        assert "was not found for SYN18S_BLANK_R1.fastq.gz" in str(message)
        assert _samples_from_files(files[:1], tmp_path, None, None, "Loaded")[0] is no_update


# ── samples stay with their project ────────────────────────────────────────

def _project(name="Study"):
    return {"active_id": "proj_1", "projects": {"proj_1": {"id": "proj_1", "name": name, "project_name": name}}}


def _samples():
    return [{"internal_id": name, "display_label": name, "selected": True, "r1_path": f"/reads/{name}_R1.fastq.gz"} for name in ("a", "b")]


class TestSamplesAreKept:
    @pytest.mark.parametrize("callback", ["_update_sample_selection", "_update_sample_type", "_update_sample_group", "_update_sample_host", "_group_by", "_apply", "_clear_samples", "_make_samples", "_repeat_run"])
    def test_every_change_of_the_samples_is_written(self, app, callback):
        function = _callback(app, callback)
        source = inspect.getsource(function)
        assert "remember_samples(project_data" in source or "store_made_samples(" in source

    def test_an_edit_is_there_when_the_project_is_opened_again(self, app):
        from tests.test_sample_table_edits import _edit

        project = _project()
        project_store.save_project_bundle("proj_1", project["projects"]["proj_1"], {"samples": _samples()})
        _edit(app.server.test_client(), "sample-host", "setup", "b", "Gadus morhua", _samples(), project)
        _, kept = project_store.load_project_bundle("proj_1")
        assert [sample.get("host") for sample in kept["samples"]] == [None, "Gadus morhua"]

    def _run(self, tmp_path, name="study"):
        run = tmp_path / "runs" / name / "20270101T000000Z"
        run.mkdir(parents=True)
        (run / "progress.json").write_text(json.dumps({"run_id": run.name, "done": True}))
        samples = [{**_samples()[0], "host": "Gadus morhua", "sample_type": "sample"}, {**_samples()[1], "sample_type": "pcr_blank", "is_control": True}]
        run_queue.write_request(run, {"samples_data": {"samples": samples}})
        return run

    def test_a_project_saved_before_gets_them_from_its_newest_run(self, tmp_path):
        run = self._run(tmp_path)
        assert run_sample_details(run) == {"a": {"host": "Gadus morhua", "sample_type": "sample"}, "b": {"sample_type": "pcr_blank", "is_control": True}}
        back = with_lost_details(_project(), {"samples": _samples()})["samples"]
        assert (back[0]["host"], back[1]["sample_type"]) == ("Gadus morhua", "pcr_blank")

    def test_what_the_project_says_is_not_replaced(self, tmp_path):
        self._run(tmp_path)
        mine = [{**_samples()[0], "host": None}, _samples()[1]]
        assert with_lost_details(_project(), {"samples": mine})["samples"] == mine


# ── starting ───────────────────────────────────────────────────────────────

class TestStart:
    @pytest.fixture()
    def press(self, app, monkeypatch):
        monkeypatch.setenv("PARAFISH_RUN_MODE", "queue")
        start = _callback(app, "_start_pipeline")

        def _press(config, samples=None, project=None):
            return start(1, project or _project(), {"samples": _samples() if samples is None else samples}, config)

        return _press

    def _config(self, tmp_path, **more):
        folder = tmp_path / "runs" / "study" / "20270101T000000Z"
        return {"run_id": folder.name, "output_dir": str(folder), "workflow_mode": "complete", "analysis_method": "vsearch", **more}

    def test_the_first_time_it_is_the_run_setup_prepared(self, press, tmp_path):
        config = self._config(tmp_path)
        assert press(config)[3]["run_id"] == config["run_id"] == run_queue.runs()[0]["run_id"]

    def test_a_finished_run_is_not_written_over(self, press, tmp_path):
        config = self._config(tmp_path)
        folder = Path(config["output_dir"])
        folder.mkdir(parents=True)
        (folder / "progress.json").write_text(json.dumps({"run_id": folder.name, "done": True, "overall": "success"}))
        before = {path.name: path.read_bytes() for path in folder.iterdir()}
        new = press(config)[3]
        assert new["run_id"] > config["run_id"] and Path(new["output_dir"]) == folder.with_name(new["run_id"])
        assert {path.name: path.read_bytes() for path in folder.iterdir()} == before
        assert [run["run_id"] for run in run_queue.runs()] == [new["run_id"]]
        request = json.loads((Path(new["output_dir"]) / run_queue.REQUEST_FILE).read_text())
        assert request["run_id"] == request["run_config_data"]["run_id"] == new["run_id"] and request["run_config_data"]["output_dir"] == new["output_dir"]

    def test_a_double_click_starts_one(self, press, tmp_path):
        from dash.exceptions import PreventUpdate

        config = self._config(tmp_path)
        folder = Path(config["output_dir"])
        folder.mkdir(parents=True)
        (folder / "progress.json").write_text(json.dumps({"run_id": folder.name, "done": True}))
        press(config)
        with pytest.raises(PreventUpdate):
            press(config)
        assert len(run_queue.runs()) == 1

    def test_nothing_starts_without_samples_or_without_setup(self, press, tmp_path):
        config = self._config(tmp_path)
        assert "No sample is selected" in str(press(config, samples=[])[4])
        assert "No sample is selected" in str(press(config, samples=[{**sample, "selected": False} for sample in _samples()])[4])
        for nothing in ({}, None, {key: config[key] for key in ("run_id", "output_dir")}):
            assert "Open Setup" in str(press(nothing)[4])
        assert run_queue.runs() == []


# ── one way of running ─────────────────────────────────────────────────────

def test_only_the_pipeline_runs_the_stages():
    """The pages of the stages had a path of their own, which left the primers in the reads."""
    for path in (ROOT / "ui").rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        if path.name != "callbacks_progress.py":
            for runner in ("run_fastqc(", "run_trimmomatic(", "run_merge(", "run_vsearch_filter_sample(", "run_dada2(", "run_taxonomy_pipeline(", "run_phylo_step("):
                assert runner not in text, f"{path.name}: {runner}"
        for stage in ("qc", "preprocess", "analysis", "databases", "phylo"):
            assert f"btn-run-{stage}" not in text


# ── references ─────────────────────────────────────────────────────────────

class TestReferences:
    def _config(self, marker="18S"):
        from types import SimpleNamespace

        return SimpleNamespace(samples=[SimpleNamespace(marker=marker)], vsearch_params={})

    def test_a_run_that_could_name_nothing_is_stopped_in_setup(self, monkeypatch, tmp_path):
        from types import SimpleNamespace

        from ui.callbacks_setup import _no_reference_left

        here = tmp_path / "pr2.fasta"
        here.write_text(">a\nACGT\n")
        paths = SimpleNamespace(silva=None, pr2=None)
        monkeypatch.setattr("core.config.get_db_paths", lambda: paths)
        message = _no_reference_left(["silva", "pr2", "bold"], self._config())  # BOLD has no 18S
        assert "SILVA and PR2 are chosen but not installed" in message and "parafish db fetch" in message
        assert _no_reference_left(["silva", "ncbi"], self._config()) == ""
        assert _no_reference_left([], self._config()) == ""
        paths.pr2 = here
        assert _no_reference_left(["silva", "pr2"], self._config()) == ""

    def test_setup_says_which_one_is_missing(self):
        from types import SimpleNamespace

        from core.preflight import missing_references

        paths = SimpleNamespace(silva=Path("/nowhere/silva.fasta"), pr2=None)
        assert missing_references(["silva", "pr2", "bold"], paths) == ["SILVA", "PR2"]
        assert missing_references(["silva", "pr2"], paths, ["SILVA", "PR2"]) == [] == missing_references(["ncbi"], paths)


# ── the example ────────────────────────────────────────────────────────────

def test_the_example_has_samples_a_run_may_read(app, tmp_path):
    store, samples, where, _ = _callback(app, "_load_example")(1, None)
    assert where == "/samples" and store["active_id"] == "proj_example"
    assert [(sample["mode"], sample["marker"], sample["host"]) for sample in samples["samples"]] == [("PE", "18S", "Gadus morhua")] * 2
    # A run refuses what is outside its folders (plan 4.4), the code's own among them.
    assert all(Path(sample[key]).is_file() and (tmp_path / "runs") in Path(sample[key]).parents for sample in samples["samples"] for key in ("r1_path", "r2_path"))
    assert project_store.load_project_bundle("proj_example")[1]["samples"] == samples["samples"]
