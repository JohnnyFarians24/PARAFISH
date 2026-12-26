"""Plan 3.2: a new run takes the stages an earlier run already made, and only those."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from core import stage_reuse
from core.stage_reuse import ANALYSIS, DATABASES, PHYLO, PREPROCESS, QC

ROOT = Path(__file__).resolve().parents[1]
VERSIONS = {"vsearch": "2.32", "blastn": "2.17", "fastqc": "0.13", "mafft": "7.5", "FastTree": "2.2", "RAxML-NG": "2.0", "cutadapt": "5.2", "Trimmomatic": "0.39", "boldigger3": "3.0", "PEAR": "unresolved", "Rscript": "4.5", "DADA2": "1.38"}


def _config(tmp_path, run_id="20260102T000000Z", **vsearch):
    from ui.runtime_state import run_config_from_store

    reads = []
    for sample in ("a", "b"):
        for mate in ("R1", "R2"):
            path = tmp_path / f"{sample}_{mate}.fastq"
            if not path.exists():
                path.write_text(f"@{sample}{mate}\nACGT\n+\nIIII\n")
            reads.append(str(path))
    samples = [
        {"internal_id": "a", "display_label": "A", "r1_path": reads[0], "r2_path": reads[1], "mode": "PE", "marker": "18S", "selected": True},
        {"internal_id": "b", "display_label": "B", "r1_path": reads[2], "r2_path": reads[3], "mode": "PE", "marker": "18S", "selected": True},
    ]
    data = {"run_id": run_id, "output_dir": str(tmp_path / "runs" / "project" / run_id), "vsearch_params": vsearch, "analysis_method": "vsearch"}
    return run_config_from_store({"project_name": "project"}, {"samples": samples}, data)


def _provenance(sources=("silva",), checksum="aa", marker="18S"):
    return {
        "tool_versions": dict(VERSIONS), "db_sources": list(sources), "parameters": {"databases": {"marker": marker}},
        "references": [{"source": source, "sha256": checksum} for source in sources if source not in ("bold", "ncbi")],
    }


def _keys(config, provenance=None):
    return {stage: entry.get("key") for stage, entry in stage_reuse.stage_keys(config, provenance or _provenance()).items()}


def _changed(before, after):
    return [stage for stage in before if before[stage] != after[stage]]


class TestWhatChangesAKey:
    def test_the_same_run_twice_has_the_same_keys(self, tmp_path):
        assert _keys(_config(tmp_path)) == _keys(_config(tmp_path, "20260103T000000Z"))
        assert set(_keys(_config(tmp_path))) == set(stage_reuse.STAGES)

    @pytest.mark.parametrize(
        ("group", "name", "value", "stages"),
        [
            ("vsearch_params", "sintax_cutoff", 0.5, [DATABASES, PHYLO]),
            ("vsearch_params", "delete_intermediates", True, []),
            ("vsearch_params", "id", 0.99, [ANALYSIS, DATABASES, PHYLO]),
            ("vsearch_params", "fastq_maxee", 0.5, [PREPROCESS, ANALYSIS, DATABASES, PHYLO]),  # the merger uses it too
            ("vsearch_params", "primer_preset", "COI_Leray", [PREPROCESS, ANALYSIS, DATABASES, PHYLO]),
            ("vsearch_params", "a_setting_of_tomorrow", 1, [PREPROCESS, ANALYSIS, DATABASES, PHYLO]),
            ("pear_params", "min_overlap", 25, [PREPROCESS, ANALYSIS, DATABASES, PHYLO]),
            ("trimmomatic_params", "leading", 9, [PREPROCESS, ANALYSIS, DATABASES, PHYLO]),
            ("dada2_params", "maxEE_F", 5, [ANALYSIS, DATABASES, PHYLO]),
            ("phylo_params", "bs_trees", 500, [PHYLO]),
            ("bold_params", "mode", 3, [DATABASES, PHYLO]),
        ],
    )
    def test_a_setting_repeats_its_stage_and_the_ones_after(self, tmp_path, group, name, value, stages):
        changed = _config(tmp_path)
        getattr(changed, group)[name] = value
        assert _changed(_keys(_config(tmp_path)), _keys(changed)) == stages

    def test_the_sources_and_the_references_repeat_databases_and_the_tree(self, tmp_path):
        config, before = _config(tmp_path), _keys(_config(tmp_path))
        assert _changed(before, _keys(config, _provenance(("silva", "pr2")))) == [DATABASES, PHYLO]
        assert _changed(before, _keys(config, _provenance(checksum="bb"))) == [DATABASES, PHYLO]

    def test_other_reads_under_the_same_name_repeat_everything(self, tmp_path):
        config = _config(tmp_path)
        before = _keys(config)
        (tmp_path / "a_R1.fastq").write_text("@aR1\nACGA\n+\nIIII\n")  # same size
        assert _changed(before, _keys(config)) == list(stage_reuse.STAGES)

    def test_moving_or_touching_the_reads_repeats_nothing(self, tmp_path):
        config = _config(tmp_path)
        before = _keys(config)
        moved = tmp_path / "elsewhere"
        moved.mkdir()
        for sample in config.samples:
            sample.paths.r1 = Path(shutil.copy(sample.paths.r1, moved))
        os.utime(config.samples[0].paths.r1, (1, 1))
        assert _keys(config) == before

    def test_a_tool_repeats_the_stages_that_use_it(self, tmp_path):
        provenance = _provenance()
        provenance["tool_versions"]["mafft"] = "8"
        assert _changed(_keys(_config(tmp_path)), _keys(_config(tmp_path), provenance)) == [PHYLO]
        provenance["tool_versions"]["vsearch"] = "3"
        assert _changed(_keys(_config(tmp_path)), _keys(_config(tmp_path), provenance)) == [PREPROCESS, ANALYSIS, DATABASES, PHYLO]

    def test_the_code_repeats_everything(self, tmp_path, monkeypatch):
        before = _keys(_config(tmp_path))
        monkeypatch.setattr(stage_reuse, "code_version", lambda: "another")
        assert _changed(before, _keys(_config(tmp_path))) == list(stage_reuse.STAGES)

    def test_the_host_or_type_of_a_sample_repeats_from_databases(self, tmp_path):
        config, before = _config(tmp_path), _keys(_config(tmp_path))
        config.samples[0].host = "Gadus morhua"
        assert _changed(before, _keys(config)) == [DATABASES, PHYLO]
        config.samples[0].display_label = "renamed"
        assert PREPROCESS in _changed(before, _keys(config))

    def test_a_setting_of_the_server_counts(self, tmp_path, monkeypatch):
        import core.config

        before = _keys(_config(tmp_path))
        monkeypatch.setattr(core.config, "DISCARD_UNTRIMMED", not core.config.DISCARD_UNTRIMMED)
        assert _changed(before, _keys(_config(tmp_path))) == [PREPROCESS, ANALYSIS, DATABASES, PHYLO]

    def test_a_stage_switched_off_is_another_chain(self, tmp_path):
        config = _config(tmp_path)
        before = _keys(config)
        config.enabled_stages = {"preprocess": False}
        after = _keys(config)
        assert PREPROCESS not in after and after[ANALYSIS] != before[ANALYSIS] and after[QC] == before[QC]

    def test_one_and_one_point_zero_are_the_same(self, tmp_path):
        assert _keys(_config(tmp_path, fastq_maxee=1)) == _keys(_config(tmp_path, fastq_maxee=1.0))

    def test_what_is_not_known_has_no_key(self, tmp_path):
        provenance = _provenance()
        provenance["tool_versions"]["vsearch"] = "unresolved"
        keys = stage_reuse.stage_keys(_config(tmp_path), provenance)
        assert "key" in keys[QC] and all("why" in keys[stage] for stage in stage_reuse.CHAIN)
        keys = stage_reuse.stage_keys(_config(tmp_path), {**_provenance(), "references": "unavailable"})
        assert "key" in keys[ANALYSIS] and "why" in keys[DATABASES] and "why" in keys[PHYLO]


def test_no_stage_reads_a_setting_said_to_belong_to_a_later_one():
    """The list that lets a stage be taken although a setting changed. Comments do not count."""
    folders = {PREPROCESS: "preprocess", ANALYSIS: "analysis", DATABASES: "databases", PHYLO: "phylo"}
    # The checks that stop a run whose reads lack the primers or have the wrong length: they decide whether it starts.
    allowed = {("preprocess/primer_check.py", "primer_check_min_pct"), ("preprocess/primer_check.py", "fastq_minlen")}
    for stage, folder in folders.items():
        for path in (ROOT / folder).rglob("*.py"):
            code = path.read_text(encoding="utf-8")
            for name in stage_reuse._LATER_SETTINGS[stage]:
                if (f"{folder}/{path.name}", name) in allowed or (stage in (DATABASES, PHYLO) and name == "workers"):
                    continue
                if name == "id" and stage == PREPROCESS:  # too common a word; asked as a setting
                    assert not re.search(r"""params(\.get\(|\[)["']id["']""", code), path
                    continue
                assert not re.search(rf"""["']{name}["']""", code), f"{path} reads {name}"


# ── finding and taking, on small made-up runs ───────────────────────────────

def _finished_run(tmp_path, config, provenance=None, run_id="20260101T000000Z", logs=(), **state):
    run = tmp_path / "runs" / "project" / run_id
    for name, text in {
        "qc/a/a_fastqc.html": "qc", "preprocess/a/merge/assembled.fastq": "@r\nA\n+\nI\n", "preprocess/a/a_primer.fastq.gz": "gz",
        "preprocess/metrics/tracking.csv": "sample,reads\na,1\n", "analysis/pooled/otus.fasta": ">OTU1\nA\n", "analysis/pooled/derep.fasta": ">x\nA\n",
        "analysis/otu_matrix.csv": "OTU,a\nOTU1,1\n", "analysis/comparison/species.csv": "x", "databases/otu/consensus.csv": "OTU1", "phylo/otu/tree.nwk": "(a);",
    }.items():
        (run / name).parent.mkdir(parents=True, exist_ok=True)
        (run / name).write_text(text)
    record = {
        "run_id": run_id, "done": True, "overall": "success", "run_config": provenance or _provenance(),
        "stages": dict.fromkeys(stage_reuse.STAGES, "success"),
        "stage_keys": stage_reuse.stage_keys(config, provenance or _provenance()),
        "qc_record": {"status": "success", "outputs": {"a": {"files": {"html": f"{run}/qc/a/a_fastqc.html"}}}},
        "preprocess_record": {
            "status": "success", "metrics_files": {"tracking": f"{run}/preprocess/metrics/tracking.csv"},
            "outputs": {"a": {"pear": {"files": {"assembled": f"{run}/preprocess/a/merge/assembled.fastq"}}}},
            "next_samples": [{"internal_id": "a", "r1_path": f"{run}/preprocess/a/merge/assembled.fastq", "r2_path": None}],
        },
        "analysis_record": {"status": "success", "outputs": {"feature_sets": [{"key": "otu", "fasta": f"{run}/analysis/pooled/otus.fasta", "matrix": f"{run}/analysis/otu_matrix.csv"}]}},
        "db_record": {"status": "success", "outputs": {"taxonomy_by_set": {"otu": {"files": {"consensus": f"{run}/databases/otu/consensus.csv"}}}}},
        "phylo_record": {"status": "success", "outputs": {"phylo_by_set": {"otu": {"files": {"tree": f"{run}/phylo/otu/tree.nwk"}}}}},
        "log_lines": [{"ts": str(i), "level": level, "msg": message} for i, (level, message) in enumerate(logs)],
        **state,
    }
    (run / "progress.json").write_text(json.dumps(record))
    return run


def _find(config, provenance=None, first="auto"):
    keys = stage_reuse.stage_keys(config, provenance or _provenance())
    return stage_reuse.find_reusable(config.output_dir, keys, first)


def _tree(folder):
    return {str(path.relative_to(folder)): hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(folder.rglob("*")) if path.is_file()}


class TestFinding:
    def test_an_equal_run_gives_everything(self, tmp_path):
        config = _config(tmp_path)
        run = _finished_run(tmp_path, config)
        found = _find(config)
        assert found.source == run and found.stages == list(stage_reuse.STAGES) and set(found.origins.values()) == {run.name}

    def test_other_sources_leave_databases_and_the_tree_to_do(self, tmp_path):
        config = _config(tmp_path)
        _finished_run(tmp_path, config)
        found = _find(config, _provenance(("silva", "pr2")))
        assert found.stages == [QC, PREPROCESS, ANALYSIS]
        assert found.why == "compared with run 20260101T000000Z, Databases: different reference databases, sources"

    def test_a_stage_asked_for_repeats_from_there(self, tmp_path):
        config = _config(tmp_path)
        _finished_run(tmp_path, config)
        assert _find(config, first=DATABASES).stages == [QC, PREPROCESS, ANALYSIS]
        assert _find(config, first=PREPROCESS).stages == [QC]
        assert _find(config, first="never").stages == []

    def test_remote_answers_are_asked_again_unless_told_otherwise(self, tmp_path):
        config = _config(tmp_path)
        for sources, marker, kept in ((("ncbi",), "18S", False), (("bold",), "COI", False), (("bold", "silva"), "18S", True)):
            provenance = _provenance(sources, marker=marker)
            _finished_run(tmp_path, config, provenance)
            assert (DATABASES in _find(config, provenance).stages) is kept, sources
            assert _find(config, provenance, PHYLO).stages == [QC, PREPROCESS, ANALYSIS, DATABASES]

    def test_a_failed_stage_or_one_with_a_problem_is_not_taken(self, tmp_path):
        config = _config(tmp_path)
        _finished_run(tmp_path, config, stages={**dict.fromkeys(stage_reuse.STAGES, "success"), ANALYSIS: "failure"})
        assert _find(config).stages == [QC, PREPROCESS]
        _finished_run(tmp_path, config, logs=[("RUN", "Starting Analysis stage"), ("ERR", "DADA2 failed: killed by signal 9")])
        assert _find(config).stages == [QC, PREPROCESS]

    def test_a_blank_without_reads_is_no_obstacle_and_is_said_again(self, tmp_path):
        config = _config(tmp_path)
        from core.failures import explain

        message = "VSEARCH filter a: Filtering produced 0 reads"
        assert explain(message).code in stage_reuse._FROM_THE_READS, explain(message).code
        _finished_run(tmp_path, config, logs=[("RUN", "Starting Analysis stage"), ("ERR", message)])
        found = _find(config)
        assert ANALYSIS in found.stages
        assert stage_reuse.carried_messages(found)[ANALYSIS] == [("ERR", message)]

    def test_a_run_still_going_is_left_alone_and_a_dead_one_is_continued(self, tmp_path):
        import time

        config = _config(tmp_path)
        half = {QC: "success", PREPROCESS: "success", ANALYSIS: "running"}
        _finished_run(tmp_path, config, done=False, stages=half, heartbeat={"at": time.time()})
        from core.progress_writer import heartbeat_alive, read_progress

        assert heartbeat_alive(read_progress(tmp_path / "runs/project/20260101T000000Z/progress.json"))
        assert _find(config).stages == []
        _finished_run(tmp_path, config, done=False, stages=half, heartbeat={"at": 0})
        assert _find(config).stages == [QC, PREPROCESS]

    def test_deleted_intermediate_files(self, tmp_path):
        """The tables are enough for Databases; Analysis again needs the reads."""
        config = _config(tmp_path)
        run = _finished_run(tmp_path, config)
        (run / "preprocess/a/merge/assembled.fastq").unlink()
        assert _find(config, first=DATABASES).stages == [QC, PREPROCESS, ANALYSIS]
        found = _find(config, first=ANALYSIS)
        assert found.stages == [QC] and "its files were deleted" in found.why

    def test_the_run_that_spares_the_most_wins_then_the_newest(self, tmp_path):
        config, other = _config(tmp_path, "20260109T000000Z"), _config(tmp_path, "20260109T000000Z", id=0.9)
        _finished_run(tmp_path, config, run_id="20260101T000000Z")
        _finished_run(tmp_path, config, run_id="20260102T000000Z")
        _finished_run(tmp_path, other, run_id="20260103T000000Z")
        assert _find(config).source.name == "20260102T000000Z"

    def test_runs_of_before_the_keys_and_broken_records(self, tmp_path):
        config = _config(tmp_path)
        run = _finished_run(tmp_path, config, stage_keys=None)
        assert _find(config).why == "this project has no earlier run to compare with"
        (run / "progress.json").write_text("{not json")
        assert _find(config).stages == []

    def test_another_project_is_not_looked_at(self, tmp_path):
        config = _config(tmp_path)
        _finished_run(tmp_path, config)
        (tmp_path / "runs/project").rename(tmp_path / "runs/another")
        assert _find(config).stages == []


class TestTaking:
    def _take(self, tmp_path, provenance=None, first="auto"):
        config = _config(tmp_path)
        run = _finished_run(tmp_path, config)
        before = _tree(run)
        keys, reuse, records = stage_reuse.prepare(config, provenance or _provenance(), first, "now")
        assert _tree(run) == before
        return config, run, reuse, records

    def test_the_records_point_to_the_new_run(self, tmp_path):
        config, run, reuse, records = self._take(tmp_path)
        assert set(records) == set(stage_reuse.STAGES)
        assert str(run) not in json.dumps(records) and str(config.output_dir) in json.dumps(records)
        assert records[ANALYSIS]["signature"] == config.run_id and records[ANALYSIS]["reused_from"] == run.name
        assert _tree(config.output_dir) == {name: digest for name, digest in _tree(run).items() if name != "progress.json"}

    def test_writing_in_the_new_run_never_reaches_the_old_one(self, tmp_path):
        config, run, _, _ = self._take(tmp_path)
        before = _tree(run)
        from core.disk import INTERMEDIATE_PATTERNS, delete_intermediates

        shared = [path for path in config.output_dir.rglob("*") if path.is_file() and path.stat().st_nlink > 1]
        assert {path.name for path in shared} == {"assembled.fastq", "a_primer.fastq.gz", "derep.fasta"}
        assert all(any(path.match(pattern) for pattern in INTERMEDIATE_PATTERNS) for path in shared)
        for path in set(config.output_dir.rglob("*")) - set(shared):
            if path.is_file():
                path.write_text("rewritten in place")
        delete_intermediates(config.output_dir)
        assert _tree(run) == before

    def test_the_names_of_the_old_databases_are_not_kept(self, tmp_path):
        config, _, reuse, _ = self._take(tmp_path, first=DATABASES)
        assert DATABASES not in reuse.stages
        assert not (config.output_dir / "analysis/comparison").exists() and not (config.output_dir / "databases").exists()

    def test_the_origin_is_the_run_that_made_it(self, tmp_path):
        config = _config(tmp_path, "20260103T000000Z")
        _finished_run(tmp_path, config, run_id="20260102T000000Z", reused={QC: "20260101T000000Z", PREPROCESS: "20260101T000000Z"})
        assert _find(config).origins == {QC: "20260101T000000Z", PREPROCESS: "20260101T000000Z", ANALYSIS: "20260102T000000Z", DATABASES: "20260102T000000Z", PHYLO: "20260102T000000Z"}

    def test_a_copy_that_fails_costs_only_time(self, tmp_path, monkeypatch):
        config = _config(tmp_path)
        _finished_run(tmp_path, config)

        def full(*_args, **_kwargs):
            raise OSError(28, "No space left on device")

        monkeypatch.setattr(stage_reuse.shutil, "copy2", full)
        keys, reuse, records = stage_reuse.prepare(config, _provenance(), "auto", "now")
        assert keys and not reuse.stages and not records and "No space left" in reuse.why
        assert not any((config.output_dir / folder).exists() for folder in ("qc", "preprocess", "analysis"))


# ── the pages ───────────────────────────────────────────────────────────────

def test_repeat_fills_setup_with_the_settings_of_the_run():
    from ui.callbacks_repeat import FIELD_IDS, setup_values
    from ui.pages import page_setup

    source = Path(page_setup.__file__).read_text(encoding="utf-8")
    assert all(f'"{field}"' in source for field in FIELD_IDS)
    values = setup_values({
        "analysis_method": "vsearch", "db_sources": ["pr2"],
        "parameters": {
            "enabled_stages": {"qc": False}, "trimmomatic": {"window_size": 5, "window_quality": 15, "leading": 7},
            "vsearch": {"id": 0.99, "identity_floor": {"genus": 91}, "detection_min_relative_abundance": 0.0007, "delete_intermediates": True, "host_sequences": None},
            "databases": {"bold": {"db": 2, "mode": 3}}, "phylo": {"mode": "fast", "tree": {"bs_trees": 50}},
        },
    })
    assert values["setup-trim-slidingwindow"] == "5:15" and values["setup-trim-leading"] == 7
    assert values["setup-vsearch-id"] == 0.99 and values["setup-genus-threshold"] == 91
    assert values["setup-detection-min-relative"] == 0.07 and values["setup-delete-intermediates"] == ["on"]
    assert values["setup-host-sequences"] == "" and values["setup-db-sources"] == ["pr2"] and values["setup-bold-mode"] == 3
    assert values["setup-enable-qc"] is False and values["setup-enable-phylo"] is True and values["setup-workflow-mode"] == "special"
    assert setup_values({}) == {} and setup_values({"parameters": "unavailable"}) == {}


def test_every_setting_setup_sends_comes_back_in_a_repeat():
    """A field added to Setup and forgotten here would repeat a run with another setting."""
    from ui.callbacks_repeat import FIELD_IDS

    source = (ROOT / "ui/callbacks_setup.py").read_text(encoding="utf-8")
    block = source[source.index('Input("btn-run-pipeline"'):source.index("def _run_pipeline(")]
    sent = set(re.findall(r'State\("(setup-[\w-]+)", "value"\)', block))
    # Not settings: a hidden control with no effect, one no run reads, and the choice itself.
    assert sent - set(FIELD_IDS) == {"setup-workers", "setup-vsearch-sintax", "setup-reuse-from"}


def test_provenance_says_where_the_stages_came_from():
    from core.export import _recorded_provenance_lines

    text = "\n".join(_recorded_provenance_lines({"reused_stages": {"QC": "20260101T000000Z"}}))
    assert "Stages taken from earlier runs" in text and "run 20260101T000000Z" in text
    assert "earlier runs" not in "\n".join(_recorded_provenance_lines({"reused_stages": {}}))


# ── with the tools ──────────────────────────────────────────────────────────

@pytest.mark.tools
@pytest.mark.parametrize("method", ["vsearch", "dada2"])
def test_a_repeat_gives_what_a_complete_run_gives(tmp_path, method):
    """The issue's own case: only the sources change. Then from Analysis, with a sample now declared a blank."""
    from tests.conftest import PUBLIC_RUN_TOOLS, require_tools

    require_tools(*PUBLIC_RUN_TOOLS)

    def run(out, *arguments):
        subprocess.run(
            [sys.executable, "scripts/run_pipeline.py", "--public", "18s", "--method", method, "--stages", "qc,preprocess,analysis,databases,phylo", "--out", str(out), *arguments],
            cwd=ROOT, check=False, capture_output=True, timeout=600,
        )
        return json.loads((out / "progress.json").read_text())

    first, second, third = (tmp_path / "project" / f"2026010{n}T000000Z" for n in (1, 2, 3))
    run(first, "--db-sources", "silva")
    before = _tree(first)
    repeated = run(second, "--db-sources", "silva,pr2", "--reuse-from", "auto")
    assert repeated["reused"] == {QC: first.name, PREPROCESS: first.name, ANALYSIS: first.name}
    lines = [line["msg"] for line in repeated["log_lines"]]
    assert [line for line in lines if line.startswith("Starting")] == ["Starting Databases stage"]
    assert any(line.startswith("Tree for") for line in lines) and repeated["overall"] == "success"
    assert sum(first.name in line and line.startswith("Taken") for line in lines) == 3
    chained = run(third, "--db-sources", "silva,pr2", "--sample-type", "syn18s_blank_01=field_blank", "--reuse-from", "Analysis")
    assert chained["reused"] == {QC: first.name, PREPROCESS: first.name}
    assert _tree(first) == before

    def results(folder):
        found = {}
        for name in _tree(folder):
            if Path(name).suffix in (".csv", ".tsv", ".fasta", ".fastq", ".nwk", ".txt") and not name.startswith("_references") and "log" not in name:
                found[name] = (folder / name).read_bytes().replace(folder.name.encode(), b"RUN")
        return found

    for folder, extra in ((second, ()), (third, ("--sample-type", "syn18s_blank_01=field_blank"))):
        complete = tmp_path / "complete" / folder.name
        run(complete, "--db-sources", "silva,pr2", *extra)
        mine, whole = results(folder), results(complete)
        assert set(mine) == set(whole) and len(mine) > 30
        assert [name for name in mine if mine[name] != whole[name]] == []
