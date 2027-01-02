"""Plan 3.3: a run described in a file is the run the interface makes."""

from __future__ import annotations

import inspect
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import pytest

from core import cli, run_file
from core.run_file import RunFileError, dump, parse

ROOT = Path(__file__).resolve().parents[1]
READS = ROOT / "tests/data/public/reads"


@pytest.fixture(scope="module")
def setup_page():
    """``(the Run button's function, the value of each field when nobody touches it)``."""
    from app import create_app
    from ui.pages import page_setup

    app = create_app()
    entry = next(item for name, item in app.callback_map.items() if "store-run-config.data" in name and any(i["id"] == "btn-run-pipeline" for i in item["inputs"]))
    function = inspect.unwrap(entry["callback"])
    values = {}

    def walk(component):
        if getattr(component, "id", None) and hasattr(component, "value"):
            values[component.id] = component.value
        children = getattr(component, "children", None)
        for child in children if isinstance(children, (list, tuple)) else [children]:
            if child is not None and not isinstance(child, (str, int, float)):
                walk(child)

    walk(page_setup.layout())
    fields = [state["id"] for state in entry["state"]]
    return function, fields, values


def _press_run(setup_page, samples, monkeypatch, tmp_path, **touched):
    monkeypatch.setenv("RUNS_DIR", str(tmp_path / "runs"))
    monkeypatch.setattr("ui.callbacks_setup._no_reference_left", lambda *_: "")  # the computer of the tests has none
    function, fields, values = setup_page
    stores = {"store-project": {"project_name": "Shared"}, "store-samples": {"samples": samples}, "store-custom-db": None}
    given = {**values, **stores, **{f"setup-{name.replace('_', '-')}": value for name, value in touched.items()}}
    data, _, where, message, sent, _ = function(1, *[given.get(field) for field in fields])
    assert where == "/progress", message
    return {"run_id": data["run_id"], "project_data": stores["store-project"], "samples_data": sent if isinstance(sent, dict) else stores["store-samples"], "run_config_data": data}


def _config(request):
    from ui.runtime_state import run_config_from_store, serialize_run_config

    config = serialize_run_config(run_config_from_store(request["project_data"], request["samples_data"], request["run_config_data"]))
    return {**{key: value for key, value in config.items() if key not in ("run_id", "output_dir")}, "db_sources": request["run_config_data"]["db_sources"]}


def _public_samples():
    return [
        {
            "internal_id": name.lower(), "display_label": f"{name} «ç»", "r1_path": str(READS / f"{name}_R1.fastq.gz"), "r2_path": str(READS / f"{name}_R2.fastq.gz"),
            "mode": "PE", "marker": "18S", "selected": True, "sample_type": kind, "is_control": kind != "sample", "host": host, "group": "Spring",
            "metadata": {"Season": 'Spring "2023"', "Peso (g)": "12,5"},
        }
        for name, kind, host in (("SYN18S_BLANK", "field_blank", None), ("SYN18S_SPIKED", "sample", "Gadus morhua"))
    ]


class TestTheFileAndThePage:
    def test_a_file_with_only_the_reads_is_setup_untouched(self, setup_page, monkeypatch, tmp_path):
        mine = parse(f'[run]\nproject = "Shared"\n[reads]\nfolder = "{READS}"\nr1 = "{{id}}_R1.fastq.gz"\nr2 = "{{id}}_R2.fastq.gz"\nmarker = "18S"\n', tmp_path)
        mine["samples_data"]["samples"] = [sample for sample in mine["samples_data"]["samples"] if sample["internal_id"].startswith("SYN18S")]
        page = _press_run(setup_page, [dict(sample) for sample in mine["samples_data"]["samples"]], monkeypatch, tmp_path)
        assert _config(mine) == _config(page)

    def test_every_setting_survives_the_file(self, setup_page, monkeypatch, tmp_path):
        host = tmp_path / "data" / 'host "cod".fasta'
        host.parent.mkdir()
        host.write_text(">h\nACGT\n")
        page = _press_run(
            setup_page, _public_samples() + [{**_public_samples()[0], "internal_id": "left_out", "selected": False}], monkeypatch, tmp_path,
            workflow_mode="special", enable_qc=False, analysis_method="dada2", vsearch_id=0.99, vsearch_maxee=0.5, primer_preset="18S_V4_TAReuk", trim_slidingwindow="5:15",
            db_sources=["pr2", "pkg:NCBI-SSU-MINI"], db_consensus="strict", genus_threshold=91, detection_min_relative=0.07, phylo_mode="raxml",
            dada2_pool="pseudo", merge_order="trim_first", delete_intermediates=["on"], host_sequences=str(host), workers=None, bold_mode=3,
        )
        text = dump(page)
        assert _config(parse(text, tmp_path / "elsewhere")) == _config(page)
        assert "left_out" not in text and tomllib.loads(text)["run"]["phylo_mode"] == "raxml"
        assert dump(parse(text, tmp_path)) == text

    @pytest.mark.parametrize(("choice", "mode"), [("Fast", "fasttree"), ("Robust", "raxml"), ("Hybrid", "hybrid")])
    def test_the_tree_chosen_in_setup_is_the_one_made(self, setup_page, monkeypatch, tmp_path, choice, mode):
        """Until plan 3.3 "Fast" and "Robust" were not recognised and every run was hybrid."""
        from ui.pages import page_setup
        from ui.runtime_state import enum_from_value
        from core.models import PhyloMode

        source = Path(page_setup.__file__).read_text(encoding="utf-8")
        value = re.search(rf'"label": "{choice}", "value": "(\w+)"', source).group(1)
        assert _press_run(setup_page, _public_samples(), monkeypatch, tmp_path, phylo_mode=value)["run_config_data"]["phylo_mode"] == mode
        assert enum_from_value(PhyloMode, choice.lower(), None).value == mode  # requests already saved

    def test_every_setting_the_stages_read_can_be_written(self):
        known = {name for section, values in run_file.defaults().items() for name in {**values, **run_file._OPTIONAL.get(section, {})}}
        read = set()
        for folder in ("analysis", "preprocess", "databases", "phylo"):
            for path in (ROOT / folder).glob("*.py"):
                read |= set(re.findall(r"""(?:vsearch|dada2|pear|trimmomatic|bold|mafft|phylo)_params(?: or \{\}\))?(?:\.get\(|\[)["'](\w+)["']""", path.read_text(encoding="utf-8")))
        # The engine's own note to Analysis, and test options of FastTree and RAxML-NG.
        assert len(read) > 15 and read - known <= {"primers_removed_upstream"}


MINIMAL = '[[samples]]\nr1 = "a_18S_R1.fastq.gz"\nr2 = "a_18S_R2.fastq.gz"\n'


class TestMistakes:
    @pytest.mark.parametrize(
        ("text", "message"),
        [
            (MINIMAL + "[vsearch]\nfastq_maxe = 1\n", "did you mean 'fastq_maxee'"),
            (MINIMAL + "[vsearsh]\nid = 1\n", "did you mean 'vsearch'"),
            (MINIMAL + '[vsearch]\nid = "0.97"\n', "id must be a number"),
            (MINIMAL + "[phylo]\nfasttree_gamma = 1\n", "must be true or false"),
            (MINIMAL + '[vsearch]\nprimer_preset = "MiCOI"\n', "'MiCOI' is not known"),
            (MINIMAL + "[vsearch.identity_floor]\nspecie = 90\n", "did you mean 'species'"),
            (MINIMAL + '[merging]\nmerger = "flash"\n', "use one of: vsearch, pear"),
            (MINIMAL + '[run]\nmethod = "otu"\n', "[run] method"),
            (MINIMAL + '[run]\nstages = "qc"\n', "must be a list"),
            (MINIMAL + '[run]\nstages = ["qc", "tree"]\n', "'tree' is not known"),
            (MINIMAL + '[run]\ndb_sources = ["silvia"]\n', "did you mean 'silva'"),
            (MINIMAL + '[run]\nphylo_mode = "fast"\n', "did you mean 'fasttree'"),
            (MINIMAL + MINIMAL, "two samples have the same id"),
            (MINIMAL + 'type = "blank"\n', "type: 'blank' is not known"),
            (MINIMAL + 'id = "../x"\n', "cannot be the name of a folder"),
            (MINIMAL + '[reads]\nfolder = "."\n', "not both"),
            ("[run]\n", "the file needs the reads"),
            ('[reads]\nfolder = "nowhere"\n', "is not a folder"),
            ('[reads]\nfolder = "."\n', "there is no FASTQ file"),
            ('[reads]\nfolder = "."\nr1 = "x.fastq"\n', "need one {id}"),
            ("[run\n", "not a valid TOML file"),
        ],
    )
    def test_is_said_and_nothing_runs(self, tmp_path, capsys, text, message):
        path = tmp_path / "run.toml"
        path.write_text(text)
        with pytest.raises(RunFileError, match=re.escape(message)):
            run_file.load(path)
        assert cli.main(["run", str(path), "--out", str(tmp_path / "out")]) == 2
        assert message in capsys.readouterr().err and not (tmp_path / "out").exists()

    def test_a_missing_pair_is_said(self, tmp_path):
        (tmp_path / "A_R1.fastq").write_text("")
        with pytest.raises(RunFileError, match="has no pair"):
            parse('[reads]\nfolder = "."\nr1 = "{id}_R1.fastq"\nr2 = "{id}_R2.fastq"\n', tmp_path)


class TestReads:
    def test_paths_start_at_the_file(self, tmp_path):
        request = parse(MINIMAL + '[vsearch]\nhost_sequences = "../host.fasta"\n', tmp_path / "runs")
        assert request["samples_data"]["samples"][0]["r1_path"] == str(tmp_path / "runs/a_18S_R1.fastq.gz")
        assert request["run_config_data"]["vsearch_params"]["host_sequences"] == str(tmp_path / "host.fasta")

    def test_a_folder_gives_the_samples_of_the_page(self):
        samples = parse(f'[reads]\nfolder = "{READS}"\n', ROOT)["samples_data"]["samples"]
        assert len(samples) == len(list(READS.glob("*.fastq.gz"))) / 2
        assert all(Path(sample["r1_path"]).is_file() and Path(sample["r2_path"]).is_file() for sample in samples)

    def test_a_sample_without_a_pair_is_single_end(self, tmp_path):
        assert parse('[[samples]]\nr1 = "x.fastq"\n', tmp_path)["samples_data"]["samples"][0]["mode"] == "SE"

    @pytest.mark.parametrize("path", sorted((ROOT / "examples").glob("*.toml")), ids=lambda path: path.name)
    def test_the_examples_are_valid(self, tmp_path, path):
        text = path.read_text(encoding="utf-8")
        folder = tmp_path / tomllib.loads(text)["reads"]["folder"]
        marker = tomllib.loads(text)["reads"].get("marker") or "COI"
        folder.mkdir(parents=True)
        for mate in ("1", "2"):
            (folder / f"SRR1_{marker}_R{mate}.fastq.gz").write_bytes(b"")
        request = parse(text, tmp_path)
        assert len(request["samples_data"]["samples"]) == 1
        if "guadiana" in path.name:
            assert request["samples_data"]["samples"][0]["internal_id"] == "SRR1" and _config(request)["marker"] == marker


class TestCommand:
    def test_help_and_version(self, capsys):
        assert cli.main([]) == 2 and "serve" in capsys.readouterr().out
        assert cli.main(["--version"]) == 0 and "commit" in capsys.readouterr().out

    def test_check_fails_when_a_program_is_missing(self, monkeypatch, capsys, tmp_path):
        monkeypatch.setenv("RUNS_DIR", str(tmp_path))
        versions = dict.fromkeys(cli._USED_FOR, "1.0") | {"vsearch": "unresolved", "PEAR": "unresolved"}
        monkeypatch.setattr("ui.callbacks_progress._recorded_tool_versions", lambda _config: versions)
        assert cli.main(["check"]) == 1
        out = capsys.readouterr().out
        assert re.search(r"FAIL +vsearch +not found", out) and re.search(r"warning +PEAR", out) and "is tested with" in out
        versions["vsearch"] = "2.32.0"
        assert cli.main(["check"]) == 0

    def test_check_never_prints_the_password(self, monkeypatch, capsys):
        monkeypatch.setenv("BOLD_USERNAME", "someone")
        monkeypatch.setenv("BOLD_PASSWORD", "hidden-word")
        cli.main(["check"])
        out = capsys.readouterr().out
        assert "BOLD login" in out and "hidden-word" not in out and "someone" not in out

    def test_reads_that_do_not_exist_stop_the_run(self, tmp_path, capsys):
        path = tmp_path / "run.toml"
        path.write_text(MINIMAL)
        assert cli.main(["run", str(path), "--out", str(tmp_path / "out")]) == 2
        assert "2 file(s) not found" in capsys.readouterr().out and not (tmp_path / "out").exists()

    def test_a_folder_in_use_is_never_written(self, tmp_path, capsys):
        path = tmp_path / "run.toml"
        path.write_text(MINIMAL)
        assert cli.main(["run", str(path), "--out", str(tmp_path)]) == 2
        assert "not empty" in capsys.readouterr().err

    def test_queue_leaves_the_run_to_the_worker(self, tmp_path, monkeypatch, capsys):
        from core import run_queue

        monkeypatch.setenv("RUNS_DIR", str(tmp_path / "runs"))
        path = tmp_path / "run.toml"
        path.write_text(f'[run]\nproject = "From a file"\nmethod = "vsearch"\nstages = ["preprocess"]\n[[samples]]\nr1 = "{READS}/SYN18S_SPIKED_R1.fastq.gz"\nr2 = "{READS}/SYN18S_SPIKED_R2.fastq.gz"\n')
        assert cli.main(["run", str(path), "--dry-run"]) == 0 and not run_queue.runs()
        assert cli.main(["run", str(path), "--queue"]) == 0
        [row] = run_queue.runs()
        assert row["state"] == run_queue.QUEUED and Path(row["output_dir"]).parent == tmp_path / "runs/from_a_file"
        assert cli.main(["export", row["output_dir"]]) == 0
        assert 'project = "From a file"' in capsys.readouterr().out
        assert cli.main(["export", str(tmp_path)]) == 2


@pytest.mark.tools
def test_a_run_saved_from_the_interface_is_the_same_run_from_the_command(setup_page, monkeypatch, tmp_path):
    """The issue's own condition: same keys (inputs, settings, tools, code) and the same tables."""
    from core import run_queue
    from core.run_job import run
    from tests.conftest import PUBLIC_RUN_TOOLS, require_tools

    require_tools(*PUBLIC_RUN_TOOLS)
    references = tmp_path / "references"
    import shutil

    shutil.copytree(ROOT / "tests/data/public/references", references)
    environment = {
        "DB_SILVA_PATH": "silva_mini.fasta.gz", "DB_SILVA_RANKS_PATH": "tax_slv_ssu_mini.txt.gz", "DB_PR2_PATH": "pr2_mini_mothur.fasta.gz",
        "DB_PR2_TAX_PATH": "pr2_mini_mothur.tax.gz", "DB_TAXDUMP_PATH": "taxdump_mini",
    }
    for name, value in environment.items():
        monkeypatch.setenv(name, str(references / value))
    page = _press_run(
        setup_page, _public_samples(), monkeypatch, tmp_path, analysis_method="vsearch", primer_preset="18S_V4_TAReuk",
        db_sources=["silva", "pr2"], vsearch_id=0.98, phylo_mode="fasttree",
    )
    first = Path(page["run_config_data"]["output_dir"])
    run_queue.write_request(first, page)
    assert run(first) == 0
    saved, second = tmp_path / "saved.toml", tmp_path / "again"
    assert cli.main(["export", str(first), "-o", str(saved)]) == 0
    done = subprocess.run([sys.executable, "-m", "core.cli", "run", str(saved), "--out", str(second)], cwd=ROOT, capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "Starting Analysis stage" in done.stdout and "Finished: success" in done.stdout
    states = [json.loads((folder / "progress.json").read_text()) for folder in (first, second)]
    assert states[0]["stage_keys"] == states[1]["stage_keys"] and all("key" in key for key in states[0]["stage_keys"].values())
    assert states[1]["run_config"]["parameters"]["phylo"]["mode"] == "fasttree" and not (second / "phylo/otu/raxml").exists()

    def tables(folder):
        return {
            str(path.relative_to(folder)): path.read_bytes().replace(folder.name.encode(), b"RUN")
            for path in folder.rglob("*") if path.suffix in (".csv", ".tsv", ".fasta", ".nwk") and "log" not in path.name
        }

    mine, page_tables = tables(second), tables(first)
    assert len(mine) > 30 and mine == page_tables
