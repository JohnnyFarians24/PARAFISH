"""Plan 5.5: the exported files hold the run, and the programs they are for read them.

The R tests need phyloseq, which PARAFISH does not install: ``PARAFISH_TEST_RSCRIPT`` names an
Rscript that has it (the CI job ``formats``; tests/r/environment.yml).
"""

import copy
import csv
import io
import json
import os
import re
import shutil
import subprocess
import zipfile
from pathlib import Path

import pytest

from core.standard_export import export_files, rename_tips, write_exports

ROOT = Path(__file__).resolve().parent.parent
GOLDEN = ROOT / "golden" / "public_18s_otu"
RSCRIPT = os.environ.get("PARAFISH_TEST_RSCRIPT", "")


def make_run(folder: Path, matrix: str | None = None, samples: list | None = None, taxonomy: bool = True) -> dict:
    """A run folder made of the frozen 18S run (or of ``matrix``) and its record."""
    for name in ("analysis", "phylo", "taxonomy"):
        shutil.copytree(GOLDEN / name, folder, dirs_exist_ok=True)
    if not taxonomy:
        shutil.rmtree(folder / "databases")
    table, fasta, tree = folder / "analysis" / "otu_matrix.csv", folder / "analysis" / "pooled" / "otus.fasta", folder / "phylo" / "otu" / "raxml" / "raxml.raxml.support"
    if matrix is None:
        text = (folder / "phylo" / "otu" / "mafft" / "aligned.fasta").read_text(encoding="utf-8")
        fasta.write_text("\n".join(f"{line};size=9 READ:1:2" if line[:1] == ">" else line.replace("-", "").upper() for line in text.splitlines()) + "\n", encoding="utf-8")
    else:
        table.write_text(matrix, encoding="utf-8")
        features = [line.split(",")[0] for line in matrix.splitlines()[1:]]
        fasta.write_text("".join(f">{name};size=1\nACGTN\nACGT\n" for name in features), encoding="utf-8")
        tree.unlink()
    names = table.read_text(encoding="utf-8").splitlines()[0].split(",")[1:]
    return {
        "run_id": folder.name,
        "preprocess_record": {"next_samples": samples or [{"internal_id": name, "marker": "18S", "sample_type": "sample"} for name in names]},
        "analysis_record": {"status": "success", "outputs": {"feature_sets": [{"key": "otu", "fasta": str(fasta), "matrix": str(table)}]}},
        "phylo_record": {"status": "success", "outputs": {"phylo_by_set": {"otu": {"success": True, "files": {"tree_nwk": str(tree)}}}}},
    }


def matrix_of(path: Path):
    rows = list(csv.reader(path.open(encoding="utf-8")))
    return rows[0][1:], {row[0]: [int(float(cell)) for cell in row[1:]] for row in rows[1:]}


def tsv(path: Path) -> list:
    return [line.split("\t") for line in path.read_text(encoding="utf-8").splitlines()]


@pytest.fixture
def exported(tmp_path):
    run = tmp_path / "run"
    state = make_run(run)
    write_exports(run, state)
    return run / "export" / "otu", run, state


# ── what is in the files ─────────────────────────────────────────────────

def test_every_file_names_the_same_features_and_samples(exported):
    folder, run, _ = exported
    samples, counts = matrix_of(run / "analysis" / "otu_matrix.csv")
    biom = json.loads((folder / "table.biom").read_text(encoding="utf-8"))
    assert [row["id"] for row in biom["rows"]] == list(counts) and [column["id"] for column in biom["columns"]] == samples
    assert biom["shape"] == [len(counts), len(samples)]
    assert {(row, column): value for row, column, value in biom["data"]} == {
        (row, column): value for row, values in enumerate(counts.values()) for column, value in enumerate(values) if value
    }
    assert [row[0] for row in tsv(folder / "taxonomy.tsv")[1:]] == list(counts)
    assert [row[0] for row in tsv(folder / "sample_metadata.tsv")[1:]] == samples
    assert re.findall(r"^>(.*)$", (folder / "sequences.fasta").read_text(encoding="utf-8"), re.MULTILINE) == list(counts)
    assert set(re.findall(r"[(,]([^(),:]+):", (folder / "tree.nwk").read_text(encoding="utf-8"))) == set(counts)


def test_the_counts_and_the_taxonomy_are_the_ones_of_the_frozen_export(exported):
    folder, *_ = exported
    frozen = GOLDEN / "export" / "databases" / "otu" / "phyloseq"
    assert tsv(folder / "taxonomy.tsv") == tsv(frozen / "tax_table.tsv")


def test_the_sample_data_goes_in_the_biom_table_too(tmp_path):
    run = tmp_path / "run"
    samples = [
        {"internal_id": "syn18s_blank_01", "is_control": True, "sample_type": "extraction_blank", "marker": "18S", "metadata": {}},
        {"internal_id": "syn18s_spiked_02", "group": "infected", "sample_type": "sample", "host": "Gadus morhua", "marker": "18S",
         "metadata": {"site": "Rio\tMinho\n", "tissue": "gill", "Depth (m)": 4, "empty": "", "reads": "999"}},
    ]
    write_exports(run, make_run(run, samples=samples))
    header, blank, fish = tsv(run / "export" / "otu" / "sample_metadata.tsv")
    assert header == ["sample_id", "group", "sample_type", "is_control", "host", "marker", "reads", "tissue", "site", "Depth (m)"]
    assert blank[1:4] == ["ungrouped", "extraction_blank", "yes"] and blank[-3:] == ["", "", ""]
    assert fish[1:6] == ["infected", "sample", "no", "Gadus morhua", "18S"] and fish[-3:] == ["gill", "Rio Minho", "4"]
    assert fish[6] != "999"  # the reads counted, not a field of the sheet with that name
    biom = json.loads((run / "export" / "otu" / "table.biom").read_text(encoding="utf-8"))
    assert biom["columns"][1]["metadata"]["host"] == "Gadus morhua" and biom["columns"][0]["metadata"]["sample_type"] == "extraction_blank"


def test_a_run_without_taxonomy_or_tree_is_still_exported(tmp_path):
    run = tmp_path / "run"
    state = make_run(run, taxonomy=False)
    del state["phylo_record"]
    names = {path.name for path in write_exports(run, state)}
    assert names == {"table.biom", "taxonomy.tsv", "sample_metadata.tsv", "sequences.fasta", "load_phyloseq.R"}
    assert {tuple(row[1:]) for row in tsv(run / "export" / "otu" / "taxonomy.tsv")[1:]} == {("",) * 7}
    assert write_exports(tmp_path / "nothing", {}) == []


def test_tips_get_the_name_of_their_feature():
    tree = "((ASV1:0.1,_R_OTU2:0.2)100:0.3,JOTU3:1e-06,(OTU4,OTU5)87)[x];"
    assert rename_tips(tree, {"ASV1": "seq_one"}) == "((seq_one:0.1,OTU2:0.2)100:0.3,JOTU3:1e-06,(OTU4,OTU5)87)[x];"


def test_a_record_that_points_outside_the_run_exports_nothing_from_there(tmp_path):
    run = tmp_path / "run"
    state = make_run(run)
    secret = tmp_path / "secret.csv"
    shutil.copy(run / "analysis" / "otu_matrix.csv", secret)
    outside = copy.deepcopy(state)
    outside["analysis_record"]["outputs"]["feature_sets"][0]["matrix"] = str(secret)
    assert write_exports(run, outside) == []
    outside = copy.deepcopy(state)
    outside["analysis_record"]["outputs"]["feature_sets"][0]["key"] = "../../escaped"
    assert write_exports(run, outside) == [] and not (tmp_path / "escaped").exists()


def test_an_older_run_is_exported_when_asked_and_not_changed(tmp_path):
    run = tmp_path / "run"
    state = make_run(run)
    files = export_files(run, state)
    assert "export/otu/table.biom" in files and not (run / "export").exists()
    write_exports(run, state)
    (run / "export" / "otu" / "taxonomy.tsv").write_text("mine\n", encoding="utf-8")
    assert export_files(run, state)["export/otu/taxonomy.tsv"] == b"mine\n"


def test_the_zip_of_the_run_has_them(exported):
    from core.export import run_zip

    _, run, state = exported
    names = zipfile.ZipFile(run_zip(run, state)).namelist()
    assert {f"run/export/otu/{name}" for name in ("table.biom", "sequences.fasta", "tree.nwk", "load_phyloseq.R")} <= set(names)


def test_python_reads_the_biom_table(exported):
    biom = pytest.importorskip("biom")
    folder, run, _ = exported
    samples, counts = matrix_of(run / "analysis" / "otu_matrix.csv")
    table = biom.load_table(str(folder / "table.biom"))
    assert table.shape == (len(counts), len(samples))
    assert table.metadata("OTU1", axis="observation")["taxonomy"][0].startswith("k__")
    assert table.metadata(samples[0], axis="sample")["marker"] == "18S"


@pytest.mark.tools
@pytest.mark.parametrize("name", ["18s_otu", "18s_asv", "coi_otu"])
def test_a_run_writes_them_at_the_end(name):
    from conftest import public_run

    run = Path(public_run(name))
    key = name.split("_")[1]
    names = {path.name for path in (run / "export" / key).iterdir()}
    assert {"table.biom", "sample_metadata.tsv", "sequences.fasta", "load_phyloseq.R"} <= names
    assert ("tree.nwk" in names) == (run / "phylo" / key / "mafft" / "aligned.fasta").is_file()


# ── R ────────────────────────────────────────────────────────────────────

in_r = pytest.mark.skipif(not RSCRIPT, reason="PARAFISH_TEST_RSCRIPT is not set (an Rscript with phyloseq)")

CHECK = r"""
source("load_phyloseq.R")
b <- biomformat::read_biom("table.biom")
out <- function(name, value) cat("@", name, "=", paste(value, collapse = "|"), "\n", sep = "")
out("biom", c(biomformat::nrow(b), biomformat::ncol(b)))
out("ntaxa", ntaxa(ps)); out("nsamples", nsamples(ps)); out("reads", sum(otu_table(ps)))
out("taxa", sort(taxa_names(ps))); out("samples", sample_names(ps)); out("sums", as.integer(sample_sums(ps)))
out("tree", !is.null(phy_tree(ps, errorIfNULL = FALSE)))
out("sequences", sum(Biostrings::width(refseq(ps)) > 0))
out("species", sum(!is.na(tax_table(ps)[, "Species"])))
out("variables", sample_variables(ps)); out("readclass", class(sample_data(ps)$reads))
"""


def in_phyloseq(folder: Path) -> dict:
    done = subprocess.run([RSCRIPT, "--vanilla", "-e", CHECK], cwd=folder, capture_output=True, text=True, timeout=110)
    assert done.returncode == 0, done.stderr[-2000:]
    found = dict(re.findall(r"^@(\w+)=(.*)$", done.stdout, re.MULTILINE))
    found["message"] = done.stderr
    return found


@in_r
def test_r_finds_every_feature_and_sample(exported):
    folder, run, _ = exported
    samples, counts = matrix_of(run / "analysis" / "otu_matrix.csv")
    found = in_phyloseq(folder)
    assert found["biom"] == f"{len(counts)}|{len(samples)}"
    assert (found["ntaxa"], found["nsamples"]) == (str(len(counts)), str(len(samples)))
    assert found["taxa"].split("|") == sorted(counts) and found["samples"].split("|") == samples
    assert found["sums"].split("|") == [str(sum(values[index] for values in counts.values())) for index in range(len(samples))]
    assert found["tree"] == "TRUE" and found["sequences"] == str(len(counts))
    species = [row[7] for row in tsv(folder / "taxonomy.tsv")[1:]]
    assert found["species"] == str(sum(1 for name in species if name))
    assert found["readclass"] == "integer"


@in_r
@pytest.mark.parametrize("matrix, shape", [("#OTU ID,S-1\nOTU1,5\nOTU2,0\n", "2|1"), ("#OTU ID,1a,2 b\nOTU1,5,7\n", "1|2")], ids=["one sample", "one feature"])
def test_r_loads_the_smallest_runs(tmp_path, matrix, shape):
    run = tmp_path / "run"
    samples = [{"internal_id": name, "metadata": {"site": "Pedro's #1"}} for name in matrix.splitlines()[0].split(",")[1:]]
    write_exports(run, make_run(run, matrix=matrix, samples=samples, taxonomy=False))
    found = in_phyloseq(run / "export" / "otu")
    assert found["biom"] == shape and f"{found['ntaxa']}|{found['nsamples']}" == shape
    assert found["samples"].split("|") == matrix.splitlines()[0].split(",")[1:] and "site" in found["variables"].split("|")


@in_r
def test_r_keeps_the_features_a_tree_does_not_have(exported):
    """phyloseq would drop them in silence."""
    folder, run, _ = exported
    _, counts = matrix_of(run / "analysis" / "otu_matrix.csv")
    (folder / "tree.nwk").write_text("(OTU1:0.1,OTU2:0.2,OTU3:0.1);\n", encoding="utf-8")
    found = in_phyloseq(folder)
    assert found["ntaxa"] == str(len(counts)) and found["tree"] == "FALSE" and "features are not in the tree" in found["message"]


def test_the_download_of_the_results_page(exported, monkeypatch):
    import base64

    import dash

    from ui import callbacks_results_summary as page

    _, run, state = exported
    app = dash.Dash(__name__)
    page.register_callbacks(app)
    callback = next(entry["callback"].__wrapped__ for key, entry in app.callback_map.items() if "results-download-formats" in key)
    monkeypatch.setattr(page, "_state", lambda *_: (run, state))
    data, message = callback(1, {}, {})
    names = zipfile.ZipFile(io.BytesIO(base64.b64decode(data["content"]))).namelist()
    assert data["filename"] == "run_export.zip" and "run_export/otu/table.biom" in names and message == ""
    monkeypatch.setattr(page, "_state", lambda *_: (run, {}))
    assert "Analysis stage did not finish" in callback(1, {}, {})[1]
