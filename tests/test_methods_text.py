"""Plan 5.4: the methods text says what the record says, for every tool and every parameter."""

import copy
import json
import re
import zipfile
from pathlib import Path

import pytest

from core.citations import PRESET_WORKS, WORKS, bibtex, in_text, reference
from core.methods_text import describe_run

# No two settings share a value, so a number in the text can only have come from its own.
STATE = {
    "run_id": "r1",
    "stages": {"QC": "success", "Preprocess": "success", "Analysis": "success", "Databases": "success", "Phylo": "success"},
    "run_config": {
        "db_sources": ["silva", "pr2", "ncbi", "bold", "pkg:midori2-coi"],
        "markers": ["COI"],
        "primers": {"fwd": "GGWACWGGWTGAACWGTWTAYCCYCC", "rev": "TANACYTCNGGRTGNCCRAARAAYCA"},
        "parafish_version": "9.8.7",
        "parafish_commit": "abcdef0123456789abcdef0123456789abcdef01",
        "parameters": {
            "cutadapt": {"discard_untrimmed": True},
            "trimmomatic": {"leading": 11, "trailing": 12, "window_size": 13, "window_quality": 14, "minlen": 15, "adapters": "TruSeq3-PE.fa", "illuminaclip": "2:31:16"},
            "pear": {"merger": "vsearch", "min_overlap": 17, "max_diffs": 18, "min_length": 119, "max_length": 520, "p_value": 0.021},
            "vsearch": {
                "fastq_maxee": 2.2, "fastq_minlen": 123, "min_unique_size": 24, "id": 0.925, "primer_preset": "COI_Leray", "primer_fwd": "",
                "identity_floor": {"species": 98.6, "genus": 94.7, "family": 88.8}, "detection_min_reads": 29,
                "detection_min_relative_abundance": 0.0033, "contaminant_threshold": 0.34,
            },
            "dada2": {"input": "trimmed", "maxEE_F": 3.5, "maxEE_R": 3.6, "truncQ": 37, "truncLen_F": 238, "truncLen_R": 139, "seed": 40, "pool": "pseudo"},
            "databases": {
                "marker": "COI", "sintax_cutoff": 0.41, "sintax_randseed": 43, "consensus_method": "lca",
                "ncbi": {"mode": "remote", "task": "megablast", "word_size": 44, "evalue": 1e-45, "max_target_seqs": 46, "perc_identity": 47.5, "qcov_hsp_perc": 48.5},
                "bold": {"db": 5, "mode": 6, "thresholds": [97.1, 95.2, 90.3, 85.4]},
                "reference_packages": {"task": "dc-megablast", "min_query_coverage": 51, "evalue": "1e-52"},
            },
            "phylo": {
                "mode": "hybrid", "mafft": {"mode": "auto"},
                "tree": {"model": "TN93+I", "bs_metric": "tbe", "bs_trees": 153, "seed": 54, "fasttree_gtr": True, "fasttree_gamma": True},
            },
        },
        "tool_versions": {
            "vsearch": "61.1", "blastn": "62.2+", "fastqc": "63.3", "mafft": "64.4", "FastTree": "65.5", "RAxML-NG": "66.6", "Rscript": "67.7",
            "PEAR": "68.8", "cutadapt": "69.9", "Trimmomatic": "70.7", "DADA2": "71.8", "boldigger3": "72.9",
        },
        "references": [
            {"source": "silva", "file": "SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"},
            {"source": "pr2", "file": "pr2_version_5.1.1_SSU_mothur.fasta.gz"},
            {"source": "taxdump", "file": "names.dmp", "mtime": "2026-11-05T10:00:00Z"},
            {"source": "pkg:MIDORI2-COI", "file": "/x/sequences.fasta.gz", "snapshot": "MIDORI2-COI GB273 · 2026-09-09 · MIDORI2 · licence: CC BY 4.0"},
        ],
    },
    "qc_record": {"status": "success", "outputs": {"S1": {"success": True}}},
    "preprocess_record": {
        "status": "success",
        "outputs": {
            "S1": {
                "cutadapt": {"success": True, "metrics": {"primers_removed": 1.0}},
                "trimmomatic": {"success": True, "metrics": {"trimmed_reads": 5.0}},
                "pear": {"success": True, "metrics": {"merger": "vsearch"}},
            },
        },
        "next_samples": [
            {"internal_id": "S1", "mode": "PE", "sample_type": "sample", "host": "Gadus morhua"},
            {"internal_id": "S2", "mode": "PE", "sample_type": "sample"},
            {"internal_id": "B1", "mode": "PE", "sample_type": "negative_control", "is_control": True},
        ],
    },
    "analysis_record": {
        "status": "success",
        "outputs": {
            "vsearch_pool": {"success": True, "metrics": {"joined_features": 2.0}},
            "dada2": {"success": True, "metrics": {}, "error_message": None},
            "dropped_samples": [],
        },
    },
    "db_record": {"status": "success", "updated_at": "2026-12-01T10:00:00+00:00", "outputs": {"taxonomy_by_set": {"otu": {"success": True}, "asv": {"success": True}}}},
    "phylo_record": {"status": "success", "outputs": {"phylo_by_set": {"otu": {"success": True, "files": {"best_tree": "x"}}}}},
}
SOURCES = ("SILVA", "PR2", "NCBI", "BOLD", "MIDORI2-COI")
# Numbers of the sentences themselves: the N spacer and the samples counted.
OWN_NUMBERS = {"10", "2", "1", "5"}


def write_run(folder: Path, status: dict | None = None, sources=SOURCES) -> Path:
    for name in ("otu", "asv"):
        base = folder / "databases" / name
        (base / "metrics").mkdir(parents=True, exist_ok=True)
        rows = [f"{source},{(status or {}).get(source, 'ok')},details of {source}" for source in sources]
        (base / "source_status.csv").write_text("source,status,detail\n" + "\n".join(rows) + "\n", encoding="utf-8")
        (base / "spine_map.csv").write_text("x\n", encoding="utf-8")
        for table in ("detections", "contaminants", "host_features"):
            (base / "metrics" / f"{table}.csv").write_text("x\n", encoding="utf-8")
    return folder


@pytest.fixture
def run(tmp_path):
    return write_run(tmp_path / "r1")


def changed(path: str, value, state=STATE) -> dict:
    state = copy.deepcopy(state)
    target = state
    *parents, last = path.split("/")
    for part in parents:
        target = target[part]
    if value is None:
        target.pop(last)
    else:
        target[last] = value
    return state


def leaves(tree, path=()):
    if isinstance(tree, dict):
        for key, value in tree.items():
            yield from leaves(value, (*path, key))
    else:
        yield path, tree


def without_citations(methods) -> str:
    text = methods.text
    for key in methods.works:
        text = text.replace(in_text(key), "")
    return text


# ── the text and the record ──────────────────────────────────────────────

def test_every_number_in_the_text_is_in_the_record(run):
    methods = describe_run(STATE, run)
    text = without_citations(methods)
    recorded = set(OWN_NUMBERS)
    for _, value in methods.values:
        for item in value if isinstance(value, list) else [value]:
            recorded.update(re.findall(r"\d+(?:\.\d+)*(?:e-\d+)?", str(item)))
            if isinstance(item, float):
                recorded |= {f"{item:g}", f"{item * 100:g}"}
    for name in ("BOLDigger3", "DADA2", "PR2", "MIDORI2"):
        text = text.replace(name, "")
    shown = re.findall(r"(?<![A-Za-z0-9.])v?(\d+(?:\.\d+)*(?:e-\d+)?)", text)
    assert len(shown) > 60
    assert [number for number in shown if number not in recorded] == []


# PEAR's p-value belongs to the merger that did not run; which one ran is taken from the merging itself, not from what was asked.
NOT_SHOWN = {("pear", "p_value"), ("pear", "merger")}


@pytest.mark.parametrize("path", [path for path, _ in leaves(STATE["run_config"]["parameters"])], ids="/".join)
def test_a_parameter_that_changes_in_the_record_changes_in_the_text(run, path):
    before = describe_run(STATE, run).text
    value = STATE["run_config"]["parameters"]
    for part in path:
        value = value[part]
    others = {
        "merger": "pear", "consensus_method": "strict", "input": "primer_trimmed", "pool": "false", "marker": "18S", "primer_preset": "COI_Leray_LoboR1",
        "primer_fwd": "ACGT", "bs_metric": "fbp",
    }
    if path[-1] == "mode" and path[0] == "phylo":
        other = "accurate" if "mafft" in path else "raxml"
    elif path == ("databases", "ncbi", "mode"):
        other = "local"
    elif path[-1] in others:
        other = others[path[-1]]
    elif isinstance(value, bool):
        other = not value
    elif isinstance(value, list):
        other = [77.7]
    else:
        other = "changed" if isinstance(value, str) else value + 100 if isinstance(value, int) else value / 2
    after = describe_run(changed("/".join(("run_config", "parameters", *path)), other), run).text
    assert (after == before) == (path in NOT_SHOWN)


def test_every_version_in_the_text_is_the_recorded_one(run):
    methods = describe_run(STATE, run)
    versions = STATE["run_config"]["tool_versions"]
    names = {"blastn": "BLAST+", "vsearch": "VSEARCH", "fastqc": "FastQC", "mafft": "MAFFT", "Rscript": "R", "boldigger3": "BOLDigger3"}
    for tool, version in versions.items():
        assert (f"{names.get(tool, tool)} v{version}" in methods.text) == (tool != "PEAR"), tool  # VSEARCH merged
    assert "PARAFISH v9.8.7 (Faria, 2026; commit abcdef0123)" in methods.text


def test_a_value_that_was_not_recorded_is_said_to_be_missing(run):
    methods = describe_run(changed("run_config/parameters/dada2/truncQ", None), run)
    assert "quality [not recorded]" in methods.text
    assert any("dada2.truncQ" in note for note in methods.notes)
    methods = describe_run(changed("run_config/tool_versions/DADA2", "unresolved"), run)
    assert "DADA2 (Callahan" in methods.text and "The version of DADA2 was not recorded." in methods.notes


def test_a_run_without_settings_gets_no_invented_text(run):
    methods = describe_run({"run_id": "old", "run_config": {"db_sources": ["silva"]}}, run)
    assert methods.text == "" and "did not record its settings" in methods.notes[0]
    assert describe_run({}, None).text == ""


# ── only what ran ────────────────────────────────────────────────────────

def test_a_reference_that_failed_is_not_in_the_text_and_is_in_the_notes(tmp_path):
    methods = describe_run(STATE, write_run(tmp_path, {"SILVA": "skipped", "BOLD": "failed"}))
    assert "SILVA" not in methods.text and "BOLD" not in methods.text and "PR2 5.1.1" in methods.text
    assert "The names from the 3 references" in methods.text
    assert any(note.startswith("SILVA was asked for but is not in the text for the OTUs and ASVs: skipped") for note in methods.notes)
    assert {"quast2013", "ratnasingham2007", "buchner2020"}.isdisjoint(methods.works)


def test_a_stage_that_did_not_run_is_not_in_the_text(run):
    state = copy.deepcopy(STATE)
    state["stages"].update(QC="skipped", Phylo="failed")
    state["qc_record"] = state["phylo_record"] = {"status": "skipped", "outputs": {}}
    methods = describe_run(state, run)
    assert "FastQC" not in methods.text and "MAFFT" not in methods.text
    assert "These stages did not finish and are not in the text: Phylo." in methods.notes


def test_steps_whose_reads_nobody_used_are_not_described(run):
    """DADA2 alone starts from the reads with only the primers removed: the trimmed and merged ones are only measured."""
    state = changed("run_config/parameters/dada2/input", "primer_trimmed")
    del state["analysis_record"]["outputs"]["vsearch_pool"]
    text = describe_run(state, run).text
    assert "Trimmomatic" not in text and "merged with VSEARCH" not in text
    assert "from the reads with only the primers removed" in text and "OTU" not in text.split("ASVs")[0]


def test_single_end_reads(run):
    state = copy.deepcopy(STATE)
    for sample in state["preprocess_record"]["next_samples"]:
        sample["mode"] = "SE"
    del state["preprocess_record"]["outputs"]["S1"]["pear"]
    text = describe_run(state, run).text
    assert "The single-end COI reads" in text and "pairs" not in text.replace("Pairs that", "")
    assert "Trimmomatic" in text
    for folder in ("pooled", "dada2"):
        (run / "analysis" / folder).mkdir(parents=True)
        (run / "analysis" / folder / "single_end_length.json").write_text(json.dumps({"length": 227, "reason": "common"}), encoding="utf-8")
    state["run_config"]["parameters"]["dada2"]["input"] = "primer_trimmed"
    text = describe_run(state, run).text
    assert "Reads were cut to 227 bases without quality trimming" in text and "cut to 227 bases, chosen from their qualities" in text
    assert "Trimmomatic" not in text


def test_the_truncation_dada2_chose_is_the_one_in_the_text(run):
    (run / "analysis" / "dada2").mkdir(parents=True)
    (run / "analysis" / "dada2" / "trunc_lengths.json").write_text(json.dumps({"truncLen_F": 251, "truncLen_R": 187}), encoding="utf-8")
    state = changed("run_config/parameters/dada2/truncLen_F", 0)
    state["run_config"]["parameters"]["dada2"]["truncLen_R"] = 0
    assert "cut to 251 (forward) and 187 (reverse) bases, chosen from their qualities" in describe_run(state, run).text


def test_a_tree_that_changed_method_and_few_bootstraps_are_noted(run):
    state = changed("run_config/parameters/phylo/tree/bs_trees", 20)
    state["phylo_record"]["outputs"]["phylo_by_set"]["asv"] = {
        "success": True, "files": {"tree_nwk": "y"}, "metrics": {"switched_to_fasttree": 1.0}, "error_message": "1200 features is more than 1000",
    }
    methods = describe_run(state, run)
    assert "tree of the ASVs was inferred with FastTree" in methods.text and "tree of the OTUs was inferred with RAxML-NG" in methods.text
    assert any("1200 features" in note for note in methods.notes) and any("from 20 bootstrap trees" in note for note in methods.notes)


def test_what_the_ncbi_search_wrote_about_itself_is_used(run):
    folder = run / "databases" / "otu" / "ncbi"
    folder.mkdir()
    (folder / "ncbi_search.json").write_text(json.dumps({"route": "urlapi", "database": "core_nt", "searched_at": "2026-12-24T09:00:00+00:00"}), encoding="utf-8")
    methods = describe_run(STATE, run)
    assert "the NCBI database core_nt (Sayers" in methods.text and "on the NCBI servers" in methods.text
    assert any("NCBI was searched on its servers on 2026-12-24" in note for note in methods.notes)
    (folder / "ncbi_search.json").write_text(json.dumps({"route": "local", "title": "Nucleotide collection", "date": "Dec 1, 2026"}), encoding="utf-8")
    text = describe_run(STATE, run).text
    assert "the local NCBI database Nucleotide collection (Sayers et al., 2022; Dec 1, 2026)" in text and "servers" not in text


# ── citations ────────────────────────────────────────────────────────────

def test_every_work_in_the_text_is_in_both_lists_and_the_other_way_round(run):
    methods = describe_run(STATE, run)
    for key in WORKS:
        cited = in_text(key) in methods.text
        assert cited == (f"{{{key}," in methods.bib) == (WORKS[key].link in methods.markdown.split("## References")[1]), key


@pytest.mark.parametrize("key", WORKS)
def test_a_work_has_what_a_citation_needs(key):
    work = WORKS[key]
    assert work.authors and work.title and work.link.startswith("https://")
    if work.kind == "article":
        assert work.year and work.journal and work.pages and re.fullmatch(r"10\.\d{4,}/\S+", work.doi)
    entry = bibtex([key], {key: "1.2"})
    assert entry.startswith(f"@{work.kind}{{{key},\n") and entry.endswith("}\n") and entry.count("{") == entry.count("}")
    assert ("Version 1.2" in entry) == ("version 1.2" in reference(key, "1.2")) == (work.kind == "misc")


def test_the_primer_articles_belong_to_presets_that_exist():
    from analysis.vsearch_runner import PRIMER_PRESETS

    assert set(PRESET_WORKS) <= set(PRIMER_PRESETS)
    assert {key for keys in PRESET_WORKS.values() for key in keys} <= set(WORKS)


def test_two_authors_and_many_authors():
    assert in_text("katoh2013") == "Katoh and Standley, 2013" and in_text("r_core") == "R Core Team"
    assert "Bittner L, et al. (2013)." in reference("guillou2013")
    assert "de Vargas, C." in bibtex(["guillou2013"])
    assert "Christen, R." in bibtex(["guillou2013"]) and "{R Core Team}" in bibtex(["r_core"])


# ── where it goes ────────────────────────────────────────────────────────

def test_the_zip_has_the_text_and_the_citations(run):
    from core.export import run_zip

    archive = zipfile.ZipFile(run_zip(run, STATE))
    assert archive.read("r1/methods.md").decode() == describe_run(STATE, run).markdown
    assert archive.read("r1/references.bib").decode() == describe_run(STATE, run).bib
    assert "version: 9.8.7" in archive.read("r1/PROVENANCE.txt").decode()


def test_a_text_that_cannot_be_written_does_not_lose_the_results(run, monkeypatch):
    from core import methods_text
    from core.export import run_zip

    monkeypatch.setattr(methods_text, "describe_run", lambda *_: 1 / 0)
    names = zipfile.ZipFile(run_zip(run, STATE)).namelist()
    assert "r1/methods.md" in names and "r1/PROVENANCE.txt" in names


def test_the_command_writes_both_files_and_keeps_a_text_edited_by_hand(run, tmp_path, capsys):
    from core.cli import main

    (run / "progress.json").write_text(json.dumps(STATE), encoding="utf-8")
    assert main(["methods", str(run)]) == 0
    assert (run / "methods.md").read_text(encoding="utf-8") == describe_run(STATE, run).markdown
    assert main(["methods", str(run)]) == 0  # the same again
    (run / "methods.md").write_text("mine", encoding="utf-8")
    assert main(["methods", str(run)]) != 0
    assert (run / "methods.md").read_text(encoding="utf-8") == "mine"
    assert main(["methods", str(run), "-o", str(tmp_path / "paper")]) == 0
    assert (tmp_path / "paper" / "references.bib").is_file()
    assert main(["methods", str(tmp_path / "paper")]) != 0  # not a run
    capsys.readouterr()


# ── a run made here ──────────────────────────────────────────────────────

@pytest.mark.tools
@pytest.mark.parametrize("name", ["18s_otu", "18s_asv", "coi_otu"])
def test_a_real_run_records_all_the_text_needs(name):
    from conftest import public_run

    folder = Path(public_run(name))
    state = json.loads((folder / "progress.json").read_text(encoding="utf-8"))
    methods = describe_run(state, folder)
    assert methods.text and "[not recorded]" not in methods.markdown
    assert [note for note in methods.notes if "not recorded" in note] == []
    parameters = state["run_config"]["parameters"]
    if name != "18s_asv":
        assert f"at {parameters['vsearch']['id'] * 100:g}% identity" in methods.text
    for tool, version in state["run_config"]["tool_versions"].items():
        if re.search(rf"\b{re.escape(tool)} v", methods.text, re.IGNORECASE):
            assert re.search(rf"\b{re.escape(tool)} v{re.escape(version)} ", methods.text, re.IGNORECASE), tool
