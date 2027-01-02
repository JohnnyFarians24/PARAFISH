"""Plan 2.7: 12S and 16S of fish, fragments shorter than the reads, and reads of one side only."""

from __future__ import annotations

import csv
import gzip
import inspect
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest

from analysis.single_end import choose_end, choose_length, whole_fragment_share
from analysis.vsearch_runner import PRESET_FRAGMENTS, PRESET_MARKER, PRIMER_PRESETS, preset_lengths
from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths
from core.run_file import RunFileError, parse
from databases.reference_filter import reverse_complement
from preprocess.cutadapt_runner import run_cutadapt
from preprocess.primer_check import IUPAC, run_problems

ROOT = Path(__file__).resolve().parents[1]
FISH = ROOT / "tests/data/public/references/mito_fish_mini"  # RefSeq, public domain
READS = ROOT / "tests/data/public/reads"
ADAPTERS = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAG"


def _fasta(path) -> dict:
    records, name = {}, ""
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        else:
            records[name] += line
    return records


def _species(key="id", value="species") -> dict:
    with (FISH / "taxonomy.tsv").open() as handle:
        return {row[key]: row[value] for row in csv.DictReader(handle, delimiter="\t")}


def _find(sequence: str, primer: str, budget: int) -> int:
    sites = range(len(sequence) - len(primer) + 1)
    best = min(sites, key=lambda at: sum(base not in IUPAC[code] for base, code in zip(sequence[at:], primer)))
    return best if sum(base not in IUPAC[code] for base, code in zip(sequence[best:], primer)) <= budget else -1


def _fragments(preset: str) -> dict:
    """``{species: fragment without its primers}``, by the primers themselves."""
    forward, reverse = PRIMER_PRESETS[preset]
    found, species = {}, _species()
    for name, sequence in _fasta(FISH / f"{PRESET_MARKER[preset]}.fasta").items():
        start, end = _find(sequence, forward, 4), _find(sequence, reverse_complement(reverse), 5)
        if 0 <= start < end:
            found[species[name]] = sequence[start + len(forward):end]
    return found


def _write_reads(folder: Path, preset: str, fragments: dict, copies: int = 60, length: int = 250, mixed: tuple = ()) -> dict:
    """Pairs as a sequencer gives them: a spacer, the primer, the fragment, the other primer and the adapter.

    ``mixed``: two fragments, for bad pairs whose reads are of one and of the other.
    """
    rng = random.Random(7)
    forward, reverse = PRIMER_PRESETS[preset]
    folder.mkdir(parents=True, exist_ok=True)
    paths = {side: folder / f"fish_{preset[:3]}_{side}.fastq.gz" for side in ("R1", "R2")}
    lines = {"R1": [], "R2": []}
    pairs = [(fragment, fragment) for fragment in fragments.values()] + ([mixed] if mixed else [])
    for number, pair in enumerate(pair for pair in pairs for _ in range(copies)):
        ends = "".join(rng.choice(IUPAC[code]) for code in forward), reverse_complement("".join(rng.choice(IUPAC[code]) for code in reverse))
        first, second = (ends[0] + fragment + ends[1] for fragment in pair)
        for side, strand, adapter in (("R1", first, ADAPTERS[0]), ("R2", reverse_complement(second), ADAPTERS[1])):
            read = ("ACG"[: rng.randrange(4)] + strand + adapter + "G" * length)[:length]
            read = "".join(rng.choice("ACGT") if rng.random() < 0.002 else base for base in read)
            lines[side].append(f"@r{number}\n{read}\n+\n{''.join('F' if rng.random() < 0.98 else ':' for _ in read)}\n")
    for side, path in paths.items():
        with gzip.open(path, "wt") as handle:
            handle.writelines(lines[side])
    return paths


def _config(tmp_path, paths: dict, preset="", mode="PE", marker=Marker.MT_12S, **vsearch) -> RunConfig:
    sample = Sample(
        internal_id="fish", display_label="fish", paths=SamplePaths(r1=paths.get("R1"), r2=paths.get("R2") if mode == "PE" else None),
        mode=AnalysisMode(mode), marker=marker,
    )
    config = RunConfig(run_id="t", samples=[sample], branch=AnalysisBranch.VSEARCH, output_dir=tmp_path / "out")
    config.vsearch_params.update({"primer_preset": preset, **vsearch})
    return config


# ── markers and primers ────────────────────────────────────────────────────

class TestMarkersAndPrimers:
    def test_the_names_of_the_files_say_12s(self):
        from analysis.sample_parsing import parse_fastq_name

        names = ("G12_12S_R1.fastq.gz", "G12_MiFish_R1.fastq.gz", "G12_16S_R1.fastq.gz", "G12_18S_R1.fastq.gz")
        assert [parse_fastq_name(name).marker for name in names] == ["12S", "12S", "16S", "18S"]
        assert [Marker(name).value for name in ("12S", "16S")] == ["12S", "16S"]

    @pytest.mark.parametrize("preset", PRESET_FRAGMENTS)
    def test_each_pair_takes_real_fish_and_its_lengths_fit(self, preset):
        fragments = _fragments(preset)
        shortest, longest = preset_lengths(preset)
        assert len(fragments) >= 9 and "Gadus morhua" in fragments
        assert all(shortest < len(fragment) < longest for fragment in fragments.values())
        assert all(abs(len(fragment) - PRESET_FRAGMENTS[preset][1]) < 25 for fragment in fragments.values())

    def test_mifish_takes_a_shark_too(self):
        assert "Scyliorhinus canicula" in _fragments("12S_MiFish_UE")

    def test_the_other_pairs_keep_the_usual_lengths(self):
        assert {preset_lengths(name) for name in PRIMER_PRESETS if name not in PRESET_FRAGMENTS} == {(200, 500)} == {preset_lengths(None)}

    def test_there_is_no_automatic_pair_for_12s(self, tmp_path):
        [problem] = run_problems(_config(tmp_path, _write_reads(tmp_path, "12S_MiFish_UE", {"x": "ACGT" * 42}, 5), "auto"))
        assert "12S run and no primers are set" in problem

    def test_names_without_a_marker_ask_for_the_primers_in_plain_words(self, tmp_path):
        [problem] = run_problems(_config(tmp_path, _write_reads(tmp_path, "12S_MiFish_UE", {"x": "ACGT" * 42}, 5), "auto", marker=Marker.OTHER))
        assert "names of the files do not say which marker" in problem and "OTHER" not in problem and "PCR primers" in problem


# ── lengths ────────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def lengths_callback():
    from app import create_app

    entry = next(item for item in create_app().callback_map.values() if [i["id"] for i in item["inputs"]] == ["setup-primer-preset"] and len(item["state"]) == 3)
    return inspect.unwrap(entry["callback"])


class TestLengths:
    def test_choosing_the_pair_in_setup_sets_them(self, lengths_callback):
        assert lengths_callback("12S_MiFish_UE", 200, 500, 200)[:3] == (120, 300, 120)
        assert "about 170 bases" in lengths_callback("12S_MiFish_UE", 200, 500, 200)[3]
        assert lengths_callback("COI_Leray", 120, 300, 120)[:3] == (200, 500, 200)  # and back
        assert lengths_callback("COI_Leray", 200, 500, 200) == (200, 500, 200, "")

    def test_what_was_typed_is_kept(self, lengths_callback):
        from dash import no_update

        *values, note = lengths_callback("12S_MiFish_UE", 150, 300, 150)
        assert values == [no_update] * 3 and "were kept (150 to 300" in note

    def _parse(self, tmp_path, settings):
        return parse(f'[[samples]]\nr1 = "{READS}/SRR35620912_R1.fastq.gz"\n{settings}', tmp_path)["run_config_data"]

    def test_a_run_file_gets_them_unless_it_gives_them(self, tmp_path):
        data = self._parse(tmp_path, '[vsearch]\nprimer_preset = "12S_MiFish_UE"')
        assert (data["pear_params"]["min_length"], data["pear_params"]["max_length"], data["vsearch_params"]["fastq_minlen"]) == (120, 300, 120)
        data = self._parse(tmp_path, '[vsearch]\nprimer_preset = "12S_MiFish_UE"\nfastq_minlen = 150\n[merging]\nmax_length = 260')
        assert (data["pear_params"]["min_length"], data["pear_params"]["max_length"], data["vsearch_params"]["fastq_minlen"]) == (120, 260, 150)
        data = self._parse(tmp_path, '[vsearch]\nprimer_preset = "COI_Leray"')
        assert (data["pear_params"]["min_length"], data["pear_params"]["max_length"], data["vsearch_params"]["fastq_minlen"]) == (200, 500, 200)
        with pytest.raises(RunFileError, match="12S_MiFish_UE"):
            self._parse(tmp_path, '[vsearch]\nprimer_preset = "12S_MiFish"')

    def test_a_run_that_would_lose_every_read_does_not_start(self, tmp_path):
        paths = _write_reads(tmp_path, "12S_MiFish_UE", _fragments("12S_MiFish_UE"), 10)
        [problem] = run_problems(_config(tmp_path, paths, "12S_MiFish_UE"))  # 200, as every run had
        assert "about 170 bases" in problem and "minimum length after filtering is 200 and the minimum merged length is 200" in problem and "Use 120" in problem
        config = _config(tmp_path, paths, "12S_MiFish_UE", fastq_minlen=120)
        config.pear_params.update(min_length=120, max_length=150)
        assert "maximum merged length is 150" in run_problems(config)[0]
        config.pear_params["max_length"] = 300
        assert run_problems(config) == []
        config = _config(tmp_path, paths, "12S_MiFish_UE")
        config.analysis_method = "dada2"  # has no such limits
        assert run_problems(config) == []

    def test_reads_of_a_pair_that_cannot_meet(self, tmp_path):
        paths = _write_reads(tmp_path, "16S_ArBr", _fragments("16S_ArBr"), 10)
        config = _config(tmp_path, paths, "16S_ArBr")
        config.pear_params["max_length"] = 750
        assert "do not overlap" in run_problems(config)[0] and "Load only the R1 files" in run_problems(config)[0]
        assert run_problems(_config(tmp_path, paths, "16S_ArBr", mode="SE")) == []

    def test_single_reads_shorter_than_the_minimum(self, tmp_path):
        paths = _write_reads(tmp_path, "COI_Leray", {"x": "ACGT" * 78}, 10, length=150)
        [problem] = run_problems(_config(tmp_path, paths, "COI_Leray", mode="SE"))
        assert "The reads have 124 bases without the primer and the minimum length after filtering is 200" in problem


# ── a fragment shorter than the reads ──────────────────────────────────────

@pytest.mark.tools
class TestFarPrimer:
    def _trimmed(self, tmp_path, preset, fragments, mode="PE", **more):
        done = run_cutadapt(_config(tmp_path, _write_reads(tmp_path, preset, fragments, **more), preset, mode).samples[0], _config(tmp_path, {}, preset, mode))
        assert done.success and done.metrics["primers_removed"] == 1.0, done.error_message
        sides = [done.files["r1_primer"], done.files.get("r2_primer")]
        return done, [gzip.open(path, "rt").read().splitlines()[1::4] for path in sides if path]

    @pytest.mark.parametrize("mode", ["PE", "SE"])
    def test_the_reads_end_where_the_fragment_does(self, tmp_path, mode):
        fragments = _fragments("12S_MiFish_UE")
        done, sides = self._trimmed(tmp_path, "12S_MiFish_UE", fragments, mode)
        whole = {len(fragment) for fragment in fragments.values()}
        for reads in sides:
            assert len(reads) > 0.95 * 60 * len(fragments)
            assert sum(len(read) in whole for read in reads) > 0.97 * len(reads)
        assert done.metrics["reads_with_both_primers"] > 0.97 * len(sides[0])
        assert whole_fragment_share([done.files["r1_primer"]]) > 0.97

    def test_a_longer_fragment_is_not_touched(self, tmp_path):
        rng = random.Random(1)
        done, sides = self._trimmed(tmp_path, "COI_Leray", {n: "".join(rng.choices("ACGT", k=313)) for n in range(5)})
        assert "reads_with_both_primers" not in done.metrics and whole_fragment_share([done.files["r1_primer"]]) == 0
        assert min(map(len, sides[0])) >= 250 - 26 - 3


# ── reads of one side ──────────────────────────────────────────────────────

class TestSingleEnd:
    def test_the_longest_length_most_reads_can_have(self):
        good, bad_tail = "I" * 250, "I" * 180 + "#" * 70
        assert choose_length([good] * 100, 1.0) == (250, 1.0)
        assert choose_length([good] * 97 + [bad_tail] * 3, 1.0) == (250, 0.97)
        length, passing = choose_length([good] * 60 + [bad_tail] * 40, 1.0)
        assert length == 181 and passing == 1.0  # one base of Q2 has 0.63 expected errors, two have more than one
        assert choose_length([good] * 90 + ["I" * 240] * 10, 1.0)[0] == 240  # short ones are not lost
        assert choose_length(["#" * 250] * 5, 1.0) is None and choose_length([], 1.0) is None
        assert choose_length([good, bad_tail], 1.0, shortest=200)[0] == 250  # never below what the run accepts

    def _reads(self, tmp_path, name, length, report=None):
        folder = tmp_path / name
        folder.mkdir()
        with gzip.open(folder / f"{name}_primer.fastq.gz", "wt") as handle:
            handle.write(f"@r\n{'A' * length}\n+\n{'I' * length}\n" * 20)
        if report is not None:
            (folder / "cutadapt.json").write_text(json.dumps({"read_counts": {"read1_with_adapter": 20}, "adapters_read1": [{"three_prime_end": {"matches": report}}]}))
        return folder / f"{name}_primer.fastq.gz"

    def test_when_the_reads_keep_their_own_ends(self, tmp_path):
        reads = [self._reads(tmp_path, "a", 230, report=0)]
        common = choose_end(reads, ["a"], 1.0)
        assert (common.length, common.reason) == (230, "common") and "cut to 230 bases" in common.note
        assert choose_end(reads, ["a.extendedFrags"], 1.0).reason == "own"
        assert choose_end(reads, ["a"], 1.0, variable_marker=True).length == 0
        assert choose_end([self._reads(tmp_path, "long", 420)], ["long"], 1.0).reason == "own"  # merged by someone
        whole = choose_end([self._reads(tmp_path, "b", 170, report=18)], ["b"], 1.0)
        assert (whole.length, whole.reason) == (0, "whole") and "90%" in whole.note
        assert json.loads(common.write(tmp_path / "x" / "choice.json").read_text())["length"] == 230

    def test_dada2_finds_the_reads_without_quality_trimming(self, tmp_path):
        """Single-end files have no _R1 in their name, and DADA2 was given the trimmed ones."""
        from analysis.dada2_runner import dada2_source

        for name in ("s_trimmed.fastq.gz", "s_primer.fastq.gz", "p_R1_trimmed.fastq.gz", "p_R1_primer.fastq.gz"):
            (tmp_path / name).touch()
        assert dada2_source(tmp_path / "s_trimmed.fastq.gz", "primer_trimmed").name == "s_primer.fastq.gz"
        assert dada2_source(tmp_path / "p_R1_trimmed.fastq.gz", "primer_trimmed").name == "p_R1_primer.fastq.gz"
        assert dada2_source(tmp_path / "s_trimmed.fastq.gz", "quality_trimmed").name == "s_trimmed.fastq.gz"

    def test_a_run_with_pairs_is_left_alone(self, tmp_path):
        from ui.callbacks_progress import _single_end_choice

        config = _config(tmp_path, {})
        path = str(self._reads(tmp_path, "a", 230))
        records = [{"internal_id": "a", "mode": "SE", "marker": "COI", "r1_path": path}]
        assert _single_end_choice(records, config).length == 230
        assert _single_end_choice([*records, {"internal_id": "b", "mode": "PE", "r1_path": path}], config) is None
        config.vsearch_params["fastq_trunclen"] = 210
        assert _single_end_choice(records, config).length == 210
        config.vsearch_params.update(fastq_trunclen=0, fastq_trunc_auto=False)
        assert _single_end_choice(records, config) is None


# ── names that a sequence cannot tell apart ────────────────────────────────

def test_equal_matches_are_named_down_to_what_they_share():
    from databases.reference_package import shared_name

    def hit(family, genus, species):
        return {"kingdom": "Eukaryota", "phylum": "Chordata", "class_": "Actinopteri", "order": "O", "family": family, "genus": genus, "species": species, "taxid": "1"}

    eel, other_eel = hit("Anguillidae", "Anguilla", "Anguilla anguilla"), hit("Anguillidae", "Anguilla", "Anguilla rostrata")
    record = shared_name([other_eel, eel])
    assert (record["genus"], record["species"], record["taxid"]) == ("Anguilla", "", "") and record["tied"] == "Anguilla anguilla, Anguilla rostrata"
    assert shared_name([eel, eel])["species"] == "Anguilla anguilla" and "tied" not in shared_name([eel, eel])
    assert shared_name([hit("Anguillidae", "Anguilla", ""), eel])["species"] == "Anguilla anguilla"  # a hit without a name says nothing
    record = shared_name([eel, hit("Gadidae", "Gadus", "Gadus morhua")])
    assert (record["order"], record["family"], record["genus"], record["species"]) == ("O", "", "", "") and record["tied"] == "Anguillidae, Gadidae"


# ── whole runs ─────────────────────────────────────────────────────────────

def _run(run_file: Path, out: Path) -> dict:
    done = subprocess.run([sys.executable, "-m", "core.cli", "run", str(run_file), "--out", str(out)], cwd=ROOT, capture_output=True, text=True, timeout=300)
    assert done.returncode == 0 and "Finished: success" in done.stdout, done.stdout + done.stderr
    return json.loads((out / "progress.json").read_text())


@pytest.mark.tools
@pytest.mark.parametrize("preset, mode, method", [
    ("12S_MiFish_UE", "PE", "both"), ("12S_MiFish_UE", "SE", "both"), ("12S_Riaz_V5", "PE", "vsearch"), ("16S_Berry_Fish", "PE", "vsearch"), ("16S_ArBr", "SE", "vsearch"),
])
def test_real_fish_come_out_with_their_names(tmp_path, monkeypatch, preset, mode, method):
    """Reads made from the mitochondrial genes of real fish, named with a package of the same gene."""
    from databases.package_builder import main as build
    from tests.conftest import PUBLIC_RUN_TOOLS, require_tools

    require_tools(*PUBLIC_RUN_TOOLS)
    marker, fragments, families = PRESET_MARKER[preset], _fragments(preset), _species("species", "family")
    assert build(["from-tsv", "--fasta", str(FISH / f"{marker}.fasta"), "--taxonomy", str(FISH / "taxonomy.tsv"), "--name", f"FISH-{marker}", "--version", "1",
                  "--source", "RefSeq", "--licence", "public domain", "--marker", marker, "--out", str(tmp_path / "packages" / marker)]) == 0
    monkeypatch.setenv("DB_PACKAGES_PATH", str(tmp_path / "packages"))
    paths = _write_reads(tmp_path / "reads", preset, fragments, mixed=(fragments["Gadus morhua"][::-1], fragments["Sardina pilchardus"][::-1]) if mode == "PE" else ())
    pair = f'r2 = "{paths["R2"]}"' if mode == "PE" else ""
    run_file = tmp_path / "run.toml"
    run_file.write_text(
        f'[run]\nproject = "fish"\nmethod = "{method}"\nstages = ["preprocess", "analysis", "databases"]\ndb_sources = ["pkg:FISH-{marker}"]\n'
        f'[vsearch]\nprimer_preset = "{preset}"\n[[samples]]\nid = "fish"\nmarker = "{marker}"\nr1 = "{paths["R1"]}"\n{pair}\n'
    )
    state = _run(run_file, tmp_path / "out")
    for kind in ("otu", "asv") if method == "both" else ("otu",):
        with (tmp_path / f"out/databases/{kind}/taxonomy_consensus.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        named = {row["Consensus_Species"].replace("_", " ") for row in rows if row["Consensus_Species"]}
        # What the fragment (cut at the common length, for the long one) can tell apart.
        assert named <= set(fragments), named - set(fragments)
        shared = " ".join(row["Warnings"] for row in rows)
        lost = {name for name in set(fragments) - named if name not in shared}
        if kind == "otu":  # at 97%, an OTU of 16S can hold two species (the eels; carp and barbel): 16S changes slowly
            lost = {name for name in lost if families[name] not in {families[other] for other in named}}
        assert not lost, (lost, rows)
        # A pair that holds the whole fragment and did not merge is a bad pair: joined, it would be the fragment twice.
        assert len(rows) <= len(fragments)
        features = _fasta(tmp_path / "out/analysis" / ("pooled/otus.fasta" if kind == "otu" else "dada2/asv_sequences.fasta"))
        assert max(map(len, features.values())) <= max(map(len, fragments.values())) + 2, list(features)
        with (tmp_path / f"out/databases/{kind}/source_status.csv").open() as handle:
            status = {row["source"]: row["status"] for row in csv.DictReader(handle)}
        assert status == {f"FISH-{marker}": "ok"}
    if preset == "12S_Riaz_V5":  # the two eels have the same 106 bases
        assert "FISH-12S has the same match for Anguilla anguilla, Anguilla rostrata" in shared and not any("Anguilla" in name for name in named)
    assert state["overall"] == "success"


@pytest.mark.tools
def test_one_side_of_the_coi_reads_against_the_pairs(tmp_path):
    """Public reads of the Guadiana: the R1 files alone find most of what the pairs do."""
    from tests.conftest import PUBLIC_RUN_TOOLS, require_tools

    require_tools(*PUBLIC_RUN_TOOLS)
    found = {}
    for mode in ("PE", "SE"):
        samples = "".join(
            f'[[samples]]\nid = "{name}"\nmarker = "COI"\nr1 = "{READS}/{name}_R1.fastq.gz"\n' + (f'r2 = "{READS}/{name}_R2.fastq.gz"\n' if mode == "PE" else "")
            for name in ("SRR35620912", "SRR35620923")
        )
        run_file = tmp_path / f"{mode}.toml"
        run_file.write_text(f'[run]\nproject = "coi"\nmethod = "dada2"\nstages = ["preprocess", "analysis"]\ndb_sources = []\n[vsearch]\nprimer_preset = "COI_Leray_LoboR1"\n{samples}')
        _run(run_file, tmp_path / mode)
        found[mode] = set(_fasta(tmp_path / mode / "analysis/dada2/asv_sequences.fasta").values())
    length = json.loads((tmp_path / "SE/analysis/dada2/single_end_length.json").read_text())["length"]
    assert {len(sequence) for sequence in found["SE"]} == {length} and 220 < length < 275
    recovered = [pair for pair in found["PE"] if pair[:length] in found["SE"]]
    assert len(recovered) > 0.75 * len(found["PE"]), (len(recovered), len(found["PE"]))  # 95 of 142 with the reads at their own lengths
    assert not (tmp_path / "PE/analysis/dada2/single_end_length.json").exists()
