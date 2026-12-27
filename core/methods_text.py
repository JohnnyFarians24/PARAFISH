"""Plan 5.4: the methods paragraph and the citations of a run, written from its record.

A paper has to say what was done to the reads, and a text written from memory, or from what
Setup shows today, drifts from what ran (the thesis found it in its own first draft).
``progress.json`` holds what the run used: :func:`describe_run` turns it into sentences,
``methods.md``, and the works to cite, ``references.bib``.

Three rules:

* **Only the record.** A value in the text is read from ``run_config`` or from a file the run
  wrote, never from this installation or the present settings. What an older run did not
  record is said to be missing, in the notes, and not filled in.
* **Only what ran.** A stage, a tool or a reference that was skipped or failed is not in the
  text. The notes say so.
* **Every value is traceable.** ``Methods.values`` lists where each one came from, which is
  what tests/test_methods_text.py checks the text against.
"""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple

from core.citations import PRESET_WORKS, WORKS, bibtex, in_text, reference
from core.licences import credit_line

METHODS_FILE, BIB_FILE = "methods.md", "references.bib"

# What the text calls each program, the name of its version in the record, and its article.
_TOOLS = {
    "fastqc": ("FastQC", "fastqc", "andrews_fastqc"),
    "cutadapt": ("cutadapt", "cutadapt", "martin2011"),
    "trimmomatic": ("Trimmomatic", "Trimmomatic", "bolger2014"),
    "vsearch": ("VSEARCH", "vsearch", "rognes2016"),
    "pear": ("PEAR", "PEAR", "zhang2014"),
    "dada2": ("DADA2", "DADA2", "callahan2016"),
    "r": ("R", "Rscript", "r_core"),
    "blast": ("BLAST+", "blastn", "camacho2009"),
    "boldigger": ("BOLDigger3", "boldigger3", "buchner2020"),
    "mafft": ("MAFFT", "mafft", "katoh2013"),
    "fasttree": ("FastTree", "FastTree", "price2010"),
    "raxml": ("RAxML-NG", "RAxML-NG", "kozlov2019"),
}

_SETS = {"otu": "OTUs", "asv": "ASVs"}
# source_status.csv: these took part, even when they named nothing.
_SEARCHED = ("ok", "no_hits")
_FEW_BOOTSTRAPS = 100
_UNKNOWN = ("", "unknown", "unresolved", "unavailable", "None")


@dataclass
class Methods:
    run_id: str
    paragraphs: List[Tuple[str, str]] = field(default_factory=list)  # (heading, text)
    notes: List[str] = field(default_factory=list)
    credits: List[str] = field(default_factory=list)  # the licence of each reference used (plan 7.4)
    works: List[str] = field(default_factory=list)  # keys of core.citations.WORKS, in order
    versions: Dict[str, str] = field(default_factory=dict)  # work key -> version used
    values: List[Tuple[str, Any]] = field(default_factory=list)  # (where in the record, value)

    @property
    def text(self) -> str:
        return "\n\n".join(text for _, text in self.paragraphs)

    @property
    def markdown(self) -> str:
        lines = [
            f"# Methods of run {self.run_id}", "",
            "Written by PARAFISH from the record of this run, not from the present settings. "
            "It covers the analysis only: add the sampling, DNA extraction, PCR and sequencing.", "",
        ]
        for heading, text in self.paragraphs:
            lines += [f"## {heading}", "", text, ""]
        if self.credits:
            lines += ["## Licences of the reference data", "", *(f"- {credit}" for credit in self.credits), ""]
        if self.notes:
            lines += ["## Check before publishing", "", *(f"- {note}" for note in self.notes), ""]
        if self.works:
            lines += ["## References", "", f"The same works are in `{BIB_FILE}`, for Zotero, Mendeley or LaTeX.", ""]
            lines += [f"- {line}" for line in sorted((reference(key, self.versions.get(key, "")) for key in self.works), key=str.casefold)]
        return "\n".join(lines).rstrip() + "\n"

    @property
    def bib(self) -> str:
        return bibtex(self.works, self.versions)


def _and(items: Iterable[str]) -> str:
    items = [str(item) for item in items]
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}" if items else ""


def _plain(value) -> str:
    """2.0 as "2", 1e-10 as "1e-10"."""
    try:
        return f"{float(value):g}" if not isinstance(value, bool) else str(value)
    except (TypeError, ValueError):
        return str(value)


def _count(number: int, one: str, many: str = "") -> str:
    return f"{number} {one if number == 1 else many or one + 's'}"


class _Writer:
    def __init__(self, state: dict, run_dir) -> None:
        self.state = state or {}
        config = self.state.get("run_config")
        self.config = config if isinstance(config, dict) else {}
        parameters = self.config.get("parameters")
        self.parameters = parameters if isinstance(parameters, dict) else {}
        self.run_dir = Path(run_dir) if run_dir else None
        self.out = Methods(str(self.state.get("run_id") or (self.run_dir.name if self.run_dir else "unknown")))

    # ── reading ───────────────────────────────────────────────────────────

    def value(self, where: str, default=None):
        """``run_config.parameters`` at a dotted path. What the text takes is noted in ``values``."""
        found: Any = self.parameters
        for part in where.split("."):
            found = found.get(part) if isinstance(found, dict) else None
        if found in (None, ""):
            return default
        self.out.values.append((where, found))
        return found

    def show(self, where: str) -> str:
        """The value as it goes in the text; a missing one says so and is noted."""
        found = self.value(where)
        if found is None:
            self.note(f"The record of this run has no `{where}`; complete the text by hand.")
            return "[not recorded]"
        return _plain(found)

    def percent(self, where: str) -> str:
        found = self.value(where)
        return self.show(where) if found is None else f"{float(found) * 100:g}%"

    def outputs(self, record: str) -> dict:
        found = (self.state.get(record) or {}).get("outputs")
        return found if isinstance(found, dict) else {}

    def ran(self, record: str) -> bool:
        return bool(self.outputs(record)) and (self.state.get(record) or {}).get("status") not in ("skipped", "pending", None)

    def json_file(self, inside: str) -> dict:
        try:
            found = json.loads((self.run_dir / inside).read_text(encoding="utf-8")) if self.run_dir else {}
        except (OSError, ValueError):
            return {}
        return found if isinstance(found, dict) else {}

    def table(self, inside: str) -> List[dict]:
        try:
            with (self.run_dir / inside).open(newline="", encoding="utf-8") as handle:
                return list(csv.DictReader(handle))
        except (OSError, AttributeError, csv.Error, UnicodeDecodeError):
            return []

    # ── writing ───────────────────────────────────────────────────────────

    def note(self, text: str) -> None:
        if text not in self.out.notes:
            self.out.notes.append(text)

    def credit(self, source: str, label: str = "", licence: str = "") -> None:
        line = credit_line(source, label, licence)
        if line not in self.out.credits:
            self.out.credits.append(line)

    def cite(self, *keys: str) -> str:
        """"(Edgar, 2016)"."""
        for key in keys:
            if key not in self.out.works:
                self.out.works.append(key)
        return f"({'; '.join(in_text(key) for key in keys)})"

    def tool(self, name: str) -> str:
        """The program with its version and article the first time, the name alone afterwards."""
        shown, recorded, work = _TOOLS[name]
        if work in self.out.works:
            return shown
        versions = self.config.get("tool_versions")
        version = str((versions if isinstance(versions, dict) else {}).get(recorded) or "")
        if version in _UNKNOWN:
            self.note(f"The version of {shown} was not recorded.")
            return f"{shown} {self.cite(work)}"
        self.out.values.append((f"tool_versions.{recorded}", version))
        self.out.versions[work] = version
        return f"{shown} v{version} {self.cite(work)}"

    def add(self, heading: str, sentences: Iterable[str]) -> None:
        text = " ".join(sentence for sentence in sentences if sentence)
        if text:
            self.out.paragraphs.append((heading, text))


def describe_run(state: dict, run_dir=None) -> Methods:
    """The methods text, notes and citations of the run ``state`` (its ``progress.json``)."""
    writer = _Writer(state, run_dir)
    if not writer.parameters:
        writer.note(
            "This run did not record its settings (it was made by an older version of PARAFISH), so its methods cannot be "
            "written. Repeat it, or use the notes you kept."
        )
        writer.cite("faria2026")
        return writer.out
    samples = _samples(writer)
    writer.add("Reads", _reads(writer, samples))
    writer.add("OTUs", _otus(writer, samples))
    writer.add("ASVs", _asvs(writer, samples))
    writer.add("Taxonomy", _taxonomy(writer))
    writer.add("Detections", _detections(writer, samples))
    writer.add("Phylogeny", _phylogeny(writer))
    _run_notes(writer)
    return writer.out


# ── the reads ────────────────────────────────────────────────────────────

def _samples(w: _Writer) -> List[dict]:
    return [sample for sample in (w.state.get("preprocess_record") or {}).get("next_samples") or [] if isinstance(sample, dict)]


def _paired(samples: List[dict]) -> bool:
    return any(str(sample.get("mode") or "").upper() == "PE" for sample in samples)


def _steps(w: _Writer, name: str) -> List[dict]:
    """The step ``name`` of each sample that did it."""
    steps = [sample.get(name) for sample in w.outputs("preprocess_record").values() if isinstance(sample, dict)]
    return [step for step in steps if isinstance(step, dict) and step.get("success")]


def _metric(step: dict, name: str):
    return (step.get("metrics") or {}).get(name)


def _quality_trimmed(w: _Writer) -> bool:
    return any(not _metric(step, "quality_trim_skipped") for step in _steps(w, "trimmomatic"))


def _software(w: _Writer) -> str:
    version, commit = str(w.config.get("parafish_version") or ""), str(w.config.get("parafish_commit") or "")
    name = "PARAFISH"
    if version not in _UNKNOWN:
        w.out.values.append(("parafish_version", version))
        w.out.versions["faria2026"] = version
        name += f" v{version}"
    else:
        w.note("The version of PARAFISH was not recorded, only the commit of its code." if commit not in _UNKNOWN else "The version of PARAFISH was not recorded.")
    details = []
    if commit not in _UNKNOWN:
        w.out.values.append(("parafish_commit", commit))
        details.append(f"commit {commit[:10]}")
    image = str(w.config.get("parafish_image") or "")
    if image:
        w.out.values.append(("parafish_image", image))
        digest = re.search(r"@sha256:([0-9a-f]{12})", image)
        details.append(f"Docker image sha256:{digest.group(1)}" if digest else f"Docker image {image}")
        if not digest:
            w.note(f"The Docker image is recorded by its tag ({image}), which can be moved to another image; its digest identifies it.")
    cited = w.cite("faria2026")
    return f"{name} {cited[:-1]}; {'; '.join(details)})" if details else f"{name} {cited}"


def _reads(w: _Writer, samples: List[dict]) -> List[str]:
    markers = [str(marker) for marker in w.config.get("markers") or [] if str(marker) != "OTHER"]
    marker = str(w.value("databases.marker") or "")
    markers = [marker] if marker not in ("", "OTHER", "AUTO") else markers
    kinds = [str(sample.get("sample_type") or ("negative_control" if sample.get("is_control") else "sample")) for sample in samples]
    negative, positive = kinds.count("negative_control"), kinds.count("positive_control")
    controls = [_count(number, f"{kind} control") for number, kind in ((negative, "negative"), (positive, "positive")) if number]
    what = f"{'paired-end' if _paired(samples) else 'single-end'} " if samples else ""
    subject = f"The {what}{f'{_and(markers)} ' if markers else ''}reads"
    if samples:
        subject += f" of {_count(len(samples) - negative - positive, 'sample')}" + (f" and {_and(controls)}" if controls else "")
    yield f"{subject} were analysed with {_software(w)}."

    if w.ran("qc_record"):
        yield f"Read quality was inspected with {w.tool('fastqc')}."

    yield from _primers(w)
    # Trimmed and merged reads are made in every run, but a branch that starts from the reads
    # with only the primers removed never sees them: they are described where they were used.
    otus, asvs = _made(w, "vsearch_pool"), _made(w, "dada2")
    trimmed_otus = otus and (_paired(samples) or _single_end(w).get("reason", "own") == "own")
    if _quality_trimmed(w) and (trimmed_otus or (asvs and not _from_primer_trimmed(w))):
        yield _trimming(w)
    if otus:
        yield _merging(w)


def _made(w: _Writer, branch: str) -> bool:
    step = w.outputs("analysis_record").get(branch)
    return isinstance(step, dict) and bool(step.get("success"))


def _single_end(w: _Writer) -> dict:
    return w.json_file("analysis/pooled/single_end_length.json")


def _from_primer_trimmed(w: _Writer) -> bool:
    return w.value("dada2.input") == "primer_trimmed" and bool(_steps(w, "cutadapt"))


def _primers(w: _Writer) -> Iterable[str]:
    primers = w.config.get("primers") or {}
    forward, reverse = str(primers.get("fwd") or ""), str(primers.get("rev") or "")
    if not (forward or reverse):
        w.note("No primers were given to this run, so none were removed from the reads. If the reads still have them, the names are less reliable.")
        return
    w.out.values += [("primers.fwd", forward), ("primers.rev", reverse)]
    preset = str(w.value("vsearch.primer_preset") or "")
    chosen = w.value("vsearch.primer_fwd") or w.value("vsearch.primer_rev")
    works = PRESET_WORKS.get(preset, ()) if not chosen else ()
    names = ", ".join(f"{side} {sequence}" for side, sequence in (("forward", forward), ("reverse", reverse)) if sequence)
    if works:
        names = f"{w.cite(*works)[1:-1]}; {names}"
    else:
        w.note(f"Cite the source of the primers ({names}).")
    if any(_metric(step, "primers_removed") for step in _steps(w, "cutadapt")):
        discard = w.value("cutadapt.discard_untrimmed")
        yield f"Primers ({names}) were removed with {w.tool('cutadapt')}" + (", and reads without them were discarded." if discard else ".")
        if discard is None:
            w.note("Whether reads without the primers were discarded was not recorded (they are, unless PARAFISH_DISCARD_UNTRIMMED was turned off).")
    else:
        yield f"The primers ({names}) were cut from the reads by their length."
        w.note("cutadapt did not remove the primers in this run; the VSEARCH filter cuts as many bases as they have from the ends of the reads.")


def _trimming(w: _Writer) -> str:
    adapters, clip = w.value("trimmomatic.adapters"), w.value("trimmomatic.illuminaclip")
    adapter = f"sequencing adapters ({adapters}, ILLUMINACLIP {clip})" if adapters and clip else "sequencing adapters"
    return (
        f"Reads were trimmed with {w.tool('trimmomatic')}, removing {adapter}, leading bases under quality {w.show('trimmomatic.leading')} "
        f"and trailing bases under quality {w.show('trimmomatic.trailing')}, cutting where the mean quality of a window of "
        f"{w.show('trimmomatic.window_size')} bases fell under {w.show('trimmomatic.window_quality')}, and discarding reads shorter than "
        f"{w.show('trimmomatic.minlen')} bases."
    )


def _merging(w: _Writer) -> str:
    merged = _steps(w, "pear")
    if not merged:
        return ""
    merger = str(_metric(merged[0], "merger") or w.value("pear.merger") or "pear").lower()
    without = "" if _quality_trimmed(w) else ", without quality trimming before,"
    lengths = f"a merged length of {w.show('pear.min_length')} to {w.show('pear.max_length')} bases"
    if merger == "vsearch":
        limits = f"an overlap of at least {w.show('pear.min_overlap')} bases with at most {w.show('pear.max_diffs')} mismatches, and {lengths}"
    else:
        limits = f"an overlap of at least {w.show('pear.min_overlap')} bases, p-value {w.show('pear.p_value')}, and {lengths}"
    return f"Read pairs were merged{without} with {w.tool(merger if merger in _TOOLS else 'pear')}, requiring {limits}."


# ── OTUs and ASVs ────────────────────────────────────────────────────────

def _otus(w: _Writer, samples: List[dict]) -> Iterable[str]:
    if not _made(w, "vsearch_pool"):
        return
    pool = w.outputs("analysis_record")["vsearch_pool"]
    paired, end = _paired(samples), {} if _paired(samples) else _single_end(w)
    reads = "Merged reads" if paired else "Reads"
    if end.get("length"):
        w.out.values.append(("analysis/pooled/single_end_length.json: length", end["length"]))
        reads = f"Reads were cut to {end['length']} bases without quality trimming; those"
    elif end.get("reason") == "whole":
        reads = "The reads, which hold the whole fragment, were not quality trimmed; those"
    yield (
        f"{reads} with more than {_errors(w.show('vsearch.fastq_maxee'))} or shorter than {w.show('vsearch.fastq_minlen')} bases were discarded "
        f"with {w.tool('vsearch')}."
    )
    floor = w.value("vsearch.min_unique_size", 1)
    seeds = f", keeping as cluster seeds the sequences seen at least {floor} times," if int(floor) > 1 else ""
    identity = w.percent("vsearch.id")
    yield (
        f"The reads of all samples were pooled, dereplicated{seeds} and clustered into operational taxonomic units (OTUs) by abundance at {identity} "
        f"identity. Chimeras were removed de novo with the UCHIME algorithm {w.cite('edgar2011')}, and all the filtered reads were mapped to the OTUs at "
        f"{identity} identity to count them."
    )
    if _metric(pool, "joined_features"):
        yield (
            "Pairs that could not be merged were joined end to end with 10 undetermined bases (N) between them, and those that matched no OTU were "
            "clustered at the same identity into OTUs of their own, which were not checked for chimeras."
        )


def _asvs(w: _Writer, samples: List[dict]) -> Iterable[str]:
    if not _made(w, "dada2"):
        return
    paired, message = _paired(samples), str(w.outputs("analysis_record")["dada2"].get("error_message") or "")
    before = ", from the reads with only the primers removed" if _from_primer_trimmed(w) else ""
    yield f"Amplicon sequence variants (ASVs) were inferred with {w.tool('dada2')} in {w.tool('r')}{before}."

    errors = f"{w.show('dada2.maxEE_F')} (forward) and {w.show('dada2.maxEE_R')} (reverse) expected errors" if paired else _errors(w.show("dada2.maxEE_F"))
    lengths = _truncation(w, paired, message)
    yield (
        f"Reads were truncated at the first base of quality {w.show('dada2.truncQ')} or lower, {lengths or 'not cut to a fixed length'}, "
        f"and discarded above {errors}."
    )
    pseudo = str(w.value("dada2.pool", "false")).lower() == "pseudo"
    yield (
        f"Error rates were learned from reads taken at random (seed {w.show('dada2.seed')}), samples were denoised "
        + ("with pseudo-pooling" if pseudo else "independently")
        + (", read pairs were merged" if paired else "")
        + " and chimeras were removed by consensus across samples (removeBimeraDenovo)."
    )
    if _joined_asvs(w):
        yield "Pairs that could not be merged were joined with 10 undetermined bases (N) between them and kept as ASVs of their own."


def _truncation(w: _Writer, paired: bool, message: str) -> str:
    chosen = w.json_file("analysis/dada2/trunc_lengths.json" if paired else "analysis/dada2/single_end_length.json")
    forward, reverse = (chosen.get("truncLen_F"), chosen.get("truncLen_R")) if paired else (chosen.get("length"), None)
    by_quality = bool(forward)
    if not by_quality and "ITS" not in message:
        forward, reverse = int(w.value("dada2.truncLen_F", 0) or 0), int(w.value("dada2.truncLen_R", 0) or 0) if paired else None
    if not forward and not reverse:
        return ""
    if by_quality:
        w.out.values += [("analysis/dada2: truncation", number) for number in (forward, reverse) if number]
    sides = f"{forward or 'their full'} (forward) and {reverse or 'their full'} (reverse) bases" if paired else f"{forward} bases"
    return f"cut to {sides}" + (", chosen from their qualities" if by_quality else "")


def _errors(number: str) -> str:
    return f"{number} expected error{'' if number == '1' else 's'}"


def _joined_asvs(w: _Writer) -> bool:
    try:
        with (w.run_dir / "analysis" / "dada2" / "asv_sequences.fasta").open(encoding="utf-8") as handle:
            return any(line.startswith(">JASV") for line in handle)
    except (OSError, TypeError):
        return False


# ── taxonomy ─────────────────────────────────────────────────────────────

def _feature_sets(w: _Writer, record: str, key: str) -> List[str]:
    return [name for name, step in (w.outputs(record).get(key) or {}).items() if name in _SETS and isinstance(step, dict) and step.get("success")]


def _searched_sources(w: _Writer, sets: List[str]) -> Dict[str, dict]:
    """``{source as the run reported it: its row}`` for the ones that took part, in order."""
    used: Dict[str, dict] = {}
    problems: Dict[Tuple[str, str, str], List[str]] = {}
    for name in sets:
        for row in w.table(f"databases/{name}/source_status.csv"):
            source, status = str(row.get("source") or ""), str(row.get("status") or "")
            if status in _SEARCHED:
                used.setdefault(source, row)
            else:
                problems.setdefault((source, status, str(row.get("detail") or "")), []).append(_SETS.get(name, name))
    for (source, status, detail), names in problems.items():
        w.note(f"{source} was asked for but is not in the text for the {_and(names)}: {status.replace('_', ' ')} ({detail}).")
    return used


def _reference_entry(w: _Writer, source: str) -> dict:
    entries = w.config.get("references")
    for entry in entries if isinstance(entries, list) else []:
        if isinstance(entry, dict) and str(entry.get("source") or "").lower() == source.lower():
            return entry
    return {}


def _reference_name(w: _Writer, title: str, source: str, pattern: str, work: str) -> str:
    """"SILVA 138.2 (Quast et al., 2013)", from the file name the run recorded."""
    file = Path(str(_reference_entry(w, source).get("file") or "")).name
    found = re.search(pattern, file)
    w.credit(source, f"{title} {found.group(1)}" if found else title)
    if found:
        w.out.values.append((f"references.{source}.file", found.group(1)))
        return f"{title} {found.group(1)} {w.cite(work)}"
    if file:
        w.out.values.append((f"references.{source}.file", file))
        w.note(f"The version of {title} is not in the name of its file ({file}); add it.")
        return f"{title} {w.cite(work)[:-1]}; file {file})"
    w.note(f"The version of {title} was not recorded.")
    return f"{title} {w.cite(work)}"


def _package_name(w: _Writer, source: str) -> str:
    entry = _reference_entry(w, f"pkg:{source}")
    snapshot = str(entry.get("snapshot") or "")
    label, licence = snapshot.split(" · ")[0] or source, snapshot.partition("licence: ")[2]
    w.out.values.append((f"references.pkg:{source}", label))
    w.credit(source, label, licence)
    known = {"midori": "leray2022", "bold": "ratnasingham2007", "ncbi": "sayers2022"}
    work = next((work for word, work in known.items() if word in source.lower()), "")
    if not work:
        w.note(f"Cite the source of the reference package {label}.")
    return f"{label} {w.cite(work)}" if work else label


def _taxonomy(w: _Writer) -> Iterable[str]:
    sets = _feature_sets(w, "db_record", "taxonomy_by_set")
    used = _searched_sources(w, sets)
    if not sets or not used:
        return
    features = _and(_SETS.get(name, name) for name in sets)
    for name in sets:
        for metric in w.outputs("db_record")["taxonomy_by_set"][name].get("metrics") or {}:
            if metric.endswith("_identity_error"):
                w.note(f"The names {metric.split('_')[0].upper()} gave the {_SETS.get(name, name)} could not be checked by alignment; the text says they were.")
    floor = {rank: w.value(f"vsearch.identity_floor.{rank}") for rank in ("species", "genus", "family")}
    floor = {rank: value for rank, value in floor.items() if value is not None}
    limits = _and(f"{_plain(value)}% for a {rank}" for rank, value in floor.items())

    # SINTAX: SILVA, PR2 and a FASTA of the user's written in its format.
    sintax = []
    if "SILVA" in used:
        sintax.append(_reference_name(w, "SILVA", "silva", r"SILVA_(\d+(?:\.\d+)?)", "quast2013"))
    if "PR2" in used:
        sintax.append(_reference_name(w, "PR2", "pr2", r"version_(\d+(?:\.\d+)*)", "guillou2013"))
    if "Custom database (SINTAX)" in used:
        sintax.append(_own_file(w))
    if sintax:
        yield (
            f"Taxonomy was assigned to the {features} with the SINTAX algorithm {w.cite('edgar2016')} in {w.tool('vsearch')}, against {_and(sintax)}, "
            f"with a bootstrap cutoff of {w.show('databases.sintax_cutoff')} (seed {w.show('databases.sintax_randseed')})."
        )
        if any("cut to the primers" in str(used.get(source, {}).get("detail")) for source in ("SILVA", "PR2")):
            yield f"The references were first cut to the region between the primers with {w.tool('cutadapt')}."
        if limits:
            yield f"A name was kept only if a global alignment to a reference sequence of that taxon reached {limits}; otherwise the next higher rank was used."

    # Alignment: packages, NCBI and BOLD.
    packages = [source for source in used if source not in ("SILVA", "PR2", "NCBI", "BOLD") and not source.startswith("Custom database")]
    aligned = bool(packages or "NCBI" in used or "BOLD" in used)
    subject = f"The {features} were also" if sintax else f"The {features} were"
    if packages:
        names = _and(_package_name(w, source) for source in packages)
        limits_blast = ""
        if w.value("databases.reference_packages.evalue") is not None:
            limits_blast = (
                f" (at least {w.show('databases.reference_packages.min_query_coverage')}% of the sequence aligned, "
                f"E-value up to {w.show('databases.reference_packages.evalue')})"
            )
        else:
            w.note("The BLAST limits used with the reference packages were not recorded.")
        task = w.value("databases.reference_packages.task", "megablast")
        yield f"{subject} compared with {names} using {task} from {w.tool('blast')}{limits_blast}, and hits tied for the best score were named at the rank they share."
        subject = f"The {features} were also"
    if "NCBI" in used:
        yield _ncbi(w, subject, used["NCBI"], sets)
        subject = f"The {features} were also"
    if "BOLD" in used:
        yield _bold(w, subject, used["BOLD"])
    if aligned and limits:
        yield f"A hit named a taxon only at the ranks its identity supports ({limits})."

    in_consensus = [source for source in used if source != "Custom database (BLAST)"]
    spine = any(w.run_dir and (w.run_dir / "databases" / name / "spine_map.csv").is_file() for name in sets)
    if in_consensus and spine:
        yield f"The names were translated to the NCBI Taxonomy {_taxdump(w)}."
    if len(in_consensus) > 1:
        rule = {
            "lca": "from the top rank down, as far as all the references that named a rank agreed",
            "strict": "from the top rank down, as far as every reference gave the same name",
            "majority": "from the top rank down, taking the name given by more than half of the references",
        }.get(str(w.value("databases.consensus_method", "lca")))
        yield f"The names from the {len(in_consensus)} references were combined {rule}." if rule else ""
    if "Custom database (BLAST)" in used:
        yield f"The {features} were also compared, apart from the assignment above, with {_own_file(w)} using {w.tool('blast')}."


def _own_file(w: _Writer) -> str:
    file = Path(str(_reference_entry(w, "custom").get("file") or w.value("vsearch.custom_db_path") or "")).name
    w.note(f"Say what the reference file {file or 'given in Setup'} is and where it comes from.")
    if file:
        w.out.values.append(("references.custom.file", file))
    return f"a reference file of our own ({file})" if file else "a reference file of our own"


def _taxdump(w: _Writer) -> str:
    entry, cited = _reference_entry(w, "taxdump"), w.cite("schoch2020")
    w.credit("taxdump")
    date = str(entry.get("mtime") or "")[:10]
    if not date:
        w.note("The date of the NCBI Taxonomy files was not recorded.")
        return cited
    w.out.values.append(("references.taxdump.mtime", date))
    return f"{cited[:-1]}; files of {date})"


def _search_day(w: _Writer, info: dict | None = None) -> str:
    when = str((info or {}).get("searched_at") or (w.state.get("db_record") or {}).get("updated_at") or "")
    return when[:10] or "the day of the run"


def _origin(w: _Writer, name: str, detail: str) -> None:
    """Answers kept from another day (databases/remote_cache.py)."""
    kept = re.search(r"\((\d+ answers kept [^()]*)\)", detail)
    if kept:
        w.note(f"{name}: {kept.group(1)}.")


def _ncbi(w: _Writer, subject: str, row: dict, sets: List[str]) -> str:
    # What the search wrote about itself: a local database that fails is replaced by the servers.
    info = next((found for name in sets if (found := w.json_file(f"databases/{name}/ncbi/ncbi_search.json"))), {})
    route = str(info.get("route") or w.value("databases.ncbi.mode") or w.config.get("ncbi_mode") or "")
    remote = route != "local"
    database = str(info.get("title") or Path(str(info.get("database") or "")).name)
    date = str(info.get("date") or "")
    if database:
        w.out.values.append(("ncbi database", database))
    else:
        w.note("The NCBI database that was searched was not recorded.")
    if date and not remote:
        w.out.values.append(("ncbi database date", date))
    where = f"the {'NCBI' if remote else 'local NCBI'} database{f' {database}' if database else ''} {w.cite('sayers2022')}"
    where = f"{where[:-1]}; {date})" if date and not remote else where
    w.credit("ncbi")
    word = w.value("databases.ncbi.word_size")
    _origin(w, "NCBI", str(row.get("detail") or ""))
    if remote:
        w.note(f"NCBI was searched on its servers on {_search_day(w, info)}; the database changes, so give the date.")
    # The servers run their own BLAST; blastn's version is this computer's.
    engine = f"BLAST {w.cite('camacho2009')} on the NCBI servers" if remote else w.tool("blast")
    return (
        f"{subject} compared with {where} using {w.show('databases.ncbi.task')} in {engine}"
        + (f", word size {_plain(word)}" if word else "")
        + f" (identity of at least {w.show('databases.ncbi.perc_identity')}% over at least {w.show('databases.ncbi.qcov_hsp_perc')}% of the sequence, "
        f"E-value up to {w.show('databases.ncbi.evalue')}, up to {w.show('databases.ncbi.max_target_seqs')} hits)."
    )


def _bold(w: _Writer, subject: str, row: dict) -> str:
    _origin(w, "BOLD", str(row.get("detail") or ""))
    w.credit("bold")
    w.note(f"BOLD was searched on its servers on {_search_day(w)}; the database changes, so give the date.")
    thresholds = w.value("databases.bold.thresholds") or []
    levels = f", and identity thresholds of {_and(f'{_plain(value)}%' for value in thresholds)}" if thresholds else ""
    return (
        f"{subject} identified in BOLD {w.cite('ratnasingham2007')} with {w.tool('boldigger')} "
        f"(database {w.show('databases.bold.db')}, mode {w.show('databases.bold.mode')}{levels})."
    )


# ── detections and trees ─────────────────────────────────────────────────

def _detections(w: _Writer, samples: List[dict]) -> Iterable[str]:
    sets = _feature_sets(w, "db_record", "taxonomy_by_set")
    tables = [w.run_dir / "databases" / name / "metrics" for name in sets] if w.run_dir else []
    if not any((folder / "detections.csv").is_file() for folder in tables):
        return
    share = float(w.value("vsearch.detection_min_relative_abundance", 0) or 0)
    names = " or ".join(_SETS[name][:-1] for name in sets if name in _SETS)
    yield (
        f"An {names} was taken as detected in a sample when it had at least {w.show('vsearch.detection_min_reads')} reads"
        + (f" and {share * 100:g}% of the reads of the sample." if share else ".")
    )
    if any((folder / "contaminants.csv").is_file() for folder in tables):
        yield (
            f"Contaminants were identified from the negative controls with the prevalence method of decontam {w.cite('davis2018')}, "
            f"reimplemented in PARAFISH, with a threshold of {w.show('vsearch.contaminant_threshold')}, and were not taken as detections."
        )
    if any((folder / "host_features.csv").is_file() for folder in tables):
        hosts = sorted({str(sample.get("host")) for sample in samples if sample.get("host")})
        w.out.values += [("next_samples.host", host) for host in hosts]
        yield f"Sequences of the host{f' ({_and(hosts)})' if hosts else ''} were marked as such."


def _phylogeny(w: _Writer) -> Iterable[str]:
    made: Dict[str, List[str]] = {}
    for name in _feature_sets(w, "phylo_record", "phylo_by_set"):
        step = w.outputs("phylo_record")["phylo_by_set"][name]
        kind = "raxml" if (step.get("files") or {}).get("best_tree") else "fasttree"
        if _metric(step, "switched_to_fasttree"):
            w.note(f"The tree of the {_SETS.get(name, name)} was made with FastTree and not RAxML-NG: {step.get('error_message')}")
        made.setdefault(kind, []).append(_SETS.get(name, name))
    if not made:
        return
    everything = _and(name for names in made.values() for name in names)
    accurate = w.value("phylo.mafft.mode", "auto") == "accurate"
    yield f"The {everything} were aligned with {w.tool('mafft')} ({'--maxiterate 1000' if accurate else '--auto'})."
    if "fasttree" in made:
        yield f"An approximately-maximum-likelihood tree of the {_and(made['fasttree'])} was inferred with {_fasttree(w)}."
    if "raxml" in made:
        start = f", starting from a tree made with {_fasttree(w)}" if w.value("phylo.mode") == "hybrid" else ""
        metric, trees = str(w.value("phylo.tree.bs_metric", "fbp")).lower(), w.show("phylo.tree.bs_trees")
        support = f"transfer bootstrap expectation {w.cite('lemoine2018')}" if "tbe" in metric else "Felsenstein bootstrap"
        yield (
            f"A maximum-likelihood tree of the {_and(made['raxml'])} was inferred with {w.tool('raxml')} under the {w.show('phylo.tree.model')} model{start}, "
            f"with support from {trees} bootstrap trees ({support}; seed {w.show('phylo.tree.seed')})."
        )
        if trees.isdigit() and int(trees) < _FEW_BOOTSTRAPS:
            w.note(f"The support values come from {trees} bootstrap trees. Papers usually ask for {_FEW_BOOTSTRAPS} or more (Setup, Phylogeny).")


def _fasttree(w: _Writer) -> str:
    model = "GTR" if w.value("phylo.tree.fasttree_gtr", True) else "Jukes-Cantor"
    gamma = " with gamma-distributed rates" if w.value("phylo.tree.fasttree_gamma", True) else ""
    return f"{w.tool('fasttree')} under the {model} model{gamma}"


# ── what the reader should know ──────────────────────────────────────────

def _run_notes(w: _Writer) -> None:
    stages = {str(name): str(status) for name, status in (w.state.get("stages") or {}).items()}
    failed = [name for name, status in stages.items() if status not in ("success", "skipped")]
    if failed:
        w.note(f"These stages did not finish and are not in the text: {_and(failed)}.")
    dropped = w.outputs("analysis_record").get("dropped_samples") or []
    if dropped:
        w.note(f"{_count(len(dropped), 'sample')} had no usable reads and left the analysis: {_and(dropped)}.")
    tree = w.config.get("parafish_tree")
    if isinstance(tree, dict) and tree.get("state") == "modified":
        w.note(f"The code of PARAFISH had changes that are not in its commit ({tree.get('n_changed')} files), so the commit does not identify it.")
    reused = w.config.get("reused_stages")
    if isinstance(reused, dict) and reused:
        w.note("Some stages were taken from earlier runs with the same reads, settings, tools and code: " + _and(f"{stage} from {run}" for stage, run in reused.items()) + ".")
    w.note(f"Give the DOI of the release of PARAFISH you used: {WORKS['faria2026'].link} is the record of all its versions.")
    w.note("The statistics and figures of the Results pages are not described here.")
