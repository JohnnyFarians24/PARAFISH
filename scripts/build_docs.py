#!/usr/bin/env python
"""The parts of the documentation that repeat the code, written from the code (plan 5.1).

The settings with their defaults, the primer pairs and the explanations of errors exist once,
in Setup, ``core/run_file.py``, ``analysis/vsearch_runner.py`` and ``core/failures.py``. This
script writes them into the pages, between ``<!-- generated: NAME -->`` and
``<!-- /generated -->``. ``tests/test_docs.py`` fails when a page is not what the code says.

Usage:
    python scripts/build_docs.py            # rewrite the pages
    python scripts/build_docs.py --check    # only say which are out of date
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
sys.path.insert(0, str(ROOT))

_BLOCK = re.compile(r"(<!-- generated: ([\w-]+) -->\n).*?(<!-- /generated -->)", re.DOTALL)

# Fields of Setup whose value is not one name of the run file (the others are in ui/callbacks_repeat.py).
_IN_FILE = {
    "setup-workflow-mode": "`[run] stages`",
    "setup-analysis-method": "`[run] method`",
    "setup-trim-slidingwindow": "`[trimmomatic] window_size`, `window_quality`",
    "setup-genus-threshold": "`[vsearch.identity_floor] genus`",
    "setup-family-threshold": "`[vsearch.identity_floor] family`",
    "setup-species-threshold": "`[vsearch.identity_floor] species`",
    "setup-db-sources": "`[run] db_sources`",
    "setup-server-custom-db": "`[vsearch] custom_db_path`",
    "setup-bold-db": "`[bold] db`",
    "setup-bold-mode": "`[bold] mode`",
    "setup-phylo-mode": "`[run] phylo_mode`",
    "setup-raxml-bootstraps": "`[phylo] bs_trees`",
    "setup-phylo-fast-above": "`[phylo] fast_above`",
    "setup-reuse-from": "the option `--reuse-from`",
}
# Three fields share one label in Setup, and some have no help text there.
_LABELS = {
    "setup-workflow-mode": "Stages",
    "setup-species-threshold": "Identity needed for a species name (%)",
    "setup-genus-threshold": "Identity needed for a genus name (%)",
    "setup-family-threshold": "Identity needed for a family name (%)",
    "setup-detection-min-reads": "Detection: minimum reads per sample",
    "setup-detection-min-relative": "Detection: minimum % of the sample's reads",
    "setup-remote-fresh": "Ask NCBI and BOLD again",
    "setup-delete-intermediates": "Delete intermediate files when the run succeeds",
    "setup-server-custom-db": "Your own database",
    "setup-phylo-mode": "Tree: mode",
}
_HELP = {
    "setup-workflow-mode": "Which stages run: all, a choice of them, or one.",
    "setup-analysis-method": "OTUs (VSEARCH), ASVs (DADA2), or both side by side.",
    "setup-db-sources": "The references asked. One that cannot have the marker of the run is reported as not applicable. Installed packages appear here too, as `pkg:<name>` in the run file.",
    "setup-server-custom-db": "A FASTA of yours. A plain one is compared by BLAST, outside the consensus; one with `;tax=` headers is classified and enters it.",
    "setup-sintax-cutoff": "The bootstrap confidence SINTAX needs to give a name (SILVA, PR2).",
    "setup-ncbi-evalue": "Matches in GenBank with a larger e-value are not used.",
    "setup-ncbi-maxhits": "How many matches GenBank returns for each sequence.",
    "setup-bold-db": "Which library of BOLD answers.",
    "setup-bold-mode": "How thoroughly BOLD searches: faster or more exhaustive.",
    "setup-db-consensus": "How the names given by several references become one. See [Reading the results](results.md#the-consensus).",
}
# Settings only the run file has: what each one is. A new one without its line stops this script.
_FILE_ONLY = {
    ("merging", "max_uncalled_base"): "Largest share of `N` in a merged read. 0: none.",
    ("merging", "threads"): "Threads of the merger.",
    ("merging", "test"): "(PEAR) Which of its two statistical tests is used.",
    ("vsearch", "identity_floor"): "The three identities above, as a table.",
    ("vsearch", "species_threshold"): "The species identity as Setup shows it. The one that decides is `identity_floor`.",
    ("vsearch", "workers"): "Kept for old files; it changes nothing.",
    ("vsearch", "custom_db_kind"): "What the FASTA of `custom_db_path` is: `sintax` or `blast` (a plain one). Empty: found from its headers.",
    ("vsearch", "ncbi_task"): "The BLAST task used in GenBank. Empty: `megablast` over the internet, `blastn` in a local database.",
    ("vsearch", "ncbi_word_size"): "The BLAST word size used in GenBank. 0: that of the task.",
    ("vsearch", "primer_check_min_pct"): "A run does not start when fewer than this percentage of the first reads of a sample carry the primers.",
    ("vsearch", "disk_check"): "Whether a run that does not fit the disk is refused.",
    ("vsearch", "primer_strip_left"): "Bases cut from the start by length, for reads whose primers cannot be found by sequence.",
    ("vsearch", "primer_strip_right"): "The same, from the end.",
    ("vsearch", "fastq_trunclen"): "Single-end reads: the length all are cut to. 0: chosen from the qualities.",
    ("vsearch", "fastq_trunc_auto"): "Whether that length is chosen when it is 0.",
    ("dada2", "truncQ"): "A read is cut at the first base of this quality or lower.",
    ("dada2", "ref_fasta"): "Reference for DADA2's own classifier, which the consensus does not use.",
    ("dada2", "multithread"): "Whether DADA2 uses several threads.",
    ("dada2", "trunc_auto"): "Whether the truncation lengths are chosen when both are 0.",
    ("dada2", "seed"): "Seed of the error model.",
    ("dada2", "err_nbases"): "How many bases the error model learns from. 0: up to DADA2's own number, fewer when little memory is free.",
    ("dada2", "join_unmerged"): "Whether pairs that do not overlap are kept as joined features (`JASV`).",
    ("bold", "thresholds"): "Identities BOLDigger3 asks for a species, genus, family and order.",
    ("mafft", "mode"): "`auto`, or `accurate`: slower, for hard alignments.",
    ("mafft", "adjust_direction"): "Whether MAFFT turns round the sequences that are in the other direction.",
    ("mafft", "threads"): "Threads of MAFFT.",
    ("phylo", "model"): "Substitution model of RAxML-NG.",
    ("phylo", "bs_metric"): "Which bootstrap support is written: `fbp` (Felsenstein) or `tbe` (transfer).",
    ("phylo", "threads"): "Threads of the tree programs.",
    ("phylo", "seed"): "Seed of RAxML-NG.",
    ("phylo", "fasttree_gamma"): "FastTree with gamma-distributed rates.",
    ("phylo", "fasttree_gtr"): "FastTree with the GTR model.",
}


def _text(item) -> str:
    if item is None:
        return ""
    if isinstance(item, (str, int, float)):
        return str(item)
    if isinstance(item, (list, tuple)):
        return " ".join(filter(None, map(_text, item)))
    return _text(getattr(item, "children", None))


def setup_fields() -> list[dict]:
    """Every setting the page of Setup shows, in its order: id, label, help, value, options."""
    from ui.pages.page_setup import layout

    fields, note = [], {"label": "", "help": ""}
    kinds = {"Input", "Dropdown", "RadioItems", "Checklist", "Slider"}

    def walk(item):
        if isinstance(item, (list, tuple)):
            for part in item:
                walk(part)
            return
        if not hasattr(item, "to_plotly_json") or (getattr(item, "style", None) or {}).get("display") == "none":
            return
        kind = type(item).__name__
        if kind == "Label":
            note.update(label=_text(item), help="")
        if getattr(item, "title", None):
            note["help"] = item.title
        name = str(getattr(item, "id", "") or "")
        if kind in kinds and name.startswith("setup-") and not name.startswith("setup-enable-"):
            options = {option["value"]: _text(option["label"]).strip() for option in (getattr(item, "options", None) or []) if isinstance(option, dict)}
            fields.append({"id": name, "kind": kind, "label": note["label"], "help": note["help"], "value": getattr(item, "value", None), "options": options})
        walk(getattr(item, "children", None))

    walk(layout() if callable(layout) else layout)
    return fields


def _cell(text) -> str:
    return " ".join(str(text).split()).replace("|", "\\|")


def _shown(field: dict) -> str:
    value, options = field["value"], field["options"]
    if field["kind"] == "Checklist":
        if set(options) == {"on"}:
            return "on" if value else "off"
        return ", ".join(options.get(item, item).split(" — ")[0].strip() for item in value or [])
    if options and value in options:
        return re.split(r" — |: ", options[value])[0].strip()
    return "none" if value in (None, "") else str(value)


def _place(field_id: str) -> str:
    from ui.callbacks_repeat import _FIELDS

    if field_id in _IN_FILE:
        return _IN_FILE[field_id]
    group, name, _ = _FIELDS[field_id]
    return f"`[{'merging' if group == 'pear' else group}] {name}`"


def _is_named(places: list[str], section: str, name: str) -> bool:
    return any(f"[{section}]" in place and re.search(rf"\b{name}\b", place) for place in places)


def settings() -> str:
    """The settings of Setup, then those only the run file has."""
    from core import run_file

    rows, places = [], []
    for field in setup_fields():
        place = _place(field["id"])
        places.append(place)
        text = _HELP.get(field["id"]) or re.sub(r" ?Defaults?: [^.]*(?:\.\d+)*[^.]*\.?$", "", field["help"])
        if not text:
            raise SystemExit(f"{field['id']} has no explanation: write it in Setup, or in _HELP of {Path(__file__).name}")
        rows.append(f"| {_cell(_LABELS.get(field['id']) or field['label'])} | {_cell(_shown(field))} | {place} | {_cell(text)} |")
    lines = ["| In Setup | Default | In the run file | What it is |", "|---|---|---|---|", *rows, "", "### Only in the run file", ""]
    lines += ["| Setting | Default | What it is |", "|---|---|---|"]
    seen = set()
    for section, known in run_file.defaults().items():
        for name, default in {**known, **run_file._OPTIONAL.get(section, {})}.items():
            if _is_named(places, section, name) and (section, name) not in _FILE_ONLY:
                continue
            if (section, name) not in _FILE_ONLY:
                raise SystemExit(f"[{section}] {name} is in no page: explain it in _FILE_ONLY of {Path(__file__).name}")
            seen.add((section, name))
            shown = {True: "true", False: "false", None: "none", "": "empty"}.get(default, default) if not isinstance(default, (list, dict, int, float)) or isinstance(default, bool) else default
            if isinstance(default, dict):
                shown = ", ".join(f"{key} {value:g}" for key, value in default.items())
            if isinstance(default, list):
                shown = ", ".join(map(str, default))
            lines.append(f"| `[{section}] {name}` | {_cell(shown)} | {_cell(_FILE_ONLY[(section, name)])} |")
    if set(_FILE_ONLY) - seen:
        raise SystemExit(f"explained but gone from the code: {sorted(set(_FILE_ONLY) - seen)}")
    return "\n".join(lines)


def primers() -> str:
    from analysis.vsearch_runner import PRESET_FRAGMENTS, PRESET_MARKER, PRIMER_PRESETS, preset_lengths

    lines = ["| Preset | Marker | Forward | Reverse | Fragment, without primers |", "|---|---|---|---|---|"]
    for name, (forward, reverse) in PRIMER_PRESETS.items():
        shortest, longest = preset_lengths(name)
        usual = f"about {PRESET_FRAGMENTS[name][1]} bases, " if name in PRESET_FRAGMENTS else ""
        lines.append(f"| `{name}` | {PRESET_MARKER[name]} | `{forward}` | `{reverse}` | {usual}kept from {shortest} to {longest} |")
    return "\n".join(lines)


def errors() -> str:
    from core.failures import _RULES, _UNKNOWN

    parts, seen = [], {}
    for rule in (*_RULES, _UNKNOWN):
        seen[rule.title] = seen.get(rule.title, 0) + 1
        title = rule.title if seen[rule.title] == 1 else f"{rule.title}: cutadapt failed" if rule.code == "primers_left" else f"{rule.title} ({rule.code})"
        parts.append(f"### {title}\n\n**Probable cause.** {rule.cause}\n\n**What to do.** {rule.action}")
    return "\n\n".join(parts)


GENERATED = {"settings": settings, "primers": primers, "errors": errors}


def rewrite(text: str) -> str:
    return _BLOCK.sub(lambda match: f"{match.group(1)}\n{GENERATED[match.group(2)]()}\n\n{match.group(3)}", text)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true", help="write nothing; fail when a page is out of date")
    check = parser.parse_args(argv).check
    old = []
    for page in sorted(DOCS.rglob("*.md")):
        text = page.read_text(encoding="utf-8")
        new = rewrite(text)
        if new != text:
            old.append(page)
            if not check:
                page.write_text(new, encoding="utf-8")
    for page in old:
        print(f"{'out of date' if check else 'written'}: {page.relative_to(ROOT)}")
    return 1 if check and old else 0


if __name__ == "__main__":
    raise SystemExit(main())
