"""Plan 5.5: a run in the formats other programs read, one folder per feature set.

``export/otu/`` and ``export/asv/`` each hold everything needed to go on in R, QIIME 2 or Python,
under one set of names, so nothing has to be matched by hand:

* ``table.biom``: raw counts, taxonomy and what is known of each sample (BIOM 1.0, JSON);
* ``taxonomy.tsv`` and ``sample_metadata.tsv``: the same two as tables;
* ``sequences.fasta``: the sequence of each feature, named after it and nothing else;
* ``tree.nwk``: the tree with support, its tips named after the features (when there is one);
* ``load_phyloseq.R``: puts all of it in one phyloseq object.

It is written at the end of every run from whatever ran: without the Databases stage the
taxonomy is empty, without Phylo there is no tree. The folder is made from the record of the
run (``progress.json``), so it can be made for older runs too (:func:`export_files`).
"""

from __future__ import annotations

import csv
import re
import shutil
import tempfile
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

FOLDER = "export"
BIOM, TAXONOMY, SAMPLES, SEQUENCES, TREE, SCRIPT = (
    "table.biom", "taxonomy.tsv", "sample_metadata.tsv", "sequences.fasta", "tree.nwk", "load_phyloseq.R",
)
_SETS = ("otu", "asv")
_FIRST_FIELDS = ("group", "sample_type", "is_control", "host", "marker", "reads")
_KNOWN_FIELDS = ("tissue", "individual", "site", "date")

LOAD_PHYLOSEQ = '''# This PARAFISH run as one phyloseq object, `ps`. Run it from the folder it is in (setwd).
# Needs phyloseq: install.packages("BiocManager"); BiocManager::install("phyloseq")

library(phyloseq)

tax <- as.matrix(read.delim("taxonomy.tsv", row.names = 1, colClasses = "character", na.strings = "", quote = ""))
sam <- read.delim("sample_metadata.tsv", row.names = 1, check.names = FALSE, na.strings = "", quote = "")

ps <- phyloseq(
  otu_table(import_biom("table.biom")),  # raw counts: not rarefied, not relative
  tax_table(tax),                        # empty where the consensus stopped
  sample_data(sam)
)
ps <- merge_phyloseq(ps, Biostrings::readDNAStringSet("sequences.fasta"))

# phyloseq drops, without a word, the features that are not in the tree (the ones under 100
# bases are not aligned). So the tree goes in only if it has them all.
if (file.exists("tree.nwk")) {
  tree <- read_tree("tree.nwk")
  absent <- setdiff(taxa_names(ps), tree$tip.label)
  if (length(absent) == 0) {
    ps <- merge_phyloseq(ps, tree)
  } else {
    message(length(absent), " features are not in the tree, so it was left out. To keep only the ones in it:\\n",
            "  ps <- merge_phyloseq(prune_taxa(tree$tip.label, ps), tree)")
  }
}

# The controls are kept, so that leaving them out is your decision:
#   ps <- prune_samples(sample_data(ps)$is_control == "no", ps)

ps
'''


def _inside(run_dir: Path, value) -> Optional[Path]:
    """The file ``value`` names, if it is one of this run's."""
    if not value or len(str(value)) > 4096:
        return None
    try:
        path = Path(str(value)).resolve()
        return path if path.is_file() and path.is_relative_to(run_dir.resolve()) else None
    except (OSError, ValueError):
        return None


def _feature_sets(run_dir: Path, state: dict) -> Iterable[Tuple[str, Path, Optional[Path]]]:
    outputs = (state.get("analysis_record") or {}).get("outputs") or {}
    for entry in outputs.get("feature_sets") or []:
        if isinstance(entry, dict) and entry.get("key") in _SETS and (matrix := _inside(run_dir, entry.get("matrix"))):
            yield entry["key"], matrix, _inside(run_dir, entry.get("fasta"))


def _tsv(path: Path, rows: Iterable[list]) -> None:
    # A tab or a line break inside a value would move the ones after it to other columns.
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for row in rows:
            handle.write("\t".join(re.sub(r"\s+", " ", str(cell)).strip() for cell in row) + "\n")


def sample_table(state: dict, samples: List[str], reads: Dict[str, int]) -> Tuple[List[str], Dict[str, Dict[str, str]]]:
    """``(columns, {sample: {column: value}})`` for the samples of the matrix, in its order."""
    known = {str(sample.get("internal_id")): sample for sample in (state.get("preprocess_record") or {}).get("next_samples") or [] if isinstance(sample, dict)}
    rows: Dict[str, Dict[str, str]] = {}
    for name in samples:
        sample = known.get(name) or {}
        kind = sample.get("sample_type") or ("negative_control" if sample.get("is_control") else "sample")
        row = {
            "group": sample.get("group") or "ungrouped",  # never empty: R drops the samples without a group from its plots
            "sample_type": kind,
            "is_control": "yes" if sample.get("is_control") or kind != "sample" else "no",
            "host": sample.get("host") or "",
            "marker": sample.get("marker") or "",
            "reads": str(reads.get(name, 0)),
        }
        for key, value in (sample.get("metadata") or {}).items():
            if value not in (None, "") and key not in row and key != "sample_id":
                row[str(key)] = str(value)
        rows[name] = row
    found = {key for row in rows.values() for key, value in row.items() if value}
    extra = [key for key in _KNOWN_FIELDS if key in found] + sorted(found - set(_FIRST_FIELDS) - set(_KNOWN_FIELDS), key=str.lower)
    columns = [key for key in _FIRST_FIELDS if key in found or key != "host"] + extra
    return columns, {name: {key: row.get(key, "") for key in columns} for name, row in rows.items()}


def _write_sequences(fasta: Path, features: List[str], target: Path) -> None:
    wanted, keep = set(features), False
    with fasta.open(encoding="utf-8", errors="replace") as source, target.open("w", encoding="utf-8", newline="\n") as out:
        for line in source:
            if line.startswith(">"):
                name = re.split(r"[;\s]", line[1:], maxsplit=1)[0]
                keep = name in wanted
                line = f">{name}\n"
            if keep:
                out.write(line)


def _original_names(run_dir: Path, key: str) -> Dict[str, str]:
    """``{tip: feature}`` from the table the alignment wrote."""
    try:
        with (run_dir / "phylo" / key / "mafft" / "reversed_asvs.csv").open(newline="", encoding="utf-8") as handle:
            return {row["ASV_ID"]: re.split(r"[;\s]", row["Original_Header"], maxsplit=1)[0] for row in csv.DictReader(handle)}
    except (OSError, KeyError, TypeError):
        return {}


def rename_tips(newick: str, names: Dict[str, str]) -> str:
    """The tree with the feature of each tip. MAFFT writes ``_R_`` before the ones it turned around."""

    def feature(match: re.Match) -> str:
        tip = match.group(2)
        tip = tip[3:] if tip.startswith("_R_") else tip
        return match.group(1) + names.get(tip, tip)

    # A tip follows "(" or ","; what follows ")" is a support value.
    return re.sub(r"([(,]\s*)([^\s(),:;\[\]']+)", feature, newick)


def write_exports(run_dir, state: dict, target=None) -> List[Path]:
    """Write ``<target>/<set>/`` for each feature set. ``target`` is ``<run>/export`` by default."""
    from analysis.analysis_metrics import load_matrix
    from databases.database_metrics import TAXONOMY_RANKS, consensus_lineages, write_biom

    run_dir = Path(run_dir)
    target = Path(target) if target else run_dir / FOLDER
    trees = ((state.get("phylo_record") or {}).get("outputs") or {}).get("phylo_by_set") or {}
    written: List[Path] = []
    for key, matrix, fasta in _feature_sets(run_dir, state):
        features, samples, counts = load_matrix(matrix)
        if not features or not samples:
            continue
        folder = target / key
        folder.mkdir(parents=True, exist_ok=True)
        columns, rows = sample_table(state, samples, {name: int(counts[index].sum()) for index, name in enumerate(samples)})
        consensus = run_dir / "databases" / key / "taxonomy_consensus.csv"
        consensus = consensus if consensus.is_file() else None

        write_biom(matrix, consensus, folder / BIOM, sample_metadata=rows, table_id=f"{run_dir.name} {key}")
        lineages = consensus_lineages(consensus, features)
        _tsv(folder / TAXONOMY, [["feature_id", *(rank.strip("_").capitalize() for rank in TAXONOMY_RANKS)], *([feature, *lineages[feature]] for feature in features)])
        _tsv(folder / SAMPLES, [["sample_id", *columns], *([name, *(rows[name][column] for column in columns)] for name in samples)])
        names = [BIOM, TAXONOMY, SAMPLES]
        if fasta:
            _write_sequences(fasta, features, folder / SEQUENCES)
            names.append(SEQUENCES)
        step = trees.get(key) if isinstance(trees, dict) else None
        tree = _inside(run_dir, ((step or {}).get("files") or {}).get("tree_nwk")) if (step or {}).get("success") else None
        if tree:
            (folder / TREE).write_text(rename_tips(tree.read_text(encoding="utf-8"), _original_names(run_dir, key)), encoding="utf-8")
            names.append(TREE)
        (folder / SCRIPT).write_text(LOAD_PHYLOSEQ, encoding="utf-8")
        written += [folder / name for name in (*names, SCRIPT)]
    return written


def export_files(run_dir, state: dict) -> Dict[str, bytes]:
    """``{"export/otu/table.biom": bytes}`` for a ZIP: the run's own folder, or made now for a run without one."""
    run_dir = Path(run_dir)
    names = (BIOM, TAXONOMY, SAMPLES, SEQUENCES, TREE, SCRIPT)
    there = [path for key in _SETS for name in names if (path := _inside(run_dir, run_dir / FOLDER / key / name))]
    if there:
        return {path.relative_to(run_dir.resolve()).as_posix(): path.read_bytes() for path in there}
    scratch = Path(tempfile.mkdtemp(prefix="parafish_export_"))
    try:
        return {f"{FOLDER}/{path.relative_to(scratch).as_posix()}": path.read_bytes() for path in write_exports(run_dir, state, scratch)}
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
