"""A SINTAX name is kept only where an alignment supports it (plan task 1.2).

SINTAX's confidence is the share of bootstrap subsamples of a query's k-mers that predict
the same taxon: it measures how stable the prediction is, not how close the query is to
that taxon. In the thesis a copy of the *Hysterothylacium reliquens* amplicon with 5%
random substitutions received the species name with confidence 0.86 to 1.00, and 7 of the
11 species names given to the 141 survey samples had a best identity below 97% (5.4.3,
5.4.4). That identity came from a global alignment run outside the platform.

Here the platform runs it itself: each feature is aligned globally (VSEARCH
``--usearch_global``) against the same reduced reference SINTAX classified it with, and a
SINTAX call is accepted at a rank only if the best identity to reference sequences of the
called taxon reaches that rank's floor: 97% for a species, 95% for a genus, 90% for a
family, the identity grid the reliability column already uses (thesis Table 9). Below the
floor the call moves up to the deepest rank whose floor is met. Ranks above family are not
touched. The floors are configurable (``vsearch_params["identity_floor"]``) and recorded
with the run's parameters; every decision is written to ``<source>_identity.tsv`` beside
the SINTAX table.
"""

from __future__ import annotations

import csv
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

from core.config import VSEARCH_PATH
from core.utils import is_joined_feature

DEFAULT_IDENTITY_FLOOR = {"species": 97.0, "genus": 95.0, "family": 90.0}

# How far below the floors the search still records hits, and how many hits per query it
# keeps: enough to find the best reference of the called taxon, which need not be the best
# hit overall.
SEARCH_MIN_IDENTITY = 0.70
SEARCH_MAX_ACCEPTS = 100
SEARCH_MAX_REJECTS = 500

_LABELS = {"d": "kingdom", "p": "phylum", "c": "class_", "o": "order", "f": "family", "g": "genus", "s": "species"}

EVIDENCE_COLUMNS = [
    "feature_id",
    "source",
    "called_species",
    "species_identity",
    "called_genus",
    "genus_identity",
    "called_family",
    "family_identity",
    "kept_rank",
    "decision",
]


def identity_floor(params: Optional[dict]) -> Dict[str, float]:
    """The floors to apply: the defaults, overridden by any configured value. ``{}`` disables."""
    if params is None:
        return dict(DEFAULT_IDENTITY_FLOOR)
    floor = {}
    for rank, value in dict(params).items():
        if rank in DEFAULT_IDENTITY_FLOOR and value not in (None, ""):
            floor[rank] = float(value)
    return floor


def _key(name: str) -> str:
    return " ".join(str(name or "").replace("_", " ").split()).lower()


def reference_taxonomy(label: str) -> Dict[str, str]:
    """``"AB1.1.900;tax=d:Eukaryota,g:Gadus,s:Gadus_morhua;"`` -> ranks, genus filled from the species."""
    ranks: Dict[str, str] = {}
    _, _, tax = str(label).partition(";tax=")
    for part in tax.rstrip(";").split(","):
        prefix, _, value = part.partition(":")
        rank = _LABELS.get(prefix.strip())
        if rank and value.strip():
            ranks[rank] = value.strip()
    if "genus" not in ranks and ranks.get("species"):
        ranks["genus"] = ranks["species"].replace("_", " ").split()[0]
    return ranks


def _split_joined(query_fasta: Path, out_dir: Path) -> Tuple[Optional[Path], Optional[Path]]:
    """``(continuous, joined)`` FASTA files of the queries; ``None`` for an empty part."""
    parts: Dict[bool, List[str]] = {False: [], True: []}
    current = False
    with Path(query_fasta).open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                current = is_joined_feature(line[1:].split(";")[0].split()[0])
            parts[current].append(line)
    written: List[Optional[Path]] = []
    for joined in (False, True):
        if not parts[joined]:
            written.append(None)
            continue
        path = out_dir / f".{Path(query_fasta).stem}.{'joined' if joined else 'continuous'}.fasta"
        path.write_text("".join(parts[joined]), encoding="utf-8")
        written.append(path)
    return written[0], written[1]


def run_identity_search(query_fasta: Path, db_fasta: Path, out_path: Path) -> Optional[Path]:
    """Global alignment of every query against the reference. ``None`` if VSEARCH failed.

    One thread: with several, VSEARCH can return a different set of tied hits from run to
    run, and the decision must not depend on that.

    Joined features (plan 2.2) are searched apart with ``--iddef 0``: their missing middle
    is one long internal gap, which under VSEARCH's default identity keeps every one of them
    below the search's 70% and left the 141 survey samples and the positive control with
    no identity for any JOTU. ``--iddef 0`` divides the matches by the shorter sequence,
    the query; ``read_hits`` then scores the hit on the read bases alone.
    """
    out_path.parent.mkdir(parents=True, exist_ok=True)
    continuous, joined = _split_joined(Path(query_fasta), out_path.parent)
    outputs = []
    try:
        for part, extra in ((continuous, []), (joined, ["--iddef", "0"])):
            if part is None:
                continue
            part_out = part.with_suffix(".tsv")
            if _search(part, db_fasta, part_out, extra) is None:
                return None
            outputs.append(part_out)
        with out_path.open("w", encoding="utf-8") as handle:
            for part_out in outputs:
                handle.write(part_out.read_text(encoding="utf-8", errors="replace"))
        return out_path
    finally:
        for path in (continuous, joined, *outputs):
            if path is not None:
                path.unlink(missing_ok=True)


def _search(query_fasta: Path, db_fasta: Path, out_path: Path, extra: List[str]) -> Optional[Path]:
    command = [
        VSEARCH_PATH,
        "--usearch_global", str(query_fasta),
        "--db", str(db_fasta),
        "--id", str(SEARCH_MIN_IDENTITY),
        "--maxaccepts", str(SEARCH_MAX_ACCEPTS),
        "--maxrejects", str(SEARCH_MAX_REJECTS),
        "--strand", "both",
        "--userout", str(out_path),
        # The aligned rows let a joined feature (plan 2.2) be scored on its read bases only.
        "--userfields", "query+target+id+qrow+trow",
        "--threads", "1",
        "--quiet",
        *extra,
    ]
    try:
        subprocess.run(command, capture_output=True, text=True, check=True)
    except (subprocess.CalledProcessError, OSError):
        return None
    if not out_path.exists():
        out_path.write_text("", encoding="utf-8")
    return out_path


def read_base_identity(query_row: str, target_row: str) -> float:
    """Identity over the columns where the query has a read base and the target a base.

    A joined feature (JOTU/JASV, plan 2.2) is R1 + 10 N + R2: VSEARCH counts its N as
    matches and the missing middle of the amplicon as one long gap, so its own identity
    says nothing about how well the reads match. Here the spacer and every gap are left
    out, which is the identity of the bases that were actually read.
    """
    compared = matches = 0
    for q, t in zip(query_row.upper(), target_row.upper()):
        if q in "-N" or t == "-":
            continue
        compared += 1
        matches += q == t
    return round(100.0 * matches / compared, 1) if compared else 0.0


def read_hits(path: Optional[Path]) -> Dict[str, List[Tuple[Dict[str, str], float]]]:
    """``{feature_id: [(reference taxonomy, identity), ...]}`` from the search's userout."""
    hits: Dict[str, List[Tuple[Dict[str, str], float]]] = defaultdict(list)
    if not (path and Path(path).exists()):
        return hits
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            try:
                identity = float(fields[2])
            except ValueError:
                continue
            feature = fields[0].split(";")[0].strip()
            if is_joined_feature(feature) and len(fields) >= 5:
                identity = read_base_identity(fields[3], fields[4])
            hits[feature].append((reference_taxonomy(fields[1]), identity))
    return hits


def best_identity(hits: Iterable[Tuple[Dict[str, str], float]], rank: str, taxon: str) -> Optional[float]:
    """Best identity to reference sequences of ``taxon`` at ``rank``, or ``None`` if none was hit."""
    wanted = _key(taxon)
    values = [identity for ranks, identity in hits if _key(ranks.get(rank, "")) == wanted]
    return max(values) if values else None


def apply_identity_floor(record: dict, hits, floor: Dict[str, float]) -> dict:
    """Move ``record`` (one SINTAX call, modified in place) up to the deepest rank the floors allow.

    Returns the evidence row for ``<source>_identity.tsv``.
    """
    called_genus = record.get("genus") or (record.get("species") or "").replace("_", " ").split(" ")[0]
    called = {"species": record.get("species", ""), "genus": called_genus, "family": record.get("family", "")}
    identity = {rank: (best_identity(hits, rank, taxon) if taxon else None) for rank, taxon in called.items()}
    demoted = []
    for rank in ("species", "genus", "family"):
        if not called[rank] or rank not in floor:
            continue
        value = identity[rank]
        if value is None or value < floor[rank]:
            demoted.append(rank)
            # A rank that fails takes every deeper rank with it.
            for deeper in ("species", "genus", "family")[: ("species", "genus", "family").index(rank) + 1]:
                record[deeper] = ""
        else:
            # SILVA without its rank file names the species but no genus: when the species
            # fails and its genus passes, the genus of the binomial is what remains.
            if rank == "genus" and not record.get("genus"):
                record["genus"] = called_genus
            break
    kept = next((rank for rank in ("species", "genus", "family", "order", "class_", "phylum", "kingdom") if record.get(rank)), "unassigned")

    def fmt(value):
        return "" if value is None else f"{value:.1f}"

    return {
        "feature_id": record.get("asv_id", ""),
        "source": record.get("source", ""),
        "called_species": called["species"],
        "species_identity": fmt(identity["species"]),
        "called_genus": called["genus"],
        "genus_identity": fmt(identity["genus"]),
        "called_family": called["family"],
        "family_identity": fmt(identity["family"]),
        "kept_rank": kept,
        "decision": ("moved up from " + ", ".join(demoted)) if demoted else "kept",
    }


def write_evidence(rows: List[dict], path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=EVIDENCE_COLUMNS)
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda row: (row["feature_id"], row["source"])))
    return path
