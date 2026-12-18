"""A consensus whose lineage is coherent (plan task 1.1).

The old consensus walked the ranks from the bottom up and stopped at the deepest rank where
the sources that named one agreed; it then filled every rank above with the first value any
source had there. Two flaws followed (thesis 4.4.5):

* a rank named by a single source was accepted uncontested, even when another source
  contradicted its lineage higher up;
* the ranks above came from whichever record happened to be first, so a genus of one
  source could sit under the class of another. The public test set showed it: an OTU of a
  digenean received ``Platyhelminthes;Trematoda;Azygiida;;Gadus;Gadus_morhua``.

Here every source call becomes a *vote*: its lineage, in the common NCBI spine when every
call of the feature was translated to it (plan 1.3), otherwise as the source wrote it. An
alignment-based call votes only at the ranks whose identity floor it meets (plan 1.2: 97%
species, 95% genus, 90% family), and not at all below the family floor; SINTAX calls were already moved up to the ranks their
identity supports before they got here. The ranks are then walked from the top down, and
the walk stops at the first rank where the votes that name one disagree. The lineage of the
agreed taxon is taken whole from a vote that names it, so on the spine it is NCBI's own
lineage of that taxon, never a patchwork. A rank supported by a single source is still
accepted, but the support column says so ("1/3").

The three rules differ only in how a rank is accepted:

* ``lca``: every vote that names the rank names the same taxon;
* ``strict``: every vote names the rank, and the same taxon (no single-source ranks);
* ``majority``: one taxon is named by more than half of all the votes; the votes that name
  another are set aside for the ranks below.

Without the spine, names above family are not comparable across references (SILVA's
"Nematozoa" is NCBI's "Nematoda", SILVA's kingdom is "Eukaryota" where NCBI's lineages
say "Metazoa"), so the walk compares family, genus and species only and the ranks above are
the donor's own; with nothing agreed at those ranks, the deepest upper rank on which the
votes agree is used, as before. The preflight warns when no taxdump is configured.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional

TAXONOMY_LEVELS = ["kingdom", "phylum", "class_", "order", "family", "genus", "species"]
# Ranks compared when the votes are the sources' own names (no spine).
SOURCE_COMPARABLE_LEVELS = ("family", "genus", "species")
# Identity floors applied to alignment-based calls, top-down: below the family floor the
# call votes above family only, and so on.
FLOOR_LEVELS = ("family", "genus", "species")

_EMPTY = {"", "na", "unclassified", "unknown", "none", "nan", "no-match", "nomatch", "incompletetaxonomy"}


def _text(value) -> str:
    text = str(value or "").strip()
    return "" if text.lower() in _EMPTY else text


def _key(value: str) -> str:
    """Comparison key: case, spaces/underscores and a trailing "(common name)" ignored."""
    clean = _text(value)
    if clean.endswith(")") and "(" in clean:
        clean = clean[: clean.rindex("(")]
    return "_".join(clean.replace("_", " ").split()).lower()


def _identity(record: dict) -> Optional[float]:
    try:
        return float(str(record.get("similarity")).strip())
    except (TypeError, ValueError):
        return None


@dataclass
class Vote:
    source: str
    labels: Dict[str, str]
    keys: Dict[str, str]
    # Ranks removed because the alignment's identity was below that rank's floor.
    floored: List[str] = field(default_factory=list)


@dataclass
class Consensus:
    lineage: Dict[str, str]
    rank: str  # deepest consensus rank, or "unassigned"
    support: int  # votes naming the consensus taxon at that rank
    total: int  # votes cast (sources that named any taxon)
    sources: List[str]  # sources whose vote names the consensus taxon
    on_spine: bool

    @property
    def support_label(self) -> str:
        return f"{self.support}/{self.total}" if self.total else ""


def _spine_labels(record: dict) -> Dict[str, str]:
    lineage = {level: _text(name) for level, name in (record.get("spine_lineage") or {}).items() if _text(name)}
    # A species missing from NCBI was translated through its genus: the spine lineage stops
    # at the genus and the source's binomial is kept below it.
    if "species" not in lineage and str(record.get("spine_match", "")).startswith("genus of binomial") and _text(record.get("species")):
        lineage["species"] = _text(record.get("species"))
    # Spine names are written like the reference labels (underscores), so a consensus does
    # not switch spelling depending on whether a taxdump was configured.
    return {level: name.replace(" ", "_") for level, name in lineage.items()}


def _source_labels(record: dict) -> Dict[str, str]:
    labels = {level: _text(record.get(level)) for level in TAXONOMY_LEVELS if _text(record.get(level))}
    if "species" in labels and "genus" not in labels:
        # A binomial names its genus: without it, a reference that gives only the species
        # would not vote at the genus and a strict consensus would stop above it.
        genus = labels["species"].replace("_", " ").split()[0]
        if genus[:1].isupper() and genus[1:].islower():
            labels["genus"] = genus
    return labels


def build_votes(records: List[dict], floor: Optional[Dict[str, float]] = None) -> tuple:
    """``(votes, on_spine)`` for the records of one feature. Records that name nothing do not vote."""
    named = [record for record in records if _source_labels(record)]
    on_spine = bool(named) and all(record.get("spine_lineage") for record in named)
    votes: List[Vote] = []
    for record in named:
        labels = _spine_labels(record) if on_spine else _source_labels(record)
        floored: List[str] = []
        identity = _identity(record)
        if floor and identity is not None:
            # Plan 1.2's floors, now also for aligners: a 92% BLAST hit does not vote for a
            # genus, let alone a species. Top-down, so a configuration whose floors are not
            # monotone still yields a contiguous lineage.
            for level in FLOOR_LEVELS:
                threshold = floor.get(level)
                if threshold is not None and identity < float(threshold):
                    cut = TAXONOMY_LEVELS.index(level)
                    floored = [rank for rank in TAXONOMY_LEVELS[cut:] if rank in labels]
                    labels = {rank: name for rank, name in labels.items() if TAXONOMY_LEVELS.index(rank) < cut}
                    if level == FLOOR_LEVELS[0]:
                        # Below the family floor an alignment is not evidence for the ranks
                        # above either: a 78% hit over 58% of a cod OTU, to a digenean of
                        # the NCBI SSU package, put the host under Platyhelminthes and
                        # vetoed the 2/2 species call of SILVA and PR2. It does not vote.
                        labels = {}
                    break
        if not labels:
            continue
        votes.append(Vote(str(record.get("source") or ""), labels, {level: _key(name) for level, name in labels.items()}, floored))
    return votes, on_spine


def _accept(level: str, alive: List[Vote], total: int, method: str):
    """``(key, alive_after)`` if ``level`` is accepted, ``None`` if the walk must stop, ``()`` for a gap."""
    having = [vote for vote in alive if level in vote.keys]
    if not having:
        return ()
    counts = Counter(vote.keys[level] for vote in having)
    if method == "majority":
        key, count = max(counts.items(), key=lambda item: (item[1], item[0]))
        if count * 2 <= total:
            return None
        return key, [vote for vote in alive if vote.keys.get(level, key) == key]
    if len(counts) > 1:
        return None
    # Strict: every vote must name the rank, so its support is always n/n. A vote whose
    # lineage ends above it, or skips it, stops the walk.
    if method == "strict" and len(having) < len(alive):
        return None
    return next(iter(counts)), alive


def coherent_consensus(records: List[dict], method: str = "lca", floor: Optional[Dict[str, float]] = None) -> Consensus:
    method = (method or "lca").strip().lower()
    votes, on_spine = build_votes(records, floor)
    total = len(votes)
    if not votes:
        return Consensus({"kingdom": "unclassified"}, "unassigned", 0, 0, [], on_spine)

    comparable = TAXONOMY_LEVELS if on_spine else list(SOURCE_COMPARABLE_LEVELS)
    accepted = None
    alive = list(votes)
    for level in comparable:
        outcome = _accept(level, alive, total, method)
        if outcome == ():
            continue
        if outcome is None:
            break
        key, alive = outcome
        accepted = (level, key)

    if accepted is None and not on_spine:
        # Nothing agreed at family or below: the deepest upper rank on which the votes agree,
        # each rank judged on its own (the names are not comparable across ranks of
        # different references, so no top-down walk here).
        for level in reversed([rank for rank in TAXONOMY_LEVELS if rank not in SOURCE_COMPARABLE_LEVELS]):
            outcome = _accept(level, list(votes), total, method)
            if outcome:
                accepted = (level, outcome[0])
                break

    if accepted is None:
        return Consensus({"kingdom": "unclassified"}, "unassigned", 0, total, [], on_spine)

    level, key = accepted
    agreeing = [vote for vote in votes if vote.keys.get(level) == key]
    cut = TAXONOMY_LEVELS.index(level)
    # The donor gives the whole lineage of the agreed taxon. On the spine every agreeing vote
    # carries the same NCBI lineage above it; on source names the one with the fullest
    # lineage is used (first in source order on a tie), never a mix of several.
    donor = max(agreeing, key=lambda vote: sum(1 for rank in TAXONOMY_LEVELS[: cut + 1] if rank in vote.labels))
    lineage = {rank: donor.labels[rank] for rank in TAXONOMY_LEVELS[: cut + 1] if rank in donor.labels}
    sources = sorted({vote.source.upper() for vote in agreeing if vote.source})
    return Consensus(lineage, level, len(agreeing), total, sources, on_spine)
