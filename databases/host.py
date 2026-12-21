"""The declared host, marked and set apart (plan task 1.6).

In tissue data the host dominates: in the thesis one OTU held 95.6% of the reads, and the
V4 consensus named the black scabbardfish host *Labrus bergylta* (thesis 5.4.4). Until
now the host was guessed from a fixed list of names (Chordata, Actinopteri...), which
misses a host outside it and, applied to one rank at a time, cannot tell host from prey.

Each sample may now declare its host species (sample table; the sample sheet of phase 5
will fill it in bulk). A feature is marked as host when

* its consensus lineage falls within a declared host's NCBI lineage down to at least the
  host's class (every rank both name agrees down to family, and the consensus reaches
  class or deeper: no parasite of a fish is a fish), or
* every source's call (its taxon on the NCBI spine, ``source_assignments.csv``) lies on
  the host's own NCBI path and one of them below the host's phylum. This is the case of a
  call at a rank no consensus column holds: in the 141 survey samples the host OTU (95.6%
  of reads) is 100% identical to the unnamed teleost record FR874430, so SILVA says only
  *Actinopterygii*, a superclass for NCBI, and the consensus stops at *Chordata*; or
* it matches the host sequences the user supplied (global alignment, 97% identity by
  default).

``host_features.csv`` lists the marked features; the parasite composition and the
ordination leave them out by default. ``host_check.csv`` gives, for each sample with a
declared host, the feature with most reads and whether its consensus family is the
declared host's family; a different family is a warning (the SAC samples of the thesis).

Below family the names are not compared when the host's family is known. V4 rarely tells
the genera of a fish family apart and the reference holds few of them: in the thesis
survey every pouting (*Trisopterus luscus*) host OTU was named *Gadus morhua*, a cod of
the same family, and a genus rule left the host unmarked in all its samples. A consensus
of the host's family is the host or a confamilial prey that V4 cannot tell from it.
Without a taxonomy only the binomial is known, so genus and species must agree.

With no declared host and no host sequences nothing is written, and the old name list
still decides in the interface.
"""

from __future__ import annotations

import csv
import subprocess
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set

RANKS = ["kingdom", "phylum", "class_", "order", "family", "genus", "species"]
CONSENSUS_COLUMN = {
    "kingdom": "Consensus_Kingdom",
    "phylum": "Consensus_Phylum",
    "class_": "Consensus_Class",
    "order": "Consensus_Order",
    "family": "Consensus_Family",
    "genus": "Consensus_Genus",
    "species": "Consensus_Species",
}
# The consensus must reach this rank, inside the host's lineage, to be called host.
HOST_MIN_RANK = "class_"
# Deepest rank compared when the host's family is known; below it V4 overclassifies.
HOST_DEEPEST_COMPARED = "family"
DEFAULT_HOST_SEQUENCE_IDENTITY = 0.97

HOST_FEATURE_COLUMNS = ["feature_id", "host", "reason", "consensus_taxon", "sequence_identity"]
HOST_CHECK_COLUMNS = [
    "sample_id",
    "declared_host",
    "declared_family",
    "dominant_feature",
    "dominant_pct_reads",
    "dominant_taxon",
    "dominant_family",
    "dominant_is_host",
    "status",
    "warning",
]


def _key(name) -> str:
    return "_".join(str(name or "").replace("_", " ").split()).lower()


def declared_hosts(samples: Iterable) -> Dict[str, str]:
    """``{sample_id: host}`` from Sample objects or sample dicts; samples without a host are left out."""
    hosts = {}
    for sample in samples or []:
        if isinstance(sample, dict):
            sample_id, host = sample.get("internal_id"), sample.get("host")
        else:
            sample_id, host = getattr(sample, "internal_id", None), getattr(sample, "host", None)
        host = " ".join(str(host or "").replace("_", " ").split())
        if sample_id and host:
            hosts[str(sample_id)] = host
    return hosts


def host_lineage(name: str, spine=None) -> Dict[str, str]:
    """The host's lineage: NCBI's when a spine is open and knows the name, else what the binomial says."""
    if spine is not None:
        candidates = spine.candidates(name)
        # A host is a eukaryote: among homonyms the first eukaryotic candidate.
        lineages = [spine.lineage(taxid) for taxid, _ in candidates]
        for lineage in sorted(lineages, key=lambda lineage: lineage.get("kingdom") != "Eukaryota"):
            if lineage:
                return {rank: value for rank, value in lineage.items() if value}
    words = name.replace("_", " ").split()
    lineage = {}
    if words:
        lineage["genus"] = words[0]
    if len(words) >= 2:
        lineage["species"] = " ".join(words[:2])
    return lineage


def consensus_lineage(row: dict) -> Dict[str, str]:
    return {rank: (row.get(column) or "").strip() for rank, column in CONSENSUS_COLUMN.items() if (row.get(column) or "").strip()}


def falls_in_host(lineage: Dict[str, str], host: Dict[str, str]) -> bool:
    """The consensus agrees with the host at every rank both name down to the host's family
    (all ranks when the family is unknown), compares at one rank at least, and reaches the
    host's class or deeper."""
    if not lineage or not host:
        return False
    deepest = max(RANKS.index(rank) for rank in lineage)
    if deepest < RANKS.index(HOST_MIN_RANK):
        return False
    shared = [rank for rank in RANKS if rank in lineage and rank in host]
    if host.get("family"):
        upper = [rank for rank in shared if RANKS.index(rank) <= RANKS.index(HOST_DEEPEST_COMPARED)]
        # A consensus with only genus and species still has to name the host's.
        shared = upper or shared
    if not shared:
        return False
    return all(_key(lineage[rank]) == _key(host[rank]) for rank in shared)


def host_taxid(name: str, spine=None):
    """The host's NCBI taxid (the first eukaryotic candidate, as in ``host_lineage``)."""
    if spine is None:
        return None
    candidates = [taxid for taxid, _ in spine.candidates(name)]
    for taxid in sorted(candidates, key=lambda taxid: spine.lineage(taxid).get("kingdom") != "Eukaryota"):
        if spine.lineage(taxid):
            return taxid
    return None


def read_source_taxa(path) -> Dict[str, List[int]]:
    """``{feature_id: [spine taxid of each source's call]}`` from ``source_assignments.csv``."""
    taxa: Dict[str, List[int]] = {}
    path = Path(path) if path else None
    if not path or not path.exists():
        return taxa
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            text = str(row.get("spine_taxid") or "").strip()
            feature = str(row.get("feature_id") or "").strip()
            if feature and text.isdigit():
                taxa.setdefault(feature, []).append(int(text))
    return taxa


def _on_host_path(taxids: List[int], host: Optional[int], spine) -> bool:
    """Every taxid lies on the host's NCBI path and one of them below the host's phylum."""
    if spine is None or host is None or not taxids:
        return False
    path = [node for node, _ in spine.full_path(host)]
    ranks = {node: rank for node, rank in spine.full_path(host)}
    phylum = next((index for index, node in enumerate(path) if ranks[node] == "phylum"), None)
    if phylum is None:
        return False
    positions = []
    for taxid in taxids:
        taxid = spine._current(taxid)
        if taxid not in ranks:
            return False
        positions.append(path.index(taxid))
    # The path runs from the host up to the root: below the phylum is a smaller index.
    return min(positions) < phylum


def _agrees(lineage: Dict[str, str], host: Dict[str, str]) -> bool:
    """No rank both name disagrees (the consensus may name none, or only the domain)."""
    return all(_key(lineage[rank]) == _key(host[rank]) for rank in RANKS if rank in lineage and rank in host)


def _deepest_name(lineage: Dict[str, str]) -> str:
    for rank in reversed(RANKS):
        if lineage.get(rank):
            return lineage[rank]
    return ""


def host_sequence_hits(features_fasta, host_fasta, identity: float = DEFAULT_HOST_SEQUENCE_IDENTITY, threads: int = 1) -> Dict[str, float]:
    """``{feature_id: identity %}`` for features that align to the user's host sequences."""
    features_fasta, host_fasta = Path(features_fasta), Path(host_fasta)
    out = features_fasta.parent / "host_sequences_hits.tsv"
    command = [
        "vsearch",
        "--usearch_global",
        str(features_fasta),
        "--db",
        str(host_fasta),
        "--id",
        f"{identity:.2f}",
        "--strand",
        "both",
        "--maxaccepts",
        "1",
        "--threads",
        str(max(1, int(threads))),
        "--userout",
        str(out),
        "--userfields",
        "query+target+id",
        "--quiet",
    ]
    subprocess.run(command, check=True, capture_output=True, text=True)
    hits: Dict[str, float] = {}
    try:
        for line in out.read_text(encoding="utf-8").splitlines():
            parts = line.split("\t")
            if len(parts) >= 3:
                feature = parts[0].split(";")[0]
                hits[feature] = max(hits.get(feature, 0.0), float(parts[2]))
    finally:
        out.unlink(missing_ok=True)
    return hits


def mark_host_features(
    consensus_rows: List[dict],
    hosts: Dict[str, str],
    spine=None,
    sequence_hits: Optional[Dict[str, float]] = None,
    source_taxa: Optional[Dict[str, List[int]]] = None,
) -> List[dict]:
    """One row per host feature (``HOST_FEATURE_COLUMNS``)."""
    lineages = {name: host_lineage(name, spine) for name in sorted(set(hosts.values()))}
    taxids = {name: host_taxid(name, spine) for name in lineages}
    sequence_hits = sequence_hits or {}
    source_taxa = source_taxa or {}
    rows = []
    for row in consensus_rows:
        feature = (row.get("feature_id") or row.get("ASV_ID") or "").strip()
        if not feature:
            continue
        lineage = consensus_lineage(row)
        matched = [name for name, host in lineages.items() if falls_in_host(lineage, host)]
        reasons = []
        if matched:
            reasons.append("lineage")
        else:
            matched = [
                name
                for name, host in lineages.items()
                if _agrees(lineage, host) and _on_host_path(source_taxa.get(feature, []), taxids[name], spine)
            ]
            if matched:
                reasons.append("source taxa")
        if feature in sequence_hits:
            reasons.append("sequence")
        if not reasons:
            continue
        rows.append(
            {
                "feature_id": feature,
                "host": "|".join(matched) if matched else ("|".join(sorted(lineages)) or "host sequences"),
                "reason": "+".join(reasons),
                "consensus_taxon": _deepest_name(lineage),
                "sequence_identity": f"{sequence_hits[feature]:.2f}" if feature in sequence_hits else "",
            }
        )
    return rows


def host_check(
    matrix_path,
    consensus_rows: List[dict],
    hosts: Dict[str, str],
    host_features: Set[str],
    spine=None,
) -> List[dict]:
    """Per sample with a declared host: the dominant feature and whether its family is the host's."""
    from analysis.analysis_metrics import load_matrix

    features, samples, counts = load_matrix(matrix_path)
    by_feature = {(row.get("feature_id") or row.get("ASV_ID") or "").strip(): consensus_lineage(row) for row in consensus_rows}
    lineages = {name: host_lineage(name, spine) for name in sorted(set(hosts.values()))}
    rows = []
    for sample_id, host in sorted(hosts.items()):
        declared_family = lineages[host].get("family", "")
        row = {column: "" for column in HOST_CHECK_COLUMNS}
        row.update({"sample_id": sample_id, "declared_host": host, "declared_family": declared_family})
        if sample_id not in samples:
            row.update({"status": "sample not in the abundance table"})
            rows.append(row)
            continue
        values = counts[samples.index(sample_id)]
        total = float(values.sum())
        if total <= 0:
            row.update({"status": "no reads"})
            rows.append(row)
            continue
        index = int(values.argmax())
        feature = features[index]
        lineage = by_feature.get(feature, {})
        family = lineage.get("family", "")
        row.update(
            {
                "dominant_feature": feature,
                "dominant_pct_reads": f"{values[index] / total * 100:.2f}",
                "dominant_taxon": _deepest_name(lineage) or "unclassified",
                "dominant_family": family,
                "dominant_is_host": "yes" if feature in host_features else "no",
            }
        )
        if not declared_family:
            row["status"] = "host family unknown"
            row["warning"] = f"{host} is not in the taxonomy; configure DB_TAXDUMP_PATH to check the dominant feature"
        elif not family and feature in host_features:
            # Marked host from its sources' calls (Actinopterygii in the survey): the
            # dominant feature is the host, which is what the check asks.
            row["status"] = "ok"
        elif not family:
            row["status"] = "no consensus family"
            row["warning"] = (
                f"The dominant feature ({feature}, {row['dominant_pct_reads']}% of reads) has no consensus family to compare with {declared_family}"
            )
        elif _key(family) == _key(declared_family):
            row["status"] = "ok"
        else:
            row["status"] = "family differs"
            row["warning"] = (
                f"The dominant feature ({feature}, {row['dominant_pct_reads']}% of reads) is {row['dominant_taxon']} "
                f"({family}), not the declared host's family {declared_family}: check the host assignment"
            )
        rows.append(row)
    return rows


def read_host_features(databases_dir) -> Optional[Set[str]]:
    """The marked host features of a feature set, or ``None`` when the run declared no host."""
    path = Path(databases_dir) / "metrics" / "host_features.csv"
    if not path.exists():
        return None
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["feature_id"] for row in csv.DictReader(handle) if row.get("feature_id")}


def read_host_warnings(databases_dir) -> List[dict]:
    path = Path(databases_dir) / "metrics" / "host_check.csv"
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as handle:
        return [row for row in csv.DictReader(handle) if row.get("warning")]
