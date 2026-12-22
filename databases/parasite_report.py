"""Plan 5.3: what was found in each fish, by taxonomic group (Table 19 of the thesis).

A parasitologist wants, at the end of a run, one table: for every group of organisms, how
many features and reads, which names, how many fish carried it out of how many were sampled
(overall and per host species, or per any field of the sample sheet), in which tissues, how
deep the consensus went and how close the best match was. The thesis built it with scripts
outside the platform; here it comes from the run's own tables:

* the detections (plan 1.7): a feature counts in a sample only where it is a detection, so
  the read thresholds and the contaminants apply;
* the host features (plan 1.6), which are left out: the fish itself is not a finding;
* the sample information the run was given (plan 5.2), written to ``sample_info.csv``:
  controls are left out, and samples of the same fish (host + individual) are one fish.
  A sample with no individual is a fish of its own, and the table says how many such.

A feature not resolved down to the chosen rank goes to a group named after its deepest
rank, "Nematoda (family unresolved)", so that nothing found is dropped from the table.
"""

from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Optional

RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
GROUP_RANKS = RANKS[1:]
DEFAULT_RANK = "family"
DEFAULT_COLUMN = "host"
RANK_LETTER = {"species": "S", "genus": "G", "family": "F", "order": "O", "class": "C", "phylum": "P", "kingdom": "K"}
ANY_GROUP = "Any group"

SAMPLE_INFO_COLUMNS = ["sample_id", "host", "sample_type", "individual", "tissue", "site", "date", "group"]
GROUP_COLUMNS = [
    "group",
    "features",
    "reads",
    "names",
    "best_matches",
    "identity_min",
    "identity_max",
    "positive_fish",
    "fish_sampled",
    "by_column",
    "tissues",
    "consensus_ranks",
    "reliability",
]
INDIVIDUAL_COLUMNS = ["fish", "host", "column_value", "samples", "tissues_sampled", "group", "features", "reads", "tissues_positive"]


def _rows(path) -> list[dict]:
    if not (path and Path(path).is_file()):
        return []
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_sample_info(path, hosts: Optional[dict] = None, sample_types: Optional[dict] = None, metadata: Optional[dict] = None, groups: Optional[dict] = None, samples: Iterable[str] = ()) -> Optional[Path]:
    """``sample_info.csv``: what the run knew of each sample, so the report can be rebuilt from disk."""
    hosts, sample_types, metadata, groups = hosts or {}, sample_types or {}, metadata or {}, groups or {}
    names = list(dict.fromkeys([*samples, *hosts, *sample_types, *metadata, *groups]))
    if not names:
        return None
    extra = sorted({key for values in metadata.values() for key in (values or {}) if key not in SAMPLE_INFO_COLUMNS}, key=str.lower)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([*SAMPLE_INFO_COLUMNS, *extra])
        for name in names:
            fields = metadata.get(name) or {}
            writer.writerow(
                [
                    name,
                    hosts.get(name) or "",
                    sample_types.get(name) or "sample",
                    fields.get("individual", ""),
                    fields.get("tissue", ""),
                    fields.get("site", ""),
                    fields.get("date", ""),
                    groups.get(name) or "",
                    *(fields.get(key, "") for key in extra),
                ]
            )
    return path


def _deepest(consensus: dict) -> tuple[str, str]:
    """``(rank, taxon)`` of the deepest consensus rank."""
    for rank in reversed(RANKS):
        value = (consensus.get(f"Consensus_{rank.capitalize()}") or "").strip()
        if value:
            return rank, value
    return "", ""


def feature_group(consensus: dict, rank: str) -> str:
    """The group of a feature at ``rank``; one not resolved that far is named after its deepest rank."""
    value = (consensus.get(f"Consensus_{rank.capitalize()}") or "").strip()
    if value:
        return value.replace("_", " ")
    deepest_rank, deepest = _deepest(consensus)
    if not deepest:
        return f"Unassigned ({rank} unresolved)"
    return f"{deepest.replace('_', ' ')} ({rank} unresolved)"


def _fish_key(info: dict, sample: str) -> str:
    individual = (info.get("individual") or "").strip()
    if not individual:
        return sample
    host = (info.get("host") or "").strip()
    return f"{host} {individual}".strip() if host else individual


def best_matches(set_dir) -> dict[str, tuple[float, str]]:
    """``{feature: (identity, name)}``: the closest reference sequence over every source.

    From the global alignments the identity floor runs (``<source>_identity_hits.tsv``,
    plan 1.2), the same evidence the thesis Table 19 gave as "best match (identity)".
    """
    from databases.identity_floor import read_hits

    best: dict[str, tuple[float, str]] = {}
    for path in sorted(Path(set_dir).glob("*/*_identity_hits.tsv")) if set_dir and Path(set_dir).is_dir() else []:
        for feature, hits in read_hits(path).items():
            for ranks, identity in hits:
                name = next((ranks.get(rank) for rank in ("species", "genus", "family", "order", "class_", "phylum") if ranks.get(rank)), "")
                if feature not in best or identity > best[feature][0]:
                    best[feature] = (identity, name.replace("_", " "))
    return best


def _number(value) -> Optional[float]:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parasite_report(
    consensus_csv,
    detections_csv,
    sample_info_csv=None,
    host_features_csv=None,
    rank: str = DEFAULT_RANK,
    column: str = DEFAULT_COLUMN,
    matches: Optional[dict] = None,
) -> dict:
    """The table by group and the table by fish.

    ``matches`` is :func:`best_matches` of the reference set; without it the identity is
    the consensus' own Best_Identity (empty for SINTAX-only sources).

    Returns ``{"groups": [...], "fish": [...], "columns": [values of the column, in order],
    "sampled": {value: fish sampled}, "fish_without_individual": n, "rank": rank, "column": column}``.
    """
    rank = rank if rank in GROUP_RANKS else DEFAULT_RANK
    consensus = {row["feature_id"]: row for row in _rows(consensus_csv)}
    host_features = {row["feature_id"] for row in _rows(host_features_csv)}
    info = {row["sample_id"]: row for row in _rows(sample_info_csv)}
    detections = _rows(detections_csv)

    def sample_info(sample: str) -> dict:
        return info.get(sample) or {}

    def is_control(sample: str) -> bool:
        record = sample_info(sample)
        if record:
            return (record.get("sample_type") or "sample") != "sample"
        return False

    def column_value(sample: str) -> str:
        record = sample_info(sample)
        return (record.get(column) or "").strip() or "—"

    # Every biological sample of the table, positive or not: the denominators.
    samples = sorted({row["sample"] for row in detections} | {name for name in info if not is_control(name)})
    samples = [sample for sample in samples if not is_control(sample)]
    fish_of = {sample: _fish_key(sample_info(sample), sample) for sample in samples}
    fish_column = {}
    for sample in samples:
        fish_column.setdefault(fish_of[sample], column_value(sample))
    columns = sorted(set(fish_column.values()), key=lambda value: (value == "—", value.lower()))
    sampled = Counter(fish_column.values())
    tissues_sampled = defaultdict(set)
    samples_of_fish = defaultdict(list)
    for sample in samples:
        samples_of_fish[fish_of[sample]].append(sample)
        tissue = (sample_info(sample).get("tissue") or "").strip()
        if tissue:
            tissues_sampled[fish_of[sample]].add(tissue)

    by_group = defaultdict(lambda: {"features": set(), "reads": 0, "fish": set(), "tissues": Counter(), "samples": set()})
    by_fish = defaultdict(lambda: {"features": set(), "reads": 0, "tissues": set()})
    for row in detections:
        sample, feature = row["sample"], row["feature"]
        if row.get("detected") != "yes" or feature in host_features or sample not in fish_of:
            continue
        reads = int(float(row.get("reads") or 0))
        group = feature_group(consensus.get(feature, {}), rank)
        fish = fish_of[sample]
        tissue = (sample_info(sample).get("tissue") or "").strip()
        for key in (group, ANY_GROUP):
            entry = by_group[key]
            entry["features"].add(feature)
            entry["reads"] += reads
            entry["fish"].add(fish)
            if (sample, key) not in entry["samples"] and tissue:
                entry["tissues"][tissue] += 1
            entry["samples"].add((sample, key))
        fish_entry = by_fish[(fish, group)]
        fish_entry["features"].add(feature)
        fish_entry["reads"] += reads
        if tissue:
            fish_entry["tissues"].add(tissue)

    matches = matches or {}
    group_rows = []
    for group, entry in by_group.items():
        features = sorted(entry["features"])  # sets iterate in a hash order that changes per process
        records = [consensus.get(feature, {}) for feature in features]
        identities = [
            value
            for value in (matches[feature][0] if feature in matches else _number(consensus.get(feature, {}).get("Best_Identity")) for feature in features)
            if value is not None
        ]
        closest = Counter()
        for feature in features:
            if feature in matches and matches[feature][1]:
                identity, name = matches[feature]
                closest[(name, identity)] += 1
        by_name: dict[str, list[float]] = defaultdict(list)
        for (name, identity), _ in closest.items():
            by_name[name].append(identity)
        best_names = sorted(by_name.items(), key=lambda item: (-max(item[1]), item[0]))[:3]
        best_text = ", ".join(f"{name} ({max(values):.1f})" for name, values in best_names)
        if len(by_name) > 3:
            best_text += f" and {len(by_name) - 3} more"
        reads_by_name = Counter()
        for row in detections:
            if row["feature"] in entry["features"] and row.get("detected") == "yes" and row["sample"] in fish_of:
                reads_by_name[_deepest(consensus.get(row["feature"], {}))[1].replace("_", " ") or "unassigned"] += int(float(row.get("reads") or 0))
        names = [name for name, _ in sorted(reads_by_name.items(), key=lambda item: (-item[1], item[0]))[:3]]
        more = len(reads_by_name) - len(names)
        ranks = Counter(RANK_LETTER.get(_deepest(record)[0], "?") for record in records)
        positives = Counter(fish_column[fish] for fish in entry["fish"])
        group_rows.append(
            {
                "group": group,
                "features": len(entry["features"]),
                "reads": entry["reads"],
                "names": ", ".join(names) + (f" and {more} more" if more > 0 else ""),
                "best_matches": "" if group == ANY_GROUP else best_text,
                "identity_min": f"{min(identities):.1f}" if identities else "",
                "identity_max": f"{max(identities):.1f}" if identities else "",
                "positive_fish": len(entry["fish"]),
                "fish_sampled": len(fish_column),
                "by_column": {value: positives.get(value, 0) for value in columns},
                "tissues": ", ".join(f"{tissue} {count}" for tissue, count in sorted(entry["tissues"].items(), key=lambda item: (-item[1], item[0]))),
                "consensus_ranks": ", ".join(f"{ranks[letter]} {letter}" for letter in ("S", "G", "F", "O", "C", "P", "K", "?") if ranks.get(letter)),
                "reliability": ", ".join(
                    f"{count} {level}"
                    for level, count in sorted(Counter((record.get("Reliability") or "—") for record in records).items(), key=lambda item: (-item[1], item[0]))
                ),
            }
        )
    group_rows.sort(key=lambda row: (row["group"] == ANY_GROUP, -row["reads"], row["group"]))

    fish_rows = []
    for (fish, group), entry in sorted(by_fish.items(), key=lambda item: (item[0][0], -item[1]["reads"])):
        first = samples_of_fish[fish][0]
        fish_rows.append(
            {
                "fish": fish,
                "host": sample_info(first).get("host", ""),
                "column_value": fish_column[fish],
                "samples": len(samples_of_fish[fish]),
                "tissues_sampled": ", ".join(sorted(tissues_sampled.get(fish, ()))),
                "group": group,
                "features": len(entry["features"]),
                "reads": entry["reads"],
                "tissues_positive": ", ".join(sorted(entry["tissues"])),
            }
        )
    return {
        "groups": group_rows,
        "fish": fish_rows,
        "columns": columns,
        "sampled": dict(sampled),
        "fish_without_individual": sum(1 for sample in samples if not (sample_info(sample).get("individual") or "").strip()),
        "rank": rank,
        "column": column,
    }


def flat_group_rows(report: dict) -> tuple[list[str], list[dict]]:
    """The table by group with one column per value of the column (``APTL /17``)."""
    value_headers = [f"{value} /{report['sampled'].get(value, 0)}" for value in report["columns"]]
    header = [
        "group",
        "features",
        "reads",
        "names",
        "best_matches",
        "identity_min",
        "identity_max",
        f"positive_fish /{report['groups'][0]['fish_sampled'] if report['groups'] else 0}",
        *value_headers,
        "tissues",
        "consensus_ranks",
        "reliability",
    ]
    rows = []
    for row in report["groups"]:
        flat = {key: row[key] for key in ("group", "features", "reads", "names", "best_matches", "identity_min", "identity_max", "tissues", "consensus_ranks", "reliability")}
        flat[header[7]] = row["positive_fish"]
        for value, title in zip(report["columns"], value_headers):
            flat[title] = row["by_column"].get(value, 0)
        rows.append(flat)
    return header, rows


def write_report(metrics_dir, consensus_csv, detections_csv, sample_info_csv, host_features_csv, rank: str = DEFAULT_RANK, column: str = DEFAULT_COLUMN) -> dict[str, Path]:
    """``parasites_by_group.csv`` and ``parasites_by_fish.csv`` at the default rank and column."""
    matches = best_matches(Path(metrics_dir).parent)
    report = parasite_report(consensus_csv, detections_csv, sample_info_csv, host_features_csv, rank, column, matches)
    if not report["groups"]:
        return {}
    metrics_dir = Path(metrics_dir)
    written = {}
    header, rows = flat_group_rows(report)
    path = metrics_dir / "parasites_by_group.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)
    written["parasites_by_group_csv"] = path
    path = metrics_dir / "parasites_by_fish.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=INDIVIDUAL_COLUMNS)
        writer.writeheader()
        writer.writerows(report["fish"])
    written["parasites_by_fish_csv"] = path
    return written


def report_xlsx(report: dict) -> bytes:
    """Both tables as an Excel workbook, with a sheet saying how they were made."""
    import io

    import pandas as pd

    header, rows = flat_group_rows(report)
    notes = [
        ["Rank", report["rank"]],
        ["Columns", report["column"]],
        ["Fish", "samples of the same host and individual are one fish; a sample with no individual is a fish of its own"],
        ["Samples without an individual", report["fish_without_individual"]],
        ["Counted", "detections only (read thresholds and contaminants applied); host features and controls left out"],
        ["Consensus ranks", "deepest rank of each feature's consensus: S species, G genus, F family, O order, C class, P phylum, K kingdom"],
    ]
    buffer = io.BytesIO()
    with pd.ExcelWriter(buffer, engine="openpyxl") as writer:
        pd.DataFrame(rows, columns=header).to_excel(writer, sheet_name="By group", index=False)
        pd.DataFrame(report["fish"], columns=INDIVIDUAL_COLUMNS).to_excel(writer, sheet_name="By fish", index=False)
        pd.DataFrame(notes, columns=["", ""]).to_excel(writer, sheet_name="About", index=False, header=False)
    return buffer.getvalue()
