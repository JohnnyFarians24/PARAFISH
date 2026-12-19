#!/usr/bin/env python3
"""Compare PEAR and VSEARCH merging on the same data (plan task 2.1).

Either runs the public test set twice, once with each merger:

    python scripts/compare_mergers.py --public 18s
    python scripts/compare_mergers.py --public coi

or compares two runs already made in the app (Setup -> Preprocess -> Merger), for the
thesis data (MiCOI, FishATL_Cocktail2, faneca 18S):

    python scripts/compare_mergers.py --runs output/run_pear output/run_vsearch

and prints a Markdown table for the DEVLOG: merge rate per sample, number of features,
reads in the feature table, and the species (and fish species) in the consensus.
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _rows(path: Path) -> list:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _feature_table(run: Path):
    for name in ("analysis/pooled/otu_table.tsv", "analysis/dada2/asv_table.tsv"):
        path = run / name
        if path.exists():
            lines = [line.rstrip("\n").split("\t") for line in path.read_text(encoding="utf-8").splitlines() if line and not line.startswith("# ")]
            body = lines[1:]
            reads = sum(float(value) for row in body for value in row[1:] if value)
            return len(body), int(reads)
    return 0, 0


def _consensus(run: Path):
    for feature_set in ("otu", "asv"):
        rows = _rows(run / "databases" / feature_set / "taxonomy_consensus.csv")
        if rows:
            species = {row["Consensus_Species"] for row in rows if row.get("Consensus_Species")}
            fish = {
                row["Consensus_Species"]
                for row in rows
                if row.get("Consensus_Species") and row.get("Consensus_Class") in {"Actinopteri", "Actinopterygii", "Chondrichthyes", "Elasmobranchii"}
            }
            return species, fish
    return set(), set()


def summarize(run: Path) -> dict:
    tracking = _rows(run / "preprocess" / "metrics" / "read_tracking.csv")
    pairs = sum(int(row.get("trimmed_reads") or 0) for row in tracking)
    merged = sum(int(row.get("assembled_reads") or 0) for row in tracking)
    features, reads = _feature_table(run)
    species, fish = _consensus(run)
    return {
        "per_sample": {row["sample"]: row.get("pct_assembled", "") for row in tracking},
        "merge_rate": f"{merged / pairs * 100:.1f}" if pairs else "",
        "merged": merged,
        "features": features,
        "reads_in_table": reads,
        "species": species,
        "fish": fish,
    }


def table(names: list, summaries: list) -> str:
    lines = ["| | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for label, key in (
        ("Merge rate (%)", "merge_rate"),
        ("Merged reads", "merged"),
        ("Features (OTUs/ASVs)", "features"),
        ("Reads in the table", "reads_in_table"),
    ):
        lines.append(f"| {label} | " + " | ".join(str(summary[key]) for summary in summaries) + " |")
    lines.append("| Species in the consensus | " + " | ".join(str(len(summary["species"])) for summary in summaries) + " |")
    lines.append("| Fish species | " + " | ".join(str(len(summary["fish"])) for summary in summaries) + " |")
    samples = sorted(set().union(*(summary["per_sample"] for summary in summaries)))
    for sample in samples:
        lines.append(f"| merge % {sample} | " + " | ".join(str(summary["per_sample"].get(sample, "")) for summary in summaries) + " |")
    if len(summaries) == 2:
        only_a = sorted(summaries[0]["species"] - summaries[1]["species"])
        only_b = sorted(summaries[1]["species"] - summaries[0]["species"])
        lines.append("")
        lines.append(f"Species only with {names[0]}: {', '.join(only_a) or 'none'}")
        lines.append(f"Species only with {names[1]}: {', '.join(only_b) or 'none'}")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--public", choices=["18s", "coi"])
    group.add_argument("--runs", nargs=2, type=Path, metavar=("PEAR_RUN", "VSEARCH_RUN"))
    parser.add_argument("--out", type=Path, default=Path("/tmp/parafish_mergers"))
    parser.add_argument("--stages", default=None, help="passed to run_pipeline.py (the public COI set has no reference: qc,preprocess,analysis)")
    args = parser.parse_args()

    if args.runs:
        runs = list(args.runs)
    else:
        runs = []
        for merger in ("pear", "vsearch"):
            out = args.out / f"{args.public}_{merger}"
            command = [sys.executable, str(ROOT / "scripts" / "run_pipeline.py"), "--public", args.public, "--merger", merger, "--out", str(out)]
            stages = args.stages or ("qc,preprocess,analysis" if args.public == "coi" else None)
            if stages:
                command += ["--stages", stages]
            subprocess.run(command, check=True)
            runs.append(out)
    print(table(["PEAR", "VSEARCH"], [summarize(run) for run in runs]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
