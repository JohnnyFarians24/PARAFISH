#!/usr/bin/env python3
"""Short summary of a Trivy report of the image; fails on a critical vulnerability that has a fix.

    python scripts/image_vulnerabilities.py ci_logs/07_trivy.json

Trivy lists every package it looked at, some 140 of them. This prints one line per place
that has a vulnerability with a fix, and the critical ones by name. Exit code: 0, or 1 when
one of them is critical. Standard library only: it runs on the CI machine, not in the image.
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path


def with_a_fix(report: dict) -> list[dict]:
    """The report's vulnerabilities that a newer version fixes, each once, with its place."""
    found = {}
    for result in report.get("Results") or []:
        for item in result.get("Vulnerabilities") or []:
            if not item.get("FixedVersion"):
                continue
            row = {
                "place": item.get("PkgPath") or result.get("Target", "?"),
                "package": item.get("PkgName", "?"),
                "version": item.get("InstalledVersion", "?"),
                "fixed": item["FixedVersion"],
                "id": item.get("VulnerabilityID", "?"),
                "severity": item.get("Severity", "UNKNOWN"),
            }
            found[(row["place"], row["package"], row["version"], row["id"])] = row
    return list(found.values())


def summary(rows: list[dict]) -> str:
    """The rows as Markdown, for the job summary."""
    lines = ["## Known vulnerabilities in the image, with a fix", ""]
    if not rows:
        return "\n".join([*lines, "None.", ""])
    lines += ["| Where | Package | Critical | High | Other |", "|---|---|---|---|---|"]
    counts: dict = {}
    for row in rows:
        counts.setdefault((row["place"], f"{row['package']} {row['version']}"), Counter())[row["severity"]] += 1
    for (place, package), count in sorted(counts.items()):
        other = sum(count.values()) - count["CRITICAL"] - count["HIGH"]
        lines.append(f"| {place} | {package} | {count['CRITICAL']} | {count['HIGH']} | {other} |")
    critical = [row for row in rows if row["severity"] == "CRITICAL"]
    if critical:
        lines += ["", "**Critical, so this check fails:**", ""]
        lines += [f"- {row['id']}: {row['package']} {row['version']} in {row['place']}, fixed in {row['fixed']}" for row in critical]
    return "\n".join([*lines, ""])


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    rows = with_a_fix(json.loads(Path(argv[0]).read_text(encoding="utf-8")))
    print(summary(rows))
    # A GitHub annotation, on stderr so that it stays out of the summary: the totals are then
    # shown on the run's page without opening any log.
    places = Counter(f"{Path(row['place']).name} ({row['package']})" if "/" in row["place"] else row["place"] for row in rows)
    critical = sum(row["severity"] == "CRITICAL" for row in rows)
    detail = "; ".join(f"{place}: {count}" for place, count in sorted(places.items())) or "none"
    print(f"::notice title=Vulnerabilities with a fix::{len(rows)}, {critical} critical. {detail}", file=sys.stderr)
    return 1 if any(row["severity"] == "CRITICAL" for row in rows) else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
