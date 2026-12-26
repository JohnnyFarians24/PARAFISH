"""Plan 2.7: what to do with the end of the reads when only one side was sequenced.

In a pair the other read says where the fragment ends. A single read just stops: after 250
bases, minus the primer and the spacer in front of it, minus what quality trimming took. Two
reads of the same fish then have 272 and 275 bases, and a method that compares whole sequences
(dereplication, DADA2) takes them for two different ones. On the COI reads of tests/data/public
half of the sequences were unique and DADA2 found 95 of the 142 ASVs of the pairs; cut to one
length, a third and 118 (DEVLOG 2026-12-26).

So the reads of a run get one length, unless they already end where the fragment does:

* the fragment is shorter than the reads (MiFish, 170 bases): cutadapt found the other primer
  in most of them and cut there;
* the reads were merged before they came here;
* ITS, whose fragments differ in length from species to species.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, List, Optional

# The longest length at which this share of the reads that pass the filter when short still do.
KEEP = 0.95
# From this share of the reads with both primers, the reads hold the whole fragment.
WHOLE_SHARE = 0.5
_MERGED_NAMES = ("extendedfrag", "assembled", "merged")
# No Illumina read is longer (300 cycles, and one more some instruments write).
_LONGEST_READ = 302


@dataclass
class EndChoice:
    length: int = 0  # 0: the reads keep their own ends
    # "common" (one length), "whole" (the fragment ends inside the reads), "own" (left as they are)
    reason: str = "own"
    note: str = ""
    passing: Optional[float] = None
    reads_sampled: int = 0

    def write(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(asdict(self), indent=2) + "\n", encoding="utf-8")
        return path


def whole_fragment_share(reads: Iterable) -> Optional[float]:
    """The share of reads in which cutadapt found the primer of the other end too, from the
    reports beside the preprocessed reads. ``None`` when there is no report."""
    carrying = whole = 0.0
    for path in reads:
        try:
            report = json.loads((Path(path).parent / "cutadapt.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        carrying += float((report.get("read_counts") or {}).get("read1_with_adapter") or 0)
        whole += far_primer_reads(report)
    return whole / carrying if carrying else None


def holds_whole_fragment(reads: Iterable) -> bool:
    """True when most reads reach the primer of the other end. A pair of such reads that did not
    merge is a bad pair, not a long fragment: joining the two would write the fragment twice."""
    share = whole_fragment_share(reads)
    return share is not None and share >= WHOLE_SHARE


def far_primer_reads(report: dict) -> float:
    """The forward reads of a cutadapt JSON report that also had the far primer."""
    return float(sum(((adapter or {}).get("three_prime_end") or {}).get("matches") or 0 for adapter in report.get("adapters_read1") or []))


def choose_length(qualities: List[str], max_ee: float, shortest: int = 0, keep: float = KEEP) -> Optional[tuple]:
    """``(length, share of the reads that pass at it)``, or ``None`` when none pass.

    A read passes at a length when it is that long and its expected errors up to there are at
    most ``max_ee``. ``shortest`` is the shortest length the run accepts.
    """
    import numpy as np

    from analysis.vsearch_runner import _cumulative_errors

    if not qualities:
        return None
    longest = max(len(quality) for quality in qualities)
    errors = np.full((len(qualities), longest + 1), np.inf)
    for index, quality in enumerate(qualities):
        errors[index, : len(quality) + 1] = _cumulative_errors(quality)
    passing = (errors <= max_ee).sum(axis=0)
    start = max(1, shortest, int(np.median([len(quality) for quality in qualities])) // 2)
    if start > longest or not passing[start]:
        return None
    length = int(np.flatnonzero(passing >= keep * passing[start]).max())
    return length, float(passing[length] / len(qualities))


def choose_end(reads: List[Path], names: Iterable[str], max_ee: float, shortest: int = 0, variable_marker: bool = False) -> EndChoice:
    """How the single-end reads of a run end. ``reads`` have only the primers removed."""
    from analysis.dada2_runner import _quality_reads

    reads = [Path(path) for path in reads if path and Path(path).exists()]
    if variable_marker:
        return EndChoice(note="Single-end ITS: the fragments differ in length, so the reads keep their own.")
    if any(word in str(name).lower() for name in names for word in _MERGED_NAMES):
        return EndChoice(note="Single-end: the reads were merged before (by their name), so they keep their own length.")
    share = whole_fragment_share(reads)
    if share is not None and share >= WHOLE_SHARE:
        return EndChoice(reason="whole", note=f"Single-end: {share:.0%} of the reads reach the other primer, so they hold the whole fragment and are cut at it.")
    qualities = _quality_reads(reads)
    if qualities and max(len(quality) for quality in qualities) > _LONGEST_READ:
        return EndChoice(note="Single-end: reads longer than a sequencer makes were merged before, so they keep their own length.")
    choice = choose_length(qualities, max_ee, shortest)
    if choice is None:
        return EndChoice(note=f"Single-end: no read passes the filter of {max_ee:g} expected errors, so no common length was chosen.", reads_sampled=len(qualities))
    length, passing = choice
    return EndChoice(
        length, "common", f"Single-end: every read is cut to {length} bases, chosen from their qualities ({passing:.0%} of {len(qualities)} sampled reads have them with at most {max_ee:g} expected errors).",
        round(passing, 4), len(qualities),
    )
