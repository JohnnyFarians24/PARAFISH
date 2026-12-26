"""Check, before a run starts, that the reads carry the run's primers (plan task 2.5).

With the primers of another assay about 0% of the pairs pass primer removal, and a COI
run left without primers kept them in every feature, with only a line in the log (run
20261019T155214Z of the thesis). The Setup now reads the first pairs of every sample,
counts how many carry each primer, and refuses to start below a threshold (50% of the
pairs by default; ``vsearch_params["primer_check_min_pct"]``, 0 to switch it off).

The matching is cutadapt's rule for a 5' primer, written out: IUPAC codes, at most 10%
mismatches, the primer starting within the first bases of the read (heterogeneity
spacers and inline tags sit in front of it).
"""

from __future__ import annotations

import gzip
import zlib
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT", "I": "ACGT",
}
DEFAULT_PAIRS = 1000
DEFAULT_MIN_PCT = 50.0
MAX_ERROR_RATE = 0.10
MAX_OFFSET = 15


def _open(path: Path):
    path = Path(path)
    with path.open("rb") as probe:
        magic = probe.read(2)
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if magic == b"\x1f\x8b" else path.open(encoding="utf-8", errors="replace")


def _sequences(path: Path, limit: int) -> List[str]:
    out: List[str] = []
    with _open(path) as handle:
        while len(out) < limit:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            out.append(sequence)
    return out


def _matches(sequence: str, start: int, allowed: list, error_rate: float) -> bool:
    budget = int(error_rate * len(allowed))
    mismatches = 0
    for offset, bases in enumerate(allowed):
        if sequence[start + offset] not in bases:
            mismatches += 1
            if mismatches > budget:
                return False
    return True


def carries_primer(sequence: str, primer: str, max_offset: int = MAX_OFFSET, error_rate: float = MAX_ERROR_RATE) -> bool:
    """True if ``primer`` (IUPAC) starts within the first ``max_offset`` bases of ``sequence``,
    or the read starts inside it (its 3' part, at least 60% of it: cocktails mix primers of
    slightly different starts, as on FishATL_Cocktail2)."""
    allowed = [IUPAC.get(base, base) for base in primer.upper()]
    length = len(allowed)
    for start in range(0, min(max_offset, len(sequence) - length) + 1):
        if _matches(sequence, start, allowed, error_rate):
            return True
    shortest = max(1, -(-6 * length // 10))
    for kept in range(length - 1, shortest - 1, -1):
        if len(sequence) >= kept and _matches(sequence, 0, allowed[length - kept:], error_rate):
            return True
    return False


def primer_presence(r1: Path, r2: Optional[Path], forward: str, reverse: str, pairs: int = DEFAULT_PAIRS) -> Dict[str, float]:
    """Percentages of the first ``pairs`` reads with the forward primer (R1), the reverse
    primer (R2), and both. A primer left empty counts as present."""
    reads1 = _sequences(Path(r1), pairs)
    reads2 = _sequences(Path(r2), pairs) if r2 else []
    total = len(reads1)
    if not total:
        return {"pairs": 0, "forward_pct": 0.0, "reverse_pct": 0.0, "both_pct": 0.0}
    forward_hits = [carries_primer(read, forward) if forward else True for read in reads1]
    if reads2 and reverse:
        reverse_hits = [carries_primer(read, reverse) for read in reads2[:total]]
        reverse_hits += [False] * (total - len(reverse_hits))
    else:
        reverse_hits = [True] * total
    both = sum(1 for f, r in zip(forward_hits, reverse_hits) if f and r)
    return {
        "pairs": total,
        "forward_pct": round(100.0 * sum(forward_hits) / total, 1),
        "reverse_pct": round(100.0 * sum(reverse_hits) / total, 1),
        "both_pct": round(100.0 * both / total, 1),
    }


def check_samples(samples: Iterable, forward: str, reverse: str, min_pct: float = DEFAULT_MIN_PCT, pairs: int = DEFAULT_PAIRS) -> Tuple[List[str], Dict[str, dict]]:
    """``(problems, measures)``: one problem per sample whose pairs carry the primers less
    than ``min_pct`` of the time. ``samples`` are Sample objects or sample dicts."""
    problems: List[str] = []
    measures: Dict[str, dict] = {}
    if not (forward or reverse) or not min_pct:
        return problems, measures
    for sample in samples:
        if isinstance(sample, dict):
            sample_id = sample.get("display_label") or sample.get("internal_id")
            r1, r2 = sample.get("r1_path"), sample.get("r2_path")
        else:
            sample_id = getattr(sample, "display_label", None) or sample.internal_id
            r1, r2 = sample.paths.r1, sample.paths.r2
        if not r1 or not Path(r1).exists():
            continue
        try:
            measure = primer_presence(Path(r1), Path(r2) if r2 and Path(r2).exists() else None, forward, reverse, pairs)
        except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
            measures[str(sample_id)] = {"pairs": 0, "damaged": str(exc)}
            continue
        except (OSError, UnicodeError):
            continue
        measures[str(sample_id)] = measure
        if measure["pairs"] and measure["both_pct"] < min_pct:
            problems.append(
                f"{sample_id}: {measure['both_pct']:.0f}% of the first {measure['pairs']} pairs carry the primers "
                f"(forward {measure['forward_pct']:.0f}%, reverse {measure['reverse_pct']:.0f}%)"
            )
    return problems, measures


def run_problems(config) -> List[str]:
    """What stops this run before it starts: no primers for a COI run, or primers the reads
    do not carry. Empty when the run may start."""
    from preprocess.cutadapt_runner import auto_without_pair, resolve_primers, unknown_preset, unknown_preset_message

    params = getattr(config, "vsearch_params", {}) or {}
    try:
        min_pct = float(params.get("primer_check_min_pct", DEFAULT_MIN_PCT))
    except (TypeError, ValueError):
        min_pct = DEFAULT_MIN_PCT
    preset = unknown_preset(config)
    if preset:  # a setting error, refused even with the read check switched off
        return [unknown_preset_message(preset)]
    if not min_pct:
        return []
    marker = auto_without_pair(config)
    if marker:
        return [
            f"This is a {marker} run and no primers are set: {marker} has no single standard pair. "
            "Choose a primer preset or type the primers in Setup (Analysis → Primers)."
        ]
    forward, reverse = resolve_primers(config)
    problems, measures = check_samples(getattr(config, "samples", None) or [], forward, reverse, min_pct)
    damaged = [f"{sample}: {measure['damaged']}" for sample, measure in measures.items() if measure.get("damaged")]
    if damaged:
        # Plan 3.8: this used to end the page's action with nothing on the screen.
        return [
            f"The reads file of {len(damaged)} sample(s) is damaged or incomplete, probably cut short when it was copied or "
            "uploaded. Copy or upload it again and compare its size with the original, or leave the sample out in Samples."
        ] + damaged[:8] + ([f"... and {len(damaged) - 8} more"] if len(damaged) > 8 else [])
    if problems:
        shown = problems[:8] + ([f"... and {len(problems) - 8} more"] if len(problems) > 8 else [])
        return [
            f"The reads do not carry the run's primers ({forward} / {reverse}) in {len(problems)} sample(s); "
            f"the threshold is {min_pct:.0f}% of the pairs. Check the primer preset (another assay's primers?)."
        ] + shown
    return []
