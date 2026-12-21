"""Paired-end merging: VSEARCH by default, PEAR on request (plan task 2.1).

PEAR is licensed CC BY-NC-SA 3.0: no commercial use, and H-ITS's academic terms require the
data and analyses to be published, which projects with industrial partners cannot promise.
The Docker image redistributed it inside an MIT platform. VSEARCH, already used to filter
and cluster, merges pairs with ``--fastq_mergepairs`` and writes the pairs it could not
merge, which task 2.2 needs.

Both mergers sit behind one call, ``run_merge``, and give the same files:

``assembled``
    the merged reads (``<sample>.assembled.fastq``);
``unassembled_fwd`` / ``unassembled_rev``
    the pairs that were not merged;
``log`` and ``merge_stats.json``
    the merger's own log and the counts every merger reports the same way
    (``pairs``, ``assembled_reads``, ``not_assembled_reads``, ``discarded_reads``).

Parameters (``RunConfig.pear_params``, the merge step's parameters whatever the merger):
``merger`` (``vsearch`` or ``pear``), ``min_overlap``, ``min_length``, ``max_length``,
``max_diffs`` (VSEARCH only; PEAR tests the overlap statistically instead, ``p_value``),
``max_uncalled_base`` (0 = no N allowed), ``threads``. The step keeps the name "pear" in
the stored outputs so runs made before this change still read.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

from core.config import VSEARCH_PATH
from core.models import AnalysisBranch, RunConfig, Sample, StepOutput

DEFAULT_MERGER = "vsearch"
MERGERS = ("vsearch", "pear")
# Plan 2.3: the order of quality trimming and merging. "trim_first" is the thesis order
# (Trimmomatic, then merge); "merge_first" merges the primer-trimmed pairs and leaves the
# quality to the expected-error filter of the Analysis stage (--fastq_maxee).
MERGE_ORDERS = ("trim_first", "merge_first")
DEFAULT_MERGE_ORDER = "merge_first"
DEFAULT_MAX_DIFFS = 10  # VSEARCH's own default
STATS_FILE = "merge_stats.json"

# VSEARCH --fastq_mergepairs summary, on stderr:
#     9502  Pairs
#     8931  Merged (94.0%)
#      571  Not merged (6.0%)
#   Pairs that failed merging due to various reasons:
#       12  too few kmers found on same diagonal
#      ...
_PAIRS = re.compile(r"^\s*(\d+)\s+Pairs\s*$", re.MULTILINE)
_MERGED = re.compile(r"^\s*(\d+)\s+Merged\b", re.MULTILINE)
_NOT_MERGED = re.compile(r"^\s*(\d+)\s+Not merged\b", re.MULTILINE)
_REASON = re.compile(r"^\s*(\d+)\s+([a-z].*?)\s*$", re.MULTILINE)
# Pairs that did overlap but were rejected afterwards: PEAR's "discarded" reads.
_DISCARD_REASONS = ("merged too short", "merged too long", "too many ns", "expected error too high")


def merge_order_of(config: RunConfig) -> str:
    order = str((config.pear_params or {}).get("order") or DEFAULT_MERGE_ORDER).strip().lower()
    return order if order in MERGE_ORDERS else DEFAULT_MERGE_ORDER


def merger_of(config: RunConfig) -> str:
    merger = str((config.pear_params or {}).get("merger") or DEFAULT_MERGER).strip().lower()
    return merger if merger in MERGERS else DEFAULT_MERGER


def parse_vsearch_merge_log(text: str) -> dict:
    """The counts of a ``--fastq_mergepairs`` run, or ``{}``."""
    pairs, merged = _PAIRS.search(text or ""), _MERGED.search(text or "")
    if not pairs or not merged:
        return {}
    not_merged = _NOT_MERGED.search(text)
    reasons = {}
    tail = text[text.find("various reasons") :] if "various reasons" in text else ""
    for count, reason in _REASON.findall(tail):
        reasons[reason.strip().lower()] = int(count)
    discarded = sum(count for reason, count in reasons.items() if reason.startswith(_DISCARD_REASONS))
    return {
        "pairs": int(pairs.group(1)),
        "assembled_reads": int(merged.group(1)),
        "not_assembled_reads": int(not_merged.group(1)) if not_merged else int(pairs.group(1)) - int(merged.group(1)),
        "discarded_reads": discarded,
        "reasons": reasons,
    }


def write_stats(output_dir: Path, merger: str, stats: dict) -> Path:
    path = Path(output_dir) / STATS_FILE
    path.write_text(json.dumps({"merger": merger, **stats}, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def read_stats(output_dir: Path) -> dict:
    try:
        return json.loads((Path(output_dir) / STATS_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _fail(message: str, files: dict, log_path: Path) -> StepOutput:
    return StepOutput(step_name="pear", success=False, files=files, log=log_path, error_message=message)


def run_vsearch_merge(sample: Sample, config: RunConfig, trimmed_output: StepOutput) -> StepOutput:
    r1, r2 = trimmed_output.files.get("r1_trimmed"), trimmed_output.files.get("r2_trimmed")
    output_dir = config.output_dir / "preprocess" / sample.internal_id / "merge"
    output_dir.mkdir(parents=True, exist_ok=True)
    prefix = output_dir / sample.internal_id
    files = {
        "assembled": Path(f"{prefix}.assembled.fastq"),
        "unassembled_fwd": Path(f"{prefix}.unassembled.forward.fastq"),
        "unassembled_rev": Path(f"{prefix}.unassembled.reverse.fastq"),
        "log": output_dir / "merge.log",
    }
    if r1 is None or r2 is None:
        return _fail("Merging needs r1_trimmed and r2_trimmed from Trimmomatic.", files, files["log"])

    params = config.pear_params or {}
    command = [
        VSEARCH_PATH,
        "--fastq_mergepairs", str(r1),
        "--reverse", str(r2),
        "--fastqout", str(files["assembled"]),
        "--fastqout_notmerged_fwd", str(files["unassembled_fwd"]),
        "--fastqout_notmerged_rev", str(files["unassembled_rev"]),
        "--fastq_minovlen", str(max(5, int(params.get("min_overlap", 10)))),
        "--fastq_minmergelen", str(int(params.get("min_length", 200))),
        "--fastq_maxmergelen", str(int(params.get("max_length", 500))),
        "--fastq_maxdiffs", str(int(params.get("max_diffs", DEFAULT_MAX_DIFFS))),
        # PEAR's -u 0.0: no uncalled base in the merged read.
        "--fastq_maxns", str(int(round(float(params.get("max_uncalled_base", 0.0)) * int(params.get("max_length", 500))))),
        # The amplicon can be shorter than a read (COI Leray, 313 bp, read 2x300): the reads
        # overrun each other. PEAR merges these; VSEARCH discards them unless allowed, and
        # then keeps the overlap only, which is the amplicon.
        "--fastq_allowmergestagger",
        # Binned NovaSeq/HiSeq qualities reach 41-42; VSEARCH refuses above --fastq_qmax.
        "--fastq_qmax", "42",
        "--threads", str(max(1, int(params.get("threads", 4)))),
    ]
    completed = subprocess.run(command, capture_output=True, text=True)
    files["log"].write_text(" ".join(command) + "\n\n" + (completed.stdout or "") + (completed.stderr or ""), encoding="utf-8")
    if completed.returncode != 0:
        return _fail(f"VSEARCH merging failed: {(completed.stderr or '').strip()[-300:]}", files, files["log"])

    stats = parse_vsearch_merge_log(completed.stderr or "")
    if not stats:
        return _fail("VSEARCH merging finished but printed no summary.", files, files["log"])
    write_stats(output_dir, "vsearch", stats)
    return _result(files, stats, "vsearch")


def _result(files: dict, stats: dict, merger: str) -> StepOutput:
    pairs = float(stats.get("pairs") or 0)
    assembled = float(stats.get("assembled_reads") or 0)
    if assembled == 0:
        return _fail(f"{merger.upper()} merged no read pair.", files, files["log"])
    merge_rate = assembled / pairs if pairs else 0.0
    warning = f"{'VSEARCH' if merger == 'vsearch' else 'PEAR'} merge rate below 50%." if merge_rate < 0.50 else None
    return StepOutput(
        step_name="pear",
        success=True,
        files=files,
        log=files["log"],
        metrics={
            "merger": merger,
            "merge_rate": merge_rate,
            "discarded_rate": (float(stats.get("discarded_reads") or 0) / pairs) if pairs else 0.0,
            "total_reads": pairs,
            "assembled_reads": assembled,
        },
        error_message=warning,
    )


def run_merge(sample: Sample, config: RunConfig, trimmed_output: StepOutput) -> StepOutput:
    """Merge one sample's trimmed pairs with the run's merger."""
    if config.branch != AnalysisBranch.VSEARCH:
        raise RuntimeError("Read merging is only used on the VSEARCH branch. DADA2 merges reads internally.")
    if merger_of(config) == "pear":
        from preprocess.pear_runner import run_pear

        result = run_pear(sample, config, trimmed_output)
        if result.success:
            from preprocess.preprocess_metrics import parse_pear_log

            stats = parse_pear_log(result.files["log"])
            if stats:
                stats["pairs"] = int(result.metrics.get("total_reads") or 0) or sum(stats.get(key, 0) for key in ("assembled_reads", "discarded_reads", "not_assembled_reads"))
                write_stats(Path(result.files["log"]).parent, "pear", stats)
            result.metrics["merger"] = "pear"
    else:
        result = run_vsearch_merge(sample, config, trimmed_output)
    return result

