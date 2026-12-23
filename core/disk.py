"""Plan 3.7: will the run fit on the disk, and what can be deleted when it is over.

A MiCOI run of 38 samples took 8.6 GB, and the shared Braga server went down to 30 GB free.
A run that runs out of disk dies hours in, in the middle of a stage, with an error that
says nothing about disk. So the run is now refused at the start when the disk cannot hold
it, with how much is missing.

The estimate is from the reads as they will be written, uncompressed: the outputs of
merging, filtering and dereplication are uncompressed FASTQ and FASTA. On three real runs
(the 141 18S survey; MiCOI and FishATL_Cocktail2 from the Guadiana) the whole run took
1.0-1.5 times the uncompressed size of its reads (the 18S survey the most): preprocessing
0.5-0.8 of it, the VSEARCH branch 0.4-0.7. The factors below take the high end and add
DADA2's copies of the reads. The uncompressed size of a gzip file is estimated from its
first megabyte, and remembered per file (Setup asks again at every change).
"""

from __future__ import annotations

import os
import shutil
import zlib
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Optional

PREPROCESS_FACTOR = 0.85
VSEARCH_FACTOR = 0.75
DADA2_FACTOR = 0.4
MARGIN_BYTES = 1 * 1024**3
_SAMPLE_BYTES = 1024**2

# Plan 3.7: what "delete intermediate files" removes when a run is over. The reads after
# each step and the pooled sequences behind the OTU table; never the tables, the OTU/ASV
# sequences, the metrics, the logs or anything the pages show as a result.
INTERMEDIATE_PATTERNS = (
    "preprocess/*/*_primer.fastq.gz",
    "preprocess/*/*_trimmed.fastq.gz",
    "preprocess/*/*_unpaired.fastq.gz",
    "preprocess/*/merge/*.fastq",
    "preprocess/*/merge/*.fastq.gz",
    "analysis/*/filtered.fasta",
    "analysis/pooled/pooled_filtered.fasta",
    "analysis/pooled/derep.fasta",
    "analysis/pooled/clusters.uc",
    "analysis/pooled/map.uc",
    "analysis/pooled/joined*.fasta",
    "analysis/pooled/joined/*.fasta",
    "analysis/pooled/joined/*.fastq",
    "analysis/dada2/filtered_input/*",
    "analysis/dada2/filtered/*",
)


def uncompressed_size(path) -> int:
    """The size of a FASTQ once decompressed, measured on its first megabyte if gzipped."""
    path = Path(path)
    stat = path.stat()
    return _uncompressed_size(str(path), stat.st_size, stat.st_mtime_ns)


@lru_cache(maxsize=4096)
def _uncompressed_size(path: str, size: int, _mtime_ns: int) -> int:
    path = Path(path)
    if not path.name.endswith(".gz"):
        return size
    decompressor = zlib.decompressobj(zlib.MAX_WBITS | 16)
    consumed = produced = 0
    with path.open("rb") as handle:
        while consumed < _SAMPLE_BYTES:
            chunk = handle.read(256 * 1024)
            if not chunk:
                break
            consumed += len(chunk)
            try:
                produced += len(decompressor.decompress(chunk))
            except zlib.error:
                return size * 4
            if decompressor.eof:  # a short file, or the first of concatenated members
                break
    if not consumed or not produced:
        return size
    return int(size * produced / consumed)


def estimate_run_bytes(read_files: Iterable, analysis_method: str = "vsearch", stages: Optional[dict] = None) -> int:
    """Bytes a run will write, from its read files and the stages that run."""
    stages = stages or {}
    reads = sum(uncompressed_size(path) for path in read_files if path and Path(path).is_file())
    factor = 0.0
    if stages.get("preprocess", True):
        factor += PREPROCESS_FACTOR
    if stages.get("analysis", True):
        method = (analysis_method or "vsearch").lower()
        factor += VSEARCH_FACTOR if method in ("vsearch", "both") else 0.0
        factor += DADA2_FACTOR if method in ("dada2", "both") else 0.0
    return int(reads * factor) + (MARGIN_BYTES if factor else 0)


def free_bytes(folder) -> int:
    folder = Path(folder)
    while not folder.exists() and folder != folder.parent:
        folder = folder.parent
    return shutil.disk_usage(folder).free


def check_disk_enabled(params: Optional[dict] = None) -> bool:
    if os.environ.get("PARAFISH_DISK_CHECK", "1").strip().lower() in ("0", "false", "no", "off"):
        return False
    return bool((params or {}).get("disk_check", True))


def gb(value: float) -> str:
    return f"{value / 1024**3:.1f} GB"


def disk_problem(read_files, output_dir, analysis_method="vsearch", stages=None) -> str:
    """Why the run does not fit, or ``""``."""
    needed = estimate_run_bytes(read_files, analysis_method, stages)
    if not needed:
        return ""
    free = free_bytes(output_dir)
    if free >= needed:
        return ""
    return (
        f"Not enough disk for this run: it needs about {gb(needed)} and {gb(free)} are free on the disk of "
        f"{output_dir}; free {gb(needed - free)} (old runs, or the intermediate files of finished runs) and start again."
    )


def run_read_files(samples) -> list:
    files = []
    for sample in samples or []:
        paths = getattr(sample, "paths", None)
        for path in (getattr(paths, "r1", None), getattr(paths, "r2", None)):
            if path:
                files.append(Path(path))
    return files


def delete_intermediates(run_dir) -> tuple[int, int]:
    """Delete a finished run's intermediate files. Returns ``(files, bytes)`` removed.

    A symbolic link (the reads used in place) is removed as a link: what it points to,
    the user's own data, is never touched.
    """
    run_dir = Path(run_dir)
    removed = freed = 0
    for pattern in INTERMEDIATE_PATTERNS:
        for path in run_dir.glob(pattern):
            try:
                if path.is_symlink():
                    path.unlink()
                    removed += 1
                elif path.is_file():
                    size = path.stat().st_size
                    path.unlink()
                    removed += 1
                    freed += size
            except OSError:
                continue
    return removed, freed
