"""Whether a file is a FASTQ, from its first read: said when it is loaded, not in the middle of a run."""

from __future__ import annotations

import gzip
import zlib
from pathlib import Path


def fastq_problem(path) -> str:
    """What is wrong with the file, or ``""``. A file without reads is a FASTQ: a blank can be empty."""
    path = Path(path)
    try:
        with path.open("rb") as probe:
            packed = probe.read(2) == b"\x1f\x8b"
        with gzip.open(path, "rb") if packed else path.open("rb") as handle:
            lines = [handle.readline(1_000_000).rstrip(b"\r\n") for _ in range(4)]
    except (OSError, EOFError, zlib.error):
        return "cannot be opened: it is damaged, or its copy did not finish"
    if not any(lines):
        return ""
    header, sequence, separator, quality = lines
    if not (header.startswith(b"@") and separator.startswith(b"+") and len(sequence) == len(quality)):
        return "is not a FASTQ file, whatever its name says"
    return ""
