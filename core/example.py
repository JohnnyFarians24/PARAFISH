"""The example of the Project page: the synthetic 18S reads of the tutorial, which come with the code."""

from __future__ import annotations

from pathlib import Path
from typing import List

EXAMPLE_NAME = "Example 18S"
EXAMPLE_HOST = "Gadus morhua"
_READS = Path(__file__).resolve().parent.parent / "tests" / "data" / "public" / "reads"


def example_reads() -> List[Path]:
    """Its FASTQ files, or nothing when PARAFISH was installed without them."""
    return sorted(_READS.glob("SYN18S_*_R[12].fastq.gz"))
