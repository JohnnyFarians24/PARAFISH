"""FASTA sanitization utilities shared across phylo runners."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict

VALID_IUPAC = set("ACGTRYSWKMBDHVN")


_FEATURE_ID = re.compile(r"^J?(OTU|ASV)\d+$")


def sanitize_fasta_for_phylo(fasta_path: Path, output_path: Path, prefix: str = "ASV") -> Dict[str, str]:
    """Rename headers to short feature IDs, drop short sequences, normalize bases.

    ``prefix`` should name what the features actually are: VSEARCH produces OTUs
    (abundance-sorted clusters) and DADA2 produces ASVs (denoised variants). Calling
    a cluster an ASV is not a cosmetic slip — they are different objects.
    """
    mapping: Dict[str, str] = {}
    output_path.parent.mkdir(parents=True, exist_ok=True)
    current_header = None
    current_sequence: list[str] = []
    index = 1

    def flush(handle):
        nonlocal index, current_header, current_sequence
        if current_header is None:
            return
        sequence = "".join(current_sequence).upper()
        sequence = "".join(b if b in VALID_IUPAC else "N" for b in sequence)
        if len(sequence) < 100:
            current_header = None
            current_sequence = []
            return
        # A header that already carries a feature id (OTU7, ASV3, JOTU1: plan 2.2) keeps it,
        # so a tip is named after the row it is in every table; anything else is numbered.
        feature = re.split(r"[;\s]", current_header, maxsplit=1)[0]
        new_name = feature if _FEATURE_ID.match(feature) and feature not in mapping else f"{prefix}{index}"
        mapping[new_name] = current_header
        handle.write(f">{new_name}\n{sequence}\n")
        index += 1
        current_header = None
        current_sequence = []

    with fasta_path.open("r", encoding="utf-8", errors="replace") as src, \
         output_path.open("w", encoding="utf-8") as dst:
        for line in src:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush(dst)
                current_header = line[1:].strip()
                continue
            current_sequence.append(line)
        flush(dst)

    return mapping
