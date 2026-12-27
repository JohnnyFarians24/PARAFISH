#!/usr/bin/env python3
"""Build a reference package (plan task 1.5): sequences, taxonomy table and manifest.

    # Any FASTA plus a taxonomy table (id, kingdom..species, taxid):
    parafish db build from-tsv --fasta refs.fasta --taxonomy refs.tsv \\
        --name LAB-PARASITES --version 2027.1 --source "lab curated" --licence "internal" --marker 18S --out packages/lab

    # An NCBI BLAST database (e.g. SSU_eukaryote_rRNA from ftp.ncbi.nlm.nih.gov/blast/db/),
    # lineages from a local NCBI taxdump:
    parafish db build ncbi-blastdb --db SSU_eukaryote_rRNA --taxdump taxdump/ \\
        --name NCBI-SSU --marker 18S --out packages/ncbi_ssu

    # MIDORI2, BLAST-format FASTA (headers ">ACC###root_1;Eukaryota_2759;...;Genus species_taxid"):
    parafish db build midori2 --fasta MIDORI2_UNIQ_NUC_GB264_CO1_BLAST.fasta.gz \\
        --version GB264 --marker COI --out packages/midori2_coi

    # BOLD (COI-5P), from the export of a BOLDcurator snapshot (scripts of the thesis server:
    # bold_to_fasta.py writes <prefix>.fasta and <prefix>_taxonomy.tsv) or from a BOLD public
    # data package (BOLD_Public.<date>.tsv); --taxon keeps the lineages that name one of them:
    parafish db build bold --export ~/bold_local/bold_coi \
        --version 2026-10-06 --taxon Actinopterygii --taxon Platyhelminthes --out packages/bold_coi
    parafish db build bold --tsv BOLD_Public.02-Oct-2026.tsv --version 2026-10-02 ...

BOLD's public data are CC BY-SA 4.0 (its page of data packages, 23 October 2026): a BOLD package can be
passed on with credit to BOLD and under the same licence. Its manifest says so.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
from datetime import date
from pathlib import Path
from typing import Dict, Iterator, Tuple

from core.utils import is_open_nomenclature, is_placeholder_name
from databases.reference_package import TAXONOMY_COLUMNS, load_package, write_manifest

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]
SPINE_TO_COLUMN = {"kingdom": "kingdom", "phylum": "phylum", "class_": "class", "order": "order", "family": "family", "genus": "genus", "species": "species"}


def _open(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else Path(path).open(encoding="utf-8")


def _fasta(path: Path) -> Iterator[Tuple[str, str]]:
    header, chunks = None, []
    with _open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            elif line.strip():
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


class Writer:
    """Writes sequences.fasta.gz and taxonomy.tsv.gz side by side, one id at a time."""

    def __init__(self, out: Path):
        self.out = Path(out)
        self.out.mkdir(parents=True, exist_ok=True)
        # mtime=0: the same inputs give byte-identical files, so the checksum is stable.
        self._fasta = gzip.GzipFile(self.out / "sequences.fasta.gz", "wb", mtime=0)
        self._tax = gzip.GzipFile(self.out / "taxonomy.tsv.gz", "wb", mtime=0)
        self._tax.write(("\t".join(TAXONOMY_COLUMNS) + "\n").encode())
        self.seen: set = set()
        self.count = 0

    def add(self, identifier: str, sequence: str, lineage: Dict[str, str], taxid: str = "") -> None:
        identifier = identifier.split()[0]
        if not identifier or identifier in self.seen or not sequence:
            return
        species = lineage.get("species", "")
        if species and (is_placeholder_name(species) or is_open_nomenclature(species)):
            species = ""
        row = [identifier] + [lineage.get(rank, "").replace("\t", " ") for rank in RANKS[:-1]] + [species, str(taxid or "")]
        self._fasta.write(f">{identifier}\n{sequence.upper()}\n".encode())
        self._tax.write(("\t".join(row) + "\n").encode())
        self.seen.add(identifier)
        self.count += 1

    def close(self) -> None:
        self._fasta.close()
        self._tax.close()


def _finish(writer: Writer, args, source: str, licence: str, extra=None) -> int:
    writer.close()
    write_manifest(
        writer.out,
        name=args.name,
        version=args.version,
        source=source,
        licence=licence,
        markers=[marker.upper() for marker in args.marker],
        date=args.date or date.today().isoformat(),
        extra={"n_sequences": writer.count, **dict(extra or {})},
    )
    package = load_package(writer.out)
    print(f"OK  {package.label}: {writer.count} sequences, markers {'/'.join(package.markers)} -> {writer.out}")
    return 0


def cmd_from_tsv(args) -> int:
    with _open(Path(args.taxonomy)) as handle:
        rows = {row["id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    writer = Writer(args.out)
    missing = 0
    for header, sequence in _fasta(Path(args.fasta)):
        identifier = header.split()[0]
        row = rows.get(identifier)
        if row is None:
            missing += 1
            continue
        writer.add(identifier, sequence, {rank: (row.get(rank) or "").strip() for rank in RANKS}, (row.get("taxid") or "").strip())
    if missing:
        print(f"WARN {missing} sequences without a taxonomy row were left out")
    return _finish(writer, args, args.source, args.licence)


def _spine(taxdump: Path):
    from databases.taxonomy_spine import Spine, spine_db_for

    return Spine(spine_db_for(taxdump))


def cmd_ncbi_blastdb(args) -> int:
    spine = _spine(Path(args.taxdump))
    info = subprocess.run(["blastdbcmd", "-db", args.db, "-info"], check=True, capture_output=True, text=True).stdout
    title = info.splitlines()[0].replace("Database:", "").strip() if info else args.db
    listing = subprocess.Popen(["blastdbcmd", "-db", args.db, "-entry", "all", "-outfmt", "%a\t%T\t%s"], stdout=subprocess.PIPE, text=True)
    writer = Writer(args.out)
    unknown = 0
    for line in listing.stdout:
        accession, taxid, sequence = (line.rstrip("\n").split("\t") + ["", "", ""])[:3]
        lineage = {}
        if taxid.isdigit():
            current = spine._current(int(taxid))
            lineage = {SPINE_TO_COLUMN[rank]: name for rank, name in spine.lineage(current).items()}
            taxid = str(current)
        if not lineage:
            unknown += 1
        writer.add(accession, sequence, lineage, taxid)
    listing.wait()
    spine.close()
    if unknown:
        print(f"WARN {unknown} sequences with a taxid the taxdump does not know (kept without lineage)")
    date_line = next((line.split("\t")[0] for line in info.splitlines() if line.strip().startswith("Date:")), "")
    return _finish(
        writer,
        args,
        source=f"NCBI BLAST database {Path(args.db).name} ({title}; {date_line.strip()}), lineages from the NCBI taxdump",
        licence=args.licence,
        extra={"taxdump": str(Path(args.taxdump).name)},
    )


def parse_midori2_header(header: str) -> Tuple[str, Dict[str, str], str]:
    """``(identifier, lineage, species taxid)`` of a MIDORI2 header, BLAST or SINTAX format.

    SINTAX: ``ACC;tax=k:Eukaryota_2759,p:Chordata_7711,...,s:Gadus_morhua_8049``.
    """
    if ";tax=" in header:
        identifier, _, taxonomy = header.partition(";tax=")
        letters = dict(field.split(":", 1) for field in taxonomy.strip(" ;").split(",") if ":" in field)
        pairs = [(rank, letters[rank[0]]) for rank in RANKS if rank[0] in letters]
    else:
        identifier, _, taxonomy = header.partition("###")
        if not taxonomy:
            identifier, _, taxonomy = header.partition(" ")
        fields = [field for field in taxonomy.strip().split(";") if field]
        if fields and fields[0].lower().startswith("root"):
            fields = fields[1:]
        pairs = list(zip(RANKS, fields))
    lineage, taxid = {}, ""
    for rank, field in pairs:
        name, _, number = field.rpartition("_")
        if not name:
            name, number = field, ""
        name = name.replace("_", " ").strip()
        # MIDORI2 writes ranks missing from NCBI as e.g. "class_Chordata_7711"-like
        # placeholders; keep only real names.
        if name and not name.lower().startswith(("class ", "order ", "family ", "genus ", "species ", "phylum ")):
            lineage[rank] = name
        if rank == "species":
            taxid = number if number.isdigit() else ""
    return identifier.split()[0] if identifier.split() else "", lineage, taxid


def cmd_midori2(args) -> int:
    writer = Writer(args.out)
    for header, sequence in _fasta(Path(args.fasta)):
        identifier, lineage, taxid = parse_midori2_header(header)
        writer.add(identifier, sequence, lineage, taxid)
    return _finish(
        writer,
        args,
        source=f"MIDORI2 {Path(args.fasta).name} (www.reference-midori.info)",
        licence=args.licence,
    )


BOLD_MARKER = "COI-5P"
BOLD_LICENCE = (
    "CC BY-SA 4.0 (BOLD Systems public data, boldsystems.org): credit BOLD, cite Ratnasingham & Hebert 2007 and the "
    "data release, and share copies or adapted versions under the same licence"
)
_IUPAC = set("ACGTRYSWKMBDHVN")


def clean_bold_sequence(raw: str, min_len: int = 100) -> str:
    """The rules of the thesis export (bold_to_fasta.py): U->T, upper case, only IUPAC
    letters, no leading or trailing N, at least ``min_len`` bases, half of them A/C/G/T."""
    sequence = "".join(base for base in str(raw or "").upper().replace("U", "T") if base in _IUPAC).strip("N")
    if len(sequence) < min_len:
        return ""
    if sum(sequence.count(base) for base in "ACGT") < 0.5 * len(sequence):
        return ""
    return sequence


def _wanted(lineage: Dict[str, str], taxa) -> bool:
    if not taxa:
        return True
    names = {value.strip().lower() for value in lineage.values() if value}
    return bool(names & taxa)


def _bold_rows_from_export(prefix: Path):
    with _open(Path(f"{prefix}_taxonomy.tsv")) as handle:
        rows = {row["id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    for header, sequence in _fasta(Path(f"{prefix}.fasta")):
        identifier = header.split()[0]
        row = rows.get(identifier)
        if row is not None:
            yield identifier, sequence, {rank: (row.get(rank) or "").strip() for rank in RANKS}


def _bold_rows_from_tsv(path: Path):
    """A BOLD public data package: one specimen per row; COI-5P rows with a sequence."""
    with _open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            marker = (row.get("marker_code") or BOLD_MARKER).strip()
            if marker != BOLD_MARKER:
                continue
            lineage = {rank: (row.get(rank) or "").strip() for rank in RANKS}
            yield (row.get("processid") or "").strip(), row.get("nuc") or "", lineage


def cmd_bold(args) -> int:
    if bool(args.export) == bool(args.tsv):
        print("FAIL give exactly one of --export (BOLDcurator export prefix) or --tsv (BOLD data package)")
        return 2
    taxa = {name.strip().lower() for name in (args.taxon or []) if name.strip()}
    rows = _bold_rows_from_export(Path(args.export).expanduser()) if args.export else _bold_rows_from_tsv(Path(args.tsv).expanduser())
    writer = Writer(args.out)
    seen_pairs: set = set()
    skipped = {"taxon": 0, "sequence": 0, "duplicate": 0}
    for identifier, raw, lineage in rows:
        if not _wanted(lineage, taxa):
            skipped["taxon"] += 1
            continue
        sequence = clean_bold_sequence(raw, args.min_len)
        if not sequence or not identifier:
            skipped["sequence"] += 1
            continue
        # One record per sequence and lineage, as the thesis export; different names on the
        # same sequence stay apart so no label is lost.
        key = (sequence, tuple(lineage.get(rank, "") for rank in RANKS))
        if key in seen_pairs:
            skipped["duplicate"] += 1
            continue
        seen_pairs.add(key)
        writer.add(identifier, sequence, lineage)
    print("left out: " + ", ".join(f"{count} {reason}" for reason, count in skipped.items()))
    source = f"BOLD {BOLD_MARKER}, " + (f"BOLDcurator export {Path(args.export).name}" if args.export else f"data package {Path(args.tsv).name}")
    extra = {"taxa": sorted(taxa) if taxa else "all", "min_length": args.min_len, "left_out": skipped}
    return _finish(writer, args, source=source, licence=args.licence, extra=extra)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="parafish db build", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    def common(sub, name=None, licence=None):
        sub.add_argument("--out", required=True, type=Path)
        sub.add_argument("--name", required=name is None, default=name)
        sub.add_argument("--version", required=True)
        sub.add_argument("--marker", action="append", required=True, help="repeat for several markers")
        sub.add_argument("--date", default="")
        if licence is not None:
            sub.add_argument("--licence", default=licence)

    sub = commands.add_parser("from-tsv")
    common(sub)
    sub.add_argument("--fasta", required=True)
    sub.add_argument("--taxonomy", required=True)
    sub.add_argument("--source", required=True)
    sub.add_argument("--licence", required=True)
    sub.set_defaults(func=cmd_from_tsv)

    sub = commands.add_parser("ncbi-blastdb")
    common(sub, licence="NCBI: public domain, no restrictions (submitters may claim rights to individual sequences)")
    sub.add_argument("--db", required=True, help="BLAST database prefix")
    sub.add_argument("--taxdump", required=True)
    sub.set_defaults(func=cmd_ncbi_blastdb)

    sub = commands.add_parser("midori2")
    common(sub, name="MIDORI2", licence="MIDORI2: derived from GenBank; cite Leray et al. 2022")
    sub.add_argument("--fasta", required=True)
    sub.set_defaults(func=cmd_midori2)

    sub = commands.add_parser("bold")
    common(sub, name="BOLD-COI", licence=BOLD_LICENCE)
    sub.add_argument("--export", default="", help="prefix of a BOLDcurator export: <prefix>.fasta and <prefix>_taxonomy.tsv")
    sub.add_argument("--tsv", default="", help="a BOLD public data package (BOLD_Public.<date>.tsv[.gz])")
    sub.add_argument("--taxon", action="append", help="keep lineages that name this taxon (any rank); repeat")
    sub.add_argument("--min-len", type=int, default=100)
    sub.set_defaults(func=cmd_bold)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
