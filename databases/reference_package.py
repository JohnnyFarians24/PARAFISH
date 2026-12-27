"""Reference packages: local references as first-class consensus sources (plan task 1.5).

The local BOLD agreed with the remote one on 93.9% of the species and took 14.7 minutes
instead of 25 h 48 min (thesis 5.4.1), but it came in as a user reference, BLASTed outside
the consensus, so a COI run left the Results composition empty (5.3). A package is a folder
that says what it is:

``manifest.json``
    ``name`` (the source name in every table, e.g. ``MIDORI2``), ``version``, ``date``,
    ``source`` (where it came from), ``licence``, ``markers`` (e.g. ``["COI"]``; the run's
    marker must be one of them, as for SILVA/PR2/BOLD), optional ``primers``,
    ``sequences`` and ``taxonomy`` (file names) and ``sha256`` (one per file).
``sequences.fasta[.gz]``
    One record per reference sequence; the identifier is the first word of the header.
``taxonomy.tsv[.gz]``
    ``id``, ``kingdom``, ``phylum``, ``class``, ``order``, ``family``, ``genus``,
    ``species``, ``taxid``, with a header. Empty cells are allowed; ``taxid`` is the NCBI
    taxid when known, and then the call joins the common spine (1.3) by taxid, not by name.

A package is BLASTed (``blastn``, megablast), and the best hit per feature joins the
consensus as an alignment source: it votes at a rank only where its identity reaches the
floor (1.1/1.2). Its BLAST database is built once into a cache named after the declared
checksum of the sequences, after checking that the file has that checksum, so it is rebuilt
only when the checksum changes.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import shutil
import subprocess
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

MANIFEST = "manifest.json"
TAXONOMY_COLUMNS = ["id", "kingdom", "phylum", "class", "order", "family", "genus", "species", "taxid"]
REQUIRED_FIELDS = ("name", "version", "source", "licence", "markers", "sequences", "taxonomy", "sha256")
# Names the built-in sources already use: a package may not pass itself off as one of them.
RESERVED_NAMES = {"SILVA", "PR2", "NCBI", "BOLD", "CUSTOM"}
BLAST_OUTFMT = "6 qseqid sseqid pident length qlen evalue bitscore qcovhsp"
CACHE_DIR_NAME = ".parafish_cache"
MIN_QUERY_COVERAGE = 50
BLAST_TASK, BLAST_EVALUE = "megablast", "1e-10"


class PackageError(ValueError):
    """A package that cannot be used, with the reason in words."""


def _open(path: Path, mode: str = "rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8") if "t" in mode else gzip.open(path, mode)
    return path.open(mode, encoding="utf-8") if "t" in mode else path.open(mode)


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


@dataclass
class ReferencePackage:
    root: Path
    name: str
    version: str
    source: str
    licence: str
    markers: List[str]
    sequences: Path
    taxonomy: Path
    sha256: Dict[str, str]
    date: str = ""
    primers: Dict[str, str] = field(default_factory=dict)

    @property
    def label(self) -> str:
        return f"{self.name} {self.version}".strip()

    def applies_to(self, marker) -> bool:
        """True unless the run's marker is known and not one this package declares."""
        marker = str(marker or "").strip().upper()
        markers = {str(item).strip().upper() for item in self.markers}
        if not marker or marker == "OTHER" or not markers or "*" in markers:
            return True
        return marker in markers

    def provenance(self) -> Dict[str, str]:
        return {
            "name": self.name,
            "version": self.version,
            "date": self.date,
            "source": self.source,
            "licence": self.licence,
            "markers": "/".join(self.markers),
            "sequences_sha256": self.sha256.get(self.sequences.name, ""),
        }


def load_package(path) -> ReferencePackage:
    """Read and check a package's manifest. Raises :class:`PackageError` with the reason."""
    root = Path(path)
    manifest_path = root / MANIFEST
    if not manifest_path.is_file():
        raise PackageError(f"{root}: no {MANIFEST}")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise PackageError(f"{manifest_path}: not valid JSON ({exc})") from exc
    missing = [name for name in REQUIRED_FIELDS if not manifest.get(name)]
    if missing:
        raise PackageError(f"{manifest_path}: missing {', '.join(missing)}")
    name = str(manifest["name"]).strip()
    if name.upper() in RESERVED_NAMES:
        raise PackageError(f"{manifest_path}: the name {name} is used by a built-in source; choose another")
    markers = manifest["markers"]
    if isinstance(markers, str):
        markers = [markers]
    sequences, taxonomy = root / str(manifest["sequences"]), root / str(manifest["taxonomy"])
    for label, file in (("sequences", sequences), ("taxonomy", taxonomy)):
        if not file.is_file():
            raise PackageError(f"{manifest_path}: the {label} file {file.name} is missing")
    sha256 = {str(key): str(value).lower() for key, value in dict(manifest["sha256"]).items()}
    if sequences.name not in sha256:
        raise PackageError(f"{manifest_path}: no sha256 for {sequences.name}")
    with _open(taxonomy) as handle:
        header = handle.readline().rstrip("\n").split("\t")
    if header[: len(TAXONOMY_COLUMNS)] != TAXONOMY_COLUMNS:
        raise PackageError(f"{taxonomy}: the header must be {' '.join(TAXONOMY_COLUMNS)}")
    return ReferencePackage(
        root=root,
        name=name,
        version=str(manifest["version"]),
        source=str(manifest["source"]),
        licence=str(manifest["licence"]),
        markers=[str(marker).strip().upper() for marker in markers],
        sequences=sequences,
        taxonomy=taxonomy,
        sha256=sha256,
        date=str(manifest.get("date") or ""),
        primers=dict(manifest.get("primers") or {}),
    )


def discover_packages(locations: Iterable) -> Dict[str, Path]:
    """``{name: folder}`` for every package found in ``locations`` (package folders, or folders of packages)."""
    found: Dict[str, Path] = {}
    for location in locations or []:
        location = Path(location)
        candidates = [location] if (location / MANIFEST).is_file() else sorted(p for p in location.glob("*") if (p / MANIFEST).is_file()) if location.is_dir() else []
        for candidate in candidates:
            try:
                package = load_package(candidate)
            except PackageError:
                continue
            found.setdefault(package.name, candidate)
    return found


PACKAGE_SOURCE_PREFIX = "pkg:"


def package_source_key(name: str) -> str:
    """The value a package has in a run's ``db_sources``."""
    return f"{PACKAGE_SOURCE_PREFIX}{name}"


def selected_packages(db_sources: Iterable[str], locations: Iterable) -> List[Path]:
    """The folders of the packages a run selected (``pkg:<name>`` in its sources), in a stable order."""
    names = {str(source)[len(PACKAGE_SOURCE_PREFIX):].lower() for source in db_sources or [] if str(source).lower().startswith(PACKAGE_SOURCE_PREFIX)}
    if not names:
        return []
    found = {name.lower(): path for name, path in discover_packages(locations).items()}
    return [found[name] for name in sorted(names) if name in found]


def write_manifest(root, *, name, version, source, licence, markers, sequences="sequences.fasta.gz", taxonomy="taxonomy.tsv.gz", date="", primers=None, extra=None) -> Path:
    """Write ``manifest.json`` with the checksums of the files as they are now."""
    root = Path(root)
    manifest = {
        "name": name,
        "version": version,
        "date": date,
        "source": source,
        "licence": licence,
        "markers": list(markers),
        "primers": dict(primers or {}),
        "sequences": sequences,
        "taxonomy": taxonomy,
        "sha256": {sequences: sha256_of(root / sequences), taxonomy: sha256_of(root / taxonomy)},
        **dict(extra or {}),
    }
    path = root / MANIFEST
    path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


# ── BLAST ────────────────────────────────────────────────────────────────────


def blast_database(package: ReferencePackage, cache_root: Optional[Path] = None) -> Path:
    """The package's BLAST database prefix, built on first use and when the checksum changes."""
    declared = package.sha256[package.sequences.name]
    cache = Path(cache_root or package.root / CACHE_DIR_NAME) / f"blastdb.{declared[:12]}"
    prefix = cache / "db"
    if (cache / "BUILT").is_file():
        return prefix
    actual = sha256_of(package.sequences)
    if actual != declared:
        raise PackageError(
            f"{package.label}: {package.sequences.name} has sha256 {actual[:12]}…, the manifest says {declared[:12]}…; "
            "the file changed after the package was built"
        )
    if cache.parent.exists():
        for stale in cache.parent.glob("blastdb.*"):
            shutil.rmtree(stale, ignore_errors=True)
    cache.mkdir(parents=True, exist_ok=True)
    plain = cache / "sequences.fasta"
    with _open(package.sequences) as source, plain.open("w", encoding="utf-8") as dest:
        shutil.copyfileobj(source, dest)
    try:
        subprocess.run(
            ["makeblastdb", "-in", str(plain), "-dbtype", "nucl", "-out", str(prefix), "-title", package.label],
            check=True,
            capture_output=True,
            text=True,
        )
    except subprocess.CalledProcessError as exc:
        raise PackageError(f"{package.label}: makeblastdb failed: {(exc.stderr or exc.stdout or '').strip()[:300]}") from exc
    finally:
        plain.unlink(missing_ok=True)
    (cache / "BUILT").write_text(declared + "\n", encoding="utf-8")
    return prefix


def run_package_blast(fasta_path, package: ReferencePackage, output_dir, threads: int = 1, max_target_seqs: int = 100, cache_root=None) -> Path:
    """BLAST the features against the package. Returns the hits table (``BLAST_OUTFMT``)."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    database = blast_database(package, cache_root)
    table = output_dir / f"{package.name.lower()}_blast.tsv"
    command = [
        "blastn",
        "-task", BLAST_TASK,
        "-query", str(fasta_path),
        "-db", str(database),
        "-outfmt", BLAST_OUTFMT,
        "-max_target_seqs", str(int(max_target_seqs)),
        # One alignment per reference, over at least half of the feature: a 98% match over
        # 15% of an OTU is a conserved stretch, not a hit.
        "-max_hsps", "1",
        "-qcov_hsp_perc", str(MIN_QUERY_COVERAGE),
        "-evalue", BLAST_EVALUE,
        "-num_threads", str(max(1, int(threads))),
        "-out", str(table),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    (output_dir / f"{package.name.lower()}_blast.log").write_text(" ".join(command) + "\n" + (result.stderr or ""), encoding="utf-8")
    if result.returncode != 0:
        raise PackageError(f"{package.label}: blastn failed: {(result.stderr or '').strip()[:300]}")
    return table


def taxonomy_for(package: ReferencePackage, identifiers: Iterable[str]) -> Dict[str, Dict[str, str]]:
    """The taxonomy rows of ``identifiers`` only, streamed: a package can hold millions of rows."""
    wanted = set(identifiers)
    rows: Dict[str, Dict[str, str]] = {}
    if not wanted:
        return rows
    with _open(package.taxonomy) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("id") in wanted:
                rows[row["id"]] = row
                if len(rows) == len(wanted):
                    break
    return rows


# How many hits of each feature go to taxonomy_hits.csv; the rest only count as ties.
LISTED_HITS = 10
_RANKS = ("kingdom", "phylum", "class_", "order", "family", "genus", "species")


def shared_name(tied: List[dict]) -> dict:
    """One record for hits that match equally well: the first one's, down to the rank they share.

    Plan 2.7. The fragments of 12S are so short that sister species often have the same one: with
    106 bases Anguilla anguilla and A. rostrata are equal, and the first of the list was reported
    as if the sequence could tell them apart. A hit with no name at a rank does not count there.
    """
    record = dict(tied[0])
    for index, rank in enumerate(_RANKS):
        names = sorted({hit[rank] for hit in tied if hit.get(rank)})
        if len(names) > 1:
            for lower in _RANKS[index:]:
                record[lower] = ""
            record["taxid"] = ""  # it is of one of them
            record["tied"] = ", ".join(names[:5]) + (f" and {len(names) - 5} more" if len(names) > 5 else "")
            break
        # The first hit may be the unnamed one of the group.
        record[rank] = names[0] if names else ""
    return record


def package_hits(table: Path, package: ReferencePackage, normalize) -> Tuple[Dict[str, List[dict]], Dict[str, List[dict]]]:
    """``(best record per feature, every hit per feature)`` with the package's taxonomy filled in.

    ``normalize`` is the runner's ``_normalize_source_row`` (so the same name cleaning and
    placeholder rules apply as to every other source).
    """
    columns = [token for token in BLAST_OUTFMT.split() if not token.isdigit()]
    raw: List[dict] = []
    if table.exists():
        with table.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.strip() and not line.startswith("#"):
                    raw.append(dict(zip(columns, line.rstrip("\n").split("\t"))))
    taxonomy = taxonomy_for(package, {row["sseqid"] for row in raw})
    hits: Dict[str, List[dict]] = defaultdict(list)
    for row in raw:
        lineage = taxonomy.get(row["sseqid"], {})
        merged = {**row, **{key: value for key, value in lineage.items() if key != "id"}}
        merged["class_"] = lineage.get("class", "")
        record = normalize(package.name, merged)
        if not record["asv_id"]:
            continue
        record["taxid"] = (lineage.get("taxid") or "").strip()
        record["subject"] = row["sseqid"]
        record["evalue"] = row.get("evalue", "")
        record["bitscore"] = row.get("bitscore", "")
        hits[record["asv_id"]].append(record)
    best: Dict[str, List[dict]] = {}
    for feature, feature_hits in hits.items():
        def score(record):
            return float(record.get("bitscore") or 0), float(record.get("similarity") or 0)

        top = max(map(score, feature_hits))
        best[feature] = [shared_name([record for record in feature_hits if score(record) == top])]
    return best, {feature: feature_hits[:LISTED_HITS] for feature, feature_hits in hits.items()}
