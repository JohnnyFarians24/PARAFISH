"""A common taxonomic spine: every source's names translated to NCBI Taxonomy (plan task 1.3).

SILVA, PR2, NCBI and BOLD name and rank the same organisms differently. In the thesis the
conflict report counted the top rank of 8 OTUs as a conflict only because NCBI says Metazoa
or Fungi where SILVA and PR2 say Eukaryota (5.4.2); with the rank file SILVA says Nematozoa
where NCBI says Nematoda (5.4.4); synonyms such as Tritia and Nassarius counted as
disagreement. Each source call is therefore translated to an NCBI taxid through a local copy
of the NCBI taxdump, with the method of the match, and compared on that common lineage.

**Why a local taxdump and not Entrez.** The platform used Entrez online because the
development laptop had 3 GB. The taxdump (about 3.5 million nodes and 6 million names) is
converted once, streaming, into a small SQLite file beside it, so a lookup costs a query and
no memory; it works without network and is identified by its date in the run record.

**Matching.** A name is looked up as written (SILVA's "Gadus morhua", PR2's "Gadus_morhua")
among NCBI's scientific names, then among its synonyms and other name classes. A name
shared by several taxa (a homonym: a genus name used in two kingdoms) is resolved by the
source's own lineage: the candidate whose NCBI lineage contains one of the higher names the
source gave wins; if none or several do, the name stays untranslated and is marked
"ambiguous", never guessed. A species not in NCBI is translated through its genus
("genus of binomial"). An untranslated call keeps its source lineage and is marked.

The domain is harmonised before any comparison: the spine's ``kingdom`` slot holds NCBI's
domain (Eukaryota, Bacteria, Archaea), the level SILVA, PR2 and the consensus call kingdom;
NCBI's own kingdom rank (Metazoa, Fungi) is not compared against it.
"""

from __future__ import annotations

import hashlib
import sqlite3
import tarfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

SPINE_FORMAT_VERSION = "v2"

# The consensus ranks, and the NCBI ranks that fill them. NCBI calls the top level
# "superkingdom" in older dumps and "domain" since 2024/2025.
SPINE_RANKS = ("kingdom", "phylum", "class_", "order", "family", "genus", "species")
_NCBI_RANK_TO_SPINE = {
    "superkingdom": "kingdom",
    "domain": "kingdom",
    "phylum": "phylum",
    "class": "class_",
    "order": "order",
    "family": "family",
    "genus": "genus",
    "species": "species",
}
# Name classes tried after the scientific name, in this order. Authorities, acronyms and
# common names are left out: reference names are scientific (SILVA's common names are
# stripped before they get here), and those classes would triple the file.
_SECONDARY_NAME_CLASSES = ("synonym", "equivalent name", "genbank synonym", "includes")


def _normal(name: str) -> str:
    return " ".join(str(name or "").replace("_", " ").split()).lower()


def _taxdump_members(source: Path) -> Dict[str, Path]:
    """``names.dmp``, ``nodes.dmp`` and ``merged.dmp`` of a taxdump folder or tar.gz."""
    if source.is_dir():
        return {name: source / name for name in ("names.dmp", "nodes.dmp", "merged.dmp") if (source / name).exists()}
    return {}


def _iter_dmp(handle) -> Iterable[List[str]]:
    for raw in handle:
        line = raw.decode("utf-8", "replace") if isinstance(raw, bytes) else raw
        yield [field.strip() for field in line.rstrip("\n").rstrip("\t|").split("\t|\t")]


def _open_member(source: Path, name: str):
    if source.is_dir():
        return (source / name).open("r", encoding="utf-8", errors="replace")
    archive = tarfile.open(source, "r:gz")
    member = archive.extractfile(name)
    if member is None:
        raise FileNotFoundError(f"{name} not in {source}")
    return member


def taxdump_fingerprint(source: Path) -> str:
    """A short digest naming the cache: sizes and mtimes of the files it was built from."""
    source = Path(source)
    parts = []
    paths = [source] if source.is_file() else [source / name for name in ("names.dmp", "nodes.dmp", "merged.dmp")]
    for path in paths:
        if path.exists():
            stat = path.stat()
            parts.append(f"{path.name}:{stat.st_size}:{int(stat.st_mtime)}")
    return hashlib.sha256("|".join(parts).encode()).hexdigest()[:10]


def build_spine_db(source: Path, sqlite_path: Path) -> Path:
    """Convert a taxdump (folder with names.dmp/nodes.dmp, or taxdump.tar.gz) into SQLite."""
    source, sqlite_path = Path(source), Path(sqlite_path)
    sqlite_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = sqlite_path.with_suffix(sqlite_path.suffix + ".tmp")
    tmp.unlink(missing_ok=True)
    connection = sqlite3.connect(tmp)
    try:
        connection.executescript(
            "CREATE TABLE nodes (taxid INTEGER PRIMARY KEY, parent INTEGER, rank TEXT);"
            "CREATE TABLE names (key TEXT, taxid INTEGER, name TEXT, class TEXT);"
            "CREATE TABLE merged (old INTEGER PRIMARY KEY, new INTEGER);"
            "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);"
        )
        with _open_member(source, "nodes.dmp") as handle:
            batch = []
            for fields in _iter_dmp(handle):
                batch.append((int(fields[0]), int(fields[1]), fields[2]))
                if len(batch) >= 100_000:
                    connection.executemany("INSERT INTO nodes VALUES (?,?,?)", batch)
                    batch = []
            connection.executemany("INSERT INTO nodes VALUES (?,?,?)", batch)
        with _open_member(source, "names.dmp") as handle:
            batch = []
            for fields in _iter_dmp(handle):
                name_class = fields[3] if len(fields) > 3 else ""
                if name_class != "scientific name" and name_class not in _SECONDARY_NAME_CLASSES:
                    continue
                # The written name is only needed to display a scientific name.
                batch.append((_normal(fields[1]), int(fields[0]), fields[1] if name_class == "scientific name" else None, name_class))
                if len(batch) >= 100_000:
                    connection.executemany("INSERT INTO names VALUES (?,?,?,?)", batch)
                    batch = []
            connection.executemany("INSERT INTO names VALUES (?,?,?,?)", batch)
        try:
            with _open_member(source, "merged.dmp") as handle:
                connection.executemany("INSERT OR REPLACE INTO merged VALUES (?,?)", ((int(f[0]), int(f[1])) for f in _iter_dmp(handle)))
        except (FileNotFoundError, KeyError):
            pass
        connection.execute("CREATE INDEX names_key ON names (key)")
        # v2: lineages look scientific names up by taxid; without this index each lookup
        # scanned 6 M rows (a package of 8,784 sequences took more than 10 minutes).
        connection.execute("CREATE INDEX names_taxid ON names (taxid, class)")
        connection.execute("INSERT INTO meta VALUES ('format', ?)", (SPINE_FORMAT_VERSION,))
        connection.execute("INSERT INTO meta VALUES ('source', ?)", (source.name,))
        connection.commit()
    finally:
        connection.close()
    tmp.replace(sqlite_path)
    return sqlite_path


def spine_db_for(source: Path, cache_dir: Optional[Path] = None) -> Path:
    """The SQLite spine for ``source``, built on first use. Beside the taxdump if writable."""
    source = Path(source)
    name = f"{source.name.split('.')[0]}.spine.{SPINE_FORMAT_VERSION}.{taxdump_fingerprint(source)}.sqlite"
    candidates = [source.parent / name if source.is_file() else source / name]
    if cache_dir is not None:
        candidates.append(Path(cache_dir) / name)
    for candidate in candidates:
        if candidate.exists():
            return candidate
    last_error: Optional[Exception] = None
    for candidate in candidates:
        try:
            built = build_spine_db(source, candidate)
        except OSError as exc:  # a read-only mount: try the next place
            last_error = exc
            continue
        # Our own caches of earlier formats or taxdumps, half a gigabyte each.
        for stale in candidate.parent.glob(f"{source.name.split('.')[0]}.spine.*.sqlite"):
            if stale != built:
                stale.unlink(missing_ok=True)
        return built
    raise last_error or OSError(f"cannot build the taxonomy spine for {source}")


@dataclass
class Translation:
    taxid: Optional[int]
    method: str
    lineage: Dict[str, str]
    rank: str = ""
    name: str = ""


class Spine:
    """Read-only lookups in a spine SQLite file."""

    def __init__(self, sqlite_path: Path):
        self.path = Path(sqlite_path)
        self._connection = sqlite3.connect(f"file:{self.path}?mode=ro", uri=True, check_same_thread=False)
        self._lineage_cache: Dict[int, Dict[str, str]] = {}

    def close(self) -> None:
        self._connection.close()

    def _current(self, taxid: int) -> int:
        row = self._connection.execute("SELECT new FROM merged WHERE old = ?", (taxid,)).fetchone()
        return int(row[0]) if row else taxid

    def candidates(self, name: str) -> List[Tuple[int, str]]:
        """``[(taxid, name class)]`` for ``name``, scientific names first."""
        rows = self._connection.execute("SELECT taxid, class FROM names WHERE key = ?", (_normal(name),)).fetchall()
        order = {"scientific name": 0, **{name_class: index + 1 for index, name_class in enumerate(_SECONDARY_NAME_CLASSES)}}
        seen, result = set(), []
        for taxid, name_class in sorted(rows, key=lambda row: (order.get(row[1], 99), row[0])):
            taxid = self._current(int(taxid))
            if taxid not in seen:
                seen.add(taxid)
                result.append((taxid, name_class))
        return result

    def scientific_name(self, taxid: int) -> str:
        row = self._connection.execute("SELECT name FROM names WHERE taxid = ? AND class = 'scientific name'", (taxid,)).fetchone()
        return row[0] if row else ""

    def rank(self, taxid: int) -> str:
        row = self._connection.execute("SELECT rank FROM nodes WHERE taxid = ?", (taxid,)).fetchone()
        return row[0] if row else ""

    def full_path(self, taxid: int) -> List[Tuple[int, str]]:
        """``[(taxid, rank)]`` from ``taxid`` up to the root."""
        path, seen = [], set()
        current = taxid
        while current and current not in seen:
            seen.add(current)
            row = self._connection.execute("SELECT parent, rank FROM nodes WHERE taxid = ?", (current,)).fetchone()
            if not row:
                break
            path.append((current, row[1]))
            if int(row[0]) == current:
                break
            current = int(row[0])
        return path

    def lineage(self, taxid: int) -> Dict[str, str]:
        """The spine ranks of ``taxid``'s lineage (kingdom = NCBI's domain)."""
        if taxid not in self._lineage_cache:
            lineage: Dict[str, str] = {}
            for node, ncbi_rank in self.full_path(taxid):
                spine_rank = _NCBI_RANK_TO_SPINE.get(ncbi_rank)
                if spine_rank and spine_rank not in lineage:
                    lineage[spine_rank] = self.scientific_name(node)
            self._lineage_cache[taxid] = lineage
        return self._lineage_cache[taxid]

    def _all_names_on_path(self, taxid: int) -> set:
        return {_normal(self.scientific_name(node)) for node, _ in self.full_path(taxid)}

    def resolve(self, name: str, hints: Iterable[str] = ()) -> Tuple[Optional[int], str]:
        """``(taxid, method)`` for ``name``; ``hints`` are the source's higher names, for homonyms."""
        found = self.candidates(name)
        if not found:
            return None, "not found"
        if len(found) == 1:
            taxid, name_class = found[0]
            return taxid, "exact" if name_class == "scientific name" else name_class
        hint_keys = {_normal(hint) for hint in hints if hint}
        scientific = [item for item in found if item[1] == "scientific name"] or found
        if hint_keys:
            # The candidate whose NCBI lineage shares the most names with the source's own
            # lineage, if it is the only one with that score: "Eukaryota" matches both the
            # bird and the plant genus Morus, "Chordata" only the bird.
            scores = [(len(hint_keys & self._all_names_on_path(item[0])), item) for item in scientific]
            best = max(score for score, _ in scores)
            leaders = [item for score, item in scores if score == best]
            if best > 0 and len(leaders) == 1:
                taxid, name_class = leaders[0]
                return taxid, ("exact" if name_class == "scientific name" else name_class) + " (homonym resolved by lineage)"
        if len(scientific) == 1 and found[0][1] == "scientific name":
            # One scientific name, other candidates only through secondary names.
            return scientific[0][0], "exact"
        return None, "ambiguous"


def _taxid_translation(spine: Spine, value, deepest: str) -> Optional[Translation]:
    """The spine translation of a call's taxid, or ``None`` to fall back to its names.

    The taxid never makes a call deeper than its own names: an "uncultured Gadus sp."
    whose species name was dropped as a placeholder keeps its genus, not the placeholder.
    """
    from core.utils import is_placeholder_name

    text = str(value or "").strip()
    if not text.isdigit():
        return None
    taxid = spine._current(int(text))
    if not spine.rank(taxid) or is_placeholder_name(spine.scientific_name(taxid)):
        return None
    lineage = spine.lineage(taxid)
    if not lineage or deepest not in lineage:
        return None
    cut = SPINE_RANKS.index(deepest)
    if any(SPINE_RANKS.index(rank) > cut for rank in lineage):
        return None
    return Translation(taxid, "taxid", lineage, spine.rank(taxid), spine.scientific_name(taxid))


def translate_record(spine: Spine, record: Dict[str, str]) -> Translation:
    """Translate one source call (deepest named rank first) to the spine."""
    ranks = [rank for rank in SPINE_RANKS if str(record.get(rank, "") or "").strip()]
    if not ranks:
        return Translation(None, "unassigned", {})
    deepest = ranks[-1]
    hints = [record.get(rank, "") for rank in ranks[:-1]]
    name = str(record[deepest]).strip()
    # A call that carries its NCBI taxid (a reference package, plan 1.5) joins the spine by
    # it, merged taxids followed, when the taxdump knows it: no name to misread.
    by_taxid = _taxid_translation(spine, record.get("taxid"), deepest)
    if by_taxid is not None:
        return by_taxid
    taxid, method = spine.resolve(name, hints)
    if taxid is None and deepest == "species":
        genus = record.get("genus") or name.replace("_", " ").split(" ")[0]
        genus_taxid, genus_method = spine.resolve(genus, hints)
        if genus_taxid is not None:
            return Translation(genus_taxid, "genus of binomial", spine.lineage(genus_taxid), spine.rank(genus_taxid), spine.scientific_name(genus_taxid))
        method = method if method == "ambiguous" else genus_method if genus_method == "ambiguous" else method
    if taxid is None:
        return Translation(None, method, {})
    return Translation(taxid, method, spine.lineage(taxid), spine.rank(taxid), spine.scientific_name(taxid))
