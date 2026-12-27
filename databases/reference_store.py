"""Plan 3.4: the references PARAFISH downloads and keeps, by name and version.

    parafish db fetch                      SILVA, PR2 and the NCBI taxonomy
    parafish db fetch ncbi-ssu midori2     others, by name
    parafish db list                       what there is and what is installed

They used to be downloaded one by one by hand, put in the right folders and written in
``.env``; a new user could not know that SILVA needs its rank file. Each one now goes to
``<PARAFISH_REFS_DIR>/<name>/<version>/`` with a ``manifest.json`` (what, from where, licence,
SHA-256 of every file), and a run finds it there without any setting. A path written in
``.env`` always wins over what is installed here.

**Nothing is installed half-way or unchecked.** A download goes to a ``.part`` file, which
continues where it stopped, and the folder gets its final name only when every file matched
the checksum this version of PARAFISH has for it, or the one its publisher puts beside it.
The manifest says which of the two it was.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import shutil
import ssl
import tarfile
import time
import urllib.error
import urllib.request
import zipfile
import zlib
from dataclasses import dataclass
from datetime import date
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

MANIFEST = "manifest.json"
CURRENT = "current"  # a text file with the version in use, beside the folders of the versions
DEFAULT_SET = ("silva", "pr2", "taxdump")
_SILVA = "https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports"
_PR2 = "https://github.com/pr2database/pr2database/releases/download/v5.1.1"
_NCBI = "https://ftp.ncbi.nlm.nih.gov"
_MIDORI = "https://zenodo.org/records/22685701/files"


class InstallError(RuntimeError):
    """A reference that could not be installed, with the reason in words."""


@dataclass(frozen=True)
class Remote:
    """One file to download. ``sha256`` is pinned here; ``sums`` is a file of the publisher."""

    url: str
    sha256: str = ""
    sums: str = ""
    # The publisher may not have the file of sums; then only the gzip's own check is left.
    sums_may_be_missing: bool = False
    # For a zip whose publisher gives the checksums of the files in it, not of the zip:
    # ``(name, sha256)`` of the ones used.
    inside: Tuple[Tuple[str, str], ...] = ()

    @property
    def name(self) -> str:
        return self.url.rsplit("/", 1)[1].split("?")[0]


@dataclass(frozen=True)
class Reference:
    name: str
    title: str
    version: str  # "" when the publisher only keeps the latest: its date is used
    files: Tuple[Remote, ...]
    licence: str
    use: str
    disk: float  # GB, while installing
    package: bool = False  # becomes a reference package, a source of its own in Setup


CATALOGUE: Dict[str, Reference] = {
    item.name: item
    for item in (
        Reference(
            "silva", "SILVA SSU NR99", "138.2",
            (
                Remote(f"{_SILVA}/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz", sums=f"{_SILVA}/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz.md5"),
                Remote(f"{_SILVA}/taxonomy/tax_slv_ssu_138.2.txt.gz", sums=f"{_SILVA}/taxonomy/tax_slv_ssu_138.2.txt.gz.md5", sums_may_be_missing=True),
            ),
            "CC BY 4.0; cite Quast et al. 2013", "18S", 0.3,
        ),
        Reference(
            "pr2", "PR2", "5.1.1",
            (
                Remote(f"{_PR2}/pr2_version_5.1.1_SSU_mothur.fasta.gz", "a1c951608107576c2edef30488717ec5477dc9e491187fdc6e6e7ad702689f6c"),
                Remote(f"{_PR2}/pr2_version_5.1.1_SSU_mothur.tax.gz", "e0f0031dcfcd37ba18a4fa21c6c8e62029137ea97142c171a942be048e31f861"),
                Remote(f"{_PR2}/pr2_version_5.1.1_SSU_dada2.fasta.gz", "0c8728abcbb2126eed2c7e587f820cbce39c138cdfdb51239bbf18621498462d"),
            ),
            "MIT; cite Guillou et al. 2013", "18S", 0.2,
        ),
        Reference(
            "taxdump", "NCBI Taxonomy", "", (Remote(f"{_NCBI}/pub/taxonomy/taxdump.tar.gz", sums=f"{_NCBI}/pub/taxonomy/taxdump.tar.gz.md5"),),
            "public domain (NCBI)", "compares the names of all sources", 1.5,
        ),
        Reference(
            "ncbi-ssu", "NCBI SSU eukaryote rRNA", "", (Remote(f"{_NCBI}/blast/db/SSU_eukaryote_rRNA.tar.gz", sums=f"{_NCBI}/blast/db/SSU_eukaryote_rRNA.tar.gz.md5"),),
            "public domain (NCBI); submitters may claim rights to individual sequences", "18S", 0.5, package=True,
        ),
        Reference(
            "midori2", "MIDORI2 COI, 12S and 16S", "GB273", (
                # From release_sha256.txt of the release (9 September 2026), which lists what is inside the zips.
                Remote(f"{_MIDORI}/MIDORI2_GB273_SINTAX.zip?download=1", inside=(
                    ("MIDORI2_UNIQ_NUC_GB273_CO1_SINTAX.fasta.gz", "d1fdbb40151e87259c7b7a57f077486bb7c3035f30f2fcb89ded84b0721af84a"),
                    ("MIDORI2_UNIQ_NUC_GB273_srRNA_SINTAX.fasta.gz", "21e67d20bf9531cabdd32335057f84b991f4fe92954571ac30d1305d40a03b26"),
                    ("MIDORI2_UNIQ_NUC_GB273_lrRNA_SINTAX.fasta.gz", "75be2258e8c913305cc166c2b2ab1fbba7e8ac43109ad280baa867723f902414"),
                )),
            ),
            "CC BY 4.0; cite Leray et al. 2022 (doi:10.1002/edn3.303)", "COI, 12S and 16S, optional: only used when chosen in Setup", 2.0, package=True,
        ),
    )
}


def root() -> Path:
    """``PARAFISH_REFS_DIR``, or a folder of the user: never the folder of the code."""
    return Path(os.environ.get("PARAFISH_REFS_DIR", "").strip() or "~/.local/share/parafish/refs").expanduser()


# ── what is installed ────────────────────────────────────────────────────

def _manifest(folder: Path) -> Optional[dict]:
    try:
        manifest = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return manifest if isinstance(manifest, dict) else None


def versions(name: str) -> List[Path]:
    """The folders of the installed versions, oldest first."""
    folder = root() / name
    if not folder.is_dir():
        return []
    return sorted((path for path in folder.iterdir() if path.is_dir() and not path.name.startswith(".") and _manifest(path)), key=lambda path: path.name)


def installed(name: str) -> Optional[Path]:
    """The folder of the version in use, or ``None``."""
    found = versions(name)
    try:
        chosen = (root() / name / CURRENT).read_text(encoding="utf-8").strip()
    except OSError:
        chosen = ""
    return next((path for path in found if path.name == chosen), found[-1] if found else None)


def installed_file(name: str, ending: str) -> Optional[Path]:
    folder = installed(name)
    return next(iter(sorted(folder.glob(f"*{ending}"))), None) if folder else None


def _packages_in(folder: Path) -> List[Path]:
    """A reference is one package, or a folder with one per gene (MIDORI2, plan 2.7)."""
    return sorted(path for path in folder.iterdir() if path.is_dir() and _manifest(path)) or [folder]


def installed_packages() -> Tuple[Path, ...]:
    return tuple(package for name, item in CATALOGUE.items() if item.package and (folder := installed(name)) for package in _packages_in(folder))


def overview() -> List[dict]:
    """One row per reference of the catalogue, for ``parafish db list`` and the References page."""
    rows = []
    for name, item in CATALOGUE.items():
        folder = installed(name)
        manifest = _manifest(folder) if folder else {}
        size = sum(path.stat().st_size for path in folder.rglob("*") if path.is_file()) if folder else 0
        rows.append({
            "name": name, "title": item.title, "use": item.use, "licence": item.licence, "installed": bool(folder), "path": str(folder or ""),
            "version": folder.name if folder else item.version or "latest", "date": (manifest or {}).get("installed", ""), "size": size,
            "checked": (manifest or {}).get("checked", ""), "default": name in DEFAULT_SET,
            "others": [path.name for path in versions(name) if path != folder],
            "files": (manifest or {}).get("sha256") or {},
        })
    return rows


# ── downloading ──────────────────────────────────────────────────────────

def _open_url(url: str, start: int = 0):
    request = urllib.request.Request(url, headers={"User-Agent": "parafish", **({"Range": f"bytes={start}-"} if start else {})})
    return urllib.request.urlopen(request, timeout=60, context=ssl.create_default_context())


def _reason(exc: Exception) -> str:
    if isinstance(exc, urllib.error.HTTPError):
        return f"the server answered {exc.code} ({exc.reason})"
    if isinstance(exc, urllib.error.URLError):
        return f"no answer ({exc.reason})"
    return str(exc) or type(exc).__name__


def _download(url: str, target: Path, say: Callable[[str], None], attempts: int = 4, wait: float = 5.0) -> str:
    """Download ``url`` to ``target``, going on from an earlier ``.part``. Returns Last-Modified."""
    part = target.with_name(target.name + ".part")
    for attempt in range(1, attempts + 1):
        try:
            start = part.stat().st_size if part.exists() else 0
            try:
                answer = _open_url(url, start)
            except urllib.error.HTTPError as exc:
                if exc.code != 416:  # the .part is already whole, or from another file
                    raise
                part.unlink()
                start, answer = 0, _open_url(url)
            with answer:
                if start and answer.status != 206:  # the server starts again
                    start = 0
                total = start + int(answer.headers.get("Content-Length") or 0)
                done, shown = start, time.monotonic()
                with part.open("ab" if start else "wb") as handle:
                    while chunk := answer.read(1 << 20):
                        handle.write(chunk)
                        done += len(chunk)
                        if time.monotonic() - shown > 10:
                            shown = time.monotonic()
                            say(f"    {done / 1e6:.0f} of {total / 1e6:.0f} MB" if total > done else f"    {done / 1e6:.0f} MB")
                if answer.headers.get("Content-Length") and done != total:
                    raise OSError(f"the connection ended at {done / 1e6:.0f} of {total / 1e6:.0f} MB")
                modified = answer.headers.get("Last-Modified") or ""
            part.replace(target)
            return modified
        except (OSError, urllib.error.URLError) as exc:
            final = isinstance(exc, urllib.error.HTTPError) and exc.code in (401, 403, 404, 410)
            if final or attempt == attempts:
                raise InstallError(f"{url} could not be downloaded: {_reason(exc)}") from exc
            say(f"    {_reason(exc)}; trying again")
            time.sleep(wait * attempt)
    raise AssertionError("unreachable")


def _hash(path: Path, kind: str) -> str:
    digest = hashlib.new(kind)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _published_sum(text: str, name: str) -> str:
    """The checksum of ``name`` in a file of sums: a line with both, in any order, or one sum alone."""
    lines = [line for line in text.splitlines() if line.strip()]
    whole_name = re.compile(rf"(?<![\w.-]){re.escape(name)}(?![\w.-])")
    for line in lines:
        sums = re.findall(r"(?<![0-9A-Fa-f])(?:[0-9A-Fa-f]{64}|[0-9A-Fa-f]{32})(?![0-9A-Fa-f])", line)
        if len(sums) == 1 and whole_name.search(line):
            return sums[0].lower()
    if len(lines) == 1 and len(lines[0].split()) == 1:
        return lines[0].strip().lower()
    return ""


def _check_inside(path: Path, remote: Remote) -> str:
    try:
        with zipfile.ZipFile(path) as archive:
            members = {name.rsplit("/", 1)[-1]: name for name in archive.namelist()}
            for name, expected in remote.inside:
                if name not in members:
                    raise InstallError(f"{remote.name} has no {name}: its publisher changed the layout")
                digest = hashlib.sha256()
                with archive.open(members[name]) as source:
                    for block in iter(lambda: source.read(1 << 20), b""):
                        digest.update(block)
                if digest.hexdigest() != expected:
                    raise InstallError(_mismatch(f"{name}, in {remote.name},", "its publisher's checksum", "sha256", digest.hexdigest(), expected))
    except (OSError, EOFError, zlib.error, zipfile.BadZipFile) as exc:
        raise InstallError(f"{path.name} is damaged or incomplete ({exc}); nothing was installed") from exc
    return "the publisher's checksums, kept in PARAFISH"


def _mismatch(what: str, by: str, kind: str, found: str, expected: str) -> str:
    return (
        f"{what} does not match {by} ({kind} {found[:12]}..., expected {expected[:12]}...). It was damaged on the way, or changed at the source; "
        "nothing was installed. Try again, and if it happens again do not use the file."
    )


def _check(path: Path, remote: Remote, sums: Optional[str]) -> str:
    """How the file was checked. Raises when it does not match."""
    if remote.inside:
        return _check_inside(path, remote)
    if remote.sha256:
        expected, kind, by = remote.sha256, "sha256", "the checksum in PARAFISH"
    else:
        expected = _published_sum(sums or "", remote.name)
        kind, by = ("sha256" if len(expected) == 64 else "md5"), "the publisher's checksum"
        if sums is not None and not re.fullmatch(r"[0-9a-f]{32}|[0-9a-f]{64}", expected):
            shown = " | ".join(line.strip()[:110] for line in (sums or "").splitlines() if line.strip())[:400] or "nothing"
            raise InstallError(f"{remote.name}: its publisher's file of checksums does not have it. That file begins with: {shown}")
        if sums is None:
            return "only the file's own integrity: no checksum was available"
    found = _hash(path, kind)
    if found != expected:
        raise InstallError(_mismatch(remote.name, by, kind, found, expected))
    return by


def _whole_archive(path: Path) -> None:
    """gzip and zip carry their own check: read them to the end."""
    try:
        if path.name.endswith(".gz"):
            with gzip.open(path, "rb") as handle:
                while handle.read(1 << 22):
                    pass
        elif path.name.endswith(".zip"):
            with zipfile.ZipFile(path) as archive:
                bad = archive.testzip()
            if bad:
                raise zlib.error(bad)
    except (OSError, EOFError, zlib.error, zipfile.BadZipFile) as exc:
        raise InstallError(f"{path.name} is damaged or incomplete ({exc}); nothing was installed") from exc


# ── from the files to what a run uses ────────────────────────────────────

def _unpack_taxdump(work: Path, _version: str, _say) -> None:
    wanted = ("names.dmp", "nodes.dmp", "merged.dmp")
    archive_path = work / "taxdump.tar.gz"
    with tarfile.open(archive_path) as archive:
        for member in archive:
            if member.isfile() and member.name.lstrip("./") in wanted:
                with archive.extractfile(member) as source, (work / member.name.lstrip("./")).open("wb") as target:
                    shutil.copyfileobj(source, target, 1 << 20)
    missing = [name for name in wanted if not (work / name).is_file()]
    if missing:
        raise InstallError(f"taxdump.tar.gz has no {', '.join(missing)}")
    archive_path.unlink()


def _build(arguments: List[str]) -> None:
    from databases.package_builder import main

    if main(arguments) != 0:
        raise InstallError("the package could not be built; see the lines above")


def _build_ncbi_ssu(work: Path, version: str, say) -> None:
    taxdump = installed("taxdump")
    if taxdump is None:
        raise InstallError("ncbi-ssu needs the NCBI taxonomy first: parafish db fetch taxdump ncbi-ssu")
    if not shutil.which("blastdbcmd"):
        raise InstallError("ncbi-ssu needs blastdbcmd, which comes with BLAST+")
    archive_path, source = work / "SSU_eukaryote_rRNA.tar.gz", work / "source"
    with tarfile.open(archive_path) as archive:
        archive.extractall(source, filter="data")
    say("  building the package")
    _build(["ncbi-blastdb", "--db", str(source / "SSU_eukaryote_rRNA"), "--taxdump", str(taxdump), "--name", "NCBI-SSU", "--version", version, "--marker", "18S", "--out", str(work)])
    shutil.rmtree(source)
    archive_path.unlink()


# Marker -> how MIDORI2 names the gene. The two rRNAs are the mitochondrial ones.
MIDORI2_GENES = {"COI": "CO1", "12S": "srRNA", "16S": "lrRNA"}


def _build_midori2(work: Path, version: str, say) -> None:
    archive_path = work / f"MIDORI2_{version}_SINTAX.zip"
    with zipfile.ZipFile(archive_path) as archive:
        members = {name.rsplit("/", 1)[-1]: name for name in archive.namelist()}
        for marker, gene in MIDORI2_GENES.items():
            fasta = work / f"MIDORI2_UNIQ_NUC_{version}_{gene}_SINTAX.fasta.gz"
            if fasta.name not in members:
                raise InstallError(f"{archive_path.name} has no {fasta.name}: its publisher changed the layout")
            with archive.open(members[fasta.name]) as source, fasta.open("wb") as target:
                shutil.copyfileobj(source, target, 1 << 20)
            say(f"  building the {marker} package")
            _build(["midori2", "--fasta", str(fasta), "--name", f"MIDORI2-{marker}", "--version", version, "--marker", marker, "--licence", CATALOGUE["midori2"].licence, "--out", str(work / marker)])
            fasta.unlink()
            _names_were_read(work / marker, archive_path.name)
    archive_path.unlink()


def _names_were_read(package: Path, source: str, rows: int = 2000) -> None:
    """Refuse a package whose names were not understood: its runs would name nothing, and look finished."""
    with gzip.open(package / "taxonomy.tsv.gz", "rt", encoding="utf-8") as handle:
        columns = handle.readline().rstrip("\n").split("\t")
        read = [dict(zip(columns, line.rstrip("\n").split("\t"))) for line, _ in zip(handle, range(rows))]
    named = sum(bool(row.get("phylum") and row.get("species")) for row in read)
    if named < len(read) / 2 or not read:
        raise InstallError(f"{source}: only {named} of the first {len(read)} sequences have a phylum and a species as PARAFISH reads them: its publisher changed the format")


def _whole(name: str, folder: Path) -> bool:
    """False for a MIDORI2 installed when only its COI was (before plan 2.7)."""
    return name != "midori2" or all(_manifest(folder / marker) for marker in MIDORI2_GENES)


_FINISH = {"taxdump": _unpack_taxdump, "ncbi-ssu": _build_ncbi_ssu, "midori2": _build_midori2}


def _write_manifest(item: Reference, work: Path, version: str, checks: Dict[str, str], from_folder: Optional[Path]) -> None:
    """The package's own manifest gains what is known of the download; the others get theirs."""
    manifest = _manifest(work) or {"name": item.title, "source": "", "licence": item.licence}
    files = [path for path in sorted(work.rglob("*")) if path.is_file() and path != work / MANIFEST]
    manifest.update(
        version=version, installed=date.today().isoformat(), urls=[remote.url for remote in item.files],
        checked="; ".join(dict.fromkeys(checks.values())), sha256={path.relative_to(work).as_posix(): _hash(path, "sha256") for path in files},
    )
    manifest["source"] = manifest["source"] or item.files[0].url
    if from_folder:
        manifest["copied_from"] = str(from_folder)
    (work / MANIFEST).write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def fetch(name: str, say: Callable[[str], None] = print, from_folder=None, again: bool = False) -> Path:
    """Install one reference and make it the one in use. ``from_folder`` has the files already
    downloaded (a computer without internet); they are checked the same way."""
    if name not in CATALOGUE:
        raise InstallError(f"'{name}' is not known; use one of: {', '.join(CATALOGUE)}")
    item = CATALOGUE[name]
    base = root() / name
    if item.version and (base / item.version) in versions(name) and not again and _whole(name, base / item.version):
        (base / CURRENT).write_text(item.version + "\n", encoding="utf-8")
        say(f"{item.title} {item.version}: already installed")
        return base / item.version
    say(f"{item.title} {item.version or '(latest)'}")
    try:
        base.mkdir(parents=True, exist_ok=True)
        writable = os.access(base, os.W_OK)
    except OSError:
        writable = False
    if not writable:
        raise InstallError(f"{base} cannot be written by this user. Create the folder with the right owner, or set PARAFISH_REFS_DIR")
    free = shutil.disk_usage(base).free / 1e9
    if free < item.disk:
        raise InstallError(f"{item.title} needs about {item.disk:.1f} GB and {free:.1f} GB are free in {base}")
    downloads, work = base / ".download", base / ".new"
    downloads.mkdir(exist_ok=True)
    checks, modified = {}, ""
    for remote in item.files:
        target = downloads / remote.name
        sums: Optional[str] = None
        if from_folder:
            source = Path(from_folder).expanduser() / remote.name
            if not source.is_file():
                raise InstallError(f"{source} was not found. These files are needed: {', '.join(r.name for r in item.files)}")
            shutil.copy2(source, target)
            modified = modified or date.fromtimestamp(source.stat().st_mtime).isoformat()
            beside = [source.with_name(remote.sums.rsplit("/", 1)[1].split("?")[0])] if remote.sums else []
            sums = beside[0].read_text(encoding="utf-8", errors="replace") if beside and beside[0].is_file() else None
        else:
            if remote.sums:
                sums_path = downloads / "sums.txt"
                try:
                    _download(remote.sums, sums_path, say)
                    sums = sums_path.read_text(encoding="utf-8", errors="replace")
                except InstallError:
                    if not remote.sums_may_be_missing:
                        raise
            # Not kept from an earlier attempt: the publisher may have changed it since.
            target.unlink(missing_ok=True)
            say(f"  downloading {remote.name}")
            stamp = _download(remote.url, target, say)
            modified = modified or (parsedate_to_datetime(stamp).date().isoformat() if stamp else "")
        try:
            checks[remote.name] = _check(target, remote, sums)
            _whole_archive(target)
        except InstallError:
            target.unlink(missing_ok=True)
            raise
    version = item.version or modified or date.today().isoformat()
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir()
    for remote in item.files:
        shutil.move(downloads / remote.name, work / remote.name)
    try:
        if name in _FINISH:
            _FINISH[name](work, version, say)
        _write_manifest(item, work, version, checks, Path(from_folder) if from_folder else None)
    except BaseException:
        shutil.rmtree(work, ignore_errors=True)
        raise
    final = base / version
    shutil.rmtree(final, ignore_errors=True)
    work.rename(final)
    (base / CURRENT).write_text(version + "\n", encoding="utf-8")
    shutil.rmtree(downloads, ignore_errors=True)
    say(f"  installed: {final}")
    say(f"  checked against: {'; '.join(dict.fromkeys(checks.values()))}")
    return final


def verify(name: str) -> List[str]:
    """The files of the version in use that are missing or no longer what was installed."""
    folder = installed(name)
    if folder is None:
        return []
    return [
        f"{file}: {'missing' if not (folder / file).is_file() else 'changed since it was installed'}"
        for file, digest in ((_manifest(folder) or {}).get("sha256") or {}).items()
        if not (folder / file).is_file() or _hash(folder / file, "sha256") != digest
    ]
