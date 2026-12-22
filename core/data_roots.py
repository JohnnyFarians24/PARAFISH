"""Plan 3.5: reading FASTQ folders and reference packages where they already are on the server.

The browser upload (dcc.Upload) carries every file through the page as base64 in memory;
it failed in Firefox above about 150 MB, so the 76 Guadiana COI samples never ran whole from
the interface. On a laboratory server the data are already on disk: the administrator lists
the folders the application may read (``PARAFISH_DATA_ROOTS``), the Samples page browses
them, and the samples point at the files in place, with no copy.

Every path the page asks for is resolved (symbolic links and ``..`` included) and must lie
inside one of those folders; anything else is refused. The page never sees paths outside
them, and nothing here writes, moves or deletes.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

ENV_VAR = "PARAFISH_DATA_ROOTS"
FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
MAX_ENTRIES = 2000


class OutsideDataRoots(PermissionError):
    """A path that does not lie inside the configured data folders."""


def data_roots(value: Optional[str] = None) -> List[Path]:
    """The folders the application may read, as resolved paths that exist.

    ``PARAFISH_DATA_ROOTS`` holds them separated by ``:`` (or ``;`` / ``,``); an entry
    may be ``Name=/path`` to show a name instead of the path.
    """
    text = os.environ.get(ENV_VAR, "") if value is None else value
    roots: List[Path] = []
    for item in text.replace(";", ":").replace(",", ":").split(":"):
        item = item.split("=", 1)[-1].strip()
        if not item:
            continue
        path = Path(item).expanduser()
        try:
            resolved = path.resolve(strict=True)
        except (OSError, RuntimeError):
            continue
        if resolved.is_dir() and resolved not in roots:
            roots.append(resolved)
    return roots


def root_labels(value: Optional[str] = None) -> dict:
    """``{resolved root: label}``; the label is the ``Name=`` given, or the path."""
    text = os.environ.get(ENV_VAR, "") if value is None else value
    labels = {}
    for item in text.replace(";", ":").replace(",", ":").split(":"):
        name, _, path = item.rpartition("=")
        path = path.strip()
        if not path:
            continue
        try:
            resolved = Path(path).expanduser().resolve(strict=True)
        except (OSError, RuntimeError):
            continue
        labels.setdefault(resolved, name.strip() or str(resolved))
    return labels


def resolve_within(path, roots: Optional[List[Path]] = None) -> Path:
    """``path`` resolved, if it exists and lies inside a data folder; :class:`OutsideDataRoots` otherwise."""
    roots = data_roots() if roots is None else roots
    if not roots:
        raise OutsideDataRoots(f"No data folders are configured ({ENV_VAR}).")
    try:
        resolved = Path(path).expanduser().resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        raise OutsideDataRoots(f"{path} does not exist.") from exc
    for root in roots:
        if resolved == root or root in resolved.parents:
            return resolved
    raise OutsideDataRoots(f"{path} is outside the data folders.")


def is_fastq(name: str) -> bool:
    return name.lower().endswith(FASTQ_SUFFIXES)


@dataclass
class Entry:
    name: str
    path: str
    is_dir: bool
    size: int = 0
    fastq_inside: int = 0  # directories: FASTQ files directly inside


def list_folder(path, roots: Optional[List[Path]] = None) -> List[Entry]:
    """Sub-folders and FASTQ files of a folder inside the data folders, folders first."""
    folder = resolve_within(path, roots)
    if not folder.is_dir():
        raise OutsideDataRoots(f"{path} is not a folder.")
    entries: List[Entry] = []
    roots = data_roots() if roots is None else roots
    for child in sorted(folder.iterdir(), key=lambda item: item.name.lower())[:MAX_ENTRIES]:
        if child.name.startswith("."):
            continue
        try:
            target = resolve_within(child, roots)  # a link leading out is not shown
        except OutsideDataRoots:
            continue
        if target.is_dir():
            try:
                inside = sum(1 for item in target.iterdir() if item.is_file() and is_fastq(item.name))
            except OSError:
                inside = 0
            entries.append(Entry(child.name, str(target), True, 0, inside))
        elif is_fastq(child.name):
            entries.append(Entry(child.name, str(child), False, target.stat().st_size))
    return entries


def fastq_files(path, roots: Optional[List[Path]] = None, recursive: bool = False) -> List[dict]:
    """``[{"filename", "path", "size"}]`` for the FASTQ files of a folder: the shape of an upload's files."""
    folder = resolve_within(path, roots)
    roots = data_roots() if roots is None else roots
    found = []
    candidates = folder.rglob("*") if recursive else folder.iterdir()
    for child in sorted(candidates):
        if not (child.is_file() and is_fastq(child.name)):
            continue
        try:
            resolve_within(child, roots)
        except OutsideDataRoots:
            continue
        found.append({"filename": child.name, "path": str(child), "size": child.stat().st_size, "in_place": True})
    return found


REFERENCE_SUFFIXES = (".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz")


def reference_files(roots: Optional[List[Path]] = None, max_depth: int = 4, limit: int = 500) -> List[dict]:
    """FASTA files under the data folders, a few levels deep: references to use in place."""
    roots = data_roots() if roots is None else roots
    found: List[dict] = []
    for root in roots:
        stack = [(root, 0)]
        while stack and len(found) < limit:
            folder, depth = stack.pop()
            try:
                children = sorted(folder.iterdir(), key=lambda item: item.name.lower())
            except OSError:
                continue
            for child in children:
                if child.name.startswith("."):
                    continue
                try:
                    target = resolve_within(child, roots)
                except OutsideDataRoots:
                    continue
                if target.is_dir() and depth < max_depth:
                    stack.append((target, depth + 1))
                elif target.is_file() and child.name.lower().endswith(REFERENCE_SUFFIXES):
                    found.append({"filename": child.name, "path": str(child), "size": target.stat().st_size})
    return sorted(found, key=lambda item: item["path"])[:limit]
