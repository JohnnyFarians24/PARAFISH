"""Plan 4.4: names and paths that come from the browser are checked before anything uses them.

Dash keeps the page's state (the samples, the run's folder, the tables each stage wrote) in
the browser, and the browser sends it back with every action. So a path in it is input like
any other: a request made by hand could name any file of the server, and some fifty places
would open it. Those places are not the right ones to check, since the next one added would
forget to. The check is here, once, on the request itself, before any callback sees it.

**What the page may point at:** the runs, the projects, the data folders the administrator
listed (``PARAFISH_DATA_ROOTS``) and the configured references. Links are followed first, so
a link leading out of a folder counts as outside it.

**What happens to anything else:** the value is replaced by a path that cannot exist nor be
created (below ``/dev/null``, which is not a folder), and the original goes to the server's
log. The request is not refused as a whole, because a browser also remembers old projects:
one sample whose folder is no longer configured must show as a missing file, not break
every page.

Programs run on the server itself (``scripts/run_pipeline.py``) are not affected: whoever
runs them already has the files.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Iterable, List, Optional

logger = logging.getLogger("parafish.security")

REFUSED_ROOT = "/dev/null/outside-the-parafish-folders"

# Folders the application writes to: inside the runs folder, whether they exist yet or not.
_WRITTEN_KEYS = frozenset({"output_dir", "run_root"})
# Properties that hold addresses of pages or the bytes of an upload, not paths of files.
_NOT_PATHS = frozenset({"pathname", "href", "search", "hash", "contents"})
_FASTQ = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
_MAX_PATH = 4096
_MAX_NAME_BYTES = 200  # the tools append to it ("_R1_trimmed.fastq.gz", ".part"); the limit is 255

_reported: set = set()


class NameRefused(ValueError):
    """An uploaded file whose name cannot be used on the server."""


# ── names of uploaded files ──────────────────────────────────────────────

def upload_name(filename) -> str:
    """The last component of an uploaded file's name, or :class:`NameRefused`.

    Folders in the name are dropped, Windows ones included. Refused: an empty or hidden
    name, one starting with ``-`` (a program would read it as an option), control
    characters, and a name too long for what the tools append to it.
    """
    name = str(filename or "").replace("\\", "/").rsplit("/", 1)[-1]
    if not name.strip() or name.startswith("."):
        raise NameRefused(f"The file name {name!r} is empty or hidden.")
    if name.startswith("-"):
        raise NameRefused(f"The file name {name!r} starts with '-': rename the file.")
    if any(ord(char) < 32 or ord(char) == 127 for char in name):
        raise NameRefused(f"The file name {name!r} has control characters: rename the file.")
    if len(name.encode("utf-8", errors="surrogatepass")) > _MAX_NAME_BYTES:
        raise NameRefused(f"The file name {name[:40]!r}... is too long (over {_MAX_NAME_BYTES} bytes): rename the file.")
    return name


def path_component(value, fallback: str = "sample") -> str:
    """``value`` as ONE folder name: separators and control characters become ``_``."""
    text = "".join("_" if char in "/\\" or ord(char) < 32 else char for char in str(value or ""))
    return fallback if text.strip() in ("", ".", "..") else text


# ── paths ────────────────────────────────────────────────────────────────

def _resolved(path) -> Optional[Path]:
    try:
        return Path(path).resolve()
    except (OSError, RuntimeError, ValueError):  # ValueError: a null byte
        return None


def is_inside(path, roots: Iterable[Path]) -> bool:
    """Whether ``path``, links followed, is one of ``roots`` or lies inside one."""
    resolved = _resolved(path)
    return resolved is not None and any(resolved == root or root in resolved.parents for root in roots)


def run_roots() -> List[Path]:
    """Where runs are written: ``RUNS_DIR``, or ``runs`` here when it cannot be created."""
    from core.config import get_runs_dir

    return [root for root in (_resolved(get_runs_dir()), _resolved(Path.cwd() / "runs")) if root]


def allowed_roots() -> List[Path]:
    """Every folder (and reference file) the page may point at."""
    from core.config import get_db_paths
    from core.data_roots import data_roots
    from core.project_store import projects_root

    roots = [*run_roots(), projects_root(), *data_roots()]
    for value in vars(get_db_paths()).values():
        for item in value if isinstance(value, (tuple, list)) else (value,):
            resolved = _resolved(item) if item else None
            if resolved is not None and resolved.exists():
                roots.append(resolved)
    return roots


def is_refused(value) -> bool:
    return isinstance(value, str) and value.startswith(REFUSED_ROOT)


def _refuse(value: str) -> str:
    if value not in _reported and len(_reported) < 1000:  # a remembered path returns with every action
        _reported.add(value)
        logger.warning("a path sent by the page is outside the folders PARAFISH may use, and was not used: %r", value[:300])
    name = path_component(value.replace("\\", "/").rstrip("/").rsplit("/", 1)[-1], "path")
    return f"{REFUSED_ROOT}/{name}"


class _Checker:
    """The folders are read once per request, not once per value."""

    def __init__(self):
        self.roots = allowed_roots()
        self.run_roots = run_roots()
        try:
            self.here = set(os.listdir("."))
        except OSError:
            self.here = set()

    def text(self, value: str, key=None) -> str:
        path = value.strip()  # as the callbacks do before using it
        if not path or is_refused(path):
            return value
        if key in _WRITTEN_KEYS:
            inside = is_inside(path, self.run_roots) and _resolved(path) not in self.run_roots
            return value if inside else _refuse(path)
        if len(path) > _MAX_PATH or "\n" in path or path == "/":
            return value
        if path == "~" or path.startswith("~/"):
            path = os.path.expanduser(path)
        parts = path.replace("\\", "/").split("/")
        if len(parts) > 1 and ".." in parts:
            return value if is_inside(path, self.roots) else _refuse(path)
        if not path.startswith("/"):
            # Relative to the folder the program runs in, i.e. its own files (.env among them).
            # Most values are plain text: only one naming something that is there is a path.
            if parts[0] not in self.here:
                return value
            if len(parts) == 1 and (path.lower().endswith(_FASTQ) or not os.path.isfile(path)):
                return value
        # What does not exist is left as it is: it opens nothing, and it may be a message.
        if not os.path.lexists(path) or is_inside(path, self.roots):
            return value
        return _refuse(path)

    def value(self, value, key=None):
        if isinstance(value, str):
            return self.text(value, key)
        items = value.items() if isinstance(value, dict) else enumerate(value) if isinstance(value, list) else ()
        for name, item in items:
            checked = self.value(item, name if isinstance(name, str) else key)
            if checked is not item:
                value[name] = checked
        return value


def check_callback_body(body: dict) -> dict:
    """Check, in place, every value a Dash callback request carries (its inputs and state)."""
    checker = _Checker()

    def check(items) -> None:
        for item in items if isinstance(items, list) else ():
            if isinstance(item, list):  # pattern-matching ids arrive as a list per input
                check(item)
            elif isinstance(item, dict) and "value" in item and item.get("property") not in _NOT_PATHS:
                item["value"] = checker.value(item["value"])

    check(body.get("inputs"))
    check(body.get("state"))
    return body


def install(server) -> None:
    """Check every callback request of the Flask ``server`` before Dash reads it."""
    from flask import request

    @server.before_request
    def _check_paths_from_the_page():
        if request.method == "POST" and request.path.endswith("/_dash-update-component"):
            # Flask keeps the parsed body, and Dash is given this same object.
            body = request.get_json(silent=True)
            if isinstance(body, dict):
                check_callback_body(body)
        return None


# ── downloads ────────────────────────────────────────────────────────────

def run_folder_of(path) -> Optional[Path]:
    """The run a file belongs to (the folder above it with a progress.json), or ``None``.

    Beside the runs, the runs folder holds the queue, the projects and the uploads still
    arriving; none of them is a result to download.
    """
    resolved = _resolved(path)
    if resolved is None:
        return None
    for root in run_roots():
        if root not in resolved.parents:
            continue
        for folder in resolved.parents:
            if folder == root:
                break
            if (folder / "progress.json").is_file():
                return folder
    return None


def only_inside_run(value, run_dir):
    """``value`` (a run's recorded outputs) without the paths of files outside ``run_dir``.

    A link inside the run to reads used in place (plan 3.5) stays: the folder it leads to is
    one the application may read.
    """
    run_dir = Path(os.path.abspath(run_dir))
    resolved_run = run_dir.resolve()
    roots = [resolved_run, *allowed_roots()]

    def keep(item):
        if isinstance(item, dict):
            return {key: keep(inner) for key, inner in item.items()}
        if isinstance(item, list):
            return [keep(inner) for inner in item]
        if not isinstance(item, str) or not item or len(item) > _MAX_PATH or "\n" in item or "\0" in item:
            return item
        if not os.path.lexists(item):
            return item
        path = Path(os.path.abspath(item))
        in_run = any(folder in path.parents for folder in (run_dir, resolved_run))
        return item if in_run and is_inside(path, roots) else None

    return keep(value)
