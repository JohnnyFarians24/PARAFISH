"""Plan 3.8: one ZIP with what is needed to understand a failed run, and no data.

Whoever maintains PARAFISH has to reproduce a problem without being sent the reads, which
may be unpublished. The package holds the run's record and log, the tools' logs, the
settings, the versions and the machine's resources. It never holds reads, sequences,
tables of results, sample metadata (only the names of its columns) or passwords.

**Files are chosen by what they are, not by what they are not:** only logs and the two small
status files go in. What goes in is then cleaned as text, since a log can hold what no file
name announces (MAFFT writes the alignment in its own).
"""

from __future__ import annotations

import io
import json
import os
import platform
import re
import sys
import zipfile
from pathlib import Path
from typing import Iterable, List, Optional

_LOG_NAMES = ("*.log", "trimlog.txt", "source_status.csv")
MAX_LOG_BYTES = 200_000  # of each log: the start (the command) and the end (the error)
MAX_TOTAL_BYTES = 50_000_000
_HEAD_BYTES = 50_000

_SECRET_NAME = re.compile(r"PASSWORD|PASSWD|SECRET|TOKEN|API_?KEY|USERNAME|EMAIL|CREDENTIAL", re.IGNORECASE)
_SETTINGS = re.compile(
    r"^(?:DB_|PARAFISH_|ENABLE_|NCBI_|BLAST|BOLD|DADA2_|TRIMMOMATIC_|MAKEBLASTDB_|RUNS_DIR$|KEEP_INTERMEDIATES$|MIN_UNIQUE_SIZE$)|_(?:PATH|TIMEOUT_SEC)$"
)
# Longer than any primer; alignments have gaps in the middle.
_SEQUENCE = re.compile(r"(?<![A-Za-z])[ACGTUNRYSWKMBDHVacgtunryswkmbdhv][ACGTUNRYSWKMBDHVacgtunryswkmbdhv.\-]{40,}(?![A-Za-z])")
_SEQUENCE_LINE = re.compile(r"^[ACGTUNRYSWKMBDHVacgtunryswkmbdhv.\-*]+$")

README = """PARAFISH support package

This file helps whoever maintains PARAFISH to find out why a run failed.

  FAILURES.txt        what failed, the probable cause and what to do
  run_state.json      the run's record: stages, parameters, versions, log
  run_request.json    the settings and the list of samples, to start the same run again
  PROVENANCE.txt      versions, parameters and reference checksums, as in the results ZIP
  system.json         memory, disk, program versions and the PARAFISH settings
  logs/               the log of each program, in the folders of the run

Not included: reads, sequences, tables of results, the values of the sample metadata,
passwords and e-mail addresses. It does have the names of the samples, of their files and of
the folders, and the host species: look inside before you send it if those are confidential.

To reproduce the run with reads of the same names: put run_request.json in an empty folder,
correct the paths of the reads in it, and run
  python -m core.run_job <that folder>
"""


def _secrets() -> List[str]:
    values = [value for name, value in os.environ.items() if _SECRET_NAME.search(name) and len(value) >= 4]
    return sorted(values, key=len, reverse=True)


def clean_text(text: str, secrets: Optional[Iterable[str]] = None) -> str:
    """``text`` without sequences, passwords or the name of the user's own folder."""
    for secret in _secrets() if secrets is None else secrets:
        text = text.replace(secret, "[hidden]")
    home = str(Path.home())
    if len(home) > 1:
        text = re.sub(re.escape(home) + r"(?![\w.-])", "~", text)
    lines, in_fasta = [], False
    for line in text.split("\n"):
        stripped = line.strip()
        if in_fasta and stripped and _SEQUENCE_LINE.match(stripped):
            continue
        in_fasta = stripped.startswith(">")
        lines.append(line)
        if in_fasta:
            lines.append("[sequence removed]")
    return _SEQUENCE.sub("[sequence removed]", "\n".join(lines))


def _groups(value) -> set:
    """Every group name in a record: a group is a value of a metadata column (a site, a season)."""
    if isinstance(value, dict):
        found = {value["group"]} if isinstance(value.get("group"), str) and value["group"] else set()
        return found.union(*[_groups(inner) for inner in value.values()])
    if isinstance(value, list):
        return set().union(*[_groups(inner) for inner in value])
    return set()


def _clean_metadata(value, groups: dict):
    """The same record without the values of the sample metadata: the columns keep their names
    and the groups become "group 1", "group 2"..., so which samples go together is still seen."""
    if isinstance(value, dict):
        cleaned = {}
        for key, inner in value.items():
            if key == "metadata" and isinstance(inner, dict):
                cleaned[key] = {name: "" for name in inner}
            elif key == "group" and isinstance(inner, str):
                cleaned[key] = groups.get(inner, inner)
            else:
                cleaned[key] = _clean_metadata(inner, groups)
        return cleaned
    if isinstance(value, list):
        return [_clean_metadata(inner, groups) for inner in value]
    return value


def _clean_json(value, groups: Optional[dict] = None) -> str:
    # indent: one value per line, so that clean_text works on each by itself.
    return clean_text(json.dumps(_clean_metadata(value, groups or {}), indent=1, ensure_ascii=False, default=str))


def _reads(record: dict) -> dict:
    found = {}
    for key in ("r1_path", "r2_path"):
        path = record.get(key)
        if path:
            try:
                found[key] = {"name": Path(path).name, "bytes": Path(path).stat().st_size}
            except OSError:
                found[key] = {"name": Path(path).name, "bytes": None}  # not there any more
    return found


def clean_request(request: Optional[dict]) -> dict:
    """The request that starts the run (``run_request.json``), for this run only.

    The page's project store holds every project of that browser: only the active one is
    kept, without its notes.
    """
    request = dict(request or {})
    project_data = request.get("project_data") or {}
    active = project_data.get("active_id")
    project = (project_data.get("projects") or {}).get(active) or {}
    kept = {key: project[key] for key in ("id", "name", "project_name", "mode") if key in project}
    samples_data = request.get("samples_data") or {}
    samples = [sample for sample in samples_data.get("samples") or [] if isinstance(sample, dict)]
    return {
        "run_id": request.get("run_id"),
        "project_data": {"active_id": active, "projects": {active: kept} if active else {}},
        "samples_data": {"samples": samples},
        "run_config_data": request.get("run_config_data") or {},
        "reads": {str(sample.get("internal_id")): _reads(sample) for sample in samples},
    }


def _shortened(path: Path) -> str:
    size = path.stat().st_size
    with path.open("rb") as handle:
        if size <= MAX_LOG_BYTES:
            return handle.read().decode("utf-8", errors="replace")
        head = handle.read(_HEAD_BYTES)
        handle.seek(size - (MAX_LOG_BYTES - _HEAD_BYTES))
        tail = handle.read()
    # Whole lines only: half a sequence could be short enough to pass for a word.
    head, tail = head.rpartition(b"\n")[0], tail.partition(b"\n")[2]
    return head.decode("utf-8", errors="replace") + f"\n\n[... {size} bytes in all, the middle left out ...]\n\n" + tail.decode("utf-8", errors="replace")


def _logs(run_dir: Path) -> List[Path]:
    """The logs of the run, the most recent first: if they do not all fit, those stay."""
    root = run_dir.resolve()
    found = {path for pattern in _LOG_NAMES for path in run_dir.rglob(pattern) if path.is_file() and not path.is_symlink()}
    inside = [path for path in found if root in path.resolve().parents]
    return sorted(inside, key=lambda path: (-path.stat().st_mtime, str(path)))


def system_info(run_dir: Path, tool_versions=None) -> dict:
    from core.config import get_db_paths
    from core.export import git_commit, git_tree_state, image_reference
    from core.preflight import available_memory_bytes, total_memory_bytes
    from core.run_queue import run_mode

    def described(value):
        if isinstance(value, (list, tuple)):
            return [described(item) for item in value]
        path = Path(str(value))
        return {"path": str(path), "exists": path.exists(), "bytes": path.stat().st_size if path.is_file() else None}

    disk = os.statvfs(run_dir)
    return {
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "processors": os.cpu_count(),
        "memory_total_bytes": total_memory_bytes(),
        "memory_available_bytes": available_memory_bytes(),
        "runs_disk_free_bytes": disk.f_bavail * disk.f_frsize,
        "parafish_commit": git_commit(),
        "parafish_image": image_reference(),
        "parafish_tree": git_tree_state(),
        "run_mode": run_mode(),
        "tool_versions_now": {str(tool): str(version) for tool, version in tool_versions or []},
        "references": {name: described(value) for name, value in vars(get_db_paths()).items() if value},
        "settings": {
            name: ("[hidden]" if _SECRET_NAME.search(name) else value) for name, value in sorted(os.environ.items()) if _SETTINGS.search(name)
        },
    }


def build_support_package(run_dir, request: Optional[dict] = None, tool_versions=None) -> io.BytesIO:
    """The package of one run. ``request`` is used when the run kept no ``run_request.json``."""
    from core.export import render_provenance
    from core.failures import as_text, run_failures
    from core.run_queue import REQUEST_FILE
    from core.run_registry import load_run_state

    run_dir = Path(run_dir)
    state = load_run_state(run_dir)
    try:
        request = json.loads((run_dir / REQUEST_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        pass
    beat = state.get("heartbeat")
    if isinstance(beat, dict):
        state["heartbeat"] = {key: value for key, value in beat.items() if key != "host"}

    request = clean_request(request)
    groups = {name: f"group {index}" for index, name in enumerate(sorted(_groups(request) | _groups(state)), start=1)}

    def attempt(make) -> str:
        # The package is asked for when something is already wrong: one part that cannot be
        # made must not cost the others.
        try:
            return make()
        except Exception as exc:
            return f"This part could not be made: {type(exc).__name__}: {clean_text(str(exc))}\n"

    parts = {
        "README.txt": lambda: README,
        "FAILURES.txt": lambda: clean_text(as_text(run_failures(state, run_dir))) + "\n",
        "run_state.json": lambda: _clean_json(state, groups),
        "run_request.json": lambda: _clean_json(request, groups),
        "PROVENANCE.txt": lambda: clean_text(render_provenance(state.get("run_config") or {}, tool_versions)),
        "system.json": lambda: _clean_json(system_info(run_dir, tool_versions)),
    }
    name = f"parafish_support_{run_dir.name}"
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for part, make in parts.items():
            archive.writestr(f"{name}/{part}", attempt(make))
        written, left_out = 0, []
        for path in _logs(run_dir):
            inside = path.relative_to(run_dir)
            if written >= MAX_TOTAL_BYTES:
                left_out.append(str(inside))
                continue
            text = attempt(lambda path=path: clean_text(_shortened(path)))
            written += len(text)
            archive.writestr(f"{name}/logs/{inside}", text)
        if left_out:
            archive.writestr(f"{name}/logs/LEFT_OUT.txt", "Not included, the package was too large:\n" + "\n".join(sorted(left_out)) + "\n")
    buffer.seek(0)
    return buffer
