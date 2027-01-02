"""Server-side persistence for projects and their samples.

Projects live in the browser store (localStorage) for responsiveness, but that
is per-browser and lost on a different machine or after clearing site data. This
module mirrors each project (metadata + its sample store) to
``projects/<id>/project.json`` so previously created projects can be listed and
reopened from any session, with their uploaded samples restored.
"""

from __future__ import annotations

import os

import json
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional


def _projects_root() -> Path:
    # Plan 3.1: on a server the interface and the worker are two containers; projects (and
    # the custom references uploaded into them) must be one folder both see and that
    # survives a rebuild: PARAFISH_PROJECTS_DIR (docker-compose sets it under the runs).
    root = Path(os.environ.get("PARAFISH_PROJECTS_DIR") or "projects")
    root.mkdir(parents=True, exist_ok=True)
    return root


def projects_root() -> Path:
    return _projects_root().resolve()


def _project_dir(project_id) -> Optional[Path]:
    """The project's folder, or ``None`` when the id is not one plain folder name.

    The id comes back from the browser (plan 4.4): ``..`` or a path in it would write,
    read or delete outside the projects, and an empty one is the projects folder itself.
    """
    from core.path_guard import path_component

    text = str(project_id or "")
    if not text or text.startswith(".") or path_component(text, "") != text:
        return None
    return _projects_root() / text


def _now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def save_project_bundle(project_id: str, project: dict, samples: Optional[dict] = None) -> bool:
    """Persist a project's metadata and sample store to disk."""
    try:
        project_dir = _project_dir(project_id)
        if project_dir is None:
            return False
        project_dir.mkdir(parents=True, exist_ok=True)
        payload = {"project": project or {}, "samples": samples or {}, "saved_at": _now()}
        # Whole or not at all: it is written at every edit, and another browser may be reading it.
        from core.progress_writer import _atomic_write

        _atomic_write(project_dir / "project.json", json.dumps(payload, default=str))
        return True
    except Exception:
        return False


def load_all_projects() -> dict:
    """Return ``{project_id: project_metadata}`` for every persisted project."""
    projects: dict = {}
    root = _projects_root()
    if not root.exists():
        return projects
    for entry in sorted(root.iterdir()):
        manifest = entry / "project.json"
        if not (entry.is_dir() and manifest.exists()):
            continue
        try:
            payload = json.loads(manifest.read_text(encoding="utf-8"))
        except Exception:
            continue
        project = payload.get("project") or {}
        project_id = project.get("id") or entry.name
        project.setdefault("id", project_id)
        projects[project_id] = project
    return projects


def load_project_bundle(project_id: str) -> tuple[Optional[dict], Optional[dict]]:
    """Return ``(project_metadata, sample_store)`` for a persisted project."""
    project_dir = _project_dir(project_id)
    if project_dir is None or not (project_dir / "project.json").exists():
        return None, None
    manifest = project_dir / "project.json"
    try:
        payload = json.loads(manifest.read_text(encoding="utf-8"))
    except Exception:
        return None, None
    return payload.get("project") or {}, payload.get("samples") or {}


def delete_project(project_id: str) -> bool:
    project_dir = _project_dir(project_id)
    if project_dir is None or not project_dir.exists():
        return False
    try:
        shutil.rmtree(project_dir)
        return True
    except Exception:
        return False
