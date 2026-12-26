"""Plan 3.1: the queue of runs, in SQLite, beside the runs.

The pipeline used to run in a thread of the web process: one run at a time, a crash or a
restart of the interface killed it, and a run started from the command line looked
interrupted because the interface thought it owned every run. Now the interface only
*asks* for a run: it writes the run's request (the three stores it was built from) into
the run folder and a row into this queue. A separate process, the worker
(``python -m core.worker``), takes requests from the queue and starts each run in a
process of its own (``python -m core.run_job``), up to ``PARAFISH_MAX_RUNS`` at once.

The queue is a file, not a service: a laboratory has nothing extra to keep running
(Redis, Celery). SQLite's own locking makes taking a request atomic, so two workers, or
a worker and the interface, never start the same run twice. Whether a run is alive is
read from its heartbeat (core/progress_writer.py), not from this table.
"""

from __future__ import annotations

import json
import os
import sqlite3
import time
from contextlib import closing
from pathlib import Path
from typing import Optional

QUEUED, RUNNING, DONE, FAILED, CANCELLED, INTERRUPTED = "queued", "running", "done", "failed", "cancelled", "interrupted"
FINISHED = frozenset({DONE, FAILED, CANCELLED, INTERRUPTED})
REQUEST_FILE = "run_request.json"

_SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    run_id TEXT PRIMARY KEY,
    output_dir TEXT NOT NULL,
    state TEXT NOT NULL,
    submitted_at REAL NOT NULL,
    started_at REAL,
    finished_at REAL,
    pid INTEGER,
    cancel_requested INTEGER NOT NULL DEFAULT 0,
    exit_code INTEGER
)
"""


def run_mode() -> str:
    """``queue`` when a worker runs the pipeline (servers), ``inprocess`` otherwise (one person, one machine)."""
    value = os.environ.get("PARAFISH_RUN_MODE", "inprocess").strip().lower()
    return "queue" if value == "queue" else "inprocess"


def max_runs() -> int:
    try:
        return max(1, int(os.environ.get("PARAFISH_MAX_RUNS", "1")))
    except ValueError:
        return 1


def queue_path(runs_root=None) -> Path:
    from core.config import get_runs_dir

    root = Path(runs_root) if runs_root else Path(get_runs_dir())
    root.mkdir(parents=True, exist_ok=True)
    return root / "queue.sqlite"


def _connect(path=None) -> sqlite3.Connection:
    connection = sqlite3.connect(str(path or queue_path()), timeout=30, isolation_level=None)
    connection.row_factory = sqlite3.Row
    connection.execute("PRAGMA journal_mode=WAL")
    connection.execute(_SCHEMA)
    return connection


def write_request(output_dir, request: dict) -> None:
    """What the page asked for, kept in the run's folder: core.run_job starts the run from it."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / REQUEST_FILE).write_text(json.dumps(request, default=str), encoding="utf-8")


def submit(run_id: str, output_dir, request: dict, path=None) -> None:
    """Write the run's request into its folder and queue it."""
    from core.progress_writer import write_progress_state

    output_dir = Path(output_dir)
    write_request(output_dir, request)
    write_progress_state(
        output_dir / "progress.json",
        {"run_id": run_id, "overall": QUEUED, "queued_at": time.time(), "stages": {}, "log_lines": []},
    )
    with closing(_connect(path)) as connection:
        connection.execute(
            "INSERT OR REPLACE INTO runs (run_id, output_dir, state, submitted_at) VALUES (?, ?, ?, ?)",
            (run_id, str(output_dir), QUEUED, time.time()),
        )


def claim_next(limit: int, path=None) -> Optional[sqlite3.Row]:
    """The oldest queued run, marked running, if fewer than ``limit`` runs are running."""
    with closing(_connect(path)) as connection:
        connection.execute("BEGIN IMMEDIATE")
        try:
            running = connection.execute("SELECT COUNT(*) FROM runs WHERE state = ?", (RUNNING,)).fetchone()[0]
            row = None
            if running < limit:
                row = connection.execute(
                    "SELECT * FROM runs WHERE state = ? AND cancel_requested = 0 ORDER BY submitted_at LIMIT 1", (QUEUED,)
                ).fetchone()
                if row is not None:
                    connection.execute("UPDATE runs SET state = ?, started_at = ? WHERE run_id = ?", (RUNNING, time.time(), row["run_id"]))
            connection.execute("COMMIT")
            return row
        except Exception:
            connection.execute("ROLLBACK")
            raise


def set_pid(run_id: str, pid: int, path=None) -> None:
    with closing(_connect(path)) as connection:
        connection.execute("UPDATE runs SET pid = ? WHERE run_id = ?", (pid, run_id))


def finish(run_id: str, state: str, exit_code: Optional[int] = None, path=None) -> None:
    with closing(_connect(path)) as connection:
        connection.execute(
            "UPDATE runs SET state = ?, finished_at = ?, exit_code = ? WHERE run_id = ?", (state, time.time(), exit_code, run_id)
        )


def request_cancel(run_id: str, path=None) -> bool:
    """Ask for a run to stop. A queued run is cancelled at once; a running one by the worker."""
    with closing(_connect(path)) as connection:
        row = connection.execute("SELECT state, output_dir FROM runs WHERE run_id = ?", (run_id,)).fetchone()
        if row is None or row["state"] in FINISHED:
            return False
        connection.execute("UPDATE runs SET cancel_requested = 1 WHERE run_id = ?", (run_id,))
        if row["state"] == QUEUED:
            connection.execute("UPDATE runs SET state = ?, finished_at = ? WHERE run_id = ?", (CANCELLED, time.time(), run_id))
    if row["state"] == QUEUED:
        mark_cancelled(Path(row["output_dir"]) / "progress.json")
    return True


def mark_cancelled(progress_path: Path) -> None:
    """The run's own record says cancelled; stages that were running say so too."""
    from core.progress_writer import read_progress, write_progress

    state = read_progress(progress_path)
    stages = {name: ("cancelled" if status in ("running", "pending") else status) for name, status in (state.get("stages") or {}).items()}
    write_progress(progress_path, {"done": True, "overall": CANCELLED, "cancelled": True, "stages": stages})


def get(run_id: str, path=None) -> Optional[dict]:
    with closing(_connect(path)) as connection:
        row = connection.execute("SELECT * FROM runs WHERE run_id = ?", (run_id,)).fetchone()
    return dict(row) if row else None


def runs(path=None, states=None) -> list[dict]:
    with closing(_connect(path)) as connection:
        if states:
            marks = ",".join("?" for _ in states)
            rows = connection.execute(f"SELECT * FROM runs WHERE state IN ({marks}) ORDER BY submitted_at", tuple(states)).fetchall()
        else:
            rows = connection.execute("SELECT * FROM runs ORDER BY submitted_at").fetchall()
    return [dict(row) for row in rows]


def position(run_id: str, path=None) -> Optional[int]:
    """1 for the next queued run, 2 for the one after it...; None if not queued."""
    queued = [row["run_id"] for row in runs(path, states=[QUEUED])]
    return queued.index(run_id) + 1 if run_id in queued else None
