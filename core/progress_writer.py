"""Thread-safe pipeline progress writer, and the heartbeat that says a run is alive.

Plan 3.1: a run may now be written by one process (the run's own, started by the worker
or from the command line) and read by another (the interface). So every write replaces
the file atomically (a temporary file renamed over it): a reader never sees half a JSON.
And whether a run is alive is no longer "does this process own a thread for it" but
"has its process written a heartbeat lately": the run's process writes its PID, host and
the time every HEARTBEAT_SECONDS, and any reader can tell a live run from a dead one.
"""

from __future__ import annotations

import json
import os
import socket
import threading
import time
from pathlib import Path
from typing import Optional

_lock = threading.Lock()

HEARTBEAT_SECONDS = 10
# A heartbeat older than this means the run's process is gone (killed, machine restarted).
HEARTBEAT_STALE_SECONDS = 60


def _atomic_write(path: Path, text: str) -> None:
	path.parent.mkdir(parents=True, exist_ok=True)
	temporary = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
	temporary.write_text(text, encoding="utf-8")
	os.replace(temporary, path)


def _read(path: Path) -> dict:
	try:
		return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
	except Exception:
		return {}


def write_progress_state(progress_path: Path, state: dict) -> None:
	"""Replace the whole file (the start of a run)."""
	with _lock:
		_atomic_write(progress_path, json.dumps(state))


def write_progress(progress_path: Path, update: dict) -> None:
	with _lock:
		existing = _read(progress_path)
		for key, value in update.items():
			if key == "stages" and isinstance(value, dict) and isinstance(existing.get(key), dict):
				merged = dict(existing.get(key) or {})
				merged.update(value)
				existing[key] = merged
			elif key == "log_lines" and isinstance(value, list) and isinstance(existing.get(key), list):
				existing[key] = list(existing.get(key) or []) + value
			else:
				existing[key] = value
		_atomic_write(progress_path, json.dumps(existing))


def append_log(progress_path: Path, entry: dict) -> None:
	with _lock:
		existing = _read(progress_path)
		lines = existing.get("log_lines") or []
		lines.append(entry)
		existing["log_lines"] = lines
		_atomic_write(progress_path, json.dumps(existing))


def read_progress(progress_path: Path) -> dict:
	with _lock:
		return _read(progress_path)


# ── heartbeat (plan 3.1) ──────────────────────────────────────────────────────


def beat(progress_path: Path) -> None:
	write_progress(progress_path, {"heartbeat": {"pid": os.getpid(), "host": socket.gethostname(), "at": time.time()}})


def start_heartbeat(progress_path: Path, interval: float = HEARTBEAT_SECONDS) -> threading.Event:
	"""Beat now and every ``interval`` seconds until the returned event is set."""
	stop = threading.Event()
	beat(progress_path)

	def _loop():
		while not stop.wait(interval):
			try:
				beat(progress_path)
			except Exception:
				pass

	threading.Thread(target=_loop, name="parafish-heartbeat", daemon=True).start()
	return stop


def _pid_alive(pid: int) -> bool:
	try:
		os.kill(pid, 0)
	except ProcessLookupError:
		return False
	except PermissionError:
		return True
	except OSError:
		return False
	return True


def heartbeat_alive(state: dict, now: Optional[float] = None, stale: float = HEARTBEAT_STALE_SECONDS) -> bool:
	"""True if the run's process beat recently and, on this machine, still exists."""
	if not state or state.get("done"):
		return False
	heart = state.get("heartbeat") or {}
	try:
		age = (now or time.time()) - float(heart.get("at"))
	except (TypeError, ValueError):
		return False
	if age > stale:
		return False
	if heart.get("host") == socket.gethostname() and heart.get("pid"):
		return _pid_alive(int(heart["pid"]))
	return True
