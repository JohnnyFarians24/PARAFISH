"""Plan 3.6: what NCBI and BOLD already answered is kept, and only one run asks at a time.

The remote BOLD took almost 26 hours for 4,767 OTUs and failed when several runs asked at once;
GenBank failed once by time limit (thesis 5.4.1, 5.4.2). Either way every answer already given
was lost. Each answer is now saved as it arrives, by sequence, source and search settings, in
``remote_answers.sqlite`` beside the runs. A search first takes what is there and asks only for
the rest, so a run that failed half-way goes on from that point, in the same run or in another.

**An answer has a date.** The databases grow, so one older than ``PARAFISH_REMOTE_CACHE_DAYS`` (30
by default, 0 to keep nothing) is asked again, and so is every one when the run says so
("Ask NCBI and BOLD again", Setup). How many answers were kept ones, and from when, is written
with the results.

This only saves work: if the file cannot be read or written, everything is asked as before.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import sqlite3
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Dict, Iterable, Optional, Tuple

DEFAULT_DAYS = 30.0
_SCHEMA = """
CREATE TABLE IF NOT EXISTS answers (
    source TEXT NOT NULL, settings TEXT NOT NULL, sequence TEXT NOT NULL, answered_at REAL NOT NULL, answer TEXT NOT NULL,
    PRIMARY KEY (source, settings, sequence)
)
"""


def days_kept() -> float:
    try:
        return max(0.0, float(os.environ.get("PARAFISH_REMOTE_CACHE_DAYS", "").strip() or DEFAULT_DAYS))
    except ValueError:
        return DEFAULT_DAYS


def _folder() -> Path:
    from core.config import get_runs_dir

    return get_runs_dir()


def _digest(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def day(moment: float) -> str:
    return datetime.fromtimestamp(moment, tz=timezone.utc).strftime("%Y-%m-%d")


class Answers:
    """The kept answers of one source with one set of search settings. Never raises."""

    def __init__(self, source: str, settings: dict, since: Optional[float] = None, path: Optional[Path] = None):
        """``since``: nothing answered before this moment (seconds) is taken."""
        self.source, self.settings = source, _digest(json.dumps(settings, sort_keys=True, default=str))
        days = days_kept()
        self.path = Path(path) if path else _folder() / "remote_answers.sqlite"
        self.enabled = days > 0
        self.since = max(since or 0.0, time.time() - days * 86400)
        self.problem = ""

    @contextlib.contextmanager
    def _database(self):
        connection = sqlite3.connect(self.path, timeout=60)
        try:
            connection.execute(_SCHEMA)
            yield connection
            connection.commit()
        finally:
            connection.close()

    def get(self, sequences: Iterable[str]) -> Dict[str, Tuple[object, float]]:
        """``{sequence: (answer, moment)}`` for the ones already answered."""
        found: Dict[str, Tuple[object, float]] = {}
        if not self.enabled or not self.path.is_file():
            return found
        wanted = {_digest(sequence.upper()): sequence for sequence in sequences}
        try:
            with self._database() as connection:
                names = list(wanted)
                for start in range(0, len(names), 500):
                    chunk = names[start : start + 500]
                    rows = connection.execute(
                        f"SELECT sequence, answer, answered_at FROM answers WHERE source = ? AND settings = ? AND answered_at >= ? AND sequence IN ({','.join('?' * len(chunk))})",
                        (self.source, self.settings, self.since, *chunk),
                    )
                    for name, answer, moment in rows:
                        found[wanted[name]] = (json.loads(answer), moment)
        except (sqlite3.Error, OSError, ValueError) as exc:
            self.problem = f"the kept answers could not be read ({exc})"
            return {}
        return found

    def put(self, answers: Dict[str, object], moment: Optional[float] = None) -> None:
        if not self.enabled or not answers:
            return
        moment = time.time() if moment is None else moment
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            with self._database() as connection:
                connection.executemany(
                    "INSERT OR REPLACE INTO answers (source, settings, sequence, answered_at, answer) VALUES (?, ?, ?, ?, ?)",
                    [(self.source, self.settings, _digest(sequence.upper()), moment, json.dumps(answer)) for sequence, answer in answers.items()],
                )
        except (sqlite3.Error, OSError, TypeError) as exc:
            self.problem = f"the answers could not be kept ({exc})"


def summary(kept: Dict[str, Tuple[object, float]], asked: int) -> dict:
    """What a result says about where its answers came from."""
    moments = [moment for _, moment in kept.values()]
    return {
        "answers_asked": asked, "answers_kept": len(kept),
        **({"kept_from": day(min(moments)), "kept_to": day(max(moments))} if moments else {}),
    }


def in_words(info: dict) -> str:
    """``""`` when everything was asked now."""
    if not info.get("answers_kept"):
        return ""
    first, last = info.get("kept_from"), info.get("kept_to")
    return f"{info['answers_kept']} answers kept from {first if first == last else f'{first} to {last}'}, {info.get('answers_asked', 0)} asked now"


@contextlib.contextmanager
def turn(name: str, say: Callable[[str], None] = lambda _line: None):
    """One search of this service at a time, among all the runs of this installation.

    The lock belongs to the process: a run that is killed gives its turn back.
    """
    handle = None
    try:
        import fcntl

        folder = _folder()
        folder.mkdir(parents=True, exist_ok=True)
        handle = (folder / f"remote_{name.lower()}.lock").open("a")
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            say(f"{name}: waiting, because another run is asking it")
            fcntl.flock(handle, fcntl.LOCK_EX)
            say(f"{name}: it is this run's turn")
    except (ImportError, OSError):  # no locks on this system or disk: ask anyway
        pass
    try:
        yield
    finally:
        if handle is not None:
            handle.close()
