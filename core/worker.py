"""Plan 3.1: the worker that runs the queued runs: ``python -m core.worker``.

It takes requests from the queue (core/run_queue.py) and starts each run as a process of
its own, in its own process group (``python -m core.run_job``), up to ``PARAFISH_MAX_RUNS``
at once. Every few seconds it:

* notes the runs that ended, from their exit code and their progress.json;
* stops the runs whose cancellation was asked: the whole process group (the run and the
  VSEARCH, cutadapt, R... it started) gets SIGTERM, then SIGKILL after a grace period, and
  the run is recorded as cancelled;
* adopts, after its own restart, runs it did not start but whose heartbeat is still
  fresh, and records them when they end; a run whose heartbeat stopped is interrupted;
* starts queued runs while there is room.

The interface can be restarted, or crash, without touching a running analysis: the runs
belong to the worker's processes, and their state is on disk.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable, Optional

from core import run_queue
from core.progress_writer import heartbeat_alive, read_progress, write_progress

POLL_SECONDS = 2.0
CANCEL_GRACE_SECONDS = 10.0
REPO_ROOT = Path(__file__).resolve().parent.parent


def job_command(output_dir: str) -> list[str]:
    return [sys.executable, "-m", "core.run_job", str(output_dir)]


def _state_from_progress(output_dir: str, exit_code: Optional[int]) -> str:
    state = read_progress(Path(output_dir) / "progress.json")
    if state.get("cancelled"):
        return run_queue.CANCELLED
    if state.get("done"):
        return run_queue.DONE if state.get("overall") in ("success", "partial") else run_queue.FAILED
    return run_queue.FAILED if exit_code not in (None, 0) else run_queue.INTERRUPTED


def _mark_interrupted(output_dir: str, reason: str) -> None:
    progress = Path(output_dir) / "progress.json"
    state = read_progress(progress)
    if state.get("done"):
        return
    stages = {name: ("interrupted" if status == "running" else status) for name, status in (state.get("stages") or {}).items()}
    write_progress(progress, {"interrupted": True, "overall": "interrupted", "stages": stages, "interrupted_reason": reason})


class Worker:
    def __init__(self, queue=None, limit: Optional[int] = None, command: Callable[[str], list] = job_command, grace: float = CANCEL_GRACE_SECONDS):
        self.queue = queue
        self.limit = limit
        self.command = command
        self.grace = grace
        self.children: dict[str, subprocess.Popen] = {}
        self.adopted: set[str] = set()
        self.cancelling: dict[str, float] = {}
        self._adopt_on_start()

    # A worker restarted while its runs went on (or a second worker on the same queue):
    # runs it has no process handle for are watched through their heartbeat.
    def _adopt_on_start(self) -> None:
        for row in run_queue.runs(self.queue, states=[run_queue.RUNNING]):
            state = read_progress(Path(row["output_dir"]) / "progress.json")
            if heartbeat_alive(state):
                self.adopted.add(row["run_id"])
            else:
                _mark_interrupted(row["output_dir"], "the worker restarted and the run's process was gone")
                run_queue.finish(row["run_id"], run_queue.INTERRUPTED, path=self.queue)

    def _start(self, row) -> None:
        output_dir = row["output_dir"]
        log = open(Path(output_dir) / "run_job.log", "ab")
        process = subprocess.Popen(
            self.command(output_dir), cwd=str(REPO_ROOT), stdout=log, stderr=subprocess.STDOUT, start_new_session=True
        )
        log.close()
        self.children[row["run_id"]] = process
        run_queue.set_pid(row["run_id"], process.pid, path=self.queue)

    def _signal_group(self, pid: int, sig) -> None:
        try:
            os.killpg(os.getpgid(pid), sig)
        except (ProcessLookupError, PermissionError, OSError):
            pass

    def _handle_cancellations(self) -> None:
        for row in run_queue.runs(self.queue, states=[run_queue.RUNNING]):
            if not row["cancel_requested"] or not row["pid"]:
                continue
            run_id = row["run_id"]
            if run_id not in self.cancelling:
                self.cancelling[run_id] = time.time()
                self._signal_group(row["pid"], signal.SIGTERM)
            elif time.time() - self.cancelling[run_id] >= self.grace:
                self._signal_group(row["pid"], signal.SIGKILL)
            process = self.children.get(run_id)
            finished = process.poll() is not None if process else not heartbeat_alive(read_progress(Path(row["output_dir"]) / "progress.json"))
            if finished:
                run_queue.mark_cancelled(Path(row["output_dir"]) / "progress.json")
                run_queue.finish(run_id, run_queue.CANCELLED, process.returncode if process else None, path=self.queue)
                self.children.pop(run_id, None)
                self.adopted.discard(run_id)
                self.cancelling.pop(run_id, None)

    def _reap(self) -> None:
        for run_id, process in list(self.children.items()):
            if run_id in self.cancelling or process.poll() is None:
                continue
            row = run_queue.get(run_id, self.queue)
            output_dir = row["output_dir"] if row else ""
            state = _state_from_progress(output_dir, process.returncode)
            if state == run_queue.INTERRUPTED:
                _mark_interrupted(output_dir, f"the run's process ended with code {process.returncode}")
            run_queue.finish(run_id, state, process.returncode, path=self.queue)
            self.children.pop(run_id, None)
        for run_id in list(self.adopted):
            if run_id in self.cancelling:
                continue
            row = run_queue.get(run_id, self.queue)
            if row is None:
                self.adopted.discard(run_id)
                continue
            progress = read_progress(Path(row["output_dir"]) / "progress.json")
            if heartbeat_alive(progress):
                continue
            state = _state_from_progress(row["output_dir"], None)
            if state == run_queue.INTERRUPTED:
                _mark_interrupted(row["output_dir"], "the run's heartbeat stopped")
            run_queue.finish(run_id, state, path=self.queue)
            self.adopted.discard(run_id)

    def step(self) -> None:
        self._handle_cancellations()
        self._reap()
        limit = self.limit or run_queue.max_runs()
        while True:
            row = run_queue.claim_next(limit, path=self.queue)
            if row is None:
                break
            self._start(row)

    def busy(self) -> bool:
        return bool(self.children or self.adopted)

    def serve(self, poll: float = POLL_SECONDS) -> None:
        stopping = {"now": False}

        def _stop(*_):
            stopping["now"] = True

        signal.signal(signal.SIGTERM, _stop)
        signal.signal(signal.SIGINT, _stop)
        print(f"PARAFISH worker: queue {self.queue or run_queue.queue_path()}, up to {self.limit or run_queue.max_runs()} run(s) at once", flush=True)
        while not stopping["now"]:
            try:
                self.step()
            except Exception as exc:  # one bad row must not stop every other run
                print(f"worker: {exc}", file=sys.stderr, flush=True)
            time.sleep(poll)
        # Stopping the worker does not stop the runs: they are their own process groups,
        # and a new worker adopts them through their heartbeat.


if __name__ == "__main__":
    Worker().serve()
