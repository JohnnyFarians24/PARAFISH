"""Plan 3.1: runs queued by the interface and run by a worker, each in a process of its own.

The plan's checks: a run survives the interface (it belongs to the worker's processes and
its state is on disk); a run started elsewhere (the command line) is seen as alive, by its
heartbeat; two runs go side by side; Cancel leaves the run cancelled and stops the
programs it started.
"""

import json
import os
import signal
import sys
import tempfile
import textwrap
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from core import run_queue
from core.progress_writer import heartbeat_alive, read_progress, start_heartbeat, write_progress, write_progress_state
from core.run_registry import reconcile_interrupted_runs
from core.worker import Worker

REPO = Path(__file__).resolve().parent.parent

# A stand-in for core.run_job: beats, runs a child program (as the pipeline runs VSEARCH),
# and finishes after RUN_SECONDS, or when told to fail.
FAKE_JOB = textwrap.dedent(
    """
    import json, subprocess, sys, time
    sys.path.insert(0, {repo!r})
    from pathlib import Path
    from core.progress_writer import start_heartbeat, write_progress, write_progress_state
    out = Path(sys.argv[1])
    request = json.loads((out / "run_request.json").read_text())
    progress = out / "progress.json"
    write_progress_state(progress, {{"run_id": request["run_id"], "stages": {{"QC": "running"}}, "log_lines": []}})
    beat = start_heartbeat(progress, interval=0.2)
    child = subprocess.Popen(["sleep", "60"])
    (out / "child.pid").write_text(str(child.pid))
    time.sleep(float(request.get("seconds", 1)))
    child.kill()
    ok = not request.get("fail")
    write_progress(progress, {{"done": True, "overall": "success" if ok else "failure", "stages": {{"QC": "success" if ok else "failure"}}}})
    beat.set()
    sys.exit(0 if ok else 1)
    """
)


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    # A zombie still answers kill(0); read its state.
    try:
        return Path(f"/proc/{pid}/stat").read_text().split()[2] != "Z"
    except OSError:
        return False


class QueueTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.queue = self.root / "queue.sqlite"
        self.script = self.root / "fake_job.py"
        self.script.write_text(FAKE_JOB.format(repo=str(REPO)))

    def tearDown(self):
        for row in run_queue.runs(self.queue):
            if row["pid"]:
                try:
                    os.killpg(os.getpgid(row["pid"]), signal.SIGKILL)
                except OSError:
                    pass
        self.tmp.cleanup()

    def _submit(self, run_id, **request):
        out = self.root / "runs" / run_id
        run_queue.submit(run_id, out, {"run_id": run_id, **request}, path=self.queue)
        return out

    def _worker(self, limit=2, grace=1.0):
        return Worker(queue=self.queue, limit=limit, command=lambda out: [sys.executable, str(self.script), out], grace=grace)

    def _until(self, worker, condition, timeout=30):
        deadline = time.time() + timeout
        while time.time() < deadline:
            worker.step()
            if condition():
                return True
            time.sleep(0.2)
        return False

    def test_queued_then_two_side_by_side_and_a_third_waits(self):
        outs = [self._submit(f"run{index}", seconds=2) for index in range(3)]
        self.assertEqual(read_progress(outs[0] / "progress.json")["overall"], run_queue.QUEUED)
        self.assertEqual(run_queue.position("run2", self.queue), 3)
        worker = self._worker(limit=2)
        worker.step()
        states = {row["run_id"]: row["state"] for row in run_queue.runs(self.queue)}
        self.assertEqual(states, {"run0": "running", "run1": "running", "run2": "queued"})
        self.assertTrue(self._until(worker, lambda: all(row["state"] == "done" for row in run_queue.runs(self.queue))))
        for out in outs:
            self.assertEqual(read_progress(out / "progress.json")["overall"], "success")

    def test_a_failed_run_is_recorded_as_failed(self):
        self._submit("bad", seconds=0.2, fail=True)
        worker = self._worker()
        self.assertTrue(self._until(worker, lambda: run_queue.get("bad", self.queue)["state"] == run_queue.FAILED))
        self.assertEqual(run_queue.get("bad", self.queue)["exit_code"], 1)

    def test_cancel_stops_the_run_and_its_programs(self):
        out = self._submit("long", seconds=60)
        worker = self._worker(grace=2.0)
        self.assertTrue(self._until(worker, lambda: (out / "child.pid").exists()))
        child = int((out / "child.pid").read_text())
        self.assertTrue(run_queue.request_cancel("long", path=self.queue))
        self.assertTrue(self._until(worker, lambda: run_queue.get("long", self.queue)["state"] == run_queue.CANCELLED))
        state = read_progress(out / "progress.json")
        self.assertEqual((state["overall"], state["stages"]["QC"], state["done"]), ("cancelled", "cancelled", True))
        time.sleep(0.5)
        self.assertFalse(_alive(child))  # the whole process group went

    def test_cancel_a_queued_run(self):
        self._submit("first", seconds=5)
        out = self._submit("second", seconds=5)
        worker = self._worker(limit=1)
        worker.step()
        self.assertTrue(run_queue.request_cancel("second", path=self.queue))
        self.assertEqual(run_queue.get("second", self.queue)["state"], run_queue.CANCELLED)
        self.assertEqual(read_progress(out / "progress.json")["overall"], "cancelled")
        worker.step()
        self.assertIsNone(run_queue.get("second", self.queue)["pid"])  # never started
        self.assertFalse(run_queue.request_cancel("second", path=self.queue))

    def test_a_new_worker_adopts_live_runs_and_drops_dead_ones(self):
        out = self._submit("kept", seconds=3)
        worker = self._worker()
        worker.step()
        self.assertTrue(self._until(worker, lambda: heartbeat_alive(read_progress(out / "progress.json")), timeout=10))
        restarted = self._worker()  # the first worker is gone; its run goes on
        self.assertIn("kept", restarted.adopted)
        self.assertTrue(self._until(restarted, lambda: run_queue.get("kept", self.queue)["state"] == run_queue.DONE))

        dead = self._submit("dead")
        with run_queue._connect(self.queue) as connection:
            connection.execute("UPDATE runs SET state = 'running', pid = 999999 WHERE run_id = 'dead'")
        write_progress(dead / "progress.json", {"stages": {"QC": "running"}, "heartbeat": {"pid": 999999, "host": "x", "at": time.time() - 600}})
        self._worker()
        self.assertEqual(run_queue.get("dead", self.queue)["state"], run_queue.INTERRUPTED)
        self.assertEqual(read_progress(dead / "progress.json")["stages"]["QC"], "interrupted")


class HeartbeatTests(unittest.TestCase):
    def test_a_run_started_elsewhere_is_not_taken_for_an_abandoned_one(self):
        with tempfile.TemporaryDirectory() as d:
            run = Path(d) / "project" / "cli_run"
            progress = run / "progress.json"
            write_progress_state(progress, {"run_id": "cli_run", "stages": {"QC": "running"}})
            stop = start_heartbeat(progress, interval=0.2)
            try:
                self.assertEqual(reconcile_interrupted_runs(d), [])  # alive: left alone
            finally:
                stop.set()
            write_progress(progress, {"heartbeat": {"pid": os.getpid(), "host": "elsewhere", "at": time.time() - 3600}})
            self.assertEqual(reconcile_interrupted_runs(d), [run])  # stale: interrupted
            self.assertTrue(read_progress(progress)["interrupted"])

    def test_a_finished_or_beatless_run_is_not_alive(self):
        self.assertFalse(heartbeat_alive({}))
        self.assertFalse(heartbeat_alive({"done": True, "heartbeat": {"at": time.time()}}))
        self.assertTrue(heartbeat_alive({"heartbeat": {"host": "another-machine", "pid": 1, "at": time.time()}}))

    def test_writes_are_atomic(self):
        with tempfile.TemporaryDirectory() as d:
            progress = Path(d) / "progress.json"
            write_progress(progress, {"a": 1})
            self.assertEqual(json.loads(progress.read_text()), {"a": 1})
            self.assertEqual([path.name for path in Path(d).iterdir()], ["progress.json"])


class ModeTests(unittest.TestCase):
    def test_run_mode_and_limit(self):
        with patch.dict(os.environ, {"PARAFISH_RUN_MODE": "queue", "PARAFISH_MAX_RUNS": "3"}):
            self.assertEqual((run_queue.run_mode(), run_queue.max_runs()), ("queue", 3))
        with patch.dict(os.environ, {"PARAFISH_RUN_MODE": "", "PARAFISH_MAX_RUNS": "x"}):
            self.assertEqual((run_queue.run_mode(), run_queue.max_runs()), ("inprocess", 1))


if __name__ == "__main__":
    unittest.main()


class RealRunTests(unittest.TestCase):
    """The worker runs the real engine (core.run_job) on the public 18S reads, preprocess
    and analysis, with no interface running, and the run ends as it does from the page."""

    def test_the_worker_runs_the_pipeline(self):
        import shutil

        import pytest

        if os.environ.get("PARAFISH_REQUIRE_TOOLS") != "1" and not shutil.which("vsearch"):
            pytest.skip("needs the bioinformatics tools")
        sys.path.insert(0, str(REPO / "scripts"))
        from run_pipeline import PUBLIC_INPUTS, build_stores

        public = PUBLIC_INPUTS["18s"]
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "runs" / "projeto_1" / "queued_run"
            project, samples, run_config = build_stores(
                public["samples"], out, ["preprocess", "analysis"], [], "queued_run", {"threads": 2, "primer_preset": public["primer_preset"]}, marker="18S"
            )
            queue = Path(d) / "queue.sqlite"
            run_queue.submit("queued_run", out, {"run_id": "queued_run", "project_data": project, "samples_data": samples, "run_config_data": run_config}, path=queue)
            worker = Worker(queue=queue, limit=1)
            deadline = time.time() + 600
            while time.time() < deadline and run_queue.get("queued_run", queue)["state"] in (run_queue.QUEUED, run_queue.RUNNING):
                worker.step()
                time.sleep(1)
            row = run_queue.get("queued_run", queue)
            state = read_progress(out / "progress.json")
            log = (out / "run_job.log").read_text(errors="replace")[-2000:]
        self.assertEqual(row["state"], run_queue.DONE, log)
        self.assertEqual((state["overall"], state["stages"]["Preprocess"], state["stages"]["Analysis"]), ("success", "success", "success"))
        self.assertFalse(heartbeat_alive(state))
