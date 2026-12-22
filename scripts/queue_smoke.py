#!/usr/bin/env python
"""Plan 3.1 smoke test for a deployment: queue a run of the public 18S reads and wait for it.

    python scripts/queue_smoke.py submit <run folder>   # queue preprocess + analysis
    python scripts/queue_smoke.py wait <run folder>     # until the worker has finished it

Used by the docker-validation workflow, which restarts the interface between the two to
show that a running analysis does not depend on it.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))


def submit(out: Path) -> int:
    from core import run_queue
    from run_pipeline import PUBLIC_INPUTS, build_stores

    public = PUBLIC_INPUTS["18s"]
    run_id = out.name
    project, samples, run_config = build_stores(
        public["samples"], out, ["preprocess", "analysis"], [], run_id, {"threads": 2, "primer_preset": public["primer_preset"]}, marker="18S"
    )
    run_queue.submit(run_id, out, {"run_id": run_id, "project_data": project, "samples_data": samples, "run_config_data": run_config})
    print(f"queued {run_id}")
    return 0


def wait(out: Path, timeout: float = 900) -> int:
    from core import run_queue
    from core.progress_writer import read_progress

    deadline = time.time() + timeout
    while time.time() < deadline:
        row = run_queue.get(out.name)
        if row and row["state"] in run_queue.FINISHED:
            state = read_progress(out / "progress.json")
            print(f"{out.name}: queue {row['state']}, run {state.get('overall')}, stages {state.get('stages')}")
            return 0 if row["state"] == run_queue.DONE and state.get("overall") == "success" else 1
        time.sleep(5)
    print(f"{out.name}: not finished after {timeout:.0f} s: {run_queue.get(out.name)}")
    return 1


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("submit", "wait"):
        print(__doc__)
        sys.exit(2)
    sys.exit((submit if sys.argv[1] == "submit" else wait)(Path(sys.argv[2])))
