"""Plan 3.1: one run, in a process of its own: ``python -m core.run_job <run folder>``.

Started by the worker (core/worker.py) for a request the interface queued. It rebuilds the
run from the request the interface wrote (``run_request.json``: the project, samples and
run-configuration stores) exactly as the Start button does, and runs it with the same
engine. The run's own heartbeat (in progress.json) tells everyone else it is alive.
The exit code is 0 when the run finished with at least one stage delivered.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path


def _with_home(value):
    """Paths written as ``~/...`` in full: a support package hides the user's folder (plan 3.8)."""
    if isinstance(value, dict):
        return {key: _with_home(inner) for key, inner in value.items()}
    if isinstance(value, list):
        return [_with_home(inner) for inner in value]
    return os.path.expanduser(value) if isinstance(value, str) and value.startswith("~/") else value


def run(output_dir) -> int:
    from core.run_queue import REQUEST_FILE

    output_dir = Path(output_dir)
    request = _with_home(json.loads((output_dir / REQUEST_FILE).read_text(encoding="utf-8")))

    from ui.callbacks_progress import _run_pipeline_thread, _selected_samples
    from ui.runtime_state import run_config_from_store

    run_config_data = request["run_config_data"]
    run_config = run_config_from_store(request.get("project_data"), request.get("samples_data"), run_config_data)
    run_config.samples = _selected_samples(run_config.samples)
    run_config.run_id = request["run_id"]
    run_config.output_dir = output_dir
    progress_path = output_dir / "progress.json"
    _run_pipeline_thread(run_config, run_config_data, progress_path)

    from core.progress_writer import read_progress

    overall = read_progress(progress_path).get("overall")
    return 0 if overall in ("success", "partial") else 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: python -m core.run_job <run folder>", file=sys.stderr)
        sys.exit(2)
    sys.exit(run(sys.argv[1]))
