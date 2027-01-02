"""Shared test helpers: gating tests that run external bioinformatics tools.

A test that executes a real binary is marked ``@pytest.mark.tools`` and calls
``require_tools`` first. Without the tool it is skipped, unless
``PARAFISH_REQUIRE_TOOLS=1`` is set: then a missing tool fails the test, so the CI job
that installs the tools can never pass by skipping them in silence.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from functools import lru_cache

import pytest

# The references installed on this machine (parafish db fetch) are not part of the tests.
# Nor are the answers of NCBI and BOLD kept on it (tests/test_remote_cache.py turns them on).
# Once: tests that import tests.conftest run this file again, over what a test has set.
if os.environ.get("PARAFISH_TESTS_PID") != str(os.getpid()):
    os.environ["PARAFISH_TESTS_PID"] = str(os.getpid())
    os.environ["PARAFISH_REMOTE_CACHE_DAYS"] = "0"
    os.environ["PARAFISH_REFS_DIR"] = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "no_references_installed")


def _trimmomatic_present() -> bool:
    # Not a binary on PATH: the runner calls ``java -jar`` on the JAR core.config
    # resolves, with the adapter file its own resolver finds.
    from core.config import TRIMMOMATIC_ADAPTERS_PE, TRIMMOMATIC_JAR_PATH
    from preprocess.trimmomatic_runner import _resolve_adapter_path

    return bool(
        shutil.which("java")
        and os.path.isfile(TRIMMOMATIC_JAR_PATH)
        and _resolve_adapter_path(TRIMMOMATIC_ADAPTERS_PE).is_file()
    )


@lru_cache(maxsize=None)
def _dada2_present() -> bool:
    rscript = shutil.which("Rscript")
    if not rscript:
        return False
    try:
        completed = subprocess.run([rscript, "-e", "library(dada2)"], capture_output=True, timeout=300)
    except (OSError, subprocess.SubprocessError):
        return False
    return completed.returncode == 0


def _tool_present(name: str) -> bool:
    if name == "trimmomatic":
        return _trimmomatic_present()
    if name == "dada2":
        return _dada2_present()
    return shutil.which(name) is not None


def require_tools(*names: str) -> None:
    """Skip (or, with PARAFISH_REQUIRE_TOOLS=1, fail) unless every named tool is installed."""
    for name in names:
        if _tool_present(name):
            continue
        if os.environ.get("PARAFISH_REQUIRE_TOOLS") == "1":
            pytest.fail(f"{name} not installed, and PARAFISH_REQUIRE_TOOLS=1 forbids skipping it")
        pytest.skip(f"{name} not installed")


# ── Public runs (plan task 0.4) ─────────────────────────────────────────────
#
# Tests that need a finished run used to read runs/_real/current or
# runs/_fixture_asv/current, which exist only on the author's machine, and were skipped
# everywhere else. They now read a run of the public test set (tests/data/public),
# generated once per test session from the raw reads by the same code a user runs. The
# tests that use it are marked ``tools``: the CI job with the tools runs them, and with
# PARAFISH_REQUIRE_TOOLS=1 a missing tool fails them instead of skipping them.

PUBLIC_RUN_TOOLS = ("vsearch", "fastqc", "trimmomatic", "cutadapt", "mafft", "FastTree", "raxml-ng", "dada2")
_PUBLIC_RUNS: dict = {}


def public_run(name: str):
    """The run folder of public dataset ``name`` (see scripts/refreeze.py), run once per session."""
    import sys
    import tempfile
    from pathlib import Path

    if name not in _PUBLIC_RUNS:
        require_tools(*PUBLIC_RUN_TOOLS)
        scripts = Path(__file__).resolve().parents[1] / "scripts"
        if str(scripts) not in sys.path:
            sys.path.insert(0, str(scripts))
        from refreeze import run_dataset

        _PUBLIC_RUNS[name] = run_dataset(name, Path(tempfile.mkdtemp(prefix="parafish_public_run_")))
    return _PUBLIC_RUNS[name]


@pytest.fixture(autouse=True)
def _bold_is_up(monkeypatch):
    """The tests replace BOLDigger3, not the question whether the service answers, which would go to the internet."""
    monkeypatch.setattr("databases.bold_db._service_problem", lambda: "")
