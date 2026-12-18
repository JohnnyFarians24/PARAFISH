"""Two gaps in the run record (plan task 0.5, thesis 4.7.1).

1. The FastTree version was always "unresolved": its banner says "FastTree Version 2.2.0",
   with a capital V, and the pattern only knew lower case.
2. The record named the commit but not whether the working tree had uncommitted edits,
   so two runs "on the same commit" could have run different code.
"""

from __future__ import annotations

import os
import shutil
import stat
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pytest

from conftest import require_tools

# What FastTree 2.2.0 (bioconda build h7b50bb2_1, the one in conda-lock.yml) prints:
# with -expert, and on a bare call with an empty standard input.
_EXPERT = "Detailed usage for FastTree 2.2.0 Double precision:\nFastTree [-nt] [-n 100] [-quote] [-pseudo | -pseudo 1.0]\n"
_BARE = "FastTree Version 2.2.0 Double precision\nAlignment: standard input\nEmpty header line followed by EOF\n"


def _fake_fasttree(directory: Path) -> Path:
    script = directory / "FastTree"
    script.write_text(
        "#!/bin/sh\n"
        f"if [ \"$1\" = \"-expert\" ]; then printf '%s' '{_EXPERT}' >&2; exit 0; fi\n"
        f"printf '%s' '{_BARE}' >&2\nexit 1\n",
        encoding="utf-8",
    )
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    return script


def _fasttree_version(binary: str) -> str:
    import core.config as tool_config
    from ui.callbacks_results_summary import _resolve_tool_versions

    with patch.object(tool_config, "FASTTREE_PATH", binary):
        versions = {tool: version for tool, version, _ in _resolve_tool_versions()}
    return versions["FastTree"]


class FastTreeVersionTests(unittest.TestCase):
    def test_the_version_is_read_from_the_banner(self):
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(_fasttree_version(str(_fake_fasttree(Path(d)))), "2.2.0")

    @pytest.mark.tools
    def test_the_installed_fasttree_reports_a_version(self):
        require_tools("FastTree")
        version = _fasttree_version(shutil.which("FastTree"))
        self.assertRegex(version, r"^\d+(\.\d+)+$")


def _git(cwd: Path, *args: str) -> None:
    subprocess.run(["git", *args], cwd=str(cwd), check=True, capture_output=True,
                   env=dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@t", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@t"))


class WorkingTreeStateTests(unittest.TestCase):
    def setUp(self):
        if not shutil.which("git"):
            self.skipTest("git not installed")
        self._tmp = tempfile.TemporaryDirectory()
        self.repo = Path(self._tmp.name)
        _git(self.repo, "init", "-q")
        (self.repo / ".gitignore").write_text("runs/\n", encoding="utf-8")
        (self.repo / "app.py").write_text("print(1)\n", encoding="utf-8")
        _git(self.repo, "add", "-A")
        _git(self.repo, "commit", "-q", "-m", "init")

    def tearDown(self):
        self._tmp.cleanup()

    def test_a_committed_tree_is_clean(self):
        from core.export import git_tree_state

        (self.repo / "runs").mkdir()
        (self.repo / "runs" / "output.csv").write_text("x\n", encoding="utf-8")  # ignored
        self.assertEqual(git_tree_state(self.repo), {"state": "clean", "n_changed": 0, "changed": []})

    def test_an_edited_or_new_file_makes_it_modified(self):
        from core.export import git_tree_state

        (self.repo / "app.py").write_text("print(2)\n", encoding="utf-8")
        (self.repo / "new_module.py").write_text("x = 1\n", encoding="utf-8")
        state = git_tree_state(self.repo)
        self.assertEqual(state["state"], "modified")
        self.assertEqual(state["n_changed"], 2)
        self.assertEqual(sorted(state["changed"]), ["app.py", "new_module.py"])

    def test_without_git_the_state_is_unknown_never_clean(self):
        import core.export as export

        with patch.object(export.subprocess, "run", side_effect=FileNotFoundError("git")):
            self.assertEqual(export.git_tree_state(self.repo)["state"], "unknown")


class TreeStateInTheRecordTests(unittest.TestCase):
    def test_the_run_record_carries_the_tree_state(self):
        import ui.callbacks_progress as progress
        from test_run_provenance_recorded import _fixture_config

        with tempfile.TemporaryDirectory() as d:
            run_config, run_config_data = _fixture_config(Path(d), ["silva"], [])
            block = progress._run_provenance(run_config, run_config_data)
        self.assertIn(block["parafish_tree"]["state"], {"clean", "modified", "unknown"})

    def test_provenance_txt_says_when_the_tree_was_modified(self):
        from core.export import _recorded_provenance_lines

        lines = _recorded_provenance_lines({
            "parafish_commit": "a" * 40,
            "parafish_tree": {"state": "modified", "n_changed": 1, "changed": ["core/config.py"]},
        })
        self.assertIn("  working tree: modified (1 uncommitted files)", lines)
        self.assertIn("    core/config.py", lines)

    def test_an_older_record_without_the_state_renders_as_before(self):
        from core.export import _recorded_provenance_lines

        self.assertEqual(_recorded_provenance_lines({"parafish_commit": "a" * 40}), ["", "PARAFISH commit", "-" * 46, "  " + "a" * 40])


if __name__ == "__main__":
    unittest.main()
