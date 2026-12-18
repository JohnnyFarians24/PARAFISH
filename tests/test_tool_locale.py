"""External tools always run under C number formatting (plan task 0.5).

On the Portuguese-locale evaluation server Trimmomatic wrote its percentages with a
decimal comma and the read-tracking table came out empty (thesis 6.4). These tests start
a fresh interpreter with a Portuguese locale in its environment, import a stage runner
the way the pipeline does, and check what a tool started from there would see.
"""

from __future__ import annotations

import os
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_PROBE = (
    "import subprocess, {module}\n"
    "out = subprocess.run(['sh', '-c', 'echo \"$LC_ALL|$LC_NUMERIC|$LANG\"'], capture_output=True, text=True)\n"
    "print(out.stdout.strip())\n"
)


def _child_locale(module: str) -> str:
    env = dict(os.environ, LC_ALL="pt_PT.UTF-8", LC_NUMERIC="pt_PT.UTF-8", LANG="pt_PT.UTF-8", PYTHONPATH=str(ROOT))
    completed = subprocess.run(
        [sys.executable, "-c", _PROBE.format(module=module)],
        capture_output=True,
        text=True,
        cwd=str(ROOT),
        env=env,
        timeout=60,
    )
    if completed.returncode != 0:
        raise AssertionError(completed.stderr)
    return completed.stdout.strip().splitlines()[-1]


class ToolLocaleTests(unittest.TestCase):
    def test_config_pins_the_locale_for_child_processes(self):
        self.assertEqual(_child_locale("core.config"), "C.UTF-8|C.UTF-8|C.UTF-8")

    def test_every_stage_runner_pins_it_before_starting_a_tool(self):
        for module in (
            "preprocess.trimmomatic_runner",
            "preprocess.pear_runner",
            "preprocess.cutadapt_runner",
            "analysis.vsearch_runner",
            "analysis.dada2_runner",
            "databases.taxonomy_runner",
            "phylo.phylo_runner",
            "qc.fastqc_runner",
        ):
            with self.subTest(module=module):
                self.assertEqual(_child_locale(module), "C.UTF-8|C.UTF-8|C.UTF-8")

    def test_pin_tool_locale_writes_the_given_mapping(self):
        from core.config import TOOL_LOCALE, pin_tool_locale

        environ = {"LC_ALL": "pt_PT.UTF-8"}
        pin_tool_locale(environ)
        self.assertEqual(environ, {"LC_ALL": TOOL_LOCALE, "LC_NUMERIC": TOOL_LOCALE, "LANG": TOOL_LOCALE})


if __name__ == "__main__":
    unittest.main()
