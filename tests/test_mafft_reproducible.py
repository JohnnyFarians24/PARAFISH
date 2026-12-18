"""MAFFT gives the same alignment on every run (found by the public regression, plan 0.4).

With several threads, MAFFT's iterative refinement can return different alignments from
the same input; the MAFFT manual prescribes ``--threadit 0`` for identical results. On the
252 COI OTUs of the public test set one run in three differed, alignment and tree.
"""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from phylo.mafft_runner import run_mafft


class MafftThreadingTests(unittest.TestCase):
    def _commands(self, fail_primary: bool = False):
        calls = []

        def fake_run(command, capture_output, text, check):
            del capture_output, text, check
            calls.append(list(command))
            if fail_primary and len(calls) == 1:
                raise subprocess.CalledProcessError(1, command, output="", stderr="killed")
            return subprocess.CompletedProcess(command, 0, stdout=">OTU1\nACGT\n>OTU2\nACGT\n>OTU3\nACGT\n>OTU4\nACGT\n", stderr="")

        with tempfile.TemporaryDirectory() as d:
            fasta = Path(d) / "in.fasta"
            fasta.write_text("".join(f">OTU{i};size=1\n{'ACGT' * 30}\n" for i in range(1, 5)), encoding="utf-8")
            with patch("phylo.mafft_runner.subprocess.run", side_effect=fake_run):
                run_mafft(fasta, Path(d) / "mafft", {"threads": 8})
        return calls

    def test_the_refinement_runs_on_one_thread(self):
        command = self._commands()[0]
        self.assertIn("--threadit", command)
        self.assertEqual(command[command.index("--threadit") + 1], "0")
        self.assertEqual(command[command.index("--thread") + 1], "8", "the other stages keep their threads")

    def test_the_memory_fallback_too(self):
        calls = self._commands(fail_primary=True)
        self.assertEqual(len(calls), 2)
        self.assertEqual(calls[1][calls[1].index("--threadit") + 1], "0")


if __name__ == "__main__":
    unittest.main()
