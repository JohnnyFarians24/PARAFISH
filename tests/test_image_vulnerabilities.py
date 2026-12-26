"""Plan 4.4: the image's vulnerability report, and what the image leaves out."""

from __future__ import annotations

import contextlib
import io
import json
import re
import tempfile
import unittest
from pathlib import Path

from scripts.image_vulnerabilities import main, summary, with_a_fix

ROOT = Path(__file__).resolve().parent.parent


def _item(identifier, severity, package="zlib1g", fixed="2", **extra):
    return {"VulnerabilityID": identifier, "Severity": severity, "PkgName": package, "InstalledVersion": "1", "FixedVersion": fixed, **extra}


def _report(*items):
    return {"Results": [{"Target": "clean", "Vulnerabilities": None}, {"Target": "debian", "Vulnerabilities": list(items)}]}


class ReportTests(unittest.TestCase):
    def _run(self, report):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "report.json"
            path.write_text(json.dumps(report), encoding="utf-8")
            output = io.StringIO()
            notice = io.StringIO()
            with contextlib.redirect_stdout(output), contextlib.redirect_stderr(notice):
                code = main([str(path)])
            self.assertEqual(notice.getvalue().count("::notice"), 1)
            return code, output.getvalue()

    def test_high_ones_are_reported_and_do_not_fail(self):
        code, text = self._run(_report(_item("CVE-1", "HIGH"), _item("CVE-2", "HIGH"), _item("CVE-2", "HIGH")))
        self.assertEqual(code, 0)
        self.assertIn("| debian | zlib1g 1 | 0 | 2 | 0 |", text)
        self.assertNotIn("clean", text)

    def test_a_critical_one_with_a_fix_fails_and_is_named(self):
        code, text = self._run(_report(_item("CVE-1", "HIGH"), _item("CVE-9", "CRITICAL", "stdlib", PkgPath="bin/tool")))
        self.assertEqual(code, 1)
        self.assertIn("- CVE-9: stdlib 1 in bin/tool, fixed in 2", text)

    def test_without_a_fix_there_is_nothing_to_do(self):
        self.assertEqual(with_a_fix(_report(_item("CVE-9", "CRITICAL", fixed=""))), [])
        self.assertEqual(self._run(_report(_item("CVE-9", "CRITICAL", fixed="")))[0], 0)

    def test_a_clean_or_empty_report(self):
        for report in ({}, {"Results": None}, _report()):
            self.assertEqual(self._run(report)[0], 0)
        self.assertIn("None.", summary([]))


class ImageTests(unittest.TestCase):
    def test_mafft_runs_without_the_program_left_out(self):
        """dash_client serves only ``mafft --dash``; the image can drop it while nothing asks for that."""
        self.assertIn("libexec/mafft/dash_client", (ROOT / "Dockerfile").read_text(encoding="utf-8"))
        folders = ("analysis", "core", "databases", "phylo", "preprocess", "qc", "scripts", "ui")
        files = [path for folder in folders for path in (ROOT / folder).rglob("*") if path.suffix in (".py", ".sh", ".R")]
        self.assertGreater(len(files), 80)
        users = [str(path.relative_to(ROOT)) for path in files if re.search(r"--dash(?![\w-])", path.read_text(encoding="utf-8"))]
        self.assertEqual(users, [])


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
