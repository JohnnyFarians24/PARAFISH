"""Plan 4.4: what comes from the browser (names, paths, archives) and what goes back to it.

The path checks are exercised through Dash's own HTTP protocol, not by calling the guard:
what matters is that a callback never sees the path, whatever the callback does with it.
"""

from __future__ import annotations

import ast
import base64
import io
import json
import os
import subprocess
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from core import path_guard
from core.path_guard import NameRefused, REFUSED_ROOT, check_callback_body, only_inside_run, path_component, upload_name

ROOT = Path(__file__).resolve().parent.parent
RUN_ID = "20260724T000000Z"


class _Folders(unittest.TestCase):
    """A runs folder with one finished run, a data folder, and a secret outside both."""

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name).resolve()
        self.runs, self.reads = self.base / "runs", self.base / "reads"
        self.run = self.runs / "project" / RUN_ID
        (self.run / "databases" / "otu").mkdir(parents=True)
        self.reads.mkdir()
        self.secret = self.base / "secret.csv"
        self.secret.write_text("a,b\nSECRET,1\n", encoding="utf-8")
        self.table = self.run / "databases" / "otu" / "taxonomy_summary.csv"
        self.table.write_text("feature_id,reads\nOTU1,9\n", encoding="utf-8")
        (self.run / "progress.json").write_text(json.dumps({"run_id": RUN_ID, "done": True}), encoding="utf-8")
        environment = patch.dict(os.environ, {
            "RUNS_DIR": str(self.runs),
            "PARAFISH_PROJECTS_DIR": str(self.runs / "_projects"),
            "PARAFISH_DATA_ROOTS": f"Reads={self.reads}",
        })
        environment.start()
        self.addCleanup(environment.stop)

    def checked(self, value, key="data"):
        body = {"inputs": [{"id": "x", "property": "n_clicks", "value": 1}], "state": [{"id": "store", "property": key, "value": value}]}
        return check_callback_body(body)["state"][0]["value"]


class CallbackPathTests(_Folders):
    def _summary_download(self, outputs, run_config=None):
        from app import create_app

        client = create_app().server.test_client()
        dep = next(d for d in client.get("/_dash-dependencies").get_json() if d["output"] == "download-summary-csv.data")
        values = {"store-databases-outputs": {"outputs": outputs}, "databases-feature-set": "otu", "store-run-config": run_config}
        response = client.post("/_dash-update-component", json={
            "output": dep["output"],
            "outputs": {"id": "download-summary-csv", "property": "data"},
            "inputs": [{"id": "btn-download-summary", "property": "n_clicks", "value": 1}],
            "state": [{"id": s["id"], "property": s["property"], "value": values.get(s["id"])} for s in dep["state"]],
            "changedPropIds": ["btn-download-summary.n_clicks"],
        })
        if response.status_code == 204:
            return None
        self.assertEqual(response.status_code, 200)
        return base64.b64decode(response.get_json()["response"]["download-summary-csv"]["data"]["content"]).decode()

    def _outputs(self, path):
        return {"taxonomy_by_set": {"otu": {"files": {"taxonomy_summary_csv": str(path)}}}}

    def test_a_table_of_the_run_is_downloaded(self):
        self.assertIn("OTU1", self._summary_download(self._outputs(self.table)))

    def test_a_file_outside_the_folders_is_not(self):
        with self.assertLogs("parafish.security", "WARNING"):
            path_guard._reported.clear()
            self.assertIsNone(self._summary_download(self._outputs(self.secret)))

    def test_nor_through_the_run_folder_of_the_request(self):
        outside = self.base / "elsewhere" / "databases" / "otu"
        outside.mkdir(parents=True)
        (outside / "taxonomy_summary.csv").write_text("SECRET", encoding="utf-8")
        self.assertIsNone(self._summary_download({}, {"run_id": "x", "output_dir": str(self.base / "elsewhere")}))


class PathGuardTests(_Folders):
    def assertRefused(self, value):
        self.assertTrue(path_guard.is_refused(value), value)
        self.assertFalse(Path(value).exists())
        with self.assertRaises(OSError):
            Path(value).mkdir(parents=True)

    def test_the_folders_of_the_application_pass(self):
        reads = self.reads / "S1_R1.fastq.gz"
        reads.write_bytes(b"x")
        linked = self.run / "S1_R1_trimmed.fastq.gz"
        linked.symlink_to(reads)  # reads used in place (plan 3.5)
        for path in (self.table, self.run, reads, linked, self.runs / "_projects" / "p" / "custom.fasta"):
            self.assertEqual(self.checked({"samples": [{"r1_path": str(path)}]}), {"samples": [{"r1_path": str(path)}]})

    def test_a_configured_reference_passes_and_its_neighbours_do_not(self):
        (self.base / "refs").mkdir()
        silva, other = self.base / "refs" / "silva.fasta", self.base / "refs" / "other.txt"
        silva.write_text(">a\nACGT\n", encoding="utf-8")
        other.write_text("x", encoding="utf-8")
        with patch.dict(os.environ, {"DB_SILVA_PATH": str(silva)}):
            self.assertEqual(self.checked({"ref_fasta": str(silva)}), {"ref_fasta": str(silva)})
            self.assertRefused(self.checked({"ref_fasta": str(other)})["ref_fasta"])

    def test_outside_paths_however_written(self):
        link = self.run / "innocent.csv"
        link.symlink_to(self.secret)
        for path in (
            str(self.secret),
            f"  {self.secret}\n",
            f"{self.run}/../../../secret.csv",
            f"{self.base}/nowhere/../secret.csv",
            str(link),
            "/etc/passwd",
            "/proc/self/environ",
            "../../etc/passwd",
            "..\\..\\secret.csv",
        ):
            with self.subTest(path=path):
                self.assertRefused(self.checked([{"files": {"x": path}}])[0]["files"]["x"])

    def test_the_programs_own_files(self):
        """A relative path is read from the folder the program runs in, where .env may be."""
        here = self.base / "app"
        (here / "qc").mkdir(parents=True)
        for name in (".env", "S1_R1.fastq", "qc/module.py"):
            (here / name).write_text("x", encoding="utf-8")
        before = os.getcwd()
        os.chdir(here)
        self.addCleanup(os.chdir, before)
        self.assertRefused(self.checked(".env"))
        self.assertRefused(self.checked("qc/module.py"))
        # Plain values that happen to name something there: a stage, a sample's file name.
        self.assertEqual(self.checked(["qc", "S1_R1.fastq"]), ["qc", "S1_R1.fastq"])

    def test_the_run_folder_must_be_inside_the_runs_folder_even_if_new(self):
        new = str(self.runs / "project" / "20270101T000000Z")
        self.assertEqual(self.checked({"output_dir": new})["output_dir"], new)
        for path in (self.base / "new", self.reads / "new", self.runs, "new_folder", "/"):
            with self.subTest(path=path):
                self.assertRefused(self.checked({"output_dir": str(path)})["output_dir"])

    def test_text_is_left_as_it_is(self):
        text = ["COI/18S", "/", "n/a", "", None, 3, "/usr/bin/vsearch: error: no such option", "~5 mm", "a\n/etc/passwd", "Trachurus trachurus", "2023-05-04"]
        self.assertEqual(self.checked(list(text)), text)
        self.assertEqual(self.checked("/etc", key="pathname"), "/etc")

    def test_a_refused_path_that_comes_back_stays_the_same(self):
        once = self.checked(str(self.secret))
        self.assertEqual(self.checked(once), once)
        self.assertEqual(once, f"{REFUSED_ROOT}/secret.csv")

    def test_a_remembered_sample_shows_as_missing_and_the_page_still_works(self):
        from ui.runtime_state import samples_from_store

        gone = self.base / "old_runs" / "S1_R1.fastq"
        gone.parent.mkdir()
        gone.write_text("x", encoding="utf-8")
        samples = samples_from_store(self.checked({"samples": [{"internal_id": "s1", "r1_path": str(gone)}]}))
        self.assertEqual(len(samples), 1)
        self.assertFalse(samples[0].paths.r1.exists())

    def test_pattern_matching_values_are_checked(self):
        body = {"inputs": [[{"id": {"type": "t", "index": 1}, "property": "value", "value": str(self.secret)}]], "state": []}
        self.assertRefused(check_callback_body(body)["inputs"][0][0]["value"])


class NameTests(unittest.TestCase):
    def test_upload_names(self):
        for given, kept in (
            ("S1_R1.fastq.gz", "S1_R1.fastq.gz"),
            ("run 1/Amostra é (1)_R1.fq", "Amostra é (1)_R1.fq"),
            ("../../etc/S1_R1.fastq", "S1_R1.fastq"),
            ("C:\\reads\\S1_R1.fastq", "S1_R1.fastq"),
        ):
            self.assertEqual(upload_name(given), kept)
        for refused in ("", None, "..", "a/", ".env", "-o.fastq", "a\x00.fastq", "a\n.fastq", "x" * 300 + ".fastq"):
            with self.subTest(name=refused), self.assertRaises(NameRefused):
                upload_name(refused)

    def test_a_sample_id_is_one_folder(self):
        from ui.runtime_state import sample_record_to_sample

        self.assertEqual(path_component("aptl64b_01"), "aptl64b_01")
        self.assertEqual(sample_record_to_sample({"internal_id": "../../x", "r1_path": "a"}).internal_id, ".._.._x")
        self.assertEqual(sample_record_to_sample({"internal_id": "..", "r1_path": "a"}).internal_id, "sample")


class ProjectIdTests(_Folders):
    def test_an_id_that_is_not_one_folder_name_does_nothing(self):
        from core.project_store import delete_project, load_project_bundle, save_project_bundle

        self.assertTrue(save_project_bundle("proj_a1b2c3", {"project_name": "x"}))
        self.assertEqual(load_project_bundle("proj_a1b2c3")[0], {"project_name": "x"})
        for bad in ("", None, ".", "..", "../../escaped", str(self.base / "escaped"), "a/b"):
            with self.subTest(id=bad):
                self.assertFalse(save_project_bundle(bad, {}))
                self.assertEqual(load_project_bundle(bad), (None, None))
                self.assertFalse(delete_project(bad))
        self.assertFalse((self.base / "escaped").exists())
        self.assertIsNotNone(load_project_bundle("proj_a1b2c3")[0])


class ArchiveTests(_Folders):
    READS = b"@r\nACGT\n+\nIIII\n"

    def _rar(self, content: bytes):
        """``_extract_rar`` with an extractor that leaves reads, a link and a hard link."""
        from ui import callbacks_samples

        def extract(command, **kwargs):
            folder = Path(command[command.index("-C") + 1])
            (folder / "good_R1.fastq").write_bytes(self.READS)
            (folder / "link_R1.fastq").symlink_to(self.secret)
            os.link(self.secret, folder / "hard_R1.fastq")
            return subprocess.CompletedProcess(command, 0)

        # Beside the secret: a hard link cannot cross file systems.
        with patch.object(callbacks_samples.shutil, "which", side_effect=lambda name: "bsdtar" if name == "bsdtar" else None), \
                patch.object(callbacks_samples.subprocess, "run", side_effect=extract) as run, \
                patch.object(tempfile, "tempdir", str(self.base)):
            return callbacks_samples._extract_rar(content), run

    def test_links_inside_a_rar_are_not_followed(self):
        files, _ = self._rar(b"Rar!\x1a\x07\x01\x00")
        self.assertEqual(files, [("good_R1.fastq", self.READS)])

    def test_another_format_named_rar_is_not_opened(self):
        files, run = self._rar(b"ustar")
        self.assertEqual(files, [])
        run.assert_not_called()

    def _zip(self, members) -> bytes:
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
            for name, data in members.items():
                archive.writestr(name, data)
        return buffer.getvalue()

    def test_a_zip_that_would_fill_the_memory_is_refused_before_unpacking(self):
        from ui import callbacks_samples

        bomb = self._zip({"a_R1.fastq": b"\0" * 5_000_000})
        self.assertLess(len(bomb), 10_000)
        content = ["data:;base64," + base64.b64encode(bomb).decode()]
        with patch.object(callbacks_samples, "_memory_for_uploads", return_value=1_000_000), \
                self.assertRaisesRegex(callbacks_samples.ArchiveRefused, "Nothing was loaded"):
            callbacks_samples._extract_and_collect_fastqs(content, ["a.zip"], None)
        with patch.object(callbacks_samples, "_memory_for_uploads", return_value=10_000_000):
            self.assertEqual(len(callbacks_samples._extract_and_collect_fastqs(content, ["a.zip"], None)), 1)

    def test_a_zip_that_would_fill_the_disk_is_refused_before_unpacking(self):
        from ui import callbacks_samples

        archive = self.base / "a.zip"
        archive.write_bytes(self._zip({"x/a_R1.fastq": self.READS, "notes.txt": "n", "__MACOSX/._a_R1.fastq": "m"}))
        with patch.object(callbacks_samples, "DISK_RESERVE_BYTES", 1 << 62), self.assertRaises(callbacks_samples.ArchiveRefused):
            callbacks_samples._move_into_run([archive], self.run / "input")
        self.assertEqual(list((self.run / "input").iterdir()), [])
        written = callbacks_samples._move_into_run([archive], self.run / "input")
        self.assertEqual([item["filename"] for item in written], ["a_R1.fastq"])


class DownloadTests(_Folders):
    def _get(self, url):
        from app import create_app

        return create_app().server.test_client().get(url)

    def test_only_files_of_a_run_are_served(self):
        for name in ("queue.sqlite", "_uploads/abcdefgh/S1_R1.fastq", "_projects/proj_1/project.json"):
            path = self.runs / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("x", encoding="utf-8")
            self.assertEqual(self._get(f"/runs/{name}").status_code, 404, name)
        response = self._get(f"/runs/project/{RUN_ID}/databases/otu/taxonomy_summary.csv")
        self.assertEqual((response.status_code, response.data), (200, self.table.read_bytes()))

    def test_the_zip_of_a_run_holds_only_its_files(self):
        reads = self.reads / "S1_R1.fastq"
        reads.write_text("reads", encoding="utf-8")
        in_place = self.run / "S1_R1_trimmed.fastq"
        in_place.symlink_to(reads)
        leading_out = self.run / "table.csv"
        leading_out.symlink_to(self.secret)
        files = {"a": str(self.table), "b": str(self.secret), "c": str(in_place), "d": str(leading_out)}
        state = {"db_record": {"outputs": {"taxonomy": {"files": files}}}}
        (self.run / "progress.json").write_text(json.dumps(state), encoding="utf-8")
        response = self._get(f"/download/run_zip?run_dir={self.run}")
        names = zipfile.ZipFile(io.BytesIO(response.data)).namelist()
        self.assertEqual(sorted(Path(name).name for name in names), ["PROVENANCE.txt", "S1_R1_trimmed.fastq", "methods.md", "references.bib", "taxonomy_summary.csv"])

    def test_messages_in_the_record_are_kept(self):
        record = {"error_message": "vsearch: failed", "n": 3, "files": {"x": str(self.run / "missing.csv")}}
        self.assertEqual(only_inside_run(record, self.run), record)


class CleanupTests(_Folders):
    def test_the_end_of_a_run_deletes_no_other_run(self):
        """A project named "runs" lost every run but its newest."""
        from core.storage import _apply_cleanup_post_run

        folders = [self.runs / "runs" / name for name in ("20260101T000000Z", "20260202T000000Z", "20260303T000000Z")]
        for folder in folders:
            folder.mkdir(parents=True)
            (folder / "progress.json").write_text("{}", encoding="utf-8")
        self.assertTrue(_apply_cleanup_post_run(str(self.runs), str(folders[-1])))
        self.assertTrue(all((folder / "progress.json").exists() for folder in folders))


class SourceTests(unittest.TestCase):
    """No command goes through a shell, where a file name could become a command."""

    FORBIDDEN = {
        ("os", "system"), ("os", "popen"), ("subprocess", "getoutput"), ("subprocess", "getstatusoutput"),
        ("asyncio", "create_subprocess_shell"), ("pickle", "load"), ("pickle", "loads"),
    }

    @classmethod
    def problems(cls, source: str) -> list:
        found = []
        for node in ast.walk(ast.parse(source)):
            if not isinstance(node, ast.Call):
                continue
            for keyword in node.keywords:
                if keyword.arg == "shell" and not (isinstance(keyword.value, ast.Constant) and keyword.value.value is False):
                    found.append((node.lineno, "shell="))
            function = node.func
            if isinstance(function, ast.Attribute) and isinstance(function.value, ast.Name) and (function.value.id, function.attr) in cls.FORBIDDEN:
                found.append((node.lineno, f"{function.value.id}.{function.attr}"))
            if isinstance(function, ast.Name) and function.id in ("eval", "exec"):
                found.append((node.lineno, function.id))
        return found

    def test_the_check_sees_each_of_them(self):
        for line in ("subprocess.run(x, shell=True)", "run(x, shell=flag)", "os.system(x)", "os.popen(x)", "eval(x)", "pickle.load(x)"):
            self.assertEqual(len(self.problems(line)), 1, line)
        self.assertEqual(self.problems("subprocess.run(['ls'], shell=False)"), [])

    def test_none_in_the_code(self):
        folders = ("analysis", "core", "databases", "phylo", "preprocess", "qc", "scripts", "ui")
        files = [*ROOT.glob("*.py"), *(path for folder in folders for path in (ROOT / folder).rglob("*.py"))]
        self.assertGreater(len(files), 80)
        found = {str(path.relative_to(ROOT)): self.problems(path.read_text(encoding="utf-8")) for path in files}
        self.assertEqual({name: problems for name, problems in found.items() if problems}, {})


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
