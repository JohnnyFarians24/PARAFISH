"""Plan 3.8: the support package explains a failure and starts the same run again, without data."""

from __future__ import annotations

import io
import json
import os
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

import pytest

from conftest import require_tools
from core.failures import run_failures
from core.support_package import MAX_LOG_BYTES, build_support_package, clean_request, clean_text

READS = Path(__file__).resolve().parent / "data" / "public" / "reads"
SEQUENCE = "ACGTTGCAAC" * 12


def _request(run_dir, samples, **run_config):
    return {
        "run_id": Path(run_dir).name,
        "project_data": {
            "active_id": "p1",
            "projects": {
                "p1": {"id": "p1", "project_name": "Mine", "notes": "private notes"},
                "p2": {"id": "p2", "project_name": "Another study"},
            },
        },
        "samples_data": {"samples": samples},
        "run_config_data": {"run_id": Path(run_dir).name, "output_dir": str(run_dir), **run_config},
    }


def _sample(name, r1, r2, **extra):
    return {
        "internal_id": name, "internal_sample_id": name, "display_label": name, "mode": "PE", "kind": "PE", "marker": "18S",
        "selected": True, "r1_path": str(r1), "r2_path": str(r2), "paths": {"r1": str(r1), "r2": str(r2)}, **extra,
    }


def _open(package) -> dict:
    with zipfile.ZipFile(package) as archive:
        assert archive.testzip() is None
        return {name.split("/", 1)[1]: archive.read(name).decode("utf-8") for name in archive.namelist()}


class CleanTextTests(unittest.TestCase):
    def test_sequences_go_and_primers_stay(self):
        primer = "TANACYTCNGGRTGNCCRAARAAYCA"
        text = clean_text(f"cutadapt -g {primer}\nread: {SEQUENCE}\nAlignment of 5 sequences\n")
        self.assertIn(primer, text)
        self.assertNotIn(SEQUENCE[:41], text)
        self.assertIn("Alignment of 5 sequences", text)

    def test_an_alignment_written_in_a_log_goes_whole(self):
        """MAFFT's log ends with the alignment: wrapped lines, gaps, and a short last one."""
        text = clean_text(">OTU1;size=9\n" + "acgt-acgt-" * 6 + "\nacgta---\n>OTU2\nacg\nStrategy: L-INS-i\n")
        self.assertEqual(text, ">OTU1;size=9\n[sequence removed]\n>OTU2\n[sequence removed]\nStrategy: L-INS-i\n")

    def test_passwords_and_the_home_folder(self):
        with patch.dict(os.environ, {"BOLD_PASSWORD": "hunter22", "BOLD_USERNAME": "someone", "HOME": "/home/someperson"}):
            text = clean_text("login someone hunter22 at /home/someperson/refs, /home/someperson2/x")
        self.assertEqual(text, "login [hidden] [hidden] at ~/refs, /home/someperson2/x")


class PackageTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.run = self.base / "runs" / "project" / "20260724T000000Z"
        (self.run / "phylo" / "mafft").mkdir(parents=True)
        (self.run / "analysis").mkdir()
        self.sample = _sample("s1", self.base / "S1_R1.fastq", self.base / "S1_R2.fastq", metadata={"Site": "Secret bay"}, group="Secret bay", host="Gadus morhua")
        (self.base / "S1_R1.fastq").write_text(f"@r\n{SEQUENCE}\n+\n{'I' * 120}\n", encoding="utf-8")
        state = {
            "run_id": self.run.name, "done": True, "overall": "failure", "stages": {"Phylo": "failure"},
            "log_lines": [{"ts": "1", "level": "ERR", "msg": "Phylo otu: MAFFT failed: mafft was stopped by the system (SIGKILL, signal 9)"}],
            "preprocess_record": {"next_samples": [{"internal_id": "s1", "group": "Secret bay", "metadata": {"Site": "Secret bay"}}]},
            "heartbeat": {"pid": 1, "host": "lab-server"}, "run_config": {"parameters": {"threads": 4}},
        }
        (self.run / "progress.json").write_text(json.dumps(state), encoding="utf-8")
        (self.run / "phylo" / "mafft" / "mafft.log").write_text(f"mafft --auto\nKilled\n>OTU1\n{SEQUENCE}\n", encoding="utf-8")
        for name in ("otus.fasta", "otu_matrix.csv", "reads.fastq", "blast.tsv"):
            (self.run / "analysis" / name).write_text(SEQUENCE, encoding="utf-8")
        outside = self.base / "outside.log"
        outside.write_text("OUTSIDE", encoding="utf-8")
        (self.run / "analysis" / "link.log").symlink_to(outside)

    def _package(self, **kwargs):
        return _open(build_support_package(self.run, _request(self.run, [self.sample]), **kwargs))

    def test_contents(self):
        parts = self._package(tool_versions=[("mafft", "7.525")])
        self.assertEqual(
            sorted(parts),
            ["FAILURES.txt", "PROVENANCE.txt", "README.txt", "logs/phylo/mafft/mafft.log", "run_request.json", "run_state.json", "system.json"],
        )
        self.assertIn("Not enough memory", parts["FAILURES.txt"])
        self.assertEqual(json.loads(parts["system.json"])["tool_versions_now"], {"mafft": "7.525"})
        self.assertFalse([name for name, text in parts.items() if "could not be made" in text])

    def test_no_data_in_any_part(self):
        with patch.dict(os.environ, {"BOLD_PASSWORD": "hunter22", "NCBI_API_KEY": "abcdef123"}):
            everything = "\n".join(self._package().values())
        for secret in (SEQUENCE[:41], "Secret bay", "private notes", "Another study", "lab-server", "hunter22", "abcdef123", "OUTSIDE"):
            self.assertNotIn(secret, everything)
        for kept in ("Site", "group 1", "S1_R1.fastq", "Gadus morhua"):
            self.assertIn(kept, everything)

    def test_the_request_kept_with_the_run_wins_over_the_page(self):
        (self.run / "run_request.json").write_text(json.dumps(_request(self.run, [self.sample], marker="18S")), encoding="utf-8")
        parts = _open(build_support_package(self.run, {"run_config_data": {"marker": "COI"}}))
        self.assertEqual(json.loads(parts["run_request.json"])["run_config_data"]["marker"], "18S")

    def test_a_long_log_keeps_its_start_and_its_end(self):
        log = self.run / "phylo" / "mafft" / "mafft.log"
        log.write_text("first line\n" + "progress of the work\n" * 50_000 + "last line\n", encoding="utf-8")
        text = self._package()["logs/phylo/mafft/mafft.log"]
        self.assertTrue(text.startswith("first line") and text.endswith("last line\n") and "the middle left out" in text)
        self.assertLess(len(text), MAX_LOG_BYTES + 200)

    def test_a_broken_part_does_not_cost_the_others(self):
        with patch("core.support_package.system_info", side_effect=OSError("no")):
            parts = self._package()
        self.assertIn("could not be made", parts["system.json"])
        self.assertIn("Not enough memory", parts["FAILURES.txt"])

    def test_a_run_with_no_record_still_gives_a_package(self):
        (self.run / "progress.json").write_text("{", encoding="utf-8")
        self.assertIn("No failure was recorded", self._package()["FAILURES.txt"])

    def test_an_empty_request(self):
        self.assertEqual(clean_request(None)["samples_data"], {"samples": []})


@pytest.mark.tools
class ReproduceTests(unittest.TestCase):
    """The plan's criterion: the package is enough to reproduce the failures of these tests."""

    def _run(self, folder, request):
        from core import run_job, run_queue

        run_queue.write_request(folder, request)
        run_job.run(folder)
        return run_failures(json.loads((folder / "progress.json").read_text(encoding="utf-8")), folder)

    def test_the_failure_comes_back_from_the_package_alone(self):
        require_tools("cutadapt", "vsearch")
        cases = {
            "filtered_to_nothing": {"vsearch_params": {"primer_preset": "18S_V4_TAReuk", "fastq_minlen": 900}},
            "primers": {"vsearch_params": {"primer_preset": "COI_Leray_LoboR1"}},
            "primer_preset": {"vsearch_params": {"primer_preset": "MiCOI"}},
        }
        stages = {"qc": False, "preprocess": True, "analysis": True, "databases": False, "phylo": False}
        reads = {name: (READS / f"SYN18S_{name}_R1.fastq.gz", READS / f"SYN18S_{name}_R2.fastq.gz") for name in ("BLANK", "SPIKED")}
        for code, params in cases.items():
            # The reads under the user's own folder, as on most computers: the package writes "~".
            environment = {"HOME": str(READS.parents[3])}
            with self.subTest(code=code), tempfile.TemporaryDirectory() as folder, patch.dict(os.environ, {**environment, "RUNS_DIR": folder}):
                first = Path(folder) / "project" / "20260101T000000Z"
                samples = [_sample(name.lower(), *paths) for name, paths in reads.items()]
                before = self._run(first, _request(first, samples, marker="18S", analysis_method="vsearch", enabled_stages=stages, **params))
                self.assertIn(code, [item.code for item in before])

                parts = _open(build_support_package(first))
                # 1. The record in it says the same as the run did.
                self.assertEqual([item.code for item in run_failures(json.loads(parts["run_state.json"]))], [item.code for item in before])
                self.assertNotIn(environment["HOME"], parts["run_request.json"])
                # 2. Its request, in a new folder, fails in the same way.
                again = Path(folder) / "project" / "20260102T000000Z"
                after = self._run(again, json.loads(parts["run_request.json"]))
                self.assertEqual([(f.stage, f.code, f.samples) for f in after], [(f.stage, f.code, f.samples) for f in before])


class PageTests(unittest.TestCase):
    """Through Dash's own HTTP protocol."""

    def _post(self, output, values, trigger):
        from app import create_app

        client = create_app().server.test_client()
        dep = next(d for d in client.get("/_dash-dependencies").get_json() if output in d["output"])
        names = [part.rsplit(".", 1) for part in dep["output"].strip(".").split("...")]
        outputs = [{"id": i, "property": p} for i, p in names]
        fill = lambda items: [{"id": i["id"], "property": i["property"], "value": values.get(i["id"])} for i in items]  # noqa: E731
        return client.post("/_dash-update-component", json={
            "output": dep["output"], "outputs": outputs if dep["output"].startswith("..") else outputs[0],
            "inputs": fill(dep["inputs"]), "state": fill(dep["state"]), "changedPropIds": [trigger],
        })

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        environment = patch.dict(os.environ, {"RUNS_DIR": temp.name})
        environment.start()
        self.addCleanup(environment.stop)
        self.run = Path(temp.name) / "project" / "20260724T000000Z"
        self.run.mkdir(parents=True)
        self.config = {"run_id": self.run.name, "output_dir": str(self.run)}

    def _record(self, **state):
        base = {"run_id": self.run.name, "stages": {"QC": "failure"}, "log_lines": [{"ts": "1", "level": "ERR", "msg": "QC: r1 does not exist for s1: /x"}]}
        (self.run / "progress.json").write_text(json.dumps({**base, **state}), encoding="utf-8")

    def _progress(self):
        response = self._post("progress-failures", {"store-run-config": self.config, "progress-overall-status": "x"}, "progress-overall-status.children")
        parts = response.get_json()["response"]
        return json.dumps(parts["progress-failures"]["children"]), parts["support-package-row"]["style"]["display"]

    def test_progress_explains_a_finished_run_and_offers_the_package(self):
        self._record(done=True, overall="failure")
        panel, shown = self._progress()
        self.assertIn("A reads file is not where it was", panel)
        self.assertEqual(shown, "block")

    def test_a_live_or_cancelled_run_has_no_panel(self):
        for state in ({"done": False}, {"done": True, "cancelled": True}):
            self._record(**state)
            self.assertEqual(self._progress()[0], '""')

    def test_the_package_is_downloaded(self):
        import base64

        self._record(done=True, overall="failure")
        response = self._post("download-support-package", {"btn-support-package": 1, "store-run-config": self.config}, "btn-support-package.n_clicks")
        data = response.get_json()["response"]["download-support-package"]["data"]
        self.assertEqual(data["filename"], f"parafish_support_{self.run.name}.zip")
        self.assertIn("A reads file is not where it was", _open(io.BytesIO(base64.b64decode(data["content"])))["FAILURES.txt"])


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
