"""Plan 3.7: a run the disk cannot hold does not start; intermediate files can go; a large
tree is built with FastTree."""

import gzip
import os
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from core import disk
from core.models import AnalysisBranch, PhyloMode, RunConfig, StepOutput


def _fastq_gz(path: Path, reads: int = 2000) -> Path:
    rng = random.Random(1)
    with gzip.open(path, "wt") as handle:
        for index in range(reads):
            seq = "".join(rng.choice("ACGT") for _ in range(150))
            handle.write(f"@r{index}\n{seq}\n+\n{'I' * 150}\n")
    return path


class EstimateTests(unittest.TestCase):
    def test_the_uncompressed_size_is_estimated_from_the_start_of_the_file(self):
        with tempfile.TemporaryDirectory() as d:
            path = _fastq_gz(Path(d) / "a_R1.fastq.gz", 20000)
            real = len(gzip.open(path).read())
            self.assertAlmostEqual(disk.uncompressed_size(path) / real, 1.0, delta=0.05)
            plain = Path(d) / "b.fastq"
            plain.write_text("@r\nACGT\n+\nIIII\n")
            self.assertEqual(disk.uncompressed_size(plain), plain.stat().st_size)

    def test_the_estimate_follows_the_stages_and_the_branch(self):
        with tempfile.TemporaryDirectory() as d:
            path = _fastq_gz(Path(d) / "a_R1.fastq.gz")
            reads = disk.uncompressed_size(path)
            vsearch = disk.estimate_run_bytes([path])
            self.assertEqual(vsearch, int(reads * (disk.PREPROCESS_FACTOR + disk.VSEARCH_FACTOR)) + disk.MARGIN_BYTES)
            self.assertGreater(disk.estimate_run_bytes([path], "both"), vsearch)
            self.assertEqual(disk.estimate_run_bytes([path], stages={"preprocess": False, "analysis": False}), 0)

    def test_a_run_that_does_not_fit_is_refused_with_what_is_missing(self):
        with tempfile.TemporaryDirectory() as d:
            path = _fastq_gz(Path(d) / "a_R1.fastq.gz")
            with patch.object(disk, "free_bytes", lambda folder: 100 * 1024**2):
                problem = disk.disk_problem([path], Path(d) / "run")
            self.assertIn("Not enough disk", problem)
            self.assertIn("0.1 GB are free", problem)
            self.assertEqual(disk.disk_problem([path], Path(d) / "run"), "")  # this machine has room

    def test_the_check_can_be_switched_off(self):
        self.assertTrue(disk.check_disk_enabled({}))
        self.assertFalse(disk.check_disk_enabled({"disk_check": False}))
        with patch.dict(os.environ, {"PARAFISH_DISK_CHECK": "0"}):
            self.assertFalse(disk.check_disk_enabled({}))


class DeleteTests(unittest.TestCase):
    def test_intermediates_go_and_results_and_the_users_reads_stay(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            user_reads = root / "data" / "S1_R1.fastq.gz"
            user_reads.parent.mkdir()
            user_reads.write_bytes(b"reads")
            run = root / "run"
            files = {
                "preprocess/s1/s1_R1_primer.fastq.gz": True,
                "preprocess/s1/merge/s1.assembled.fastq": True,
                "preprocess/s1/cutadapt.json": False,
                "preprocess/metrics/read_tracking.csv": False,
                "analysis/s1/filtered.fasta": True,
                "analysis/pooled/derep.fasta": True,
                "analysis/pooled/map.uc": True,
                "analysis/pooled/otus.fasta": False,
                "analysis/pooled/otu_table.tsv": False,
                "databases/otu/taxonomy_consensus.csv": False,
            }
            for name in files:
                (run / name).parent.mkdir(parents=True, exist_ok=True)
                (run / name).write_bytes(b"x" * 100)
            link = run / "preprocess/s1/s1_R1_trimmed.fastq.gz"
            os.symlink(user_reads, link)
            removed, freed = disk.delete_intermediates(run)
            for name, intermediate in files.items():
                self.assertEqual((run / name).exists(), not intermediate, name)
            self.assertFalse(link.is_symlink())
            self.assertTrue(user_reads.exists())  # a link is removed as a link
            self.assertEqual((removed, freed), (6, 500))


class TreeTests(unittest.TestCase):
    def _run(self, mode, features, fast_above=1000):
        from phylo import phylo_runner

        with tempfile.TemporaryDirectory() as d:
            fasta = Path(d) / "otus.fasta"
            fasta.write_text("".join(f">OTU{index}\nACGT\n" for index in range(features)))
            config = RunConfig(run_id="r", samples=[], branch=AnalysisBranch.VSEARCH)
            config.phylo_mode = mode
            config.phylo_params["fast_above"] = fast_above
            aligned = Path(d) / "aligned.fasta"
            aligned.write_text(">a\nA\n")
            tree = Path(d) / "tree.nwk"
            tree.write_text("(a);")
            calls = []
            mafft = StepOutput("mafft", True, {"aligned_fasta": aligned})
            fasttree = lambda *a, **k: (calls.append("fasttree"), StepOutput("fasttree", True, {"tree_nwk": tree}))[1]  # noqa: E731
            raxml = lambda *a, **k: (calls.append("raxml"), StepOutput("raxml", True, {"best_tree": tree}))[1]  # noqa: E731
            with patch.object(phylo_runner, "run_mafft", lambda *a, **k: mafft), patch.object(phylo_runner, "run_fasttree", fasttree), patch.object(phylo_runner, "run_raxml", raxml):
                result = phylo_runner.run_phylo(fasta, config, Path(d) / "phylo")
            return calls, result

    def test_many_features_get_fasttree_and_say_so(self):
        calls, result = self._run(PhyloMode.HYBRID, 1500)
        self.assertEqual(calls, ["fasttree"])
        self.assertTrue(result.success)
        self.assertIn("1500 features is more than 1000", result.error_message)
        self.assertEqual(result.metrics["switched_to_fasttree"], 1.0)

    def test_few_features_or_no_limit_keep_the_mode(self):
        self.assertEqual(self._run(PhyloMode.HYBRID, 50)[0], ["fasttree", "raxml"])
        self.assertEqual(self._run(PhyloMode.ROBUST, 5000, fast_above=0)[0], ["raxml"])


if __name__ == "__main__":
    unittest.main()


class RunRefusedTests(unittest.TestCase):
    def test_the_run_stops_at_once_and_says_how_much_is_missing(self):
        import sys

        root = Path(__file__).resolve().parent.parent
        sys.path.insert(0, str(root / "scripts"))
        from run_pipeline import PUBLIC_INPUTS, build_stores

        from core.progress_writer import read_progress
        from ui.callbacks_progress import _run_pipeline_thread
        from ui.runtime_state import run_config_from_store

        public = PUBLIC_INPUTS["18s"]
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "run"
            project, samples, data = build_stores(public["samples"], out, ["preprocess", "analysis"], [], "run", {"threads": 1, "primer_preset": public["primer_preset"]}, marker="18S")
            config = run_config_from_store(project, samples, data)
            config.run_id, config.output_dir = "run", out
            with patch.object(disk, "free_bytes", lambda folder: 1024):
                _run_pipeline_thread(config, data, out / "progress.json")
            state = read_progress(out / "progress.json")
            self.assertEqual(state["overall"], "failure")
            self.assertTrue(any("Not enough disk" in line["msg"] for line in state["log_lines"]))
            self.assertFalse((out / "preprocess").exists())  # nothing was started
