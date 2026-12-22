"""Plan 3.5: reads and references are read in place from the configured data folders, and
nothing outside them can be opened from the page."""

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from core import data_roots
from core.data_roots import OutsideDataRoots


class DataRootTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        base = Path(self.tmp.name).resolve()
        self.root = base / "sequencing"
        self.run = self.root / "guadiana" / "MiCOI"
        self.run.mkdir(parents=True)
        for name in ("S1_R1.fastq.gz", "S1_R2.fastq.gz", "S2_R1.fastq.gz", "S2_R2.fastq.gz", "notes.txt"):
            (self.run / name).write_bytes(b"@r\nACGT\n+\nIIII\n")
        (self.root / "refs").mkdir()
        (self.root / "refs" / "fish_coi.fasta.gz").write_bytes(b"x")
        self.outside = base / "private"
        self.outside.mkdir()
        (self.outside / "secret_R1.fastq.gz").write_bytes(b"x")
        self.roots = [self.root]

    def tearDown(self):
        self.tmp.cleanup()

    def test_roots_from_the_environment(self):
        value = f"Reads={self.root}:{self.outside / 'missing'}:{self.root}"
        self.assertEqual(data_roots.data_roots(value), [self.root])  # missing dropped, duplicates once
        self.assertEqual(data_roots.root_labels(value)[self.root], "Reads")
        self.assertEqual(data_roots.data_roots(""), [])

    def test_paths_outside_are_refused(self):
        for path in (self.outside, self.outside / "secret_R1.fastq.gz", self.run / ".." / ".." / ".." / "private", Path("/etc/passwd"), self.root / "nope"):
            with self.subTest(path=str(path)):
                with self.assertRaises(OutsideDataRoots):
                    data_roots.resolve_within(path, self.roots)
        with self.assertRaises(OutsideDataRoots):
            data_roots.resolve_within(self.run, [])  # nothing configured, nothing readable
        self.assertEqual(data_roots.resolve_within(self.run / ".." / "MiCOI", self.roots), self.run)

    def test_a_link_leading_out_is_refused_and_not_listed(self):
        link = self.run / "escape"
        os.symlink(self.outside, link)
        with self.assertRaises(OutsideDataRoots):
            data_roots.resolve_within(link, self.roots)
        with self.assertRaises(OutsideDataRoots):
            data_roots.list_folder(link, self.roots)
        self.assertNotIn("escape", [entry.name for entry in data_roots.list_folder(self.run, self.roots)])
        os.symlink(self.outside / "secret_R1.fastq.gz", self.run / "S9_R1.fastq.gz")
        self.assertNotIn("S9_R1.fastq.gz", [item["filename"] for item in data_roots.fastq_files(self.run, self.roots)])

    def test_listing_and_fastq_files(self):
        entries = data_roots.list_folder(self.root / "guadiana", self.roots)
        self.assertEqual([(entry.name, entry.is_dir, entry.fastq_inside) for entry in entries], [("MiCOI", True, 4)])
        files = data_roots.fastq_files(self.run, self.roots)
        self.assertEqual([item["filename"] for item in files], ["S1_R1.fastq.gz", "S1_R2.fastq.gz", "S2_R1.fastq.gz", "S2_R2.fastq.gz"])
        self.assertTrue(all(item["in_place"] and item["path"].startswith(str(self.run)) for item in files))

    def test_references(self):
        found = data_roots.reference_files(self.roots)
        self.assertEqual([item["filename"] for item in found], ["fish_coi.fasta.gz"])

    def test_samples_point_at_the_files_where_they_are(self):
        from ui.callbacks_samples import _samples_from_files

        runs = Path(self.tmp.name) / "runs"
        with patch("core.project_store.save_project_bundle"):
            store, _config, _status = _samples_from_files(
                data_roots.fastq_files(self.run, self.roots), runs, {"project_name": "p"}, None, "Loaded", None, str(self.run)
            )
        samples = store["samples"]
        self.assertEqual(len(samples), 2)
        self.assertEqual({sample["display_label"] for sample in samples}, {"S1", "S2"})
        for sample in samples:
            self.assertTrue(sample["r1_path"].startswith(str(self.run)))
            self.assertTrue(sample["r2_path"].startswith(str(self.run)))
        self.assertFalse(runs.exists() and any(runs.rglob("*.fastq.gz")))  # nothing copied


if __name__ == "__main__":
    unittest.main()
