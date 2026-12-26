"""Which state of each reference database a run searched (plan task 0.5, thesis 4.7.1).

NCBI rebuilds core_nt continually and a local BLAST database is whatever was downloaded,
so a run record without the database's own account of itself cannot explain why two runs
a month apart differ. Each NCBI search now leaves ncbi_search.json beside its results,
and a local BOLD reference named after a BOLD snapshot carries that name in the record.
"""

from __future__ import annotations

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from test_ncbi_urlapi import QUERY, sample_xml


class UrlApiSearchInfoTests(unittest.TestCase):
    def test_the_url_api_search_records_what_ncbi_reported(self):
        from databases.ncbi_db import SEARCH_INFO_FILE, NCBIConfig, run_blast

        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            query = tmp / "otus.fasta"
            query.write_text(f">OTU1;size=156789 extra\n{QUERY}\n", encoding="utf-8")
            config = NCBIConfig(use_remote=True, remote_method="urlapi", timeout=60)
            with patch("databases.ncbi_db._qblast_xml", return_value=sample_xml()), \
                    patch("databases.ncbi_db._accession_taxids", return_value={}), \
                    patch("databases.ncbi_db._taxid_names", return_value={}):
                result = run_blast(query, config, tmp / "ncbi")
            self.assertTrue(result.success, result.error_message)
            self.assertEqual(result.files["ncbi_search_info"].name, SEARCH_INFO_FILE)
            info = json.loads(result.files["ncbi_search_info"].read_text(encoding="utf-8"))
            log = result.files["log"].read_text(encoding="utf-8")

        self.assertEqual(info["route"], "urlapi")
        self.assertEqual(info["database"], "core_nt")
        (batch,) = info["batches"]
        self.assertEqual(batch["database"], "core_nt")
        self.assertEqual(batch["blast_version"], "BLASTN 2.17.0+")
        self.assertEqual((batch["db_sequences"], batch["db_letters"]), (1, 1))
        self.assertRegex(batch["searched_at"], r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z$")
        self.assertIn("db core_nt", log)


class LocalDatabaseInfoTests(unittest.TestCase):
    # blastdbcmd -info, as BLAST+ 2.17.0 prints it for a downloaded database.
    INFO = (
        "Database: Nucleotide sequences from the core_nt database\n"
        "\t1,234,567 sequences; 9,876,543,210 total bases\n"
        "\n"
        "Date: Dec 1, 2026  10:03 AM\tLongest sequence: 99,999 bases\n"
    )

    def test_blastdbcmd_info_is_parsed(self):
        import databases.ncbi_db as ncbi

        completed = subprocess.CompletedProcess(["blastdbcmd"], 0, stdout=self.INFO, stderr="")
        with patch.object(ncbi, "_blastdbcmd_path", return_value="/usr/bin/blastdbcmd"), \
                patch.object(ncbi.subprocess, "run", return_value=completed):
            info = ncbi._local_database_info("/data/blast_db/core_nt")
        self.assertEqual(info["title"], "Nucleotide sequences from the core_nt database")
        self.assertEqual(info["date"], "Dec 1, 2026  10:03 AM")
        self.assertEqual((info["db_sequences"], info["db_letters"]), (1234567, 9876543210))

    def test_a_missing_blastdbcmd_is_said_not_hidden(self):
        import databases.ncbi_db as ncbi

        with patch.object(ncbi, "_blastdbcmd_path", return_value=None):
            self.assertEqual(ncbi._local_database_info("/x"), {"blastdbcmd": "not installed"})

    def test_a_local_search_writes_the_database_info(self):
        import databases.ncbi_db as ncbi

        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            query = tmp / "otus.fasta"
            query.write_text(f">OTU1;size=156789 extra\n{QUERY}\n", encoding="utf-8")
            config = ncbi.NCBIConfig(use_remote=False, local_db_path=tmp / "core_nt")
            completed = subprocess.CompletedProcess(["blastn"], 0, stdout="", stderr="")
            with patch.object(ncbi.NCBIConfig, "validate", return_value=[]), \
                    patch.object(ncbi.subprocess, "run", return_value=completed), \
                    patch.object(ncbi, "_local_database_info", return_value={"date": "Dec 1, 2026  10:03 AM"}):
                result = ncbi.run_blast(query, config, tmp / "ncbi")
            info = json.loads(result.files["ncbi_search_info"].read_text(encoding="utf-8"))
        self.assertEqual(info["route"], "local")
        self.assertEqual(info["date"], "Dec 1, 2026  10:03 AM")


class BoldSnapshotTests(unittest.TestCase):
    def test_the_snapshot_is_read_from_the_file_or_folder_name(self):
        from core.export import bold_snapshot_name

        self.assertEqual(bold_snapshot_name("/refs/BOLD_Public.03-Jul-2026.fasta"), "BOLD_Public.03-Jul-2026")
        self.assertEqual(bold_snapshot_name("/refs/BOLD_Public.3-Jul-2026/coi.fasta"), "BOLD_Public.3-Jul-2026")
        self.assertIsNone(bold_snapshot_name("/refs/my_coi_reference.fasta"))

    def test_the_run_record_names_the_snapshot_of_a_local_bold(self):
        import ui.callbacks_progress as progress
        from core.export import render_provenance
        from test_run_provenance_recorded import _fixture_config

        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            bold = tmp / "BOLD_Public.03-Jul-2026.fasta"
            bold.write_text(">a\nACGT\n", encoding="utf-8")
            run_config, run_config_data = _fixture_config(tmp / "run", ["silva"], ["databases"])
            run_config.vsearch_params["custom_db_path"] = str(bold)
            fake_paths = SimpleNamespace(silva=None, pr2=None, pr2_tax=None, pr2_dada2=None, bold_dir=None, blast=None)
            with patch.object(progress, "get_db_paths", return_value=fake_paths):
                block = progress._run_provenance(run_config, run_config_data)
        (entry,) = [e for e in block["references"] if e["source"] == "custom"]
        self.assertEqual(entry["snapshot"], "BOLD_Public.03-Jul-2026")
        self.assertIn("           snapshot: BOLD_Public.03-Jul-2026", render_provenance(block, []))


if __name__ == "__main__":
    unittest.main()
