"""A primer preset PARAFISH does not know is refused, not taken for "no primers".

resolve_primers answers ("", "") both for the deliberate opt-out and for a preset it does not
know, so a run asked for "MiCOI" (the assay's name, not a preset: "COI_Leray") kept the primers
on every read without a word, and the primer check passed it.
"""

import sys
import tempfile
import unittest
from pathlib import Path

from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths
from preprocess.cutadapt_runner import run_cutadapt, unknown_preset
from preprocess.primer_check import run_problems

ROOT = Path(__file__).resolve().parent.parent


def _config(**params):
    sample = Sample("s1", "s1", SamplePaths(r1=Path("/nonexistent_R1.fq"), r2=Path("/nonexistent_R2.fq")), AnalysisMode.PE, Marker.COI)
    config = RunConfig(run_id="r", samples=[sample], branch=AnalysisBranch.VSEARCH)
    config.vsearch_params.update(params)
    return config


class UnknownPresetTests(unittest.TestCase):
    def test_what_counts_as_unknown(self):
        self.assertEqual(unknown_preset(_config(primer_preset="MiCOI")), "MiCOI")
        for preset in ("COI_Leray", "auto", ""):
            self.assertEqual(unknown_preset(_config(primer_preset=preset)), "", preset)
        self.assertEqual(unknown_preset(_config(primer_preset="MiCOI", primer_fwd="ACGT", primer_rev="TTTT")), "")  # typed primers win

    def test_refused_before_the_run_even_with_the_read_check_off(self):
        for params in ({"primer_preset": "MiCOI"}, {"primer_preset": "MiCOI", "primer_check_min_pct": 0}):
            problems = run_problems(_config(**params))
            self.assertEqual(len(problems), 1)
            self.assertIn("Unknown primer preset 'MiCOI'", problems[0])
            self.assertIn("COI_Leray", problems[0])

    def test_the_primer_step_fails(self):
        result = run_cutadapt(_config(primer_preset="MiCOI").samples[0], _config(primer_preset="MiCOI"))
        self.assertFalse(result.success)
        self.assertIn("Unknown primer preset", result.error_message)

    def test_the_run_stops_with_the_reason(self):
        sys.path.insert(0, str(ROOT / "scripts"))
        from run_pipeline import PUBLIC_INPUTS, build_stores

        from core.progress_writer import read_progress
        from ui.callbacks_progress import _run_pipeline_thread
        from ui.runtime_state import run_config_from_store

        public = PUBLIC_INPUTS["18s"]
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "run"
            project, samples, data = build_stores(public["samples"], out, ["preprocess"], [], "run", {"threads": 1, "primer_preset": "V4_typo"}, marker="18S")
            config = run_config_from_store(project, samples, data)
            config.run_id, config.output_dir = "run", out
            _run_pipeline_thread(config, data, out / "progress.json")
            state = read_progress(out / "progress.json")
        self.assertEqual(state["overall"], "failure")
        self.assertTrue(any("Unknown primer preset 'V4_typo'" in line["msg"] for line in state["log_lines"]))


if __name__ == "__main__":
    unittest.main()
