"""Plan 3.8: each failure with what happened, the probable cause and what to do."""

from __future__ import annotations

import json
import subprocess
import tempfile
import unittest
from pathlib import Path

from core.failures import ERROR, WARNING, _RULES, as_text, explain, readable, run_failures, tool_failure

KILLED = "Command '['/opt/bin/vsearch', '--cluster_size', '/x/derep.fasta']' died with <Signals.SIGKILL: 9>."


def _state(stages, log=(), **records):
    lines = [{"ts": str(index), "level": level, "msg": message} for index, (level, message) in enumerate(log)]
    return {"run_id": "r", "done": True, "overall": "failure", "stages": stages, "log_lines": lines, **records}


def _step(success=False, message=None, name="step", **extra):
    return {"step_name": name, "success": success, "files": {}, "metrics": {}, "error_message": message, "log": None, **extra}


class ExplainTests(unittest.TestCase):
    # The words the runners, the tools and Python really use.
    CASES = {
        "memory": [
            KILLED, "R was killed by the system (signal 9), almost certainly for lack of memory (OOM).",
            "the run's process ended with code -9", "java.lang.OutOfMemoryError: Java heap space",
            "skipped: the database takes 0.8 GB and SINTAX needs about 2.4 GB of RAM, but only 1.0 GB is available.",
            "DADA2 (ASVs) needs about 0.9 GB free just to load the R libraries",
        ],
        "disk": ["OSError: [Errno 28] No space left on device", "Not enough disk for this run: it needs about 8.0 GB"],
        "permission": ["[Errno 13] Permission denied: '/data/runs/x'"],
        "primers": ["cutadapt did not find the primers in 92% of the reads of s1", "The reads do not carry the run's primers (A / C) in 3 sample(s)"],
        "primer_preset": ["Unknown primer preset 'MiCOI' (known: a, b)."],
        "primer_missing": ["no automatic primer pair for COI: primers were not removed."],
        "damaged_reads": [
            "Compressed file ended before the end-of-stream marker was reached",
            "cutadapt failed (cutadapt ended with exit code 1: EOFError: ...) — reads pass through with primers left in.",
        ],
        "unpaired": ["Paired-end sample with no valid R2: s1", "Reads are improperly paired."],
        "reads_missing": ["QC: r1 does not exist for s1: /x_R1.fastq", "Assembled FASTQ not found: /x."],
        "trimmed_to_nothing": ["Trimming produced 0 reads. Check the MINLEN parameter and the adapter file."],
        "filtered_to_nothing": ["Filtering produced 0 reads. Check fastq_maxee/fastq_minlen."],
        "no_otus": ["Global clustering produced 0 OTUs after chimera removal."],
        "few_sequences": ["FASTA has 2 sequences; phylo needs at least 4"],
        "stage_before": ["Databases: the analysis produced no feature set (OTU/ASV)"],
        "remote": ["NCBI did not answer within 1800s (URL API, db=nt).", "BLAST exceeded the 1800s timeout.", "HTTPError: 503 Service Unavailable"],
        "remote_refused": ["NCBI refused the search for exceeding the public CPU quota (SIGXCPU)"],
        "blast_tls": ["the installed blastn cannot talk to NCBI (TLS/MBEDTLS error)"],
        "tool_missing": ["FastQC not found: [Errno 2] No such file or directory: 'fastqc'", "[Errno 2] No such file or directory: '/opt/bin/vsearch'"],
        "reference": ["Databases: SILVA is selected but its reference was not found (DB_SILVA_PATH is not set): not used"],
        "no_taxonomy": ["No taxonomy source succeeded."],
        "primers_left": ["cutadapt failed (cutadapt ended with exit code 2) — reads pass through with primers left in."],
        "unknown": ["mafft ended with exit code 3: boom", "", None],
    }

    def test_known_messages(self):
        for code, messages in self.CASES.items():
            for message in messages:
                with self.subTest(message=message):
                    self.assertEqual(explain(message).code, code)

    def test_every_rule_has_a_cause_and_an_action(self):
        self.assertEqual(len({rule.code for rule in _RULES}), len(_RULES))
        for rule in _RULES:
            self.assertTrue(rule.title and rule.cause.endswith(".") and rule.action.endswith("."), rule.code)

    def test_the_log_decides_only_when_the_message_says_nothing(self):
        self.assertEqual(explain("the step failed", "x\nwrite error: No space left on device\n").code, "disk")
        self.assertEqual(explain("Trimming produced 0 reads.", "No space left on device").code, "trimmed_to_nothing")
        # Words that are not unmistakable are not looked for in a log.
        self.assertEqual(explain("the step failed", "primers not removed; reads truncated to 240 bases").code, "unknown")

    def test_a_command_line_becomes_a_sentence(self):
        self.assertEqual(readable(KILLED), "vsearch was stopped by the system (SIGKILL, signal 9)")
        self.assertEqual(readable("X failed: Command '['/a/mafft', '--auto']' returned non-zero exit status 3."), "X failed: mafft ended with exit code 3")
        self.assertEqual(readable("Command '['/a/cutadapt', '-j', '8', '--js"), "cutadapt failed")
        self.assertLessEqual(len(readable("x" * 5000)), 400)

    def test_the_last_words_of_the_program_are_kept(self):
        error = subprocess.CalledProcessError(1, ["/a/vsearch", "--x"], "", "Reading\nFatal error: No space left on device\n\n")
        self.assertEqual(tool_failure(error), "vsearch ended with exit code 1: Fatal error: No space left on device")
        java = subprocess.CalledProcessError(1, ["fastqc"], "", "Picked up JAVA_TOOL_OPTIONS: -Dx=y\nUnexpected end of file\n\tat java.base/Thread.run\n")
        self.assertEqual(tool_failure(java), "fastqc ended with exit code 1: Unexpected end of file")


class RunFailuresTests(unittest.TestCase):
    def test_a_run_without_failures(self):
        self.assertEqual(run_failures(_state({"QC": "success"}, [("OK", "FastQC s1: OK")])), [])
        self.assertEqual(run_failures(None), [])

    def test_the_same_failure_in_several_samples_is_one_entry(self):
        records = {"preprocess_record": {"outputs": {s: {} for s in ("s_1", "s_10", "s_2")}}}
        log = [("RUN", "Starting Preprocess stage")] + [("ERR", f"Trimmomatic {s}: Trimming produced 0 reads.") for s in ("s_1", "s_10", "s_2")]
        found = run_failures(_state({"Preprocess": "failure"}, log, **records))
        self.assertEqual([(f.stage, f.code, f.samples) for f in found], [("Preprocess", "trimmed_to_nothing", ["s_1", "s_10", "s_2"])])

    def test_missing_primers_come_from_cutadapts_counts(self):
        def sample(kept):
            return {"cutadapt": _step(True, name="cutadapt", metrics={"primers_removed": 1.0, "input_reads": 1000.0, "output_reads": kept})}

        records = {"preprocess_record": {"outputs": {"bad": sample(80.0), "good": sample(900.0)}}}
        found = run_failures(_state({"Preprocess": "success"}, **records))
        self.assertEqual([(f.code, f.samples, f.severity) for f in found], [("primers", ["bad"], WARNING)])
        self.assertIn("92% of the reads", found[0].message)

    def test_a_failure_in_a_stage_that_delivered_is_a_warning(self):
        log = [("RUN", "Starting Analysis stage"), ("ERR", f"DADA2 failed: {KILLED}")]
        self.assertEqual(run_failures(_state({"Analysis": "success"}, log))[0].severity, WARNING)
        self.assertEqual(run_failures(_state({"Analysis": "failure"}, log))[0].severity, ERROR)

    def test_the_consequence_comes_after_the_cause(self):
        log = [
            ("RUN", "Starting Analysis stage"),
            ("ERR", "Analysis: no sample produced filtered reads for VSEARCH."),
            ("ERR", "VSEARCH filter s1: Filtering produced 0 reads."),
            ("ERR", "Databases: the analysis produced no feature set (OTU/ASV)"),
        ]
        found = run_failures(_state({"Analysis": "failure", "Databases": "failure"}, log))
        self.assertEqual([f.code for f in found], ["filtered_to_nothing", "no_reads_left", "stage_before"])

    def test_too_few_sequences_is_said_once(self):
        log = [("ERR", "Phylo otu: FASTA has 1 sequences; phylo needs at least 4"), ("ERR", "Phylo: no feature set has enough sequences")]
        self.assertEqual([f.code for f in run_failures(_state({"Phylo": "failure"}, log))], ["few_sequences"])

    def test_a_crash_names_its_stage(self):
        state = _state({"QC": "success", "Preprocess": "failure", "Pipeline": "failure"}, [("ERR", "Pipeline crashed: [Errno 28] No space left on device")])
        state["crash"] = {"stage": "Preprocess", "type": "OSError", "message": "", "traceback": ""}
        self.assertEqual([(f.stage, f.code) for f in run_failures(state)], [("Preprocess", "disk")])

    def test_a_killed_run(self):
        state = {**_state({"QC": "success", "Databases": "interrupted"}), "done": False, "interrupted": True, "interrupted_reason": "the run's process ended with code -9"}
        (found,) = run_failures(state)
        self.assertEqual((found.stage, found.code), ("Databases", "interrupted"))
        self.assertIn("memory", found.cause)
        del state["interrupted_reason"]
        self.assertIn("restarted", run_failures(state)[0].cause)

    def test_every_failed_stage_says_something(self):
        """Even one whose failure nobody wrote down."""
        for stage in ("QC", "Preprocess", "Analysis", "Databases", "Phylo", "Pipeline"):
            (found,) = run_failures(_state({stage: "failure"}))
            self.assertTrue(found.stage == stage and found.cause and found.action)

    def test_sources_that_failed_are_named_and_the_others_are_not(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "databases" / "source_status.csv"
            path.parent.mkdir()
            path.write_text("source,status,detail\nSILVA,failed,out of memory (OOM)\nPR2,ok,5/5\nBOLD,not_applicable,x\nNCBI,no_hits,y\n", encoding="utf-8")
            step = _step(True, files={"source_status_csv": str(path)})
            (found,) = run_failures(_state({"Databases": "success"}, db_record={"outputs": {"taxonomy_by_set": {"otu": step, "asv": step}}}), folder)
        self.assertEqual((found.code, found.severity, found.log), ("memory", WARNING, "databases/source_status.csv"))
        self.assertTrue(found.message.startswith("SILVA failed"))

    def test_as_text(self):
        text = as_text(run_failures(_state({"QC": "failure"}, [("ERR", "QC: r1 does not exist for s1: /x")])))
        for part in ("FAILED  QC", "What happened:", "Samples: s1", "Probable cause:", "What to do:"):
            self.assertIn(part, text)


class RecordTests(unittest.TestCase):
    def test_a_killed_source_is_not_reported_as_finding_nothing(self):
        from databases.taxonomy_runner import _reconcile_source_status

        with tempfile.TemporaryDirectory() as folder:
            table = Path(folder) / "silva.csv"
            table.write_text("ASV_ID,Taxonomy\n", encoding="utf-8")  # what a killed SINTAX leaves
            entry = {"source": "SILVA", "status": "failed", "detail": "out of memory (OOM)", "key": "SILVA", "raw": table}
            (row,) = _reconcile_source_status([dict(entry)], {}, 5, marker="18S")
            self.assertEqual((row["status"], row["detail"]), ("failed", "out of memory (OOM)"))
            (row,) = _reconcile_source_status([{**entry, "status": "no_hits"}], {}, 5, marker="18S")
            self.assertEqual(row["status"], "no_hits")

    def test_a_damaged_file_fails_its_sample_and_does_not_raise(self):
        import gzip

        from core.models import AnalysisBranch, AnalysisMode, Marker, RunConfig, Sample, SamplePaths
        from preprocess.trimmomatic_runner import run_trimmomatic
        from unittest.mock import patch

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "s_R1.fastq.gz"
            path.write_bytes(gzip.compress(b"@r\nACGTACGT\n+\nIIIIIIII\n" * 500)[:60])
            sample = Sample(internal_id="s", display_label="s", mode=AnalysisMode.PE, marker=next(iter(Marker)), paths=SamplePaths(r1=path, r2=path))
            with patch("preprocess.trimmomatic_runner.quality_trim_skipped", return_value=True):
                result = run_trimmomatic(sample, RunConfig(run_id="r", samples=[sample], branch=AnalysisBranch.VSEARCH, output_dir=Path(folder)))
        self.assertFalse(result.success)
        self.assertEqual(explain(result.error_message).code, "damaged_reads")


class PanelTests(unittest.TestCase):
    STATE = _state({"QC": "failure", "Databases": "success"}, [("ERR", "QC: r1 does not exist for s1: /x"), ("ERR", "Databases: SILVA reference was not found")])

    def _text(self, component):
        return json.dumps(component.to_plotly_json(), default=lambda c: c.to_plotly_json()) if component else ""

    def test_the_panel_shows_cause_and_action(self):
        from ui.components.failures import failures_panel

        text = self._text(failures_panel(self.STATE))
        for part in ("What went wrong and what to do", "Probable cause", "What to do", "failure-error", "failure-warning"):
            self.assertIn(part, text)

    def test_a_stage_page_shows_only_its_own(self):
        from ui.components.failures import failures_panel

        self.assertNotIn("SILVA", self._text(failures_panel(self.STATE, stage="QC")))
        self.assertIn("The run finished, with warnings", self._text(failures_panel(self.STATE, stage="Databases")))
        self.assertEqual(failures_panel(self.STATE, stage="Phylo"), "")


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
