"""Plan 3.6: a remote search that fails half-way is finished later without asking the same again.

GenBank is replaced at the function that sends the request. For BOLD the real BOLDigger3 runs,
against a small server on this machine that answers as BOLD does and can be cut in the middle.
"""

from __future__ import annotations

import json
import os
import re
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pandas as pd
import pytest

from core.failures import explain
from databases import bold_db, ncbi_db, remote_cache
from databases.remote_cache import Answers


@pytest.fixture(autouse=True)
def runs(monkeypatch, tmp_path):
    monkeypatch.setenv("RUNS_DIR", str(tmp_path / "runs"))
    monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "30")
    return tmp_path / "runs"


def _sequence(number: int) -> str:
    return "".join("ACGT"[(number >> (2 * position)) & 3] for position in range(8)) * 20


def _fasta(path: Path, numbers, prefix="OTU") -> Path:
    path.write_text("".join(f">{prefix}{number};size={number + 1}\n{_sequence(number)}\n" for number in numbers))
    return path


class TestAnswers:
    def test_an_answer_is_found_by_sequence_source_and_settings(self):
        Answers("NCBI", {"db": "nt"}).put({"ACGT": [1], "TTTT": []})
        kept = Answers("NCBI", {"db": "nt"}).get(["acgt", "TTTT", "GGGG"])
        assert {name: answer for name, (answer, _) in kept.items()} == {"acgt": [1], "TTTT": []}
        assert Answers("NCBI", {"db": "core_nt"}).get(["ACGT"]) == {} and Answers("BOLD", {"db": "nt"}).get(["ACGT"]) == {}

    def test_an_old_answer_is_asked_again(self, monkeypatch):
        answers = Answers("NCBI", {})
        answers.put({"A": [1]}, time.time() - 31 * 86400)
        answers.put({"C": [2]}, time.time() - 29 * 86400)
        assert set(Answers("NCBI", {}).get(["A", "C"])) == {"C"}
        assert Answers("NCBI", {}, since=time.time()).get(["A", "C"]) == {}
        monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "60")
        assert set(Answers("NCBI", {}).get(["A", "C"])) == {"A", "C"}

    def test_zero_days_keeps_nothing(self, monkeypatch, runs):
        monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "0")
        Answers("NCBI", {}).put({"A": [1]})
        assert not (runs / "remote_answers.sqlite").exists() and Answers("NCBI", {}).get(["A"]) == {}

    def test_a_broken_file_only_costs_the_saving(self, runs):
        runs.mkdir()
        (runs / "remote_answers.sqlite").write_text("this is not a database, and it is long enough to be read as one" * 20)
        answers = Answers("NCBI", {})
        answers.put({"A": [1]})
        assert answers.get(["A"]) == {} and answers.problem

    def test_many_sequences(self):
        everything = {_sequence(number): [number] for number in range(1500)}
        Answers("NCBI", {}).put(everything)
        assert len(Answers("NCBI", {}).get(everything)) == 1500

    def test_one_search_at_a_time(self):
        order, said = [], []

        def second():
            with remote_cache.turn("BOLD", said.append):
                order.append("second")

        with remote_cache.turn("BOLD"):
            with remote_cache.turn("NCBI"):  # another service does not wait
                order.append("other")
            thread = threading.Thread(target=second)
            thread.start()
            time.sleep(0.3)
            order.append("first")
        thread.join(5)
        assert order == ["other", "first", "second"] and "waiting, because another run is asking it" in said[0]


# ── GenBank ─────────────────────────────────────────────────────────────────

def _blast_xml(fasta: str, only=None) -> str:
    from tests.test_ncbi_urlapi import _hit, _hsp, _iteration

    records = [part.split("\n") for part in fasta.split(">")[1:]]
    iterations = []
    for number, (header, sequence, *_) in enumerate(records, 1):
        if only is not None and number > only:
            break
        otu = int(re.match(r"[A-Z]+(\d+)", header).group(1))
        hits = "" if otu % 4 == 3 else _hit(1, f"gb|ACC{otu}.1|", f"ACC{otu}", _hsp(100.0 + otu, 160, 160, 1, 160, sequence, sequence))
        iterations.append(_iteration(number, header, len(sequence), hits))
    return (
        '<?xml version="1.0"?><!DOCTYPE BlastOutput PUBLIC "-//NCBI//NCBI BlastOutput/EN" "http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd">'
        "<BlastOutput><BlastOutput_program>blastn</BlastOutput_program><BlastOutput_version>BLASTN 2.17.0+</BlastOutput_version><BlastOutput_reference>r</BlastOutput_reference>"
        "<BlastOutput_db>core_nt</BlastOutput_db><BlastOutput_query-ID>Query_1</BlastOutput_query-ID><BlastOutput_query-def>q</BlastOutput_query-def><BlastOutput_query-len>160</BlastOutput_query-len>"
        "<BlastOutput_param><Parameters><Parameters_expect>1e-10</Parameters_expect><Parameters_sc-match>1</Parameters_sc-match><Parameters_sc-mismatch>-2</Parameters_sc-mismatch>"
        "<Parameters_gap-open>0</Parameters_gap-open><Parameters_gap-extend>0</Parameters_gap-extend><Parameters_filter>L</Parameters_filter></Parameters></BlastOutput_param>"
        f"<BlastOutput_iterations>{''.join(iterations)}</BlastOutput_iterations></BlastOutput>"
    )


class _GenBank:
    """What stands for NCBI: counts what is asked, and fails after ``good`` requests."""

    def __init__(self, monkeypatch, good=None, wrong=None):
        self.asked, self.requests, self.good, self.wrong = [], 0, good, wrong
        monkeypatch.setattr(ncbi_db, "_qblast_xml", self)
        monkeypatch.setattr(ncbi_db, "NCBI_REMOTE_BATCH", 4)
        monkeypatch.setattr(ncbi_db, "REMOTE_REQUEST_GAP_SEC", 0)
        monkeypatch.setattr(ncbi_db, "REMOTE_BACKOFF_SEC", (0, 0, 0))
        monkeypatch.setattr(ncbi_db, "_accession_taxids", lambda accessions: {name: "8049" for name in accessions})
        monkeypatch.setattr(ncbi_db, "_taxid_names", lambda taxids: {taxid: "Gadus morhua" for taxid in taxids})

    def __call__(self, fasta, _config):
        self.requests += 1
        if self.good is not None and self.requests > self.good:
            if self.wrong is not None:
                return self.wrong(fasta)
            raise OSError("<urlopen error [Errno -3] Temporary failure in name resolution>")
        self.asked += re.findall(r">([A-Z]+\d+)", fasta)
        return _blast_xml(fasta)


def _search(fasta, out, **settings):
    said = []
    result = ncbi_db.run_blast(fasta, ncbi_db.NCBIConfig(use_remote=True, remote_method="urlapi", timeout=30, **settings), out, say=said.append)
    return result, said


class TestGenBank:
    def test_a_cut_search_goes_on_from_where_it_stopped(self, monkeypatch, tmp_path):
        fasta = _fasta(tmp_path / "otus.fasta", range(10))
        whole = _GenBank(monkeypatch)
        monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "0")
        complete, _ = _search(fasta, tmp_path / "complete")
        assert complete.success and len(whole.asked) == 10
        monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "30")

        cut = _GenBank(monkeypatch, good=2)
        failed, _ = _search(fasta, tmp_path / "failed")
        assert not failed.success and "8 of 10 sequences are answered and kept" in failed.error_message
        assert cut.requests == 2 + 3  # the third request was tried three times
        again = _GenBank(monkeypatch)
        resumed, said = _search(fasta, tmp_path / "resumed")
        assert again.asked == ["OTU8", "OTU9"] and said[0] == "NCBI: 8 of 10 sequences were already answered"
        for name in ("blast_result.tsv", "blast_no_hit.txt"):
            assert (tmp_path / "resumed" / name).read_bytes() == (tmp_path / "complete" / name).read_bytes()
        info = json.loads((tmp_path / "resumed/ncbi_search.json").read_text())
        assert (info["answers_kept"], info["answers_asked"]) == (8, 2) and re.match(r"8 answers kept from 20\d\d-\d\d-\d\d, 2 asked now", resumed.origin)
        assert complete.origin == ""

    def test_another_run_with_other_names_uses_the_same_answers(self, monkeypatch, tmp_path):
        _GenBank(monkeypatch)
        _search(_fasta(tmp_path / "otus.fasta", range(4)), tmp_path / "first")
        again = _GenBank(monkeypatch)
        _search(_fasta(tmp_path / "asvs.fasta", [2, 0, 5], prefix="ASV"), tmp_path / "second")
        assert again.asked == ["ASV5"]
        rows = [line.split("\t") for line in (tmp_path / "second/blast_result.tsv").read_text().splitlines()]
        assert [row[0].split(";")[0] for row in rows] == ["ASV2", "ASV0", "ASV5"] and rows[0][1] == "gb|ACC2.1|" and rows[0][-2] == "Gadus morhua"

    def test_other_settings_and_asking_again_ask(self, monkeypatch, tmp_path):
        fasta = _fasta(tmp_path / "otus.fasta", range(4))
        ncbi = _GenBank(monkeypatch)
        _search(fasta, tmp_path / "a")
        _search(fasta, tmp_path / "b", evalue=1e-5)
        assert ncbi.requests == 2
        _search(fasta, tmp_path / "c", answers_since=time.time())
        assert ncbi.requests == 3
        _search(fasta, tmp_path / "d")
        assert ncbi.requests == 3

    @pytest.mark.parametrize("wrong", [lambda _fasta: "<html>Service busy</html>", lambda _fasta: "", lambda fasta: _blast_xml(fasta, only=2)], ids=["page", "empty", "short"])
    def test_an_answer_that_is_not_whole_is_a_failure_and_is_not_kept(self, monkeypatch, tmp_path, wrong):
        fasta = _fasta(tmp_path / "otus.fasta", range(8))
        _GenBank(monkeypatch, good=1, wrong=wrong)
        result, _ = _search(fasta, tmp_path / "a")
        assert not result.success and "4 of 8" in result.error_message
        again = _GenBank(monkeypatch)
        assert _search(fasta, tmp_path / "b")[0].success and len(again.asked) == 4

    def test_a_passing_failure_is_tried_again(self, monkeypatch, tmp_path):
        ncbi = _GenBank(monkeypatch)
        real = ncbi.__call__
        calls = []

        def once(fasta, config):
            calls.append(1)
            if len(calls) == 1:
                raise OSError("HTTP Error 502: Bad Gateway")
            return real(fasta, config)

        monkeypatch.setattr(ncbi_db, "_qblast_xml", once)
        result, said = _search(_fasta(tmp_path / "otus.fasta", range(4)), tmp_path / "a")
        assert result.success and len(calls) == 2 and "trying again" in said[0]


# ── BOLD, with the real BOLDigger3 ──────────────────────────────────────────

_WRAPPER = '''#!{python}
"""BOLDigger3 as installed, with BOLD at another address and a clock a hundred times faster."""
import datetime, os, sys, time, types
if os.environ.get("FAKE_BOLD") == "off":
    import socket
    def refuse(*_args, **_kwargs):
        raise OSError("no network")
    socket.socket.connect = refuse
if sys.argv[1] == "-c":
    exec(sys.argv[2])
    sys.exit(0)
import luddite, requests
luddite.get_version_pypi = lambda _name: "3.0.3"
from boldigger3 import __main__ as command, id_engine
start, sleep = datetime.datetime.now(), time.sleep
class Clock:
    now = staticmethod(lambda: start + (datetime.datetime.now() - start) * 100)
id_engine.datetime = types.SimpleNamespace(datetime=Clock, timedelta=datetime.timedelta)
id_engine.time = types.SimpleNamespace(sleep=lambda seconds: sleep(seconds / 1000))
class Session(requests.Session):
    def request(self, method, url, **kwargs):
        return super().request(method, url.replace("https://id.boldsystems.org", os.environ["FAKE_BOLD"]), **kwargs)
id_engine.requests_html = types.SimpleNamespace(HTMLSession=Session)
sys.argv = ["boldigger3", *sys.argv[3:]]
command.main()
'''


class _Bold:
    def __init__(self):
        outer = self
        self.asked, self.submissions, self.answers_left = [], [], None
        self.last_one_takes = 0.0  # seconds until the last request is ready

        class Handler(BaseHTTPRequestHandler):
            def _send(self, body):
                self.send_response(200)
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def do_POST(self):
                text = self.rfile.read(int(self.headers["Content-Length"])).decode()
                outer.submissions.append(re.findall(r">(\S+)\s+([ACGT]+)", text))
                self._send(json.dumps({"sub_id": len(outer.submissions) - 1}).encode())

            def do_GET(self):
                if outer.answers_left == 0:
                    self.close_connection = True
                    return self.connection.close()
                number = int(self.path.rsplit("/", 1)[1])
                if number == 2 and outer.last_one_takes:
                    outer.last_one_takes -= 0.25
                    time.sleep(0.25)
                    return self.send_error(404)
                if outer.answers_left is not None:
                    outer.answers_left -= 1
                lines = []
                for name, _ in outer.submissions[number]:
                    outer.asked.append(name)
                    number = int(re.sub(r"\D", "", name))
                    ranks = {"phylum": "Chordata", "class": "Actinopteri", "order": "Gadiformes", "family": "Gadidae", "subfamily": None, "genus": "Gadus", "species": "Gadus morhua" if number % 2 else None, "taxid_count": 1}
                    results = {} if number % 5 == 4 else {f"P{number}-{hit}|COI-5P|BOLD:AAA{number}|x|public": {"pdist": hit + number / 10, "taxonomy": ranks} for hit in range(3)}
                    lines.append(json.dumps({"seqid": name, "results": results}))
                return self._send("\n".join(lines).encode())

            def log_message(self, *_):
                pass

        self.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.address = f"http://127.0.0.1:{self.server.server_port}"


@pytest.fixture
def bold(monkeypatch, tmp_path):
    pytest.importorskip("boldigger3")
    service = _Bold()
    wrapper = tmp_path / "python_with_boldigger3"
    wrapper.write_text(_WRAPPER.replace("{python}", sys.executable))
    wrapper.chmod(0o755)
    monkeypatch.setattr(bold_db, "BOLDIGGER_PYTHON", str(wrapper))
    monkeypatch.setattr(bold_db, "boldigger_version", lambda: (3, 0, 3))
    monkeypatch.setattr(bold_db, "BOLD_RETRY_BACKOFF_SEC", 0)
    monkeypatch.setattr(bold_db, "_POLL_SEC", 0.1)
    monkeypatch.setenv("FAKE_BOLD", service.address)
    monkeypatch.setenv("NO_PROXY", "127.0.0.1")
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    yield service
    service.server.shutdown()


def _identify(fasta, out, tmp_path, **settings):
    said = []
    result = bold_db.run_boldigger(fasta, bold_db.BOLDConfig(db_path=tmp_path / "bold_db", **settings), out, say=said.append)
    return result, said


def _table(result) -> pd.DataFrame:
    frame = pd.read_parquet(result.files["bold_parquet"])
    return frame.drop(columns=[column for column in frame.columns if "date" in column.lower()])


class TestBold:
    def test_a_service_out_of_reach_is_said_at_once(self, bold, monkeypatch, tmp_path):
        """BOLDigger3 insists in silence, and the run stopped for 15 minutes without a word."""
        monkeypatch.undo()
        monkeypatch.setenv("RUNS_DIR", str(tmp_path / "runs"))
        monkeypatch.setattr(bold_db, "boldigger_version", lambda: (3, 0, 3))
        monkeypatch.setattr(bold_db, "BOLD_RETRY_BACKOFF_SEC", 0)
        monkeypatch.setattr(bold_db, "BOLD_ADDRESS", "http://127.0.0.1:9/")
        monkeypatch.setenv("no_proxy", "127.0.0.1")
        monkeypatch.setattr(bold_db, "_run_identify", lambda *_args, **_more: pytest.fail("BOLDigger3 was started"))
        result, said = _identify(_fasta(tmp_path / "otus.fasta", range(3)), tmp_path / "out", tmp_path)
        assert not result.success and "BOLD did not answer" in result.error_message
        assert len(said) == bold_db.BOLD_ATTEMPTS - 1 and explain(result.error_message).title == "A remote server did not answer"

    def test_any_answer_of_the_service_is_an_answer(self, bold, monkeypatch):
        monkeypatch.undo()
        monkeypatch.setenv("no_proxy", "127.0.0.1")
        monkeypatch.setattr(bold_db, "BOLD_ADDRESS", bold.address + "/upload")  # 501 or 404, not a silence
        bold.server.RequestHandlerClass.do_GET = lambda handler: handler.send_error(503)
        assert bold_db._service_problem() == ""

    def test_a_cut_search_goes_on_and_gives_what_a_whole_one_gives(self, bold, monkeypatch, tmp_path):
        fasta = _fasta(tmp_path / "otus.fasta", range(45))  # three requests
        monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "0")
        complete, _ = _identify(fasta, tmp_path / "complete", tmp_path)
        assert complete.success, complete.error_message
        assert len(bold.asked) == 45 and complete.origin == ""
        monkeypatch.setenv("PARAFISH_REMOTE_CACHE_DAYS", "30")

        bold.asked.clear()
        bold.answers_left = 2
        failed, _ = _identify(fasta, tmp_path / "failed", tmp_path)
        first = set(bold.asked)
        assert not failed.success and f"{len(first)} of 45 sequences are answered and kept" in failed.error_message, failed.error_message
        assert 0 < len(first) < 45

        bold.asked.clear()
        bold.answers_left = None
        resumed, said = _identify(fasta, tmp_path / "resumed", tmp_path)
        assert resumed.success, resumed.error_message
        assert set(bold.asked) == {f"OTU{number}" for number in range(45)} - first and f"{len(first)} of 45" in said[0]
        pd.testing.assert_frame_equal(_table(resumed), _table(complete))
        assert f"{len(first)} answers kept" in resumed.origin

    def test_nothing_left_to_ask_needs_no_internet(self, bold, monkeypatch, tmp_path):
        first, _ = _identify(_fasta(tmp_path / "otus.fasta", range(6)), tmp_path / "first", tmp_path)
        assert first.success, first.error_message
        monkeypatch.setenv("FAKE_BOLD", "off")
        again, _ = _identify(_fasta(tmp_path / "asvs.fasta", [3, 1], prefix="ASV"), tmp_path / "again", tmp_path)
        assert again.success, (tmp_path / "again/boldigger.log").read_text()
        table = _table(again)
        assert [name.split(";")[0] for name in table.iloc[:, 0]] == ["ASV3", "ASV1"] and "Gadus morhua" in table.to_string()

    def test_a_search_that_goes_on_answering_is_not_ended_by_the_time_limit(self, monkeypatch, tmp_path):
        monkeypatch.setattr(bold_db, "_POLL_SEC", 0.05)
        news = iter([True] * 12)
        started = time.monotonic()
        done = bold_db._run_identify([sys.executable, "-c", "import time; time.sleep(0.9); print('end')"], input="", cwd=str(tmp_path), timeout=0.3, tick=lambda: next(news, True))
        assert "end" in done.stdout and time.monotonic() - started > 0.8
        with pytest.raises(bold_db.subprocess.TimeoutExpired):
            bold_db._run_identify([sys.executable, "-c", "import time; time.sleep(30)"], input="", cwd=str(tmp_path), timeout=0.3)
        assert time.monotonic() - started < 10

    def test_answers_are_kept_while_it_works(self, bold, tmp_path, monkeypatch):
        """Not at the end: the process may be killed, or the machine switched off."""
        fasta = _fasta(tmp_path / "otus.fasta", range(45))
        bold.last_one_takes = 2.0
        kept_during = []
        real = Answers.put

        def put(self, answers, moment=None):
            real(self, answers, moment)
            kept_during.append((len(answers), (tmp_path / "out/boldigger3_data/sanitized_input_download_queue.pkl").exists()))

        monkeypatch.setattr(Answers, "put", put)
        assert _identify(fasta, tmp_path / "out", tmp_path)[0].success
        assert kept_during[0][1] and sum(number for number, _ in kept_during) == 45


def test_the_results_say_when_answers_were_kept():
    from databases.taxonomy_runner import _with_origin

    class Result:
        origin = "8 answers kept from 2026-12-20, 2 asked now"

    assert _with_origin("5 hits BLAST", Result) == "5 hits BLAST (8 answers kept from 2026-12-20, 2 asked now)" and _with_origin("5 hits BLAST", object()) == "5 hits BLAST"


def test_the_kept_answers_are_not_served_by_the_page(runs):
    from core.path_guard import run_folder_of

    assert run_folder_of(runs / "remote_answers.sqlite") is None
    assert os.environ["PARAFISH_REMOTE_CACHE_DAYS"] == "30"


class TestSetup:
    def test_the_time_and_the_local_alternative_are_said(self):
        from core.preflight import in_time, remote_note, remote_seconds

        assert in_time(remote_seconds("BOLD", 4767)) == "26 h"  # the thesis: 25 h 48 min
        known = remote_note(["BOLD"], "COI", 400, ["MIDORI2 GB273"])
        assert "for 400 OTUs/ASVs, BOLD about 2 h" in known and "MIDORI2 GB273" in known and "Choose it instead" in known
        unknown = remote_note(["BOLD", "NCBI"], "COI", None, [])
        assert "BOLD takes about 32 min for 100" in unknown and "NCBI takes about 3 min for 100" in unknown and "parafish db fetch midori2" in unknown

    def test_the_last_run_gives_the_number(self, runs):
        from ui.callbacks_setup import _features_of_last_run

        assert _features_of_last_run({"project_name": "P"}) is None
        run = runs / "p/20260101T000000Z"
        run.mkdir(parents=True)
        (run / "otus.fasta").write_text(">a\nA\n>b\nA\n")
        (run / "progress.json").write_text(json.dumps({"run_id": run.name, "done": True, "analysis_record": {"outputs": {"feature_sets": [{"fasta": str(run / "otus.fasta")}]}}}))
        assert _features_of_last_run({"project_name": "P"}) == 2
        (run / "otus.fasta").unlink()
        assert _features_of_last_run({"project_name": "P"}) is None
