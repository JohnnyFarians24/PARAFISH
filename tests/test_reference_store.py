"""Plan 3.4: references are installed whole and checked, or not at all, and runs find them."""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import shutil
import tarfile
import threading
import zipfile
from dataclasses import replace
from datetime import datetime, timezone
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest

from core import cli
from databases import reference_store as store
from databases.reference_store import CATALOGUE, InstallError, Remote

ROOT = Path(__file__).resolve().parents[1]
MINI = ROOT / "tests/data/public/references"
PATHS = ("DB_SILVA_PATH", "SILVA_FASTA_PATH", "DB_SILVA_RANKS_PATH", "DB_PR2_PATH", "PR2_FASTA_PATH", "DB_PR2_TAX_PATH", "PR2_MOTHUR_TAX_PATH", "DB_PR2_DADA2_PATH", "PR2_DADA2_FASTA_PATH", "DB_TAXDUMP_PATH", "DB_PACKAGES_PATH")


def _tar(files: dict) -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
        for name, content in files.items():
            member = tarfile.TarInfo(name)
            member.size = len(content)
            archive.addfile(member, io.BytesIO(content))
    return buffer.getvalue()


@pytest.fixture
def site(monkeypatch, tmp_path):
    """The publishers' files, small, on this machine; and an empty place to install them."""
    files: dict = {}
    seen: list = []
    cut: dict = {}  # name -> bytes after which the connection drops, once

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            name = self.path.rsplit("/", 1)[1].split("?")[0]
            start = int(self.headers.get("Range", "bytes=0-")[6:-1])
            seen.append((name, start))
            if name not in files:
                return self.send_error(404)
            content = files[name][start:]
            self.send_response(206 if start else 200)
            self.send_header("Content-Length", str(len(content)))
            self.send_header("Last-Modified", "Thu, 24 Dec 2026 10:00:00 GMT")
            self.end_headers()
            self.wfile.write(content[: cut.pop(name, len(content))])

        def log_message(self, *_):
            pass

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    address = f"http://127.0.0.1:{server.server_port}"

    def local(remote: Remote) -> Remote:
        return replace(remote, url=f"{address}/{remote.name}", sums=f"{address}/{remote.sums.rsplit('/', 1)[1]}" if remote.sums else "")

    files["SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"] = (MINI / "silva_mini.fasta.gz").read_bytes()
    files["tax_slv_ssu_138.2.txt.gz"] = (MINI / "tax_slv_ssu_mini.txt.gz").read_bytes()
    files["pr2_version_5.1.1_SSU_mothur.fasta.gz"] = (MINI / "pr2_mini_mothur.fasta.gz").read_bytes()
    files["pr2_version_5.1.1_SSU_mothur.tax.gz"] = (MINI / "pr2_mini_mothur.tax.gz").read_bytes()
    files["pr2_version_5.1.1_SSU_dada2.fasta.gz"] = gzip.compress(b">Eukaryota;\nACGT\n")
    files["taxdump.tar.gz"] = _tar({**{path.name: path.read_bytes() for path in (MINI / "taxdump_mini").glob("*.dmp")}, "readme.txt": b"x", "../../outside.dmp": b"x"})
    if b"merged.dmp" not in gzip.decompress(files["taxdump.tar.gz"]):
        files["taxdump.tar.gz"] = _tar({**{path.name: path.read_bytes() for path in (MINI / "taxdump_mini").glob("*.dmp")}, "merged.dmp": b""})
    header = b">KX1.1.1.700;tax=k:Eukaryota_2759,p:Chordata_7711,c:Actinopteri_186623,o:Gadiformes_8043,f:Gadidae_8045,g:Gadus_8048,s:Gadus_morhua_8049\n" + b"ACGTTGCA" * 40 + b"\n"
    genes = {f"MIDORI2_UNIQ_NUC_GB273_{gene}_SINTAX.fasta.gz": gzip.compress(header.replace(b"KX1", gene.encode())) for gene in ("CO1", "srRNA", "lrRNA")}
    inner = {name: hashlib.sha256(content).hexdigest() for name, content in genes.items()}

    def midori(**changed):
        """The zip, with ``changed`` genes; the publisher's checksums stay those of the first one."""
        target = io.BytesIO()
        with zipfile.ZipFile(target, "w") as archive:
            for name, content in {**genes, "MIDORI2_UNIQ_NUC_GB273_Cytb_SINTAX.fasta.gz": gzip.compress(b">other\nA\n"), **changed}.items():
                archive.writestr(f"SINTAX/uniq/{name}", content)
        return target.getvalue()

    files["MIDORI2_GB273_SINTAX.zip"] = midori()

    def sums():
        for name in list(files):
            if name.endswith((".gz", ".zip")):
                files[f"{name}.md5"] = f"{hashlib.md5(files[name]).hexdigest()}  {name}\n".encode()

    sums()
    catalogue = {
        name: replace(item, files=tuple(replace(local(remote), sha256=hashlib.sha256(files[remote.name]).hexdigest() if remote.sha256 else "", inside=tuple((member, inner[member]) for member, _ in remote.inside)) for remote in item.files))
        for name, item in CATALOGUE.items() if name != "ncbi-ssu"
    }
    monkeypatch.setattr(store, "CATALOGUE", {**catalogue, "ncbi-ssu": CATALOGUE["ncbi-ssu"]})
    monkeypatch.setattr(store.time, "sleep", lambda _seconds: None)
    monkeypatch.setenv("PARAFISH_REFS_DIR", str(tmp_path / "refs"))
    for name in ("no_proxy", "NO_PROXY"):
        monkeypatch.setenv(name, "127.0.0.1")
    for name in PATHS:
        monkeypatch.delenv(name, raising=False)
    site = type("Site", (), {"files": files, "seen": seen, "cut": cut, "sums": staticmethod(sums), "midori": staticmethod(midori), "inner": inner, "refs": tmp_path / "refs"})
    yield site
    server.shutdown()


def _nothing_installed(site, name):
    left = [path for path in (site.refs / name).rglob("*") if path.is_file() and not path.name.endswith((".part", "sums.txt"))]
    return store.installed(name) is None and not [path for path in left if ".download" not in path.parts]


class TestInstalling:
    def test_the_default_set_is_found_by_runs_without_any_setting(self, site, capsys):
        from core.config import get_db_paths

        assert get_db_paths().silva is None
        assert cli.main(["db", "fetch"]) == 0
        paths = get_db_paths()
        assert paths.silva == site.refs / "silva/138.2/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz" and paths.silva_ranks.name == "tax_slv_ssu_138.2.txt.gz"
        assert paths.pr2.parent == paths.pr2_tax.parent == paths.pr2_dada2.parent == site.refs / "pr2/5.1.1"
        assert paths.taxdump == site.refs / "taxdump/2026-12-24" and sorted(p.name for p in paths.taxdump.glob("*.dmp")) == ["merged.dmp", "names.dmp", "nodes.dmp"]
        assert not list(site.refs.rglob("outside.dmp")) and not list(site.refs.rglob(".download"))
        manifest = json.loads((paths.silva.parent / "manifest.json").read_text())
        assert manifest["sha256"][paths.silva.name] == hashlib.sha256(paths.silva.read_bytes()).hexdigest()
        assert manifest["checked"] == "the publisher's checksum" and "CC BY 4.0" in manifest["licence"]
        assert cli.main(["db", "verify"]) == 0 and cli.main(["db", "list"]) == 0
        assert "not in use" not in capsys.readouterr().out

    def test_a_path_in_env_wins(self, site, monkeypatch, tmp_path):
        from core.config import get_db_paths

        cli.main(["db", "fetch"])
        monkeypatch.setenv("DB_SILVA_PATH", str(tmp_path / "mine.fasta"))
        monkeypatch.setenv("DB_TAXDUMP_PATH", "/data/taxdump")
        paths = get_db_paths()
        assert paths.silva == tmp_path / "mine.fasta" and str(paths.taxdump) == "/data/taxdump"
        assert paths.silva_ranks is None  # the installed ranks are of another release, perhaps
        assert paths.pr2.is_relative_to(site.refs)

    def test_midori2_is_three_optional_packages(self, site):
        from core.config import get_db_paths
        from databases.reference_package import load_package

        assert "midori2" not in store.DEFAULT_SET
        store.fetch("midori2", say=lambda _line: None)
        packages = [load_package(folder) for folder in get_db_paths().packages]
        assert [(package.name, package.markers) for package in packages] == [("MIDORI2-12S", ["12S"]), ("MIDORI2-16S", ["16S"]), ("MIDORI2-COI", ["COI"])]
        assert all(package.version == "GB273" and "CC BY 4.0" in package.licence and not package.applies_to("18S") for package in packages)
        assert [gzip.decompress(package.taxonomy.read_bytes()).decode().splitlines()[1].split(".")[0] for package in packages] == ["srRNA", "lrRNA", "CO1"]
        folder = packages[2].root
        rows = gzip.decompress(packages[2].taxonomy.read_bytes()).decode().splitlines()
        assert rows[1:] == ["CO1.1.1.700\tEukaryota\tChordata\tActinopteri\tGadiformes\tGadidae\tGadus\tGadus morhua\t8049"]
        assert sorted(path.name for path in folder.iterdir()) == ["manifest.json", "sequences.fasta.gz", "taxonomy.tsv.gz"]
        assert store.verify("midori2") == []
        (folder / "taxonomy.tsv.gz").write_bytes(b"x")
        assert store.verify("midori2") == ["COI/taxonomy.tsv.gz: changed since it was installed"]

    def test_a_midori2_with_only_its_coi_is_completed(self, site):
        """What plan 3.4 installed: the package at the top of the folder. It works until it is replaced."""
        from databases.reference_package import discover_packages

        store.fetch("midori2", say=lambda _line: None)
        folder = store.installed("midori2")
        for path in (folder / "COI").iterdir():
            path.replace(folder / path.name)
        for name in ("COI", "12S", "16S"):
            shutil.rmtree(folder / name)
        assert store.installed_packages() == (folder,) and list(discover_packages(store.installed_packages())) == ["MIDORI2-COI"]
        store.fetch("midori2", say=lambda _line: None)
        assert len(store.installed_packages()) == 3 and not (folder / "sequences.fasta.gz").exists()
        said = []
        store.fetch("midori2", say=said.append)
        assert said == ["MIDORI2 COI, 12S and 16S GB273: already installed"]

    def test_installing_again_does_nothing_unless_asked(self, site):
        store.fetch("pr2", say=lambda _line: None)
        before = len(site.seen)
        store.fetch("pr2", say=lambda _line: None)
        assert len(site.seen) == before
        store.fetch("pr2", say=lambda _line: None, again=True)
        assert len(site.seen) > before

    def test_a_new_taxonomy_replaces_the_one_in_use_and_keeps_the_old(self, site, capsys):
        store.fetch("taxdump", say=lambda _line: None)
        old = store.installed("taxdump")
        old.rename(old.with_name("2020-01-01"))
        store.fetch("taxdump", say=lambda _line: None)
        assert store.installed("taxdump").name == "2026-12-24" and [path.name for path in store.versions("taxdump")] == ["2020-01-01", "2026-12-24"]
        cli.main(["db", "list"])
        assert "2020-01-01" in capsys.readouterr().out


class TestWhenItGoesWrong:
    def test_a_file_that_does_not_match_is_not_installed(self, site, capsys):
        site.files["pr2_version_5.1.1_SSU_mothur.tax.gz"] = gzip.compress(b"changed")
        assert cli.main(["db", "fetch", "pr2", "silva"]) == 1
        assert _nothing_installed(site, "pr2") and store.installed("silva")
        assert "does not match the checksum in PARAFISH" in capsys.readouterr().err
        site.files["SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"] = gzip.compress(b"changed")
        with pytest.raises(InstallError, match="publisher's checksum"):
            store.fetch("silva", say=lambda _line: None, again=True)
        assert store.verify("silva") == []  # the version that was there stays

    def test_a_cut_download_goes_on_from_where_it_stopped(self, site):
        name = "pr2_version_5.1.1_SSU_mothur.fasta.gz"
        site.cut[name] = 1000
        store.fetch("pr2", say=lambda _line: None)
        assert [start for seen, start in site.seen if seen == name] == [0, 1000] and store.verify("pr2") == []

    def test_a_missing_file_is_said_at_once(self, site):
        del site.files["taxdump.tar.gz"]
        with pytest.raises(InstallError, match="404"):
            store.fetch("taxdump", say=lambda _line: None)
        assert [name for name, _ in site.seen].count("taxdump.tar.gz") == 1 and _nothing_installed(site, "taxdump")

    def test_silva_without_its_checksum_is_refused_and_the_ranks_only_noted(self, site):
        del site.files["tax_slv_ssu_138.2.txt.gz.md5"]
        store.fetch("silva", say=lambda _line: None)
        assert "no checksum was available" in store.overview()[0]["checked"]
        del site.files["SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz.md5"]
        with pytest.raises(InstallError):
            store.fetch("silva", say=lambda _line: None, again=True)

    def test_a_page_of_the_site_instead_of_the_sums_is_refused(self, site):
        site.files["taxdump.tar.gz.md5"] = b"<html><body>Moved</body></html>"
        with pytest.raises(InstallError, match="does not have it"):
            store.fetch("taxdump", say=lambda _line: None)

    @pytest.mark.parametrize("line", ["{sum}  {name}", "{sum} *./files/{name}", "{name}\t{sum}", "SHA256 ({name}) = {sum}", "{name},{SUM},442000000"])
    def test_the_usual_layouts_of_a_file_of_checksums(self, line):
        digest, name = "ab" * 32, "MIDORI2_GB273_SINTAX.zip"
        text = "\n".join(line.format(name=other, sum=value, SUM=value.upper()) for other, value in ((f"x_{name}", "cd" * 32), (f"{name}.old", "ef" * 32), (name, digest)))
        assert store._published_sum(text, name) == digest
        assert store._published_sum(text, "another.zip") == ""

    def test_an_archive_with_another_layout_leaves_nothing(self, site):
        empty = io.BytesIO()
        zipfile.ZipFile(empty, "w").close()
        site.files["MIDORI2_GB273_SINTAX.zip"] = empty.getvalue()
        site.sums()
        with pytest.raises(InstallError, match="changed the layout"):
            store.fetch("midori2", say=lambda _line: None)
        assert _nothing_installed(site, "midori2")

    def test_a_changed_file_inside_the_midori2_zip_is_refused(self, site):
        name = "MIDORI2_UNIQ_NUC_GB273_srRNA_SINTAX.fasta.gz"
        for content in (site.midori(**{name: gzip.compress(b">x;tax=k:Eukaryota_2759\nACGT\n")}), site.midori()[:-40]):
            site.files["MIDORI2_GB273_SINTAX.zip"] = content
            with pytest.raises(InstallError, match=f"{name}, in MIDORI2_GB273_SINTAX.zip, does not match its publisher's checksum|damaged"):
                store.fetch("midori2", say=lambda _line: None)
            assert _nothing_installed(site, "midori2")

    def test_names_that_are_not_understood_are_refused(self, site):
        """Right checksum, another way of writing the names: the package would name nothing."""
        name = "MIDORI2_UNIQ_NUC_GB273_CO1_SINTAX.fasta.gz"
        content = gzip.compress(b">KX1 root; cellular organisms; Gadus morhua\n" + b"ACGT" * 80 + b"\n")
        site.inner[name] = hashlib.sha256(content).hexdigest()
        item = store.CATALOGUE["midori2"]
        store.CATALOGUE["midori2"] = replace(item, files=(replace(item.files[0], inside=tuple(site.inner.items())),))
        site.files["MIDORI2_GB273_SINTAX.zip"] = site.midori(**{name: content})
        with pytest.raises(InstallError, match="only 0 of the first 1 sequences have a phylum and a species"):
            store.fetch("midori2", say=lambda _line: None)
        assert _nothing_installed(site, "midori2")

    def test_no_room_no_permission_and_no_such_name(self, site, monkeypatch, capsys):
        usage = shutil.disk_usage(ROOT)
        with monkeypatch.context() as patch:
            patch.setattr(store.shutil, "disk_usage", lambda _path: usage._replace(free=1000))
            with pytest.raises(InstallError, match="are free in"):
                store.fetch("silva", say=lambda _line: None)
        with monkeypatch.context() as patch:
            patch.setattr(store.os, "access", lambda *_: False)
            with pytest.raises(InstallError, match="cannot be written"):
                store.fetch("silva", say=lambda _line: None)
        assert cli.main(["db", "fetch", "silva", "silvia"]) == 2 and not site.seen
        assert "'silvia' is not known" in capsys.readouterr().err

    def test_a_file_changed_later_is_found(self, site, capsys):
        store.fetch("pr2", say=lambda _line: None)
        (store.installed("pr2") / "pr2_version_5.1.1_SSU_mothur.tax.gz").write_bytes(b"x")
        assert cli.main(["db", "verify"]) == 1 and "changed since it was installed" in capsys.readouterr().out


class TestWithoutInternet:
    def test_files_from_a_pen_drive_are_checked_the_same(self, site, tmp_path):
        pen = tmp_path / "pen"
        pen.mkdir()
        for name, content in site.files.items():
            if name.startswith(("pr2", "SILVA", "tax_slv")):
                (pen / name).write_bytes(content)
        assert cli.main(["db", "fetch", "silva", "pr2", "--from", str(pen)]) == 0 and not site.seen
        assert store.verify("silva") == [] and (pen / "pr2_version_5.1.1_SSU_mothur.tax.gz").is_file()
        (pen / "pr2_version_5.1.1_SSU_mothur.tax.gz").write_bytes(b"cut")
        with pytest.raises(InstallError):
            store.fetch("pr2", say=lambda _line: None, from_folder=pen, again=True)

    def test_a_file_that_is_not_there_is_named(self, site, tmp_path):
        with pytest.raises(InstallError, match="taxdump.tar.gz was not found"):
            store.fetch("taxdump", say=lambda _line: None, from_folder=tmp_path)


def test_every_midori2_gene_that_is_used_is_checked():
    [remote] = CATALOGUE["midori2"].files
    version = CATALOGUE["midori2"].version
    assert [name for name, _ in remote.inside] == [f"MIDORI2_UNIQ_NUC_{version}_{gene}_SINTAX.fasta.gz" for gene in store.MIDORI2_GENES.values()]


def test_the_catalogue_is_complete():
    """Every download is over HTTPS and has a checksum, pinned here or given by its publisher."""
    for item in CATALOGUE.values():
        assert item.licence and item.use
        for remote in item.files:
            assert remote.url.startswith("https://") and (len(remote.sha256) == 64 or remote.sums.startswith("https://") or (remote.inside and all(len(digest) == 64 for _, digest in remote.inside)))
    assert not [remote for name in store.DEFAULT_SET for remote in CATALOGUE[name].files[:1] if remote.sums_may_be_missing]


def test_the_page_shows_what_is_installed(site):
    from ui.callbacks_references import in_use_table, installed_table

    before = str(installed_table())
    assert "not installed" in before and "MIDORI2" in before
    store.fetch("pr2", say=lambda _line: None)
    assert f"{datetime.now(timezone.utc):%Y-%m-%d}" in str(installed_table()) and str(site.refs) in str(in_use_table())


@pytest.mark.tools
def test_the_first_run_after_one_command_needs_no_setting(site, tmp_path, monkeypatch):
    """The issue's own condition: an empty machine, ``parafish db fetch``, and a run."""
    from tests.conftest import PUBLIC_RUN_TOOLS, require_tools

    require_tools(*PUBLIC_RUN_TOOLS)
    assert cli.main(["db", "fetch"]) == 0
    reads = ROOT / "tests/data/public/reads"
    path = tmp_path / "run.toml"
    path.write_text(f'[run]\nmethod = "vsearch"\nstages = ["preprocess", "analysis", "databases"]\ndb_sources = ["silva", "pr2"]\n[[samples]]\nr1 = "{reads}/SYN18S_SPIKED_R1.fastq.gz"\nr2 = "{reads}/SYN18S_SPIKED_R2.fastq.gz"\nmarker = "18S"\n')
    assert cli.main(["run", str(path), "--out", str(tmp_path / "out")]) == 0
    state = json.loads((tmp_path / "out/progress.json").read_text())
    used = {item["source"]: item["sha256"] for item in state["run_config"]["references"]}
    assert set(used) == {"silva", "silva_ranks", "pr2", "pr2_taxonomy", "taxdump"}
    assert set(used.values()) <= {hashlib.sha256(path.read_bytes()).hexdigest() for path in site.refs.rglob("*") if path.is_file()}
    status = (tmp_path / "out/databases/otu/source_status.csv").read_text()
    assert "SILVA" in status and "failed" not in status and "skipped" not in status
