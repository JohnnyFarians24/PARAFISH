"""A .env with the paths of the computer, handed to the container by docker compose."""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from core.config import _PATH_VARIABLES, ignore_host_paths

ROOT = Path(__file__).resolve().parents[1]
# The kind of file a person has who began without Docker.
HOST = {
    "TRIMMOMATIC_JAR_PATH": "/home/someone/project/Trimmomatic-0.39/trimmomatic-0.39.jar",
    "BLASTN_PATH": "/home/someone/blast/bin/blastn",
    "DB_SILVA_PATH": "/home/someone/project/SILVA.fasta",
    "DB_TAXDUMP_PATH": "~/refs/taxdump",
    "DB_PACKAGES_PATH": "/home/someone/refs/packages:/home/someone/more",
    "RUNS_DIR": "/home/someone/project/runs",
    "PARAFISH_DATA_ROOTS": "Mine=/home/someone/reads,/mnt/c/reads",
}


def test_outside_the_container_nothing_changes():
    environ = dict(HOST)
    assert ignore_host_paths(environ) == {} and environ == HOST


def test_inside_it_the_paths_of_the_computer_are_forgotten():
    environ = {**HOST, "PARAFISH_IN_CONTAINER": "1", "BOLD_USERNAME": "someone"}
    assert ignore_host_paths(environ) == HOST
    assert environ == {"PARAFISH_IN_CONTAINER": "1", "BOLD_USERNAME": "someone", "DB_PACKAGES_PATH": "/data/packages", "PARAFISH_DATA_ROOTS": "Reads=/data/reads"}


def test_what_the_container_has_or_should_have_is_kept(tmp_path):
    (tmp_path / "silva.fasta").touch()
    kept = {
        "DB_SILVA_PATH": str(tmp_path / "silva.fasta"),  # a folder someone mounted
        "DB_PR2_PATH": "/data/pr2/mistyped.fasta.gz",  # a mistake to be told, not hidden
        "DB_PACKAGES_PATH": f"/home/someone/packages:{tmp_path}",
        "BLASTN_PATH": "blastn", "RUNS_DIR": "/data/runs", "DB_TAXDUMP_PATH": "",
    }
    environ = {**kept, "PARAFISH_IN_CONTAINER": "1"}
    assert ignore_host_paths(environ) == {} and environ == {**kept, "PARAFISH_IN_CONTAINER": "1"}


def test_the_list_has_every_path_the_configuration_reads():
    source = (ROOT / "core/config.py").read_text(encoding="utf-8")
    read = set(re.findall(r'(?:getenv\(\s*|env_var=|path_of\(|", ")"?([A-Z0-9_]+_(?:PATH|JAR_PATH|DIR|ROOT|ADAPTERS|ADAPTERS_PE|PYTHON))"', source))
    assert len(read) > 20 and read - set(_PATH_VARIABLES) - {"PARAFISH_REFS_DIR", "PARAFISH_PROJECTS_DIR"} == set()


@pytest.mark.tools
def test_the_check_finds_the_programs_and_says_what_it_left_out(tmp_path):
    environ = {**os.environ, **HOST, "PARAFISH_IN_CONTAINER": "1"}
    done = subprocess.run([sys.executable, "-c", "import json; from core import cli, config; print(json.dumps([cli._check_host_paths(), config.BLASTN_PATH, config.TRIMMOMATIC_JAR_PATH, str(config.get_runs_dir())]))"],
                          cwd=ROOT, env=environ, capture_output=True, text=True, timeout=60)
    lines, blastn, jar, runs = json.loads(done.stdout.splitlines()[-1])
    assert lines[0][1] == "Not used" and all(name in lines[0][2] for name in HOST)
    assert "someone" not in blastn + jar and jar == "/opt/Trimmomatic/trimmomatic.jar" and runs == "/data/runs"


def test_a_runs_folder_made_by_docker_as_root(monkeypatch):
    from core.cli import _not_writable

    monkeypatch.delenv("PARAFISH_IN_CONTAINER", raising=False)  # the tests also run inside the image
    assert _not_writable("/x") == "/x cannot be written (RUNS_DIR)"
    monkeypatch.setenv("PARAFISH_IN_CONTAINER", "1")
    assert f"sudo chown -R {os.getuid()}:{os.getgid()} data" in _not_writable("/data/runs") and "HOST_RUNS_DIR" in _not_writable("/data/runs")


def test_the_readme_makes_every_folder_compose_mounts():
    """Docker makes the ones that are missing, as root."""
    compose = (ROOT / "docker-compose.yml").read_text(encoding="utf-8")
    line = next(line for line in (ROOT / "README.md").read_text(encoding="utf-8").splitlines() if line.startswith("mkdir -p data/runs"))
    references = re.search(r"data/dbs/\{(.*)\}", line).group(1).split(",")
    assert sorted(references) == sorted(re.findall(r"HOST_DB_ROOT:-./data/dbs\}/(\w+):", compose))
    assert {part for part in line.split() if part.startswith("data/") and "{" not in part} == {f"data/{name}" for name in re.findall(r":-./data/(\w+)\}:/data", compose)}


def test_compose_fixes_the_runs_folder():
    compose = (ROOT / "docker-compose.yml").read_text(encoding="utf-8")
    assert "\n  RUNS_DIR: /data/runs\n" in compose and "ENV PARAFISH_IN_CONTAINER=1" in (ROOT / "Dockerfile").read_text(encoding="utf-8")
