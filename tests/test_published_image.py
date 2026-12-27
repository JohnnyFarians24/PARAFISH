"""Plan 4.1: the archive that installs PARAFISH without its code, and the image in the record of a run."""

import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import release_bundle  # noqa: E402

DIGEST = "0123456789ab" + "c" * 52
IMAGE = f"ghcr.io/johnnyfarians24/parafish:1.2.0@sha256:{DIGEST}"


@pytest.fixture
def installed(tmp_path):
    archive = release_bundle.build(IMAGE, tmp_path / "dist")
    with tarfile.open(archive) as handle:
        handle.extractall(tmp_path, filter="data")
    return tmp_path / "parafish"


def test_the_archive_starts_the_image_and_builds_nothing(installed):
    text = (installed / "docker-compose.yml").read_text(encoding="utf-8")
    assert "build:" not in text and "Dockerfile" not in text and "parafish:latest" not in text
    assert text.count(f"image: ${{PARAFISH_IMAGE:-{IMAGE}}}") == 2 and f"PARAFISH_IMAGE: ${{PARAFISH_IMAGE:-{IMAGE}}}" in text
    assert text.count("platform: linux/amd64") == 2 and text.count('user: "${PARAFISH_UID:-1000}:${PARAFISH_GID:-1000}"') == 2
    # The rest is the file of the repository, so the two cannot drift apart.
    ours = (ROOT / "docker-compose.yml").read_text(encoding="utf-8")
    for line in ("command: [\"python\", \"-m\", \"core.worker\"]", "- \"${PARAFISH_BIND:-127.0.0.1}:8050:8050\"", "PARAFISH_RUN_MODE: queue"):
        assert line in text and line in ours


def test_the_archive_has_every_folder_and_file_compose_mounts(installed):
    text = (installed / "docker-compose.yml").read_text(encoding="utf-8")
    for folder in re.findall(r":-\./(data/[a-z]+)\}(?:/(\w+))?:/data", text):
        assert (installed / "/".join(part for part in folder if part)).is_dir(), folder
    assert (installed / "docker" / "Caddyfile").is_file() and os.access(installed / "scripts" / "proxy_user.sh", os.X_OK)
    names = {path.name for path in installed.iterdir()}
    assert {"INSTALL.md", ".env.example", "docker-compose.https.yml", "THIRD_PARTY_LICENSES.md"} <= names
    assert not names & {".env", "core", "app.py", "Dockerfile"}  # an update must not replace the user's .env


def test_the_instructions_name_the_version(installed):
    text = (installed / "INSTALL.md").read_text(encoding="utf-8")
    assert "X.Y.Z" not in text and f"parafish-{release_bundle.version()}.tar.gz" in text


def test_an_update_keeps_the_settings_and_the_runs(installed, tmp_path):
    (installed / ".env").write_text("PARAFISH_UID=1001\n", encoding="utf-8")
    (installed / "data" / "runs" / "mine").mkdir()
    with tarfile.open(release_bundle.build(IMAGE, tmp_path / "next")) as handle:
        handle.extractall(tmp_path, filter="data")
    assert (installed / ".env").read_text(encoding="utf-8") == "PARAFISH_UID=1001\n" and (installed / "data" / "runs" / "mine").is_dir()


@pytest.mark.parametrize("folder, clone", [("installed", False), ("clone", True)])
def test_compose_accepts_the_files_without_an_env(installed, tmp_path, folder, clone):
    if not shutil.which("docker") or subprocess.run(["docker", "compose", "version"], capture_output=True).returncode:
        pytest.skip("docker compose is not installed")
    where = installed
    if clone:
        where = tmp_path / "clone"
        where.mkdir()
        shutil.copy(ROOT / "docker-compose.yml", where)
    environment = {key: value for key, value in os.environ.items() if not key.startswith(("PARAFISH", "HOST_"))}
    done = subprocess.run(["docker", "compose", "config", "--format", "json"], cwd=where, capture_output=True, text=True, env=environment)
    assert done.returncode == 0, done.stderr
    services = json.loads(done.stdout)["services"]
    for service in services.values():
        assert service["image"] == ("parafish:latest" if clone else IMAGE)
        assert (service["environment"].get("PARAFISH_IMAGE") or "") == ("" if clone else IMAGE)
    assert ("build" in services["parafish"]) == clone


def test_a_tag_has_to_be_the_version_of_the_code():
    assert re.fullmatch(r"\d+\.\d+\.\d+(-(a|b|rc)\d+)?", release_bundle.version())
    release_bundle.check_tag(f"v{release_bundle.version()}")
    for tag in ("v0.0.1", release_bundle.version(), f"v{release_bundle.version()}.1"):
        with pytest.raises(SystemExit):
            release_bundle.check_tag(tag)


@pytest.mark.parametrize("name", ["", "a b", "x:1; rm -rf /", "x@sha256:12", "${HOME}"])
def test_what_is_not_an_image_is_refused(tmp_path, name):
    with pytest.raises(SystemExit):
        release_bundle.build(name, tmp_path)


def test_the_workflow_publishes_last_and_only_on_a_version_tag():
    text = (ROOT / ".github" / "workflows" / "docker.yml").read_text(encoding="utf-8")
    steps = re.findall(r"^      - name: (.+)$", text, re.MULTILINE)
    publish = steps.index("Publish the image")
    for check in ("Test suite inside the image", "Licence texts inside the image", "Installation without the code", "No critical vulnerability with a fix"):
        assert steps.index(check) < publish
    block = text.split("- name: Publish the image")[1].split("- name:")[0]
    assert "if: startsWith(github.ref, 'refs/tags/v')" in block and "continue-on-error" not in block
    assert text.count("--draft") == 1 and "pull_request" not in text


# ── the record ───────────────────────────────────────────────────────────

def test_the_image_is_recorded_only_inside_a_container(monkeypatch):
    from core.export import image_reference

    monkeypatch.setenv("PARAFISH_IMAGE", IMAGE)
    monkeypatch.delenv("PARAFISH_IN_CONTAINER", raising=False)
    assert image_reference() == ""
    monkeypatch.setenv("PARAFISH_IN_CONTAINER", "1")
    assert image_reference() == IMAGE
    monkeypatch.setenv("PARAFISH_IMAGE", "")
    assert image_reference() == ""


def test_provenance_and_methods_say_which_image(tmp_path):
    from core.export import render_provenance
    from core.methods_text import describe_run
    from tests.test_methods_text import STATE, changed, write_run

    run = write_run(tmp_path)
    state = changed("run_config/parafish_image", IMAGE)
    assert f"  image: {IMAGE}\n" in render_provenance(state["run_config"])
    assert "commit abcdef0123; Docker image sha256:0123456789ab)" in describe_run(state, run).text
    assert "Docker image" not in describe_run(STATE, run).text and "image:" not in render_provenance(STATE["run_config"])
    by_tag = describe_run(changed("run_config/parafish_image", "ghcr.io/x/parafish:1.2.0"), run)
    assert "Docker image ghcr.io/x/parafish:1.2.0)" in by_tag.text and any("its digest identifies it" in note for note in by_tag.notes)


def test_a_run_records_the_image(monkeypatch, tmp_path):
    from tests.test_run_provenance_recorded import _fixture_config

    import ui.callbacks_progress as progress

    monkeypatch.setenv("PARAFISH_IN_CONTAINER", "1")
    monkeypatch.setenv("PARAFISH_IMAGE", IMAGE)
    assert progress._run_provenance(*_fixture_config(tmp_path, [], []))["parafish_image"] == IMAGE
    monkeypatch.delenv("PARAFISH_IMAGE")
    assert "parafish_image" not in progress._run_provenance(*_fixture_config(tmp_path, [], []))
