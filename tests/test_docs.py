"""Plan 5.1: the documentation says what the code does, and its links and pictures exist."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
sys.path.insert(0, str(ROOT / "scripts"))
import build_docs  # noqa: E402

PAGES = sorted(DOCS.rglob("*.md"))
_LINK = re.compile(r"!?\[[^\]]*\]\(([^)\s]+)\)")


def _anchors(text: str) -> set:
    """The anchors GitHub and MkDocs give the headings (plain ones: letters, digits, hyphens)."""
    text = re.sub(r"```.*?```", "", text, flags=re.DOTALL)
    names = [re.sub(r"[`*]", "", line).strip().lower() for line in re.findall(r"^#+ (.+)$", text, re.MULTILINE)]
    return {re.sub(r"\s+", "-", re.sub(r"[^\w\s-]", "", name)) for name in names}


@pytest.mark.parametrize("page", PAGES, ids=lambda page: page.name)
def test_the_generated_parts_are_what_the_code_says(page):
    text = page.read_text(encoding="utf-8")
    assert build_docs.rewrite(text) == text, "out of date: run python scripts/build_docs.py"


def test_every_part_is_in_a_page():
    names = re.findall(r"<!-- generated: ([\w-]+) -->", "".join(page.read_text(encoding="utf-8") for page in PAGES))
    assert sorted(names) == sorted(build_docs.GENERATED)


def test_every_visible_setting_and_every_error_is_explained():
    from core.failures import _RULES

    settings, errors = build_docs.settings(), build_docs.errors()
    shown = [field["id"] for field in build_docs.setup_fields()]
    assert "setup-vsearch-id" in shown and "setup-workers" not in shown  # hidden in Setup: it does nothing
    assert len(re.findall(r"^\| .* \| .* \| (?:`|the option).* \| .+ \|$", settings, re.MULTILINE)) >= len(shown) > 35
    assert all(rule.cause in errors and rule.action in errors for rule in _RULES)
    titles = re.findall(r"^### (.+)$", errors, re.MULTILINE)
    assert len(titles) == len(set(titles)) == len(_RULES) + 1


def test_a_setting_without_an_explanation_stops_the_script(monkeypatch):
    from core import run_file

    monkeypatch.setitem(run_file._OPTIONAL["dada2"], "brand_new", 1)
    with pytest.raises(SystemExit, match="brand_new"):
        build_docs.settings()


@pytest.mark.parametrize("page", [*PAGES, ROOT / "README.md"], ids=lambda page: page.name)
def test_links_and_pictures_exist(page):
    text = re.sub(r"```.*?```", "", page.read_text(encoding="utf-8"), flags=re.DOTALL)
    for link in _LINK.findall(text):
        if re.match(r"https?:|mailto:", link):
            continue
        name, _, anchor = link.partition("#")
        target = (page.parent / name).resolve() if name else page
        assert target.is_file(), link
        if anchor:
            assert anchor in _anchors(target.read_text(encoding="utf-8")), link


def test_the_install_page_works_alone():
    """It goes in the release archive, where the other pages are not."""
    assert all(link.startswith("https://") for link in _LINK.findall((DOCS / "install.md").read_text(encoding="utf-8")))


def test_every_page_is_in_the_menu():
    menu = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    for page in PAGES:
        name = page.relative_to(DOCS).as_posix()
        assert re.search(rf"(?::|^) +{re.escape(name)}$", menu, re.MULTILINE), name


def test_the_tutorial_uses_the_example_that_exists():
    from core.example import EXAMPLE_HOST, example_reads

    text = (DOCS / "tutorial.md").read_text(encoding="utf-8")
    assert "**Load example**" in text and EXAMPLE_HOST in text
    samples = {path.name.split("_R")[0] for path in example_reads()}
    assert samples == set(re.findall(r"^\| `(SYN18S_\w+)` \|", text, re.MULTILINE))


def test_the_check_option_changes_nothing(tmp_path):
    before = {page: page.read_bytes() for page in PAGES}
    done = subprocess.run([sys.executable, str(ROOT / "scripts" / "build_docs.py"), "--check"], capture_output=True, text=True, cwd=tmp_path)
    assert done.returncode == 0, done.stdout + done.stderr
    assert before == {page: page.read_bytes() for page in PAGES}
