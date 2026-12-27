"""Plan 7.4: nothing enters the image, the references or the repository without a licence written down."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

from core.licences import CREDITS, LICENCE_PAGES, credit_key, credit_line, credits_of

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import licences as table_script  # noqa: E402

TEXT = (ROOT / "THIRD_PARTY_LICENSES.md").read_text(encoding="utf-8")
ROWS = [line.split("\t") for line in (ROOT / "docker" / "licences.tsv").read_text(encoding="utf-8").splitlines()]
# "NC" of Creative Commons and its like; not NCBI's public domain.
FORBIDS = re.compile(r"non-?commercial|proprietary|\bNC\b|-NC-|-ND\b", re.IGNORECASE)


def test_every_package_of_the_image_has_its_licence_and_the_address_of_its_source():
    assert ROWS[0] == list(table_script.COLUMNS)
    for row in ROWS[1:]:
        assert len(row) == len(table_script.COLUMNS) and row[3] not in ("", "UNKNOWN") and re.match(r"(https?|ftp)://\S+$", row[5]), row
        assert not FORBIDS.search(row[3]), row


def test_the_table_is_the_one_of_the_locks():
    """Fails after a change of a lock until scripts/licences.py runs again."""
    conda = [(name, version) for name, version, _ in table_script.locked_conda((ROOT / "conda-lock.yml").read_text(encoding="utf-8"))]
    pip = table_script.locked_pip((ROOT / "requirements.lock").read_text(encoding="utf-8"))
    assert len(conda) > 200 and len(pip) > 90
    assert [(row[1], row[2]) for row in ROWS[1:] if row[0] == "conda"] == conda
    assert [(row[1], row[2]) for row in ROWS[1:] if row[0] == "pip"] == pip
    assert f"has the {len(conda) + len(pip)} Conda and Python packages" in TEXT


@pytest.mark.parametrize("name, package", [
    ("FastQC", "fastqc"), ("cutadapt", "cutadapt"), ("Trimmomatic", "trimmomatic"), ("VSEARCH", "vsearch"), ("DADA2", "bioconductor-dada2"), ("R", "r-base"),
    ("BLAST+", "blast"), ("BOLDigger3", "boldigger3"), ("MAFFT", "mafft"), ("FastTree", "fasttree"), ("RAxML-NG", "raxml-ng"), ("OpenJDK", "openjdk"),
])
def test_the_main_programs_are_listed_with_the_version_of_the_image(name, package):
    version = next(row[2] for row in ROWS[1:] if row[1] == package)
    assert re.search(rf"^\| {re.escape(name)} \| {re.escape(version)} \| \S", TEXT, re.MULTILINE)


def test_the_image_keeps_the_licence_texts():
    steps = (ROOT / "Dockerfile").read_text(encoding="utf-8")
    assert steps.index("third-party-licences") < steps.index("micromamba clean")
    assert "THIRD_PARTY_LICENSES" not in (ROOT / ".dockerignore").read_text(encoding="utf-8")


def test_the_references_that_can_be_installed_have_the_same_licence_everywhere():
    from databases.reference_store import CATALOGUE

    for name, item in CATALOGUE.items():
        credit = CREDITS[credit_key(name)]
        assert credit.source in TEXT, name
        assert credit.licence in item.licence or "public domain" in item.licence, name
    assert all(credit.licence in TEXT for credit in CREDITS.values())


def test_a_bold_package_says_it_can_be_shared_and_how():
    from databases.package_builder import BOLD_LICENCE

    assert CREDITS["bold"].licence == "CC BY-SA 4.0" and "CC BY-SA 4.0" in BOLD_LICENCE and "same licence" in BOLD_LICENCE
    # One built before this still has the old words in its manifest; BOLD's licence is what counts.
    assert "CC BY-SA 4.0" in credit_line("pkg:BOLD-COI", "BOLD-COI 2026-10-06", "Redistribution assumed allowed pending BOLD's answer")


def test_every_public_test_file_is_listed():
    folder = ROOT / "tests" / "data" / "public"
    listed = [re.compile(re.escape(name.rsplit("/", 1)[-1]).replace(r"\*", ".*")) for name in re.findall(r"`([^`]+)`", TEXT.split("## Data in the repository")[1])]
    try:
        done = subprocess.run(["git", "ls-files", "references", "reads"], cwd=folder, capture_output=True, text=True)
    except FileNotFoundError:  # the image has no git
        pytest.skip("git is not installed")
    tracked = {line.split("/")[1] for line in done.stdout.splitlines()}
    if not tracked:
        pytest.skip("not a git clone")
    assert [name for name in sorted(tracked) if not any(pattern.match(name) for pattern in listed)] == []


def test_sources_find_their_credit():
    assert [credit_key(name) for name in ("silva", "pkg:MIDORI2-12S", "NCBI-SSU", "BOLD", "pkg:our-library")] == ["silva", "midori2", "ncbi", "bold", ""]
    assert "https://creativecommons.org/licenses/by-sa/4.0/" in credit_line("bold") and set(LICENCE_PAGES) <= {credit.licence for credit in CREDITS.values()}
    assert credit_line("pkg:our-library", "Our library 1", "CC0") == "Our library 1: CC0"
    assert "names no licence" in credit_line("pkg:our-library")


def test_setup_shows_the_ones_chosen():
    rows = credits_of(["silva", "pkg:MIDORI2-COI", "pkg:ours", "pkg:theirs"], {"MIDORI2-COI": "x", "Ours": "CC0"})
    assert [(row[0], row[1]) for row in rows] == [("SILVA", "CC BY 4.0"), ("MIDORI2-COI", "CC BY 4.0"), ("Ours", "CC0"), ("theirs", "not stated")]
    assert credits_of([]) == [] and credits_of(None) == []


def test_the_methods_text_has_the_licences_of_the_references_used(tmp_path):
    from core.methods_text import describe_run
    from tests.test_methods_text import STATE, write_run

    methods = describe_run(STATE, write_run(tmp_path, {"PR2": "failed"}))
    section = methods.markdown.split("## Licences of the reference data")[1].split("\n## ")[0]
    assert "- SILVA 138.2: CC BY 4.0" in section and "- BOLD: CC BY-SA 4.0" in section and "- MIDORI2-COI GB273: CC BY 4.0" in section
    assert "- NCBI: no restrictions" in section and "- NCBI Taxonomy:" in section and "PR2" not in section
