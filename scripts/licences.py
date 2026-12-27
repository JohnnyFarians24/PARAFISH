"""Plan 7.4: docker/licences.tsv, the licence and the source of every package of the image.

    python scripts/licences.py --pkgs <package cache of micromamba> [--pkgs ...]

Conda packages are the ones of conda-lock.yml; their licence and the address of their source
code come from the package itself (``info/about.json`` and its recipe), so the packages have to
be in the cache given. Python packages are the ones of requirements.lock, and have to be
installed in the environment that runs this. Run it again whenever either lock changes:
tests/test_licences.py fails until the table matches them, or if a package has no licence.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TABLE = ROOT / "docker" / "licences.tsv"
COLUMNS = ("installer", "package", "version", "licence", "licence_text", "source")

# Read by hand in the licence file of the package (or of its source), where its own field is empty or vague.
_PERL = "GPL-1.0-or-later OR Artistic-1.0-Perl"
BY_HAND = {
    ("conda", "tbb-devel"): "Apache-2.0",
    ("conda", "r-stringi"): "BSD-3-Clause AND ICU",
    ("conda", "fastqc"): "GPL-3.0-or-later",
    ("conda", "trimmomatic"): "GPL-3.0",
    ("conda", "perl-archive-tar"): _PERL,
    ("conda", "perl-io-compress"): _PERL,
    ("conda", "perl-types-serialiser"): _PERL,
    ("pip", "luddite"): "Apache-2.0",
    ("pip", "gprofiler-official"): "BSD-3-Clause",
}


def locked_conda(text: str) -> list:
    """``(name, version, file name without extension)`` of each package of conda-lock.yml."""
    found = []
    for url in re.findall(r"^\s*url: (\S+)$", text, re.MULTILINE):
        stem = re.sub(r"\.(conda|tar\.bz2)$", "", url.rsplit("/", 1)[1])
        name, version, _build = stem.rsplit("-", 2)
        found.append((name, version, stem))
    return sorted(set(found))


def locked_pip(text: str) -> list:
    """``(name, version)`` of each package of requirements.lock."""
    return sorted(set(re.findall(r"^([A-Za-z0-9_.\-]+)==([^\s;\\]+)", text, re.MULTILINE)), key=lambda item: item[0].lower())


def normal(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def _recipe_source(info: Path) -> str:
    for name in ("recipe/meta.yaml", "recipe/rendered_recipe.yaml", "recipe/recipe.yaml"):
        path = info / name
        if path.is_file():
            urls = [url for url in re.findall(r"^\s*(?:-\s+)?(?:url|git_url|git):\s*[\"']?((?:https?|ftp)://[^\s\"']+)", path.read_text(encoding="utf-8", errors="replace"), re.MULTILINE)]
            urls += re.findall(r"^\s*-\s+[\"']?((?:https?|ftp)://[^\s\"']+)", path.read_text(encoding="utf-8", errors="replace"), re.MULTILINE)
            code = [url for url in urls if "{" not in url and re.search(r"\.(tar|tgz|zip|gz|bz2|xz|git|jar)", url)]
            if code:
                return code[0]
    return ""


def conda_rows(caches: list) -> list:
    infos = {}
    for cache in caches:
        for index in Path(cache).rglob("info/index.json"):
            infos.setdefault(index.parent.parent.name, index.parent)
    rows = []
    for name, version, stem in locked_conda((ROOT / "conda-lock.yml").read_text(encoding="utf-8")):
        if stem not in infos:
            sys.exit(f"{stem} is not in the package caches given")
        info = infos[stem]
        about = json.loads((info / "about.json").read_text(encoding="utf-8")) if (info / "about.json").is_file() else {}
        licence = str(about.get("license") or json.loads((info / "index.json").read_text(encoding="utf-8")).get("license") or "").strip()
        texts = any(path.is_file() for path in (info / "licenses").rglob("*")) if (info / "licenses").is_dir() else False
        home = about.get("dev_url") or about.get("home") or ""
        home = home[0] if isinstance(home, list) and home else home
        rows.append(["conda", name, version, licence, "yes" if texts else "no", _recipe_source(info) or str(home)])
    return rows


def pip_rows() -> list:
    rows = []
    for name, version in locked_pip((ROOT / "requirements.lock").read_text(encoding="utf-8")):
        dist = metadata.distribution(name)
        if dist.version != version:
            sys.exit(f"{name} {dist.version} is installed, requirements.lock has {version}")
        meta = dist.metadata
        licence = (meta.get("License-Expression") or "").strip()
        if not licence:
            classes = [value.rsplit(" :: ", 1)[1] for value in meta.get_all("Classifier") or [] if value.startswith("License :: ") and not value.endswith("OSI Approved")]
            short = (meta.get("License") or "").strip()
            licence = short if short and len(short) < 60 and "\n" not in short else "; ".join(classes)
        texts = any(re.search(r"(^|/)(licen[cs]e|copying|notice)", str(path), re.IGNORECASE) for path in dist.files or [] if ".dist-info/" in str(path))
        rows.append(["pip", name, version, licence, "yes" if texts else "no", f"https://pypi.org/project/{normal(name)}/{version}/#files"])
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pkgs", action="append", required=True, help="package cache of micromamba (more than one: repeat)")
    rows = conda_rows(parser.parse_args().pkgs) + pip_rows()
    for row in rows:
        if (row[0], row[1]) in BY_HAND:
            row[3] = BY_HAND[row[0], row[1]]
        row[3] = re.sub(r"\s+", " ", row[3])
    missing = [f"{row[0]} {row[1]}" for row in rows if not row[3]]
    TABLE.write_text("\n".join("\t".join(row) for row in [list(COLUMNS), *rows]) + "\n", encoding="utf-8")
    print(f"{len(rows)} packages in {TABLE.relative_to(ROOT)}" + (f"; without a licence: {', '.join(missing)}" if missing else ""))


if __name__ == "__main__":
    main()
