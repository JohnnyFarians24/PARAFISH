"""Plan 7.4: the licence of each reference and the credit it asks for, in one place.

Setup shows them for the sources chosen, the methods text (plan 5.4) for the ones a run used,
and THIRD_PARTY_LICENSES.md has the same ones with where and when each was read. The
licences of the programs are in that file and in docker/licences.tsv.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Tuple


@dataclass(frozen=True)
class Credit:
    title: str
    licence: str
    source: str  # the page that states it
    asks: str  # what whoever uses or passes on the data has to do


CREDITS: Dict[str, Credit] = {
    "silva": Credit("SILVA", "CC BY 4.0", "https://www.arb-silva.de/silva-license-information", "credit SILVA and link to the licence"),
    "pr2": Credit("PR2", "MIT", "https://github.com/pr2database/pr2database/blob/master/LICENSE.md", "keep the copyright notice with copies of the data"),
    "bold": Credit(
        "BOLD", "CC BY-SA 4.0", "https://bench.boldsystems.org/index.php/datapackages/Latest",
        "credit BOLD Systems, and share copies or adapted versions of the data under the same licence",
    ),
    "midori2": Credit("MIDORI2", "CC BY 4.0", "https://doi.org/10.5281/zenodo.22685701", "credit MIDORI2 and link to the licence"),
    "ncbi": Credit(
        "NCBI", "no restrictions from NCBI", "https://www.ncbi.nlm.nih.gov/home/about/policies/",
        "acknowledge NCBI; submitters may claim rights to their own sequences",
    ),
    "taxdump": Credit("NCBI Taxonomy", "no restrictions from NCBI", "https://www.ncbi.nlm.nih.gov/home/about/policies/", "acknowledge NCBI"),
}

LICENCE_PAGES = {"CC BY 4.0": "https://creativecommons.org/licenses/by/4.0/", "CC BY-SA 4.0": "https://creativecommons.org/licenses/by-sa/4.0/"}


def credit_key(source: str) -> str:
    """The entry of a run's source (``silva``, ``pkg:MIDORI2-COI``, ``NCBI-SSU``), or ``""``."""
    name = str(source or "").lower().removeprefix("pkg:")
    if name in CREDITS:
        return name
    return next((key for key in ("midori2", "bold", "ncbi") if name.startswith(key)), "")


def credit_line(source: str, label: str = "", licence: str = "") -> str:
    """"SILVA: CC BY 4.0 (page); credit SILVA...". ``licence`` is what a package of the user's says of itself."""
    key = credit_key(source)
    if not key:
        return f"{label or str(source).removeprefix('pkg:')}: {licence or 'its package names no licence; ask who made it before sharing its data'}"
    credit = CREDITS[key]
    page = LICENCE_PAGES.get(credit.licence)
    return f"{label or credit.title}: {credit.licence}{f' ({page})' if page else ''}, stated at {credit.source}; {credit.asks}"


def credits_of(sources: Iterable[str], packages: Dict[str, str] | None = None) -> List[Tuple[str, str, str, str]]:
    """``(title, licence, page, what it asks)`` of each source chosen, for Setup. ``packages`` is ``{name: licence}``."""
    packages = {name.lower(): (name, licence) for name, licence in (packages or {}).items()}
    rows = []
    for source in sources or []:
        name = str(source).removeprefix("pkg:")
        title, stated = packages.get(name.lower(), (name, ""))
        if key := credit_key(source):
            credit = CREDITS[key]
            rows.append((title if str(source).startswith("pkg:") else credit.title, credit.licence, credit.source, credit.asks))
        else:
            rows.append((title, stated or "not stated", "", "ask who made it before sharing its data" if not stated else ""))
    return rows
