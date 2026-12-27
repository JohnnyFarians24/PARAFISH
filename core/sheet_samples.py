"""Plan 5.2: the samples themselves from the lab's sheet, when it says which files each one has.

A sheet with the columns ``sample_id``, ``r1`` and ``r2`` is enough to load a study: the names
of the files no longer have to follow a pattern, nor the pairs to be guessed from them. The
other columns (host, type, tissue...) are read as :mod:`core.sample_sheet` always did, and
belong to the sample of their row without matching names.

A file is looked for by its name among the ones at hand (uploaded, or in the folder that is
open on the server, with its sub-folders), so a path written on another computer also serves;
an absolute path of the server is used if it is in a folder PARAFISH may read. A row that has a
mistake gives no sample, and says which mistake and where.
"""

from __future__ import annotations

import difflib
import re
from dataclasses import dataclass, field, replace
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from core import sample_sheet as sheet

FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
GROUP_COLUMNS = ("group", "grupo")


@dataclass
class SheetSample:
    """What one sample of the sheet gives: the sample, or the mistakes that stop it."""

    label: str
    where: str
    sample: Optional[dict] = None
    errors: List[str] = field(default_factory=list)
    # A field that could not be used; the sample is made without it.
    warnings: List[str] = field(default_factory=list)


def has_files(reading: sheet.SheetReading) -> bool:
    return any(row.reads.get("r1") or row.reads.get("r2") for row in reading.rows)


class Files:
    """The FASTQ files at hand, by name. ``absolute`` turns a full path into one that may be read, or raises."""

    def __init__(self, files: Iterable[dict], absolute: Optional[Callable] = None):
        self.by_name: Dict[str, List[str]] = {}
        for item in files:
            paths = self.by_name.setdefault(str(item["filename"]), [])
            if str(item["path"]) not in paths:
                paths.append(str(item["path"]))
        self.absolute = absolute

    def find(self, written: str) -> Tuple[str, str]:
        """``(path, "")`` or ``("", why not)``."""
        text = written.strip().strip("\"'")
        name = re.split(r"[\\/]", text)[-1]
        if not name.lower().endswith(FASTQ_SUFFIXES):
            return "", f"{name or written} is not a FASTQ file (.fastq, .fq, .fastq.gz or .fq.gz)"
        if text.startswith(("/", "~")) and self.absolute:
            try:
                return str(self.absolute(text)), ""
            except (OSError, RuntimeError):
                pass  # written on another computer, perhaps: the name decides
        paths = self.by_name.get(name, [])
        if len(paths) > 1:
            ending = "/" + re.sub(r"[\\/]+", "/", text).lstrip("./")
            paths = [path for path in paths if path.endswith(ending)] or paths
        if len(paths) == 1:
            return paths[0], ""
        if paths:
            return "", f"{name} is in more than one folder; write the folder too ({'; '.join(paths[:3])})"
        close = difflib.get_close_matches(name, list(self.by_name), 1, 0.8)
        return "", f"{name} was not found" + (f"; the closest name is {close[0]}" if close else "")


def read_marker(text: str) -> Optional[str]:
    """The marker a cell names (``COI``, ``cox1``, ``18S V4``), or ``None``."""
    from analysis.sample_parsing import _infer_marker_from_name
    from core.config import SUPPORTED_MARKERS

    value = sheet.clean_text(text).upper()
    if value in SUPPORTED_MARKERS:
        return value
    if re.search(r"\b(COX?[ -]?1|COX?[ -]?I|MT-CO1)\b", value):
        return "COI"
    found = _infer_marker_from_name(value)
    return found if found in SUPPORTED_MARKERS else None


def _where(rows: List[sheet.SheetRow]) -> str:
    return "; ".join(f"{row.sheet}:{row.line}" for row in rows)


def _marker_of(rows: List[sheet.SheetRow], default: str, result: SheetSample) -> str:
    from analysis.sample_parsing import parse_fastq_name
    from core.config import SUPPORTED_MARKERS

    written = next((row.reads["marker"] for row in rows if row.reads.get("marker")), "")
    if written:
        marker = read_marker(written)
        if marker is None:
            result.errors.append(f"marker '{written}' is not known (use {', '.join(SUPPORTED_MARKERS)})")
        return marker or ""
    if default:
        return default
    name = re.split(r"[\\/]", rows[0].reads.get("r1") or rows[0].sample)[-1]
    found = parse_fastq_name(name).marker or read_marker(rows[0].sample)
    return found if found in SUPPORTED_MARKERS else "OTHER"


def _describe(sample: dict, rows: List[sheet.SheetRow], dictionary: Dict[str, str], checker, result: SheetSample) -> None:
    """The type, host and other columns of the sample's own rows."""
    # plan_details matches by name; here the rows are known to be of this sample.
    alone = {"internal_id": "s", "display_label": "s"}
    reading = sheet.SheetReading(rows=[replace(row, sample="s") for row in rows])
    [details] = sheet.plan_details(reading, [alone])[0]
    result.warnings += details.problems
    kind = details.sample_type or "sample"
    sample.update(sample_type=kind, is_control=kind != "sample", metadata=dict(details.fields))
    group = next((value for name, value in details.fields.items() if name.lower() in GROUP_COLUMNS), None)
    if group:
        sample["group"] = group
    if kind != "sample" or sheet.CONTROL_PATTERN.search(result.label):
        return
    answers = [sheet.resolve_host(row.hosts, dictionary, checker=checker) for row in rows if row.hosts]
    species = {answer.species for answer in answers if answer.status == sheet.OK}
    if len(species) == 1:
        sample["host"] = species.pop()
    elif species:
        result.warnings.append(f"{sheet.STATUS_TEXT[sheet.CONFLICT]}: {', '.join(sorted(species))}")
    elif answers:
        result.warnings.append(answers[0].message)


def plan_samples(
    reading: sheet.SheetReading, files: Files, dictionary: Optional[Dict[str, str]] = None, spine=None, marker: str = "", taken_ids: Iterable[str] = (),
) -> List[SheetSample]:
    """One :class:`SheetSample` per sample and marker of the sheet, in its order."""
    checked: Dict[str, sheet.Resolution] = {}

    def checker(species: str) -> sheet.Resolution:
        if species not in checked:
            checked[species] = sheet.check_species(species, spine)
        return checked[species]

    # Rows that say the same (a TOTAL sheet repeats those of each host) are one sample.
    grouped: Dict[tuple, List[sheet.SheetRow]] = {}
    for row in reading.rows:
        key = (sheet.normalize_name(row.sample), row.reads.get("r1", ""), row.reads.get("r2", ""), row.reads.get("marker", ""))
        grouped.setdefault(key, []).append(row)
    with_files = {key[0] for key in grouped if key[1] or key[2]}

    results: List[SheetSample] = []
    for (name, r1, r2, _), rows in grouped.items():
        if not (r1 or r2) and name in with_files:
            continue  # another sheet of the workbook, without the files
        result = SheetSample(rows[0].sample, _where(rows))
        results.append(result)
        if not r1:
            result.errors.append("has r2 and no r1" if r2 else "no file in the r1 column")
            continue
        paths = []
        for written in filter(None, (r1, r2)):
            path, why = files.find(written)
            paths.append(path)
            if why:
                result.errors.append(why)
        if len(paths) == 2 and paths[0] and paths[0] == paths[1]:
            result.errors.append("r1 and r2 are the same file")
        found = _marker_of(rows, marker, result)
        if result.errors:
            continue
        second = paths[1] if len(paths) == 2 else None
        names = [path.rsplit("/", 1)[-1] for path in paths]
        sample = {
            "display_label": rows[0].sample, "mode": "PE" if second else "SE", "kind": "PE" if second else "SE", "marker": found, "status": "ready", "selected": True,
            "r1": names[0], "r2": names[1] if second else None, "r1_path": paths[0], "r2_path": second,
            "paths": {"r1": paths[0], "r2": second} if second else {"se": paths[0], "r1": paths[0]},
        }
        _describe(sample, rows, dictionary or {}, checker, result)
        result.sample = sample
    _refuse_repeated(results)
    _name(results, set(taken_ids))
    return results


def _refuse_repeated(results: List[SheetSample]) -> None:
    by_name: Dict[tuple, List[SheetSample]] = {}
    by_file: Dict[str, List[SheetSample]] = {}
    for result in results:
        if result.sample:
            by_name.setdefault((sheet.normalize_name(result.label), result.sample["marker"]), []).append(result)
            for path in filter(None, (result.sample["r1_path"], result.sample["r2_path"])):
                by_file.setdefault(path, []).append(result)
    for group in by_name.values():
        for result in group if len(group) > 1 else []:
            others = ", ".join(other.where for other in group if other is not result)
            result.errors.append(f"the same sample has other files in {others}; give each its own name, or join the files")
    for path, group in by_file.items():
        for result in group if len(group) > 1 else []:
            others = ", ".join(f"{other.label} ({other.where})" for other in group if other is not result)
            result.errors.append(f"{path.rsplit('/', 1)[-1]} is also the file of {others}")
    for result in results:
        if result.errors:
            result.sample = None


def _name(results: List[SheetSample], taken: set) -> None:
    """The internal names: the sample's, with the marker where one sample has several."""
    made = [result.sample for result in results if result.sample]
    slugs = [re.sub(r"[^A-Za-z0-9]+", "_", sample["display_label"]).strip("_").lower() or "sample" for sample in made]
    for sample, slug in zip(made, slugs):
        base = f"{slug}_{sample['marker'].lower()}" if slugs.count(slug) > 1 else slug
        name, number = base, 1
        while name in taken:
            number += 1
            name = f"{base}_{number}"
        taken.add(name)
        sample["internal_id"] = sample["internal_sample_id"] = name


def problems_text(results: List[SheetSample]) -> List[str]:
    return [f"{result.where} ({result.label}): {error}" for result in results for error in result.errors]
