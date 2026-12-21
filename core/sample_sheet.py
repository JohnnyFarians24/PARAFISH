"""Host species from a sample sheet, without typing them one by one (plan tasks 1.6 / 5.2).

A laboratory already keeps, for every sample, the fish it came from: the thesis survey's
``Samples.xlsx`` has a ``Host`` column with codes (APTL, GBMM, SIMM, SAC) and a sample
column whose names do not quite match the FASTQ files (``154G`` for ``APTL154B``,
``G21B`` for ``GBMM21B``, ``SAC-9P`` for ``SAC9P``, non-breaking spaces, a TOTAL sheet that
repeats the per-host sheets). This module reads such a sheet, matches its rows to the loaded
samples, turns codes into species through a dictionary the user writes once
(``APTL = Trisopterus luscus``), and says, for every sample, what it will do and why
before anything is written. Nothing is applied that is ambiguous, conflicting or unknown.

The pieces are pure functions, so each failure mode has a test:

* reading: ``.xlsx``/``.xls`` (every sheet), ``.csv``/``.tsv``/``.txt`` (delimiter sniffed,
  UTF-8 with or without BOM, then Latin-1); header names in English or Portuguese; numbers
  read as text (``64`` not ``64.0``); empty rows skipped; non-breaking spaces removed;
* matching: exact name (case, spaces, ``-``, ``_``, ``.`` and marker tokens such as
  ``_COI`` ignored), then host code + fish number + tissue letter, with tissue synonyms
  (``G`` gills = ``B`` brânquias); a row that fits two samples, or a sample that two rows
  fit with different hosts, is reported, not guessed;
* resolving: dictionary first (codes and common names), then a binomial written as such;
  a code nobody defined is reported; with the NCBI taxdump configured, the species must
  exist there, and a close spelling in the same genus is suggested;
* applying: controls (blank, negative, mock...) keep no host; a host already typed is kept
  unless the user asks to overwrite it.
"""

from __future__ import annotations

import csv
import difflib
import io
import json
import re
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

# Column names in English and in the labs' own languages: data in a JSON file beside this
# module, so that it is read as input vocabulary and not as interface text.
_HEADERS = json.loads((Path(__file__).with_name("sample_sheet_headers.json")).read_text(encoding="utf-8"))
SAMPLE_HEADERS = tuple(_HEADERS["sample"])
HOST_HEADERS = tuple(_HEADERS["host"])
# Gills are "G" (guelra) in some sheets and "B" (brânquias) in the file names.
DEFAULT_TISSUE_SYNONYMS = {"G": "B"}
# File-name tokens that are not part of the sample's identity.
MARKER_TOKENS = ("COI", "18S", "16S", "12S", "28S", "ITS", "ITS1", "ITS2", "RBCL", "MATK", "V4", "V9")
CONTROL_PATTERN = re.compile(r"(blank|branco|\bneg|negative|negativo|\bntc\b|\bnc\d*\b|mock|ctrl|control|extraction|extra[cç][aã]o)", re.I)

# Statuses, in the order the preview lists them.
OK, OVERWRITE, UNCHANGED, KEEP_EXISTING = "ok", "overwrite", "unchanged", "keep_existing"
NO_ROW, AMBIGUOUS, CONFLICT, UNKNOWN_CODE, NOT_IN_TAXONOMY, NO_HOST, CONTROL = (
    "no_row",
    "ambiguous",
    "conflict",
    "unknown_code",
    "not_in_taxonomy",
    "no_host",
    "control",
)
APPLIED = {OK, OVERWRITE}
STATUS_TEXT = {
    OK: "will be filled",
    OVERWRITE: "will replace the host typed before",
    UNCHANGED: "already has this host",
    KEEP_EXISTING: "keeps the host typed before (overwrite is off)",
    NO_ROW: "no row of the sheet matches this sample",
    AMBIGUOUS: "a row of the sheet matches more than one sample",
    CONFLICT: "rows of the sheet give this sample different hosts",
    UNKNOWN_CODE: "host code not in the dictionary",
    NOT_IN_TAXONOMY: "species not found in the NCBI taxonomy",
    NO_HOST: "the matching row has no host",
    CONTROL: "looks like a control: no host",
}


# ── reading ──────────────────────────────────────────────────────────────────


def clean_text(value) -> str:
    """Text of a cell: NFKC (so non-breaking spaces become spaces), trimmed, numbers without .0."""
    if value is None:
        return ""
    if isinstance(value, float):
        if value != value:  # NaN
            return ""
        if value.is_integer():
            value = int(value)
    text = unicodedata.normalize("NFKC", str(value)).replace("\u200b", "")
    text = " ".join(text.split())
    return "" if text.lower() in {"nan", "none", "null"} else text


@dataclass
class SheetRow:
    sheet: str
    line: int  # 1-based row in the sheet, header = 1
    sample: str
    hosts: List[str]  # every host-like column, in order (Host, Host.1, ...)


@dataclass
class SheetReading:
    rows: List[SheetRow] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)


def _header_index(header: List[str], names: Tuple[str, ...]) -> List[int]:
    found = []
    for index, cell in enumerate(header):
        name = re.sub(r"\.\d+$", "", clean_text(cell).lower())  # pandas' Host.1
        if name in names:
            found.append(index)
    return found


def _rows_from_table(sheet: str, table: List[List[str]], reading: SheetReading) -> None:
    table = [[clean_text(cell) for cell in row] for row in table]
    header_line = next((number for number, row in enumerate(table) if _header_index(row, SAMPLE_HEADERS)), None)
    if header_line is None:
        reading.notes.append(f"Sheet '{sheet}': no sample column (expected a header such as Sample); skipped.")
        return
    header = table[header_line]
    sample_column = _header_index(header, SAMPLE_HEADERS)[0]
    host_columns = _header_index(header, HOST_HEADERS)
    if not host_columns:
        reading.notes.append(f"Sheet '{sheet}': no host column (expected a header such as Host); skipped.")
        return
    for number, row in enumerate(table[header_line + 1 :], start=header_line + 2):
        sample = row[sample_column] if sample_column < len(row) else ""
        if not sample:
            continue
        hosts = [row[column] for column in host_columns if column < len(row) and row[column]]
        reading.rows.append(SheetRow(sheet, number, sample, hosts))


def read_sample_sheet(data: bytes, filename: str) -> SheetReading:
    """Every (sample, host) row of an Excel or text sample sheet, with notes on what was skipped."""
    reading = SheetReading()
    suffix = Path(filename).suffix.lower()
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        import pandas as pd

        try:
            sheets = pd.read_excel(io.BytesIO(data), sheet_name=None, header=None, dtype=object)
        except Exception as exc:  # a corrupt or password-protected workbook
            reading.notes.append(f"Could not read {filename}: {exc}")
            return reading
        for name, frame in sheets.items():
            _rows_from_table(str(name), frame.values.tolist(), reading)
    else:
        text = None
        for encoding in ("utf-8-sig", "latin-1"):
            try:
                text = data.decode(encoding)
                break
            except UnicodeDecodeError:
                continue
        try:
            dialect = csv.Sniffer().sniff(text[:4096], delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel_tab if "\t" in text.splitlines()[0] else csv.excel
        _rows_from_table(Path(filename).name, list(csv.reader(io.StringIO(text), dialect)), reading)
    if not reading.rows:
        reading.notes.append("No sample rows found.")
    return reading


# ── the host dictionary ──────────────────────────────────────────────────────


def parse_dictionary(text: str) -> Tuple[Dict[str, str], List[str]]:
    """``{normalized code: species}`` from lines such as ``APTL = Trisopterus luscus``."""
    mapping: Dict[str, str] = {}
    problems: List[str] = []
    for number, raw in enumerate((text or "").splitlines(), start=1):
        line = clean_text(raw.split("#", 1)[0].replace("\t", " = ", 1))
        if not line:
            continue
        match = re.match(r"^(.+?)\s*(?:=|:|\t|->)\s*(.*)$", line)
        if not match:
            problems.append(f"Line {number} ('{line}'): write CODE = Genus species")
            continue
        code, species = normalize_name(match.group(1)), clean_text(match.group(2)).replace("_", " ")
        if not species:
            # "SAC = " is the line the sheet import adds for a code still to define.
            problems.append(f"{clean_text(match.group(1))}: write its species after the =")
            continue
        if code in mapping and mapping[code] != species:
            problems.append(f"Line {number}: {match.group(1)} is defined twice ({mapping[code]} / {species}); the first is used")
            continue
        mapping[code] = species
    return mapping, problems


# ── matching ─────────────────────────────────────────────────────────────────


def normalize_name(name: str) -> str:
    return re.sub(r"[\s\-_.]+", "", clean_text(name)).upper()


def sample_core(label: str) -> str:
    """A loaded sample's name without marker tokens and separators: ``APTL154B_COI`` -> ``APTL154B``."""
    text = clean_text(label)
    for token in MARKER_TOKENS:
        text = re.sub(rf"(?i)(^|[\s_\-.]){re.escape(token)}(?=$|[\s_\-.])", r"\1", text)
    return normalize_name(text)


_PARTS = re.compile(r"^([A-Z]*?)(\d+)([A-Z]*)$")


def name_parts(name: str) -> Optional[Tuple[str, int, str]]:
    """``(letters, fish number, tissue)`` of names like ``APTL154B``, ``G21B``, ``SAC9P``."""
    match = _PARTS.match(name)
    if not match:
        return None
    return match.group(1), int(match.group(2)), match.group(3)


def _tissue(letter: str, synonyms: Dict[str, str]) -> str:
    return synonyms.get(letter, letter)


@dataclass
class RowMatch:
    row: SheetRow
    samples: List[str]  # internal ids
    method: str


def match_rows(rows: List[SheetRow], samples: List[dict], tissue_synonyms: Optional[Dict[str, str]] = None) -> List[RowMatch]:
    """Each sheet row and the loaded samples it fits: by exact name first, then by code + number + tissue."""
    synonyms = dict(DEFAULT_TISSUE_SYNONYMS if tissue_synonyms is None else tissue_synonyms)
    by_core: Dict[str, List[str]] = {}
    by_parts: Dict[Tuple[str, int, str], List[str]] = {}
    for sample in samples:
        sample_id = sample.get("internal_id")
        for label in {sample.get("display_label") or "", sample_id or ""}:
            core = sample_core(label)
            if not core:
                continue
            by_core.setdefault(core, [])
            if sample_id not in by_core[core]:
                by_core[core].append(sample_id)
            parts = name_parts(core)
            if parts:
                key = (parts[0], parts[1], _tissue(parts[2], synonyms))
                by_parts.setdefault(key, [])
                if sample_id not in by_parts[key]:
                    by_parts[key].append(sample_id)
    matches = []
    for row in rows:
        name = normalize_name(row.sample)
        if name in by_core:
            matches.append(RowMatch(row, by_core[name], "name"))
            continue
        parts = name_parts(name)
        found: List[str] = []
        if parts:
            letters, number, tissue = parts
            # The host code of the row (APTL, GBMM...) stands for the letters the file
            # names carry; the row's own letters (G for GBMM, I for SIMM, SAC) are tried too.
            codes = [normalize_name(host) for host in row.hosts] + ([letters] if letters else [])
            for code in dict.fromkeys(codes):
                for candidate in by_parts.get((code, number, _tissue(tissue, synonyms)), []):
                    if candidate not in found:
                        found.append(candidate)
        matches.append(RowMatch(row, found, "code+number+tissue" if found else "none"))
    return matches


# ── resolving the host ───────────────────────────────────────────────────────


@dataclass
class Resolution:
    species: str = ""
    status: str = OK
    message: str = ""


_BINOMIAL = re.compile(r"^[A-Z][a-z]+ [a-z][a-z\-]+$")


def resolve_host(values: List[str], dictionary: Dict[str, str], spine=None, checker=None) -> Resolution:
    """The species a row's host cells stand for: dictionary, else a binomial, else unknown."""
    if not values:
        return Resolution(status=NO_HOST, message=STATUS_TEXT[NO_HOST])
    species = ""
    for value in values:
        key = normalize_name(value)
        if key in dictionary:
            species = dictionary[key]
            break
        candidate = clean_text(value).replace("_", " ")
        if _BINOMIAL.match(candidate):
            species = candidate
            break
    if not species:
        codes = ", ".join(dict.fromkeys(values))
        return Resolution(status=UNKNOWN_CODE, message=f"{STATUS_TEXT[UNKNOWN_CODE]}: {codes}")
    return checker(species) if checker else check_species(species, spine)


def check_species(species: str, spine=None) -> Resolution:
    """With the NCBI taxonomy at hand, the species must be in it; a close spelling is suggested."""
    if spine is None:
        return Resolution(species=species, status=OK)
    if spine.candidates(species):
        return Resolution(species=species, status=OK)
    suggestion = closest_species(species, spine)
    hint = f"; did you mean {suggestion}?" if suggestion else ""
    return Resolution(species=species, status=NOT_IN_TAXONOMY, message=f"{species}: {STATUS_TEXT[NOT_IN_TAXONOMY]}{hint}")


def closest_species(species: str, spine) -> str:
    genus = species.split()[0]
    try:
        names = [
            name
            for (name,) in spine._connection.execute("SELECT name FROM names WHERE class = 'scientific name' AND name LIKE ? LIMIT 5000", (f"{genus[:4]}% %",))
        ]
    except Exception:
        return ""
    close = difflib.get_close_matches(species, names, n=1, cutoff=0.8)
    return close[0] if close else ""


# ── the plan ─────────────────────────────────────────────────────────────────


@dataclass
class PlanRow:
    sample_id: str
    label: str
    current: str
    species: str
    status: str
    message: str
    source: str  # sheet and line, or ""


def plan_import(
    reading: SheetReading,
    samples: List[dict],
    dictionary: Dict[str, str],
    spine=None,
    overwrite: bool = False,
    tissue_synonyms: Optional[Dict[str, str]] = None,
) -> Tuple[List[PlanRow], List[str]]:
    """What importing the sheet would do to each loaded sample, and notes on rows that fit none."""
    matches = match_rows(reading.rows, samples, tissue_synonyms)
    checked: Dict[str, Resolution] = {}

    def checker(species: str) -> Resolution:
        # One lookup per species, not per row: a sheet of 131 samples names 3 fish.
        if species not in checked:
            checked[species] = check_species(species, spine)
        return checked[species]

    per_sample: Dict[str, List[Tuple[SheetRow, Resolution]]] = {}
    ambiguous: Dict[str, List[SheetRow]] = {}
    notes = list(reading.notes)
    unmatched = []
    for match in matches:
        if not match.samples:
            unmatched.append(match.row)
            continue
        resolution = resolve_host(match.row.hosts, dictionary, spine, checker)
        if len(match.samples) > 1:
            for sample_id in match.samples:
                ambiguous.setdefault(sample_id, []).append(match.row)
            continue
        per_sample.setdefault(match.samples[0], []).append((match.row, resolution))
    if unmatched:
        shown = ", ".join(f"{row.sample} ({row.sheet}:{row.line})" for row in unmatched[:12])
        more = f" and {len(unmatched) - 12} more" if len(unmatched) > 12 else ""
        notes.append(f"{len(unmatched)} row(s) of the sheet match no loaded sample: {shown}{more}.")

    plan: List[PlanRow] = []
    for sample in samples:
        sample_id = sample.get("internal_id")
        label = sample.get("display_label") or sample_id
        current = clean_text(sample.get("host"))
        entries = per_sample.get(sample_id, [])
        source = "; ".join(dict.fromkeys(f"{row.sheet}:{row.line} ({row.sample})" for row, _ in entries))

        def add(status, species="", message=""):
            plan.append(PlanRow(sample_id, label, current, species, status, message or STATUS_TEXT[status], source))

        if CONTROL_PATTERN.search(label or ""):
            add(CONTROL)
            continue
        if sample_id in ambiguous and not entries:
            rows = ", ".join(f"{row.sample} ({row.sheet}:{row.line})" for row in ambiguous[sample_id])
            add(AMBIGUOUS, message=f"{STATUS_TEXT[AMBIGUOUS]}: {rows}")
            continue
        if not entries:
            add(NO_ROW)
            continue
        resolved = {resolution.species for _, resolution in entries if resolution.species}
        failures = [resolution for _, resolution in entries if resolution.status != OK]
        if len(resolved) > 1:
            add(CONFLICT, message=f"{STATUS_TEXT[CONFLICT]}: {', '.join(sorted(resolved))}")
            continue
        if not resolved:
            add(failures[0].status, message=failures[0].message)
            continue
        species = next(iter(resolved))
        failure = next((resolution for resolution in failures if resolution.species == species), None)
        if failure is not None:
            add(failure.status, species, failure.message)
        elif current == species:
            add(UNCHANGED, species)
        elif current and not overwrite:
            add(KEEP_EXISTING, species, f"{STATUS_TEXT[KEEP_EXISTING]}: {current}")
        elif current:
            add(OVERWRITE, species, f"{STATUS_TEXT[OVERWRITE]}: {current}")
        else:
            add(OK, species)
    return plan, notes


def apply_plan(plan: List[PlanRow], samples: List[dict]) -> int:
    """Write the hosts of the rows the plan applies. Returns how many samples changed."""
    by_id = {sample.get("internal_id"): sample for sample in samples}
    changed = 0
    for row in plan:
        if row.status in APPLIED and row.sample_id in by_id:
            by_id[row.sample_id]["host"] = row.species
            changed += 1
    return changed


def codes_without_species(reading: SheetReading, dictionary: Dict[str, str]) -> List[str]:
    """Host values of the sheet that the dictionary does not cover and are not binomials."""
    missing = []
    for row in reading.rows:
        values = row.hosts
        if not values or any(normalize_name(value) in dictionary or _BINOMIAL.match(clean_text(value).replace("_", " ")) for value in values):
            continue
        code = clean_text(values[0])
        if code not in missing:
            missing.append(code)
    return missing


def summary(plan: Iterable[PlanRow]) -> Dict[str, int]:
    counts: Dict[str, int] = {}
    for row in plan:
        counts[row.status] = counts.get(row.status, 0) + 1
    return counts
