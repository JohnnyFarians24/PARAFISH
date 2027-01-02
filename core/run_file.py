"""Plan 3.3: a run described in one TOML file, to start it without the interface.

``parafish run my_run.toml`` does what the Setup page does, with the same engine. The file can
be written by hand (only the reads are needed: what is not said is what Setup has when nobody
touches it) or saved from a finished run, on the Results page or with ``parafish export``, and
then it holds every setting, so it does not depend on the defaults of a later version.

    [run]
    project = "guadiana"
    method = "vsearch"            # vsearch (OTUs), dada2 (ASVs) or both
    db_sources = ["silva", "pr2"]

    [reads]                       # a folder of FASTQ files ...
    folder = "/data/guadiana"
    # sheet = "samples.xlsx"      # the lab's sheet, with the columns sample_id, r1 and r2

    [[samples]]                   # ... or each sample
    r1 = "reads/A_R1.fastq.gz"
    r2 = "reads/A_R2.fastq.gz"

    [vsearch]                     # settings, by the names PROVENANCE.txt uses
    id = 0.97

A name this version does not know is an error, never ignored: a typing mistake would otherwise
run with the default and look right. Paths are relative to the folder of the file.
"""

from __future__ import annotations

import difflib
import json
import os
import re
import tomllib
from pathlib import Path
from typing import Any, Dict, List, Optional

STAGES = ("qc", "preprocess", "analysis", "databases", "phylo")
METHODS = ("vsearch", "dada2", "both")
SOURCES = ("silva", "pr2", "bold", "ncbi")
# Section of the file -> group of the run's settings.
GROUPS = {
    "trimmomatic": "trimmomatic_params", "merging": "pear_params", "vsearch": "vsearch_params", "dada2": "dada2_params",
    "bold": "bold_params", "mafft": "mafft_params", "phylo": "phylo_params",
}
# The stage each group belongs to: Setup notes in the group whether it is on.
_GROUP_STAGE = {"trimmomatic": "preprocess", "merging": "preprocess", "vsearch": "analysis", "dada2": "analysis", "bold": "databases", "phylo": "phylo"}
# Settings the page always sends and RunConfig has no default for, with the page's values.
_PAGE_SETTINGS: Dict[str, Dict[str, Any]] = {
    "vsearch": {
        "primer_preset": "auto", "primer_fwd": "", "primer_rev": "", "ncbi_evalue": "1e-10", "ncbi_maxhits": 5, "db_consensus": "lca",
        "species_threshold": 97, "host_sequences": None, "workers": 4,
    },
}
# Settings some runs have and the page does not always send.
_OPTIONAL = {
    "vsearch": {
        "custom_db_path": "", "custom_db_kind": "", "ncbi_task": "", "ncbi_word_size": 0, "primer_check_min_pct": 50.0, "disk_check": True,
        "primer_strip_left": 0, "primer_strip_right": 0,
        # Plan 2.7, single-end: one length for every read, chosen from the qualities when 0.
        "fastq_trunclen": 0, "fastq_trunc_auto": True,
    },
    "dada2": {"err_nbases": 0, "join_unmerged": True},
}
_PATHS = {("vsearch", "custom_db_path"), ("vsearch", "host_sequences"), ("dada2", "ref_fasta")}
_CHOICES = {
    ("merging", "merger"): ("vsearch", "pear"), ("merging", "order"): ("merge_first", "trim_first"), ("vsearch", "db_consensus"): ("lca", "strict", "majority"),
    ("dada2", "input"): ("primer_trimmed", "quality_trimmed"), ("dada2", "pool"): ("false", "pseudo"),
}
_RUN_KEYS = ("project", "method", "stages", "db_sources", "phylo_mode")
_READS_KEYS = ("folder", "r1", "r2", "marker", "sheet", "hosts")
_SAMPLE_KEYS = ("id", "label", "r1", "r2", "marker", "type", "group", "host", "metadata")


class RunFileError(ValueError):
    """The file cannot be used; the message says where and why."""


def defaults() -> Dict[str, Dict[str, Any]]:
    """Every setting with the value it has when Setup is not touched."""
    from core.models import AnalysisBranch, RunConfig

    config = RunConfig(run_id="", samples=[], branch=AnalysisBranch.VSEARCH)
    return {section: {**getattr(config, group), **_PAGE_SETTINGS.get(section, {})} for section, group in GROUPS.items()}


# ── reading ──────────────────────────────────────────────────────────────

def _known(name: str, names, where: str) -> None:
    if name not in names:
        close = difflib.get_close_matches(str(name), [str(item) for item in names], 1)
        raise RunFileError(f"{where}: '{name}' is not known" + (f" (did you mean '{close[0]}'?)" if close else f"; use one of: {', '.join(names)}"))


def _table(data: dict, name: str) -> dict:
    value = data.get(name, {})
    if not isinstance(value, dict):
        raise RunFileError(f"'{name}' must be a section, [{name}]")
    return value


def _same_kind(value, default) -> bool:
    if isinstance(default, bool) or isinstance(value, bool):
        return isinstance(value, bool) and isinstance(default, bool)
    if isinstance(default, (int, float)):
        return isinstance(value, (int, float))
    if default is None:
        return isinstance(value, str)
    return isinstance(value, type(default))


def _path(value: str, base: Path) -> str:
    """Absolute, without following links: the name of the file is the user's."""
    return os.path.abspath(base / os.path.expanduser(value))


def _settings(data: dict, base: Path, stages) -> Dict[str, dict]:
    groups = {}
    for section, known in defaults().items():
        given = dict(_table(data, section))
        optional = _OPTIONAL.get(section, {})
        unset = given.pop("unset", [])
        for name in unset:
            _known(name, known, f"[{section}] unset")
        for name, value in given.items():
            _known(name, {**known, **optional}, f"[{section}]")
            default = known.get(name, optional.get(name))
            if not _same_kind(value, default):
                kind = "text" if default is None else {"bool": "true or false", "int": "a number", "float": "a number", "str": "text", "list": "a list", "dict": "a table"}[type(default).__name__]
                raise RunFileError(f"[{section}] {name} must be {kind}, not {value!r}")
            if (section, name) in _CHOICES:
                _known(value, _CHOICES[(section, name)], f"[{section}] {name}")
            if isinstance(default, dict):
                for inner in value:
                    _known(inner, default, f"[{section}.{name}]")
                given[name] = {**default, **value}
            if (section, name) in _PATHS and value:
                given[name] = _path(value, base)
        settings = {**known, **given, **dict.fromkeys(unset)}
        if section in _GROUP_STAGE:
            settings["enabled"] = _GROUP_STAGE[section] in stages
        groups[GROUPS[section]] = settings
    preset = groups["vsearch_params"].get("primer_preset")
    if preset not in ("", "auto"):
        from analysis.vsearch_runner import PRIMER_PRESETS, preset_lengths

        _known(preset, tuple(PRIMER_PRESETS), "[vsearch] primer_preset")
        # Plan 2.7: a pair brings the lengths of its fragment, as Setup does when it is chosen.
        shortest, longest = preset_lengths(preset)
        for section, name, value in (("merging", "min_length", shortest), ("merging", "max_length", longest), ("vsearch", "fastq_minlen", shortest)):
            if name not in _table(data, section):
                groups[GROUPS[section]][name] = value
    return groups


def _sheet_samples(reads: dict, base: Path) -> List[dict]:
    """Plan 5.2: the samples of the lab's sheet; every mistake in it is told, and none is left out."""
    from core import sample_sheet, sheet_samples

    for name in ("r1", "r2"):
        if name in reads:
            raise RunFileError(f"[reads] {name} is not used with sheet: the sheet says the files of each sample")
    sheet_path = Path(_path(str(reads["sheet"]), base))
    if not sheet_path.is_file():
        raise RunFileError(f"[reads] sheet: {sheet_path} does not exist")
    folder = Path(_path(reads["folder"], base)) if reads.get("folder") else sheet_path.parent
    if not folder.is_dir():
        raise RunFileError(f"[reads] folder: {folder} is not a folder")
    hosts = reads.get("hosts", {})
    if not isinstance(hosts, dict) or not all(isinstance(species, str) for species in hosts.values()):
        raise RunFileError('[reads] hosts must be a table of codes, for example hosts = { APTL = "Trisopterus luscus" }')
    reading = sample_sheet.read_sample_sheet(sheet_path.read_bytes(), sheet_path.name)
    if not sheet_samples.has_files(reading):
        raise RunFileError(f"[reads] sheet: {sheet_path.name} has no files (columns r1 and r2). " + " ".join(reading.notes))
    files = [{"filename": path.name, "path": str(path)} for path in sorted(folder.rglob("*")) if path.is_file() and path.name.lower().endswith(sheet_samples.FASTQ_SUFFIXES)]

    def absolute(written: str) -> str:
        path = Path(written).expanduser()
        if not path.is_file():
            raise FileNotFoundError(written)
        return os.path.abspath(path)

    results = sheet_samples.plan_samples(
        reading, sheet_samples.Files(files, absolute), {sample_sheet.normalize_name(code): species for code, species in hosts.items()}, marker=str(reads.get("marker") or ""),
    )
    problems = sheet_samples.problems_text(results) + [f"{result.where} ({result.label}): {warning}" for result in results for warning in result.warnings]
    if problems:
        more = f"\n  and {len(problems) - 20} more" if len(problems) > 20 else ""
        raise RunFileError(f"[reads] sheet: {sheet_path.name} has {len(problems)} mistake(s):\n  " + "\n  ".join(problems[:20]) + more)
    samples = [result.sample for result in results]
    return [
        _sample({
            key: value for key, value in {
                "id": sample["internal_id"], "label": sample["display_label"], "r1": sample["r1_path"], "r2": sample["r2_path"], "marker": sample["marker"],
                "type": sample["sample_type"], "group": sample.get("group"), "host": sample.get("host"), "metadata": sample["metadata"],
            }.items() if value
        }, base, f"[reads] {sample['display_label']}")
        for sample in samples
    ]


def _folder_samples(reads: dict, base: Path) -> List[dict]:
    """The samples of a folder, as the Samples page would make them; or, with ``r1`` and ``r2``
    (``"{id}_COI_R1.fastq.gz"``), one per file that fits, named by its ``{id}``."""
    for name in reads:
        _known(name, _READS_KEYS, "[reads]")
    if reads.get("sheet"):
        return _sheet_samples(reads, base)
    if "hosts" in reads:
        raise RunFileError("[reads] hosts needs sheet")
    if not isinstance(reads.get("folder"), str) or not reads["folder"]:
        raise RunFileError("[reads] needs folder, the folder of the FASTQ files")
    folder = Path(_path(reads["folder"], base))
    if not folder.is_dir():
        raise RunFileError(f"[reads] folder: {folder} is not a folder")
    marker = str(reads.get("marker") or "")
    pattern = reads.get("r1")
    if pattern is None:
        if "r2" in reads:
            raise RunFileError("[reads] r2 needs r1")
        from ui.callbacks_samples import _samples_from_files

        files = [
            {"filename": path.name, "path": str(path), "size": path.stat().st_size}
            for path in sorted(folder.iterdir()) if path.is_file() and path.name.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))
        ]
        if not files:
            raise RunFileError(f"[reads] folder: there is no FASTQ file in {folder}")
        from core.fastq_check import fastq_problem

        for item in files:
            if problem := fastq_problem(item["path"]):
                raise RunFileError(f"[reads] {item['filename']} {problem}")
        records = _samples_from_files(files, folder, None, None, "")[0]["samples"]
        return [{**record, "marker": marker or record.get("marker")} for record in records]
    if str(pattern).count("{id}") != 1 or ("r2" in reads and str(reads["r2"]).count("{id}") != 1):
        raise RunFileError('[reads] r1 and r2 need one {id} each, for example r1 = "{id}_R1.fastq.gz"')
    before, after = pattern.split("{id}")
    records = []
    for path in sorted(folder.iterdir()):
        found = re.fullmatch(re.escape(before) + r"(.+)" + re.escape(after), path.name)
        if not found or not path.is_file():
            continue
        record = {"id": found.group(1), "r1": str(path), "marker": marker}
        if "r2" in reads:
            mate = folder / reads["r2"].replace("{id}", found.group(1))
            if not mate.is_file():
                raise RunFileError(f"[reads] {path.name} has no pair: {mate.name} is not in {folder}")
            record["r2"] = str(mate)
        records.append(record)
    if not records:
        raise RunFileError(f"[reads] no file in {folder} fits {pattern}")
    return [_sample(record, base, f"[reads] {record['id']}") for record in records]


def _sample(record: dict, base: Path, where: str) -> dict:
    from analysis.sample_parsing import parse_fastq_name
    from core.models import SAMPLE_TYPES
    from core.path_guard import path_component

    if not isinstance(record, dict):
        raise RunFileError(f"{where} must be a section, [[samples]]")
    for name, value in record.items():
        _known(name, _SAMPLE_KEYS, where)
        if not isinstance(value, dict if name == "metadata" else str):
            raise RunFileError(f"{where}: {name} must be {'a table' if name == 'metadata' else 'text'}, not {value!r}")
    if not record.get("r1"):
        raise RunFileError(f"{where} needs r1, the file of its reads")
    parsed = parse_fastq_name(record["r1"])
    identifier = record.get("id") or re.sub(r"[^A-Za-z0-9]+", "_", parsed.internal_sample_id).strip("_").lower()
    if path_component(identifier) != identifier:
        raise RunFileError(f"{where}: id '{identifier}' cannot be the name of a folder")
    marker = record.get("marker") or parsed.marker or "OTHER"
    from core.config import SUPPORTED_MARKERS

    _known(marker, (*SUPPORTED_MARKERS, "OTHER"), f"{where}: marker")
    kind = record.get("type") or "sample"
    _known(kind, tuple(SAMPLE_TYPES), f"{where}: type")
    r2 = record.get("r2")
    return {
        "internal_id": identifier, "internal_sample_id": identifier, "display_label": record.get("label") or identifier,
        "r1_path": _path(record["r1"], base), "r2_path": _path(r2, base) if r2 else None, "mode": "PE" if r2 else "SE", "marker": marker,
        "selected": True, "sample_type": kind, "is_control": kind != "sample", "group": record.get("group"), "host": record.get("host"),
        "metadata": dict(record.get("metadata") or {}),
    }


def parse(text: str, base) -> dict:
    """The run a file describes, as the request the interface writes (core/run_queue.py)."""
    base = Path(base)
    try:
        data = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        raise RunFileError(f"not a valid TOML file: {exc}") from exc
    for name in data:
        _known(name, ("run", "reads", "samples", *GROUPS), "the file")
    run = _table(data, "run")
    for name in run:
        _known(name, _RUN_KEYS, "[run]")
    project = run.get("project") or "project"
    method = run.get("method", "both")
    _known(method, METHODS, "[run] method")
    lists = {"stages": list(STAGES), "db_sources": ["silva", "pr2", "bold"]}
    for name, default in lists.items():
        lists[name] = run.get(name, default)
        if not isinstance(lists[name], list):
            raise RunFileError(f'[run] {name} must be a list, for example ["{default[0]}"]')
    for stage in lists["stages"]:
        _known(stage, STAGES, "[run] stages")
    for source in lists["db_sources"]:
        if not str(source).lower().startswith("pkg:"):
            _known(source, SOURCES, "[run] db_sources")
    from core.models import PhyloMode

    phylo_mode = run.get("phylo_mode", "hybrid")
    _known(phylo_mode, tuple(mode.value for mode in PhyloMode), "[run] phylo_mode")

    if ("reads" in data) == ("samples" in data):
        raise RunFileError("the file needs the reads: either [reads] with a folder, or one [[samples]] per sample" + (", not both" if "reads" in data else ""))
    if "reads" in data:
        samples = _folder_samples(_table(data, "reads"), base)
    else:
        if not isinstance(data["samples"], list) or not data["samples"]:
            raise RunFileError("samples are written as [[samples]], once per sample")
        samples = [_sample(record, base, f"[[samples]] number {number}") for number, record in enumerate(data["samples"], 1)]
    seen: Dict[str, int] = {}
    for sample in samples:
        seen[sample["internal_id"]] = seen.get(sample["internal_id"], 0) + 1
    repeated = [name for name, times in seen.items() if times > 1]
    if repeated:
        raise RunFileError(f"two samples have the same id: {', '.join(repeated)}")
    return {
        "project_data": {"project_name": str(project), "analysis_method": method},
        "samples_data": {"samples": samples},
        "run_config_data": {
            "analysis_method": method, "enabled_stages": {stage: stage in lists["stages"] for stage in STAGES}, "db_sources": lists["db_sources"],
            "phylo_mode": phylo_mode, **_settings(data, base, lists["stages"]),
        },
    }


def load(path) -> dict:
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise RunFileError(f"{path} cannot be read: {exc}") from exc
    try:
        return parse(text, path.absolute().parent)
    except RunFileError as exc:
        raise RunFileError(f"{path.name}: {exc}") from exc


# ── writing ──────────────────────────────────────────────────────────────

def _toml(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, dict):
        return "{ " + ", ".join(f"{_key(name)} = {_toml(inner)}" for name, inner in value.items()) + " }" if value else "{}"
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(_toml(inner) for inner in value) + "]"
    return json.dumps(str(value), ensure_ascii=False).replace("\x7f", "\\u007f")


def _key(name) -> str:
    return str(name) if re.fullmatch(r"[A-Za-z0-9_-]+", str(name)) else _toml(str(name))


def dump(request: dict, note: str = "") -> str:
    """The run file of a request: every sample and every setting, so nothing depends on defaults."""
    from ui.runtime_state import resolve_project_data, samples_from_store

    data = request.get("run_config_data") or {}
    enabled = data.get("enabled_stages") or {}
    stages = [stage for stage in STAGES if enabled.get(stage, True)]
    lines = ["# A PARAFISH run. Start it with:  parafish run <this file>"]
    lines += [f"# {line}" for line in note.splitlines()]
    lines += [
        "", "[run]", f"project = {_toml(resolve_project_data(request.get('project_data')).get('project_name') or 'project')}",
        f"method = {_toml(data.get('analysis_method') or 'vsearch')}", f"stages = {_toml(stages)}",
        f"db_sources = {_toml(data.get('db_sources') or [])}", f"phylo_mode = {_toml(data.get('phylo_mode') or 'hybrid')}",
    ]
    for section, known in defaults().items():
        given = {name: value for name, value in {**known, **(data.get(GROUPS[section]) or {})}.items() if name != "enabled"}
        lines += ["", f"[{section}]"] + [f"{_key(name)} = {_toml(value)}" for name, value in given.items() if value is not None]
        unset = [name for name, value in given.items() if value is None and known.get(name) is not None]
        if unset:
            lines.append(f"unset = {_toml(unset)}")
    for sample in samples_from_store(request.get("samples_data")):
        if not sample.selected:
            continue
        fields = {
            "id": sample.internal_id, "label": sample.display_label, "r1": sample.paths.r1, "r2": sample.paths.r2, "marker": sample.marker.value,
            "type": sample.sample_type, "group": sample.group, "host": sample.host, "metadata": sample.metadata,
        }
        lines += ["", "[[samples]]"] + [f"{name} = {_toml(value)}" for name, value in fields.items() if value]
    return "\n".join(lines) + "\n"


def of_run(run_dir) -> Optional[str]:
    """The run file of a run, from the request kept in its folder; ``None`` when it has none."""
    from core.run_queue import REQUEST_FILE

    run_dir = Path(run_dir)
    try:
        request = json.loads((run_dir / REQUEST_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    from core.export import git_commit

    return dump(request, f"From run {run_dir.name}. Written by PARAFISH {git_commit()}.")
