"""Plan 3.2: a new run takes from an earlier one the stages that would come out the same.

Trying another reference used to repeat the whole run, 23 to 34 minutes on
FishATL_Cocktail2 before the first OTU was classified. Each stage now has a **key**: a
checksum of its inputs, its parameters, the versions of its tools and PARAFISH's own code. The
keys are recorded when a run starts, and a new run of the same project copies the finished
stages whose key is equal to its own.

**When in doubt, the stage runs.** A stage taken by mistake is a wrong result that looks
right; a stage repeated for nothing is only time. So:

* a setting changes the key of every stage unless it is listed below as belonging to a later
  one (:data:`_LATER_SETTINGS`), so a setting added tomorrow repeats too much, not too little;
* the reads and references are compared by content (SHA-256), not by name or date;
* a stage that failed, or that finished with a problem the reads do not explain
  (:mod:`core.failures`), is not taken; what the reads do explain, such as a blank with too few
  of them, would happen again, so it is taken together with its warning;
* a stage that asked a remote server (NCBI, BOLD) is not taken by itself: the answer changes;
* any change to the code of the stages repeats them.

**The earlier run is never touched.** Its files are copied; only FASTQ files, which no stage
writes to once they are made, and the other intermediate files of :mod:`core.disk` are linked
(the same content under two names, no extra disk).
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Optional

QC, PREPROCESS, ANALYSIS, DATABASES, PHYLO = "QC", "Preprocess", "Analysis", "Databases", "Phylo"
CHAIN = (PREPROCESS, ANALYSIS, DATABASES, PHYLO)  # each works on what the one before made
STAGES = (QC, *CHAIN)
RECORDS = {QC: "qc_record", PREPROCESS: "preprocess_record", ANALYSIS: "analysis_record", DATABASES: "db_record", PHYLO: "phylo_record"}
_FOLDERS = {QC: "qc", PREPROCESS: "preprocess", ANALYSIS: "analysis", DATABASES: "databases", PHYLO: "phylo"}
# Written by Databases inside Analysis' folder: it holds the names of the species.
_COMPARISON = Path("analysis") / "comparison"
# Problems whose cause is in the reads: the same reads bring them back.
_FROM_THE_READS = {"few_sequences", "filtered_to_nothing", "no_reads_left", "trimmed_to_nothing", "primers_left", "primer_missing"}

AUTO, NEVER = "auto", "never"

# Settings that a stage does not read, because they belong to a later one or to no result.
# tests/test_stage_reuse.py checks that the code of the stage never names them.
_DATABASE_SETTINGS = frozenset({
    "db_sources", "db_consensus", "sintax_cutoff", "custom_db_path", "custom_db_kind", "identity_floor", "species_threshold",
    "ncbi_task", "ncbi_word_size", "ncbi_evalue", "ncbi_maxhits", "contaminant_threshold", "detection_min_reads",
    "detection_min_relative_abundance", "host_sequences", "remote_fresh",
})
_NO_RESULT = frozenset({"delete_intermediates", "disk_check", "primer_check_min_pct", "workers"})
_LATER_SETTINGS = {
    PREPROCESS: _DATABASE_SETTINGS | _NO_RESULT | {"id", "fastq_minlen", "min_unique_size"},
    ANALYSIS: _DATABASE_SETTINGS | _NO_RESULT,
    DATABASES: _NO_RESULT,
    PHYLO: _NO_RESULT,
}
_GROUPS = {
    PREPROCESS: ("trimmomatic_params", "pear_params", "vsearch_params"),
    ANALYSIS: ("vsearch_params", "dada2_params"),
    DATABASES: ("vsearch_params", "bold_params"),
    PHYLO: ("mafft_params", "phylo_params"),
}
_TOOLS = {
    QC: ("fastqc",),
    PREPROCESS: ("cutadapt", "Trimmomatic"),
    ANALYSIS: ("vsearch",),
    DATABASES: ("vsearch", "blastn", "boldigger3"),
    PHYLO: ("mafft", "FastTree", "RAxML-NG"),
}
_CODE_FOLDERS = ("analysis", "core", "databases", "phylo", "preprocess", "qc")
_CODE_FILES = ("ui/callbacks_progress.py", "ui/runtime_state.py", "ui/pipeline_state.py")


def _plain(value):
    """1 and 1.0 are the same setting: the browser turns one into the other."""
    if isinstance(value, dict):
        return {str(name): _plain(inner) for name, inner in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(inner) for inner in value]
    return int(value) if isinstance(value, float) and value.is_integer() else value


def _digest(value) -> str:
    return hashlib.sha256(json.dumps(_plain(value), sort_keys=True, default=str).encode("utf-8")).hexdigest()


@lru_cache(maxsize=1)
def code_version() -> str:
    """A checksum of the code that makes the results, committed or not."""
    root = Path(__file__).resolve().parent.parent
    files = [path for folder in _CODE_FOLDERS for path in (root / folder).rglob("*.py")] + [root / name for name in _CODE_FILES]
    hasher = hashlib.sha256()
    for path in sorted(files):
        hasher.update(str(path.relative_to(root)).encode("utf-8") + b"\0" + path.read_bytes() + b"\0")
    return hasher.hexdigest()


# ── content of the inputs ────────────────────────────────────────────────

class _Contents:
    """SHA-256 of files, remembered in ``cache`` while their size and date stay the same."""

    def __init__(self, cache: Optional[Path]):
        self.cache, self.known, self.changed = cache, {}, False
        try:
            loaded = json.loads(cache.read_text(encoding="utf-8")) if cache else {}
            self.known = loaded if isinstance(loaded, dict) else {}
        except (OSError, ValueError):
            pass

    def of(self, path) -> Optional[str]:
        """``None`` for no file; raises ``OSError`` for one that cannot be read."""
        if not path:
            return None
        path = Path(path).resolve()
        info = path.stat()
        mark = [info.st_size, info.st_mtime_ns]
        entry = self.known.get(str(path))
        if isinstance(entry, dict) and entry.get("mark") == mark:
            return entry["sha256"]
        hasher = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                hasher.update(chunk)
        self.known[str(path)] = {"mark": mark, "sha256": hasher.hexdigest()}
        self.changed = True
        return self.known[str(path)]["sha256"]

    def save(self) -> None:
        if not (self.cache and self.changed):
            return
        temporary = self.cache.with_name(f".{self.cache.name}.{os.getpid()}.tmp")
        try:
            temporary.write_text(json.dumps(self.known), encoding="utf-8")
            os.replace(temporary, self.cache)
        except OSError:  # only a cache: the next run reads the files again
            temporary.unlink(missing_ok=True)


# ── keys ─────────────────────────────────────────────────────────────────

def _settings(run_config, stage: str) -> dict:
    later = _LATER_SETTINGS[stage]
    return {
        group: {name: value for name, value in sorted((getattr(run_config, group, None) or {}).items()) if name not in later}
        for group in _GROUPS[stage]
    }


def _tools(stage: str, run_config, versions) -> dict:
    names = list(_TOOLS[stage])
    if stage == PREPROCESS:
        names.append("PEAR" if (run_config.pear_params or {}).get("merger") == "pear" else "vsearch")
    if stage == ANALYSIS and getattr(run_config, "analysis_method", "vsearch") in ("dada2", "both"):
        names += ["Rscript", "DADA2"]
    found = {name: versions.get(name) if isinstance(versions, dict) else None for name in names}
    missing = [name for name, version in found.items() if version in (None, "", "unresolved")]
    if missing:
        raise ValueError(f"the version of {', '.join(missing)} is not known")
    return found


def _environment(stage: str) -> dict:
    """Settings read from .env rather than from the run."""
    from core import config

    names = {PREPROCESS: ("DISCARD_UNTRIMMED",), ANALYSIS: ("MIN_UNIQUE_SIZE",), DATABASES: ("NCBI_USE_LOCAL_DB", "NCBI_REMOTE_FALLBACK")}
    found = {name: getattr(config, name) for name in names.get(stage, ())}
    if stage == DATABASES:
        from databases import ncbi_db

        found.update(method=ncbi_db.NCBI_REMOTE_METHOD, remote_db=ncbi_db.NCBI_REMOTE_DB)
    return found


def _packages(sources) -> list:
    """The declared checksums of the reference packages a run uses: sequences and taxonomy."""
    from core.config import get_db_paths
    from databases.reference_package import PackageError, load_package, selected_packages

    try:
        return [sorted(load_package(folder).sha256.items()) for folder in selected_packages(sources, getattr(get_db_paths(), "packages", ()))]
    except PackageError as exc:
        raise ValueError(str(exc)) from exc


def stage_keys(run_config, provenance: dict, cache_dir=None) -> Dict[str, dict]:
    """``{stage: {"key": ..., "parts": ...}}``, or ``{"why": ...}`` when the key cannot be known.

    ``parts`` holds a checksum of each thing the key is made of, to say what differs between
    two runs.

    ``provenance`` is the run's own record of itself (versions, marker, references), made
    before any stage runs.
    """
    provenance = provenance or {}
    contents = _Contents(Path(cache_dir) / "_checksums.json" if cache_dir else None)
    enabled = {stage: bool((run_config.enabled_stages or {}).get(stage.lower(), True)) for stage in STAGES}
    versions = provenance.get("tool_versions")

    def samples():
        return [
            [s.internal_id, s.display_label, s.mode.value, s.marker.value, contents.of(s.paths.r1), contents.of(s.paths.r2)]
            for s in run_config.samples
        ]

    def biology():
        return [[s.internal_id, s.is_control, s.sample_type, s.group, s.host, dict(s.metadata or {})] for s in run_config.samples]

    def own(stage: str) -> dict:
        made = {"tools": _tools(stage, run_config, versions), "environment": _environment(stage), "code": code_version()}
        if stage == QC:
            return {**made, "samples": samples()}
        made["settings"] = _settings(run_config, stage)
        if stage == PREPROCESS:
            from core.config import TRIMMOMATIC_ADAPTERS, TRIMMOMATIC_ADAPTERS_PE

            adapters = [contents.of(path) if path and Path(path).is_file() else None for path in (TRIMMOMATIC_ADAPTERS, TRIMMOMATIC_ADAPTERS_PE)]
            made.update(samples=samples(), method=run_config.analysis_method, adapters=adapters, marker=run_config.marker)
        elif stage == ANALYSIS:
            made.update(samples=samples(), method=run_config.analysis_method, marker=run_config.marker)
            made["reference"] = contents.of((run_config.dada2_params or {}).get("ref_fasta"))
        elif stage == DATABASES:
            references = provenance.get("references")
            if not isinstance(references, list) or any(entry.get("sha256") in (None, "", "unavailable") for entry in references):
                raise ValueError("the checksum of a reference is not known")
            made["references"] = [[entry.get("source"), entry["sha256"]] for entry in references]
            made.update(sources=provenance.get("db_sources"), marker=run_config.marker, samples=biology())
            made["packages"] = _packages(provenance.get("db_sources"))
            made["host"] = contents.of((run_config.vsearch_params or {}).get("host_sequences"))
        else:
            made["mode"] = getattr(run_config.phylo_mode, "value", run_config.phylo_mode)
        return made

    keys: Dict[str, dict] = {}
    before = ""  # the key of the stage this one works on
    broken = ""
    for stage in STAGES:
        if not enabled[stage]:
            # What a later stage works on is different without this one.
            before = _digest([before, stage, "off"]) if stage != QC else before
            continue
        if stage != QC and broken:
            keys[stage] = {"why": broken}
            continue
        try:
            parts = {name: _digest(value) for name, value in own(stage).items()}
            keys[stage] = {"key": _digest([stage, "" if stage == QC else before, parts]), "parts": parts}
        except (OSError, ValueError) as exc:
            keys[stage] = {"why": str(exc)}
            broken = str(exc) if stage != QC else broken
            continue
        if stage != QC:
            before = keys[stage]["key"]
    contents.save()
    return keys


# ── finding and taking ───────────────────────────────────────────────────

@dataclass
class Reuse:
    """The stages a run takes, and from where."""

    source: Optional[Path] = None
    stages: List[str] = field(default_factory=list)
    origins: Dict[str, str] = field(default_factory=dict)  # the run that really made each stage
    why: str = ""  # when nothing is taken


def _asks_remote(state: dict) -> bool:
    """NCBI always counts: a local copy that fails is replaced by the server."""
    from databases.taxonomy_runner import _marker_incompatible

    config = state.get("run_config") or {}
    sources = set(config.get("db_sources") or [])
    parameters = config.get("parameters")
    marker = ((parameters if isinstance(parameters, dict) else {}).get("databases") or {}).get("marker") or ""
    return "ncbi" in sources or ("bold" in sources and not _marker_incompatible("BOLD", marker))


_PART_NAMES = {
    "tools": "tool versions", "environment": "settings of the server", "code": "version of PARAFISH", "settings": "settings", "samples": "samples",
    "adapters": "adapters", "method": "analysis method", "marker": "marker", "reference": "DADA2 reference", "references": "reference databases",
    "packages": "reference packages", "sources": "sources", "host": "host sequences", "mode": "tree method",
}


def _difference(stage: str, mine: dict, theirs: Optional[dict]) -> str:
    """What makes ``stage`` differ between two runs, in words; ``""`` when its key is equal."""
    if not theirs or "parts" not in theirs or "parts" not in mine:
        return "it cannot be compared"
    if mine["key"] == theirs["key"]:
        return ""
    names = [_PART_NAMES.get(name, name) for name in mine["parts"] if mine["parts"][name] != theirs["parts"].get(name)]
    return "different " + ", ".join(names) if names else "different stages before it"


def _needed_files(stage: str, record: dict) -> List[str]:
    """What the next stage reads. Intermediate files may have been deleted (plan 3.7)."""
    outputs = record.get("outputs") or {}
    if stage == PREPROCESS:
        files = [sample.get(name) for sample in record.get("next_samples") or [] for name in ("r1_path", "r2_path")]
        for steps in outputs.values():
            merged = ((steps or {}).get("pear") or {}).get("files") or {}
            files += [merged.get(name) for name in ("assembled", "unassembled_fwd", "unassembled_rev")]
        return [path for path in files if path]
    if stage == ANALYSIS:
        return [path for item in outputs.get("feature_sets") or [] for path in (item.get("fasta"), item.get("matrix")) if path]
    steps = outputs.values() if stage == QC else (outputs.get("taxonomy_by_set" if stage == DATABASES else "phylo_by_set") or {}).values()
    return [str(path) for step in steps for path in ((step or {}).get("files") or {}).values() if path]


def find_reusable(run_dir, keys: Dict[str, dict], first: str = AUTO) -> Reuse:
    """The earlier run of the same project that spares the most stages.

    ``first``: ``"auto"`` takes whatever is equal; the name of a stage takes only the ones
    before it, and is the only way to keep an answer from a remote server; ``"never"``.
    """
    from core.failures import run_failures
    from core.progress_writer import heartbeat_alive, read_progress

    run_dir = Path(run_dir)
    if first == NEVER:
        return Reuse(why="every stage was asked to run again")
    wanted = [stage for stage in STAGES if stage in keys and (first not in STAGES or STAGES.index(stage) < STAGES.index(first))]
    if not any("key" in keys[stage] for stage in wanted):
        why = next((keys[stage]["why"] for stage in wanted if "why" in keys[stage]), "")
        return Reuse(why=f"the stages cannot be compared: {why}" if why else "")
    best = Reuse(why="this project has no earlier run to compare with")
    try:
        others = sorted((path.parent for path in run_dir.parent.glob("*/progress.json") if path.parent != run_dir), key=lambda path: path.name, reverse=True)
    except OSError:
        return best
    for other in others:
        state = read_progress(other / "progress.json")
        recorded = state.get("stage_keys") or {}
        if not recorded or (not state.get("done") and heartbeat_alive(state)):
            continue
        troubled = {item.stage for item in run_failures(state, other) if item.code not in _FROM_THE_READS}
        reasons: Dict[str, str] = {}

        def equal(stage: str) -> bool:
            if stage not in wanted:
                return False
            reason = keys[stage].get("why") or _difference(stage, keys[stage], recorded.get(stage))
            if not reason and ((state.get("stages") or {}).get(stage) != "success" or stage in troubled):
                reason = "it did not finish well there"
            if not reason and stage == DATABASES and first == AUTO and _asks_remote(state):
                reason = "NCBI and BOLD may answer differently today"
            reasons[stage] = reason
            return not reason

        def complete(stage: str) -> bool:
            files = _needed_files(stage, state.get(RECORDS[stage]) or {})
            # A file outside the run (reads used in place) is an input: its content is in the key.
            whole = bool(files) and all(Path(path).is_file() for path in files)
            if not whole:
                reasons[stage] = "its files were deleted there"
            return whole

        taken: List[str] = []
        for stage in CHAIN:
            if stage not in keys:  # switched off, in both runs: the key says so
                continue
            if not equal(stage):
                break
            taken.append(stage)
        # Only the last one is read by a stage that runs; of the others, what is left is copied.
        while taken and not complete(taken[-1]):
            taken.pop()
        if equal(QC) and complete(QC):
            taken.insert(0, QC)
        stopped = next((stage for stage in wanted if reasons.get(stage)), "")
        why = f"compared with run {other.name}, {stopped}: {reasons[stopped]}" if stopped else ""
        if len(taken) > len(best.stages):
            earlier = state.get("reused") or {}
            best = Reuse(other, taken, {stage: earlier.get(stage) or other.name for stage in taken}, why)
        elif not best.stages and best.why.startswith("this project"):  # the newest one, to say what differs
            best.why = why or best.why
    return best


def _copy_tree(run_dir: Path, folder: str, target: Path, leave_out: Optional[Path] = None) -> None:
    from core.disk import INTERMEDIATE_PATTERNS

    linked = {str(path) for pattern in INTERMEDIATE_PATTERNS if pattern.startswith(f"{folder}/") for path in run_dir.glob(pattern)}

    def place(source: str, copy: str) -> None:
        if str(source) in linked:
            try:
                os.link(source, copy)
                return
            except OSError:  # another disk, or links not allowed
                pass
        shutil.copy2(source, copy)

    def ignored(parent, names):
        return [name for name in names if leave_out and Path(parent) / name == leave_out]

    if target.exists():
        shutil.rmtree(target)
    if (run_dir / folder).is_dir():
        shutil.copytree(run_dir / folder, target, symlinks=True, ignore=ignored, copy_function=place)


def take(reuse: Reuse, run_dir, run_id: str, now: str) -> Dict[str, dict]:
    """Copy the stages into ``run_dir`` and return their records, as this run's own."""
    from core.progress_writer import read_progress

    run_dir = Path(run_dir)
    state = read_progress(reuse.source / "progress.json")
    old, new = json.dumps(str(reuse.source))[1:-1], json.dumps(str(run_dir))[1:-1]
    records: Dict[str, dict] = {}
    for stage in reuse.stages:
        leave_out = reuse.source / _COMPARISON if stage == ANALYSIS and DATABASES not in reuse.stages else None
        _copy_tree(reuse.source, _FOLDERS[stage], run_dir / _FOLDERS[stage], leave_out)
        text = json.dumps(state.get(RECORDS[stage]) or {})
        # The whole folder name only: .../20260101 must not match inside .../20260101_b.
        record = json.loads(text.replace(f'"{old}"', f'"{new}"').replace(f"{old}/", f"{new}/"))
        record.update(signature=run_id, reused_from=reuse.origins[stage], reused_at=now, log_lines=[])
        records[stage] = record
    return records


def carried_messages(reuse: Reuse) -> Dict[str, List[tuple]]:
    """``{stage: [(level, message)]}``: the warnings of the stages taken, true of this run too."""
    from core.failures import _log_messages
    from core.progress_writer import read_progress

    found: Dict[str, List[tuple]] = {stage: [] for stage in reuse.stages}
    for stage, level, message in _log_messages(read_progress(reuse.source / "progress.json")):
        if stage in found and level in ("ERR", "WARN"):
            found[stage].append((level, message.replace(str(reuse.source) + "/", "")))
    return found


def prepare(run_config, provenance: dict, first: str, now: str):
    """``(keys, reuse, records)`` for a run about to start. Never raises: at worst nothing is taken."""
    run_dir = Path(run_config.output_dir)
    keys: Dict[str, dict] = {}
    try:
        keys = stage_keys(run_config, provenance, run_dir.parent)
        reuse = find_reusable(run_dir, keys, first)
        if not reuse.stages:
            return keys, reuse, {}
        try:
            return keys, reuse, take(reuse, run_dir, run_config.run_id, now)
        except Exception:
            for stage in reuse.stages:
                shutil.rmtree(run_dir / _FOLDERS[stage], ignore_errors=True)
            raise
    except Exception as exc:  # a full disk, a record of another version: the run just does it all
        return keys, Reuse(why=f"the earlier run could not be used ({type(exc).__name__}: {exc})"), {}
