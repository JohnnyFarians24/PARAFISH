"""Plan 3.8: what failed in a run, the probable cause, and what to do about it.

A failed run used to say so as one more line of the log, in the words of whatever failed:
``Command '['vsearch', ...]' died with <Signals.SIGKILL: 9>``. Someone without the author at
hand cannot act on that. :func:`run_failures` reads what the run already recorded
(``progress.json`` and the tools' logs) and answers three questions for each failure: what
happened, why (probably), and what to do.

It reads and never writes, so it also explains old runs, runs the system killed, and a
state taken out of a support package (:mod:`core.support_package`).

**Evidence before guesses.** The rules look at the recorded message, and at the end of the
failed tool's own log for the few signatures that are unmistakable (memory, disk,
permissions, damaged reads). A failure no rule recognises says that the cause is not known
and points to the log; it never gets a cause made up for it.
"""

from __future__ import annotations

import csv
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, List, Optional

ERROR, WARNING = "error", "warning"

_RECORDS = (
    ("QC", "qc_record"),
    ("Preprocess", "preprocess_record"),
    ("Analysis", "analysis_record"),
    ("Databases", "db_record"),
    ("Phylo", "phylo_record"),
)
STAGES = tuple(stage for stage, _ in _RECORDS)
_LOG_TAIL_BYTES = 20_000
_MESSAGE_LENGTH = 400


@dataclass
class Failure:
    code: str  # stable name of the rule, for tests and reports
    title: str
    stage: str
    message: str  # what the run recorded, shortened
    cause: str
    action: str
    severity: str = ERROR  # "warning" when the stage still delivered results
    samples: List[str] = field(default_factory=list)
    log: str = ""  # relative to the run's folder

    def as_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True)
class _Rule:
    code: str
    pattern: str
    title: str
    cause: str
    action: str
    in_log: bool = False  # unmistakable enough to be looked for in the tool's log


# The first rule that matches wins, so the order goes from the most specific cause to the
# least. Text: the recorded message, then (``in_log`` rules only) the end of the log.
_RULES = (
    _Rule(
        "blast_tls",
        r"MBEDTLS|cannot talk to NCBI",
        "BLAST cannot connect to NCBI",
        "The installed blastn is an old package that cannot open a secure connection to NCBI.",
        "Use the blastn of the PARAFISH environment or image, or install the current BLAST+ and set BLASTN_PATH to it.",
    ),
    _Rule(
        "remote_refused",
        r"CPU usage limit|SIGXCPU|refused the search",
        "The remote server refused the search",
        "NCBI limits how much each user may search. This is a refusal, not an absence of matches.",
        "Try again later, keep megablast as the BLAST task, or use a local database (SILVA, PR2, BOLD or a reference package).",
    ),
    _Rule(
        "disk",
        r"No space left on device|Not enough disk|Errno 28\b|Disk quota exceeded",
        "Not enough disk space",
        "The disk that holds the runs is full, or too small for this run.",
        "Delete old runs, or choose \"Delete intermediate files when the run succeeds\" in Setup, and start again.",
        in_log=True,
    ),
    _Rule(
        "memory",
        r"SIGKILL|\(signal 9\)|with code -9\b|exit (?:status|code) 137\b|out of memory|OutOfMemoryError|cannot allocate|"
        r"unable to allocate|std::bad_alloc|MemoryError|free just to load|GB of RAM|\(OOM\)|line \d+: +\d+ Killed\b|^Killed$",
        "Not enough memory",
        "The step needed more memory (RAM) than was free, and the system stopped it or PARAFISH did not start it.",
        "Close other programs or wait for other runs to end, then start again. If it repeats, run fewer samples at a time "
        "or give the machine more memory (on Windows, the memory= line of .wslconfig).",
        in_log=True,
    ),
    _Rule(
        "permission",
        r"Permission denied|Errno 13\b|Read-only file system|Errno 30\b",
        "No permission on a file or folder",
        "PARAFISH may not write in the runs folder, or may not read one of the files.",
        "Check who owns the folder named in the message. With Docker, the image must be built with your user number "
        "(PARAFISH_UID and PARAFISH_GID in .env).",
        in_log=True,
    ),
    _Rule(
        "primer_preset",
        r"Unknown primer preset",
        "The primer preset does not exist",
        "The run asks for a preset that this version of PARAFISH does not have.",
        "Choose a preset from the list in Setup, or type the two primers.",
    ),
    _Rule(
        "primer_missing",
        r"no automatic primer pair|no primers are set",
        "The primers were not removed",
        "This marker has no single standard pair, and no primers were chosen.",
        "Choose the preset of your assay in Setup, or type the two primers, and run again.",
    ),
    _Rule(
        "primers",
        r"do not carry the run's primers|did not find the primers",
        "The primers are not in the reads",
        "The chosen primers are probably those of another assay, or the primers were already removed from the reads.",
        "Confirm the primer preset in Setup. If the sequencing service already removed the primers, choose \"None — do not strip primers\".",
    ),
    _Rule(
        "damaged_reads",
        r"not in gzip format|not a gzipped file|unexpected end of (?:file|input|gzip)|Unexpected EOF|EOFError|"
        r"Compressed file ended|invalid (?:stored block|distance|block type)|crc error|incorrect data check|"
        r"FastqFormatError|SequenceFormatException|Error in (?:FASTQ|FASTA) file|Invalid line .{0,20}in FASTQ|"
        r"premature end|file ended prematurely|file (?:is|was|appears) truncated|file is damaged",
        "A reads file is damaged or incomplete",
        "The file was probably cut short when it was copied or uploaded, or it is not a FASTQ.",
        "Copy or upload that sample's files again, compare their size with the original, and start again.",
        in_log=True,
    ),
    _Rule(
        "unpaired",
        r"no valid R2|improperly paired|not properly paired|(?:More|fewer) (?:forward|reverse) reads than",
        "R1 and R2 do not match",
        "One of the two files is missing, or the two do not hold the same reads in the same order.",
        "In Samples, check that R1 and R2 belong to the same sample and come from the same delivery, and load them again.",
        in_log=True,
    ),
    _Rule(
        "reads_missing",
        r"\br[12] (?:missing|does not exist) for|Input missing|Assembled FASTQ not found|No input FASTA/FASTQ",
        "A reads file is not where it was",
        "The file was moved or deleted after the sample was loaded, its folder is no longer available, or the step before did not write it.",
        "If an earlier step of this sample failed, fix that one. Otherwise load the sample again in Samples.",
    ),
    _Rule(
        "trimmed_to_nothing",
        r"Trimming produced 0 reads",
        "Quality trimming removed every read",
        "The reads are shorter than the minimum length, or their quality is too low.",
        "See the read lengths and quality in QC, then lower MINLEN in Setup.",
    ),
    _Rule(
        "no_reads_left",
        r"No reads to merge|no sample produced filtered reads",
        "No reads reached this step",
        "The steps before it removed every read.",
        "Fix the failures above first. If there is none, see how many reads each step kept in Preprocess.",
    ),
    _Rule(
        "filtered_to_nothing",
        r"Filtering produced 0 reads|No reads passed the filter",
        "The quality filter removed every read",
        "The merged reads are shorter than the minimum length or have more expected errors than allowed.",
        "See how many reads each step kept in Preprocess, then lower \"Min length\" or raise \"Max expected errors\" in Setup. "
        "If almost nothing was merged, check the marker and the primers first.",
    ),
    _Rule(
        "no_otus",
        r"produced 0 OTUs|produced no valid ASVs",
        "No OTU or ASV was left",
        "Too few reads reached this step, or all of them were taken for chimeras.",
        "See how many reads each step kept in Preprocess and Analysis; very few reads usually means wrong primers or poor quality.",
    ),
    _Rule(
        "few_sequences",
        r"phylo needs at least|Alignment has only|no feature set has enough sequences",
        "Too few sequences for a tree",
        "The analysis found fewer OTUs or ASVs than a tree needs. This says nothing against the other results.",
        "Nothing to fix: use the taxonomy. Turn Phylo off in Setup for small runs.",
    ),
    _Rule(
        "stage_before",
        r"produced no feature set|the previous analysis failed|No FASTA available",
        "This stage had nothing to work on",
        "The stage before it failed.",
        "Fix the failure of the stage before; this one needs nothing else.",
    ),
    _Rule(
        "remote",
        r"did not answer|no answer before|exceeded the \d+s timeout|URLError|HTTPError|ConnectionError|Connection (?:refused|reset|aborted|timed out)|"
        r"Max retries exceeded|Temporary failure in name resolution|Name or service not known|Failed to receive reply|\b50[234]\b.{0,40}(?:Service|Gateway|error)|"
        r"Read timed out",
        "A remote server did not answer",
        "The NCBI or BOLD server is busy or down, or this machine has no internet access.",
        "Check the internet connection and try again later. What was already answered is kept: repeat the run from Databases and only the rest is asked. A local reference (SILVA, PR2, a BOLD package or MIDORI2) does not depend on them.",
        in_log=True,
    ),
    _Rule(
        "tool_missing",
        r"(?:cutadapt|FastQC|vsearch|mafft|FastTree|raxml-ng|blastn|makeblastdb|Rscript|java|Trimmomatic|boldigger3?|PEAR)[^\n]{0,20} not (?:found|installed)|"
        r"No such file or directory: '[^']*(?:cutadapt|fastqc|vsearch|mafft|FastTree|raxml-ng|blastn|makeblastdb|Rscript|java|boldigger3?|pear)[^'/]*'|"
        r"Unable to access jarfile|there is no package called",
        "A program PARAFISH needs is not installed",
        "The program is missing, or the setting with its path points to the wrong place.",
        "The badge at the top of the page names the missing programs. Use the Docker image, or install the environment of environment.yml.",
        in_log=True,
    ),
    _Rule(
        "adapter_missing",
        r"Adapter file not found",
        "The adapter file is missing",
        "The setting with the path of Trimmomatic's adapters points to a file that is not there.",
        "Set TRIMMOMATIC_ADAPTERS and TRIMMOMATIC_ADAPTERS_PE in .env, or use the Docker image, which has them.",
    ),
    _Rule(
        "reference",
        r"\bDB_[A-Z_]+\b|reference (?:not found|missing|does not exist)|database (?:not found|missing|does not exist|is not configured)|"
        r"not configured|reference was not found|preparing the (?:database|reference)|erro a preparar a base|manifest",
        "A reference database is missing or cannot be read",
        "The source is selected in Setup, but its file is not at the configured place or is not valid.",
        "Install it: parafish db fetch (with Docker: docker compose exec parafish parafish db fetch); the page References shows what is installed. "
        "If you set its DB_ path in .env, check that path. Or deselect this source in Setup.",
    ),
    _Rule(
        "no_taxonomy",
        r"No taxonomy source succeeded",
        "No source could classify the sequences",
        "Every selected source failed, was skipped, or found nothing. Other entries of this stage say which, when it is known.",
        "Fix the sources listed here, if any, or choose at least one that covers this marker (18S: SILVA or PR2; COI: BOLD).",
    ),
    _Rule(
        "primers_left",
        r"primers left in|primers not removed",
        "The primers were not removed",
        "cutadapt failed on this sample, so its reads went on with the primers still in them. That can split one species into several OTUs.",
        "Read the cutadapt log of the sample and run again; do not use these results as they are.",
    ),
)
_COMPILED = tuple((rule, re.compile(rule.pattern, re.IGNORECASE | re.MULTILINE)) for rule in _RULES)

_UNKNOWN = _Rule(
    "unknown",
    "",
    "The step failed",
    "PARAFISH does not recognise this error, so the cause is not known.",
    "Read the end of the log named here. If it does not help, download the support package and send it to whoever maintains PARAFISH.",
)

_INTERRUPTED = "The run stopped before the end"


def explain(message, evidence: str = "") -> _Rule:
    """The rule for a recorded ``message``; ``evidence`` is the end of the tool's own log."""
    text = str(message or "")
    for rule, pattern in _COMPILED:
        if pattern.search(text):
            return rule
    for rule, pattern in _COMPILED:
        if rule.in_log and evidence and pattern.search(evidence):
            return rule
    return _UNKNOWN


_COMMAND = re.compile(r"Command '?[\[(](.*?)[\])]'? (died with <Signals\.(\w+): (\d+)>|returned non-zero exit status (-?\d+))\.?", re.DOTALL)
# Older records cut the command before its outcome.
_CUT_COMMAND = re.compile(r"Command '?[\[(]'([^']+)'.*", re.DOTALL)
_JAVA_NOTICE = re.compile(r"Picked up \w*JAVA\w*OPTIONS:[^\n]*\n?")


def readable(message) -> str:
    """A recorded message without the whole command line Python puts in it."""

    def shorten(match) -> str:
        program = Path(match.group(1).split(",")[0].strip(" '\"") or "the program").name
        if match.group(3):
            return f"{program} was stopped by the system ({match.group(3)}, signal {match.group(4)})"
        return f"{program} ended with exit code {match.group(5)}"

    text = _COMMAND.sub(shorten, _JAVA_NOTICE.sub("", str(message or "")))
    text = " ".join(_CUT_COMMAND.sub(lambda match: f"{Path(match.group(1)).name} failed", text).split())
    return text if len(text) <= _MESSAGE_LENGTH else text[: _MESSAGE_LENGTH - 1].rstrip() + "…"


def tool_failure(exc) -> str:
    """How a program ended and the last thing it said, from a ``CalledProcessError``.

    ``str(exc)`` alone is the command line and an exit code: "No space left on device" was
    in the output nobody recorded.
    """
    said = [line.strip() for line in _JAVA_NOTICE.sub("", "\n".join(str(part or "") for part in (exc.stdout, exc.stderr))).splitlines()]
    last = next((line for line in reversed(said) if line and not line.startswith("at ")), "")  # not a Java stack
    return readable(exc) + (f": {last[:200]}" if last else "")


def tool_log(exc) -> str:
    """Everything a failed program left, for its log."""
    return "\n".join(part for part in (str(exc.stdout or "").strip(), str(exc.stderr or "").strip(), str(exc)) if part)


def _tail(path) -> str:
    try:
        with open(path, "rb") as handle:
            handle.seek(0, 2)
            handle.seek(max(0, handle.tell() - _LOG_TAIL_BYTES))
            return handle.read().decode("utf-8", errors="replace")
    except (OSError, TypeError, ValueError):
        return ""


def _steps(value, name: str = "") -> Iterable[tuple]:
    """Every tool result (StepOutput) inside a stage's record, with the sample it is under."""
    if isinstance(value, dict):
        if "step_name" in value and "success" in value:
            yield name, value
            return
        for key, inner in value.items():
            yield from _steps(inner, name or str(key))


def _relative(path, run_dir) -> str:
    try:
        return str(Path(path).relative_to(run_dir)) if path and run_dir else str(path or "")
    except ValueError:
        return Path(path).name


def _stage_of(message: str, current: str) -> str:
    for stage in STAGES:
        if message.startswith((f"{stage}:", f"{stage} ")):
            return stage
    return current


def _log_messages(state: dict) -> Iterable[tuple]:
    """``(stage, level, message)`` of the run's own log, each once."""
    current, seen = "", set()
    for line in state.get("log_lines") or []:
        level, message = str(line.get("level") or ""), str(line.get("msg") or "")
        started = re.match(r"(?:Starting|Taken) (\w+) stage", message)
        if started:
            current = started.group(1)
        elif level == "RUN" and message.startswith("Tree for"):
            current = "Phylo"
        key = (line.get("ts"), level, message)
        if key not in seen:
            seen.add(key)
            yield _stage_of(message, current), level, message


def _primer_failures(record: dict) -> Iterable[tuple]:
    """Samples whose reads mostly lacked the primers, from cutadapt's own counts."""
    from preprocess.primer_check import DEFAULT_MIN_PCT

    for sample, step in _steps(record.get("outputs") or {}):
        metrics = step.get("metrics") or {}
        total, kept = metrics.get("input_reads"), metrics.get("output_reads")
        if step.get("step_name") != "cutadapt" or not metrics.get("primers_removed") or not total or kept is None:
            continue
        missing = 100.0 * (1.0 - float(kept) / float(total))
        if missing > 100.0 - DEFAULT_MIN_PCT:
            yield sample, f"cutadapt did not find the primers in {missing:.0f}% of the reads of {sample}", step


def _source_failures(state: dict) -> Iterable[tuple]:
    """Reference sources that failed or were skipped, from each source_status.csv."""
    outputs = (state.get("db_record") or {}).get("outputs") or {}
    by_set = outputs.get("taxonomy_by_set") or ({"": outputs["taxonomy"]} if outputs.get("taxonomy") else {})
    seen = set()
    for step in by_set.values():
        path = ((step or {}).get("files") or {}).get("source_status_csv")
        try:
            with open(path, newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
        except (OSError, TypeError, ValueError):
            continue
        for row in rows:
            status, source, detail = row.get("status"), row.get("source") or "?", row.get("detail") or ""
            if status in ("failed", "skipped") and (source, detail) not in seen:
                seen.add((source, detail))
                yield f"{source} {status}: {detail}", path


def run_failures(state: Optional[dict], run_dir=None) -> List[Failure]:
    """What went wrong in the run whose ``progress.json`` is ``state``, errors first.

    ``run_dir`` is only used to shorten the paths of the logs. The same failure in several
    samples is one entry that names them.
    """
    state = state or {}
    stages = state.get("stages") or {}
    records = {stage: state.get(key) or {} for stage, key in _RECORDS}
    ids = {str(sample) for stage in ("QC", "Preprocess") for sample in (records[stage].get("outputs") or {})}
    ids |= {str(s.get("internal_id")) for s in records["Preprocess"].get("next_samples") or [] if isinstance(s, dict)}
    steps = [step for record in records.values() for _, step in _steps(record.get("outputs") or {}) if step.get("error_message")]
    found: dict = {}

    def add(stage: str, message: str, log="", severity=None, sample: str = "", rule: Optional[_Rule] = None) -> None:
        rule = rule or explain(message, _tail(log) if log else "")
        if severity is None:
            severity = WARNING if stages.get(stage) == "success" else ERROR
        missing = re.search(r"(?:missing|does not exist) for ([\w.-]+)", message)
        named = [sample] if sample else [missing.group(1)] if missing else sorted((i for i in ids if re.search(rf"(?<![\w-]){re.escape(i)}(?![\w-])", message)), key=len)[-1:]
        text = readable(message)
        # One entry per cause, stage and wording: the wording without the sample's name.
        wording = text
        for name in named:
            wording = wording.replace(name, "*")
        one_entry = rule.code == "few_sequences" or (named and rule is not _UNKNOWN)
        key = (stage, rule.code, "" if one_entry else re.sub(r"\d+", "#", wording))
        if key in found:
            entry = found[key]
            entry.samples += [name for name in named if name not in entry.samples]
            if severity == ERROR:
                entry.severity = ERROR
            return
        found[key] = Failure(
            code=rule.code, title=rule.title, stage=stage, message=text, cause=rule.cause, action=rule.action,
            severity=severity, samples=named, log=_relative(log, run_dir),
        )

    crash = state.get("crash") or {}
    crashed = any(level == "ERR" and message.startswith("Pipeline crashed:") for _, level, message in _log_messages(state))
    for sample, message, step in _primer_failures(records["Preprocess"]):
        add("Preprocess", message, step.get("log"), sample=sample)
    for stage, level, message in _log_messages(state):
        if message.startswith("Pipeline finished:"):
            continue
        if message.startswith("Pipeline crashed:"):
            add(crash.get("stage") or stage or "Run", message.split(":", 1)[1].strip(), severity=ERROR)
            continue
        step = next((s for s in steps if str(s["error_message"]) in message), None)
        # Of the warnings, only the one that leaves a sample wrong: its primers still in.
        if level == "ERR" or (level == "WARN" and explain(message).code in ("primers_left", "primer_missing")):
            add(stage or "Run", message, (step or {}).get("log") or "")
    for message, path in _source_failures(state):
        add("Databases", message, path)

    if state.get("interrupted"):
        reason = str(state.get("interrupted_reason") or "the process that ran it is gone")
        stopped = next((name for name, status in stages.items() if status == "interrupted"), "Run")
        killed = explain(reason).code == "memory"
        add(stopped, reason, severity=ERROR, rule=_Rule(
            "interrupted",
            "",
            _INTERRUPTED,
            "The system stopped the run, almost always because the memory ran out."
            if killed else "The run's process ended without saying why: the machine or PARAFISH was restarted, or the memory ran out.",
            "Start the run again. If it stops at the same stage, run fewer samples at a time or give the machine more memory.",
        ))

    # A stage marked as failed always says something, whatever the engine wrote about it.
    explained = {entry.stage for entry in found.values()}
    for stage, status in stages.items():
        if status == "failure" and stage not in explained and not (stage == "Pipeline" and crashed):
            add(stage, f"{stage} ended as failed and recorded no reason", severity=ERROR)
    order = {stage: index for index, stage in enumerate(STAGES)}
    return sorted(found.values(), key=lambda f: (f.severity != ERROR, order.get(f.stage, -1), f.code in ("stage_before", "no_reads_left", "no_taxonomy")))


def as_text(failures: Iterable[Failure]) -> str:
    """The failures as plain text, for the command line and the support package."""
    blocks = []
    for item in failures:
        lines = [f"{'FAILED' if item.severity == ERROR else 'WARNING'}  {item.stage}: {item.title}", f"  What happened: {item.message}"]
        if item.samples:
            shown = ", ".join(item.samples[:10]) + (f" and {len(item.samples) - 10} more" if len(item.samples) > 10 else "")
            lines.append(f"  Samples: {shown}")
        lines += [f"  Probable cause: {item.cause}", f"  What to do: {item.action}"]
        if item.log:
            lines.append(f"  Log: {item.log}")
        blocks.append("\n".join(lines))
    return "\n\n".join(blocks) if blocks else "No failure was recorded."
