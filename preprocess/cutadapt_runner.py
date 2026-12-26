"""cutadapt PCR-primer removal for the Preprocess stage.

Trimmomatic's ILLUMINACLIP removes *sequencing adapters*, not the amplification
primers. Left in, the primer — degenerate bases and all — stays in every OTU/ASV and
is fed to the classifier and the tree as if it were biological signal. This step strips
the forward primer from R1 and the reverse primer from R2 on the *raw* reads, before
quality trimming and merging, using cutadapt's native IUPAC wildcard matching.

It is best-effort by design: with no primers configured, or with cutadapt missing, it
returns the *original* reads untouched (``metrics['primers_removed'] == 0.0``) so the
stage never fails on primers. In that fallback the older fixed-length strip in the
Analysis stage still applies, so primers are not silently kept when cutadapt is absent.
"""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path
from typing import Dict, Optional, Tuple

from core.failures import tool_failure
from core.config import CUTADAPT_PATH, DISCARD_UNTRIMMED
from core.models import AnalysisMode, RunConfig, Sample, StepOutput

try:  # the preset table lives with the length-strip that consumes it too
    from analysis.vsearch_runner import PRIMER_PRESETS
except Exception:  # pragma: no cover - defensive
    PRIMER_PRESETS = {}


# The standard primer pair for a marker, used only when the run picks "auto".
#
# Guessing is safe *here* and nowhere else in this pipeline: cutadapt matches the primer
# as a sequence and removes it only where it actually occurs, so a wrong guess removes
# nothing. The blind length-strip in the Analysis stage must never guess, because it
# cuts N bases whether or not the primer is there.
#
# COI is deliberately absent: Folmer and Leray are both standard and amplify different
# regions, so there is no single pair to fall back on.
MARKER_DEFAULT_PRESET = {"18S": "18S_V4_TAReuk"}

# The preset value meaning "work it out from the marker". Distinct from "" — which is
# the user explicitly choosing not to strip primers, and must be obeyed.
AUTO_PRESET = "auto"


def _marker_preset(config: RunConfig) -> str:
    """The preset for the marker this run targets, or ``""`` if it is mixed/unknown."""
    markers = {str(getattr(sample.marker, "value", sample.marker) or "").upper() for sample in (getattr(config, "samples", None) or [])}
    markers.discard("")
    if len(markers) != 1:
        return ""
    return MARKER_DEFAULT_PRESET.get(markers.pop(), "")


def resolve_primers(config: RunConfig) -> Tuple[str, str]:
    """``(forward, reverse)`` primer sequences from explicit fields, a preset, or the marker.

    The preset used to default to ``""``, which is also the value of the "do not strip
    primers" option — so a run that simply never touched the control was indistinguishable
    from one that opted out, and got no primer removal. Every OTU then carried the primer
    and the heterogeneous 5' spacer in front of it, which is what split one cod across
    OTU1 and OTU2. ``"auto"`` is now the default and resolves from the marker; ``""``
    stays a real opt-out.
    """
    params = getattr(config, "vsearch_params", {}) or {}
    forward = str(params.get("primer_fwd") or "").strip()
    reverse = str(params.get("primer_rev") or "").strip()
    if forward or reverse:
        return forward, reverse

    raw_preset = params.get("primer_preset")
    # Absent (an older stored run) is treated as "auto"; an explicit "" is not.
    preset = AUTO_PRESET if raw_preset is None else str(raw_preset).strip()
    if preset == AUTO_PRESET:
        preset = _marker_preset(config)
    if preset in PRIMER_PRESETS:
        return PRIMER_PRESETS[preset]
    return "", ""


def unknown_preset(config: RunConfig) -> str:
    """The primer preset asked for when it is not one PARAFISH knows, else ``""``.

    resolve_primers answers ``("", "")`` for it, the same as the deliberate opt-out, so a
    misspelt preset ("MiCOI" for "COI_Leray") ran with the primers left on the reads and
    no word anywhere. It is now refused before the run and fails the primer step.
    """
    params = getattr(config, "vsearch_params", {}) or {}
    if str(params.get("primer_fwd") or "").strip() or str(params.get("primer_rev") or "").strip():
        return ""
    raw_preset = params.get("primer_preset")
    preset = "" if raw_preset is None else str(raw_preset).strip()
    if not preset or preset == AUTO_PRESET or preset in PRIMER_PRESETS:
        return ""
    return preset


def unknown_preset_message(preset: str) -> str:
    known = ", ".join(sorted(PRIMER_PRESETS)) or "none"
    return f"Unknown primer preset '{preset}' (known: {known}). Choose one in Setup or type the primers."


def auto_without_pair(config: RunConfig) -> str:
    """The marker when "auto" was asked for but no standard pair exists for it, else ``""``.

    A COI run left on "auto" used to pass through with primers intact and no word in the
    log, which looked identical to a run whose primers had been removed.
    """
    params = getattr(config, "vsearch_params", {}) or {}
    if str(params.get("primer_fwd") or "").strip() or str(params.get("primer_rev") or "").strip():
        return ""
    raw_preset = params.get("primer_preset")
    preset = AUTO_PRESET if raw_preset is None else str(raw_preset).strip()
    if preset != AUTO_PRESET or _marker_preset(config):
        return ""
    markers = {str(getattr(sample.marker, "value", sample.marker) or "").upper() for sample in (getattr(config, "samples", None) or [])}
    markers.discard("")
    return markers.pop() if len(markers) == 1 else ""


# Plan 2.7: a fragment shorter than the reads (MiFish: 170 bases, reads of 250) is read to its
# end and beyond, into the other primer and the sequencing adapter. The other primer is looked
# for after the first one, and everything from it on is removed. It is optional: a longer
# fragment does not have it. Fifteen bases of it at least: with ten, 14 of 3,881 COI reads matched it by chance.
_FAR_PRIMER = ";min_overlap=15;optional"


def _with_far_primer(near: str, far: str) -> str:
    """cutadapt's linked adapter: ``near`` at the start and, if there, ``far`` read backwards."""
    if not far:
        return near
    from databases.reference_filter import reverse_complement

    return f"{near}...{reverse_complement(far)}{_FAR_PRIMER}"


def cutadapt_available() -> bool:
    return bool(CUTADAPT_PATH and (shutil.which(CUTADAPT_PATH) or Path(CUTADAPT_PATH).is_file()))


def _counts_from_json(report_path: Path) -> Dict[str, float]:
    """Pull input/output/with-primer read counts from cutadapt's --json report."""
    try:
        data = json.loads(report_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    read_counts = data.get("read_counts") or {}
    result: Dict[str, float] = {}
    for out_key, json_key in (("input_reads", "input"), ("output_reads", "output"), ("reads_with_primer", "read1_with_adapter")):
        value = read_counts.get(json_key)
        if isinstance(value, (int, float)):
            result[out_key] = float(value)
    # Plan 2.7: how many forward reads reach the other primer, so hold the whole fragment.
    from analysis.single_end import far_primer_reads

    whole = far_primer_reads(data)
    if whole:
        result["reads_with_both_primers"] = whole
    return result


def _passthrough(sample: Sample, message: str = "") -> StepOutput:
    """Success carrying the ORIGINAL reads, so preprocess continues unchanged."""
    return StepOutput(
        step_name="cutadapt",
        success=True,
        files={"r1_primer": sample.paths.r1, "r2_primer": sample.paths.r2},
        metrics={"primers_removed": 0.0},
        error_message=message,
    )


def run_cutadapt(sample: Sample, config: RunConfig) -> StepOutput:
    """Remove PCR primers from one sample's raw reads before quality trimming.

    ``files['r1_primer']`` / ``files['r2_primer']`` always point at the reads to feed
    downstream — the primer-trimmed outputs when they were produced, else the originals.
    ``metrics['primers_removed']`` is ``1.0`` only when cutadapt actually ran.
    """
    preset = unknown_preset(config)
    if preset:
        return StepOutput(step_name="cutadapt", success=False, files={}, metrics={"primers_removed": 0.0}, error_message=unknown_preset_message(preset))
    forward, reverse = resolve_primers(config)
    if not (forward or reverse):
        marker = auto_without_pair(config)
        if marker:
            return _passthrough(
                sample,
                f"no automatic primer pair for {marker}: primers were not removed. "
                f"Choose a primer preset or enter the primers in Setup.",
            )
        return _passthrough(sample)
    if not cutadapt_available():
        return _passthrough(
            sample,
            "cutadapt not found — primers not removed here; the length-based trim "
            "in vsearch (Analysis) still applies. Install with 'pip install cutadapt'.",
        )

    output_dir = config.output_dir / "preprocess" / sample.internal_id
    output_dir.mkdir(parents=True, exist_ok=True)
    log_path = output_dir / "cutadapt.log"
    report_path = output_dir / "cutadapt.json"
    threads = int((getattr(config, "vsearch_params", {}) or {}).get("threads") or 4)

    command = [CUTADAPT_PATH, "-j", str(threads), "--json", str(report_path)]
    if DISCARD_UNTRIMMED:
        # A read with no primer match cannot be shown to be an amplicon of the targeted
        # region, so it is dropped rather than carried through uncut.
        command += ["--discard-untrimmed"]
    is_pe = sample.mode == AnalysisMode.PE and sample.paths.r2 is not None
    if is_pe:
        r1_out = output_dir / f"{sample.internal_id}_R1_primer.fastq.gz"
        r2_out = output_dir / f"{sample.internal_id}_R2_primer.fastq.gz"
        if forward:
            command += ["-g", _with_far_primer(forward, reverse)]
        if reverse:
            command += ["-G", _with_far_primer(reverse, forward)]
        if DISCARD_UNTRIMMED:
            # Paired-end only — cutadapt rejects --pair-filter outright in single-end
            # mode, which made the whole step fall back to untrimmed passthrough.
            # "any" drops the pair unless the amplicon is verified at BOTH ends, which
            # is the claim --discard-untrimmed exists to let the study make.
            command += ["--pair-filter=any"]
        command += ["-o", str(r1_out), "-p", str(r2_out), str(sample.paths.r1), str(sample.paths.r2)]
        files: Dict[str, Optional[Path]] = {"r1_primer": r1_out, "r2_primer": r2_out, "log": log_path, "report": report_path}
    else:
        r1_out = output_dir / f"{sample.internal_id}_primer.fastq.gz"
        if forward:
            command += ["-g", _with_far_primer(forward, reverse)]
        command += ["-o", str(r1_out), str(sample.paths.r1)]
        files = {"r1_primer": r1_out, "r2_primer": None, "log": log_path, "report": report_path}

    try:
        completed = subprocess.run(command, capture_output=True, text=True, check=True)
        log_path.write_text((completed.stdout or "") + (completed.stderr or ""), encoding="utf-8")
    except subprocess.CalledProcessError as exc:
        log_path.write_text((exc.stdout or "") + (exc.stderr or ""), encoding="utf-8")
        # Fall back to the untrimmed reads rather than killing the whole stage.
        return _passthrough(sample, f"cutadapt failed ({tool_failure(exc)}) — reads pass through with primers left in.")

    metrics: Dict[str, float] = {"primers_removed": 1.0}
    metrics.update(_counts_from_json(report_path))
    return StepOutput(step_name="cutadapt", success=True, files=files, log=log_path, metrics=metrics)
