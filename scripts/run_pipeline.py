#!/usr/bin/env python
"""Run the PARAFISH pipeline end to end, headless, from one command.

Why this exists: the pipeline had no entry point outside the Dash UI, so the only
way to produce a run was to click through the app. That makes a run impossible to
reproduce exactly, and reproducibility is the precondition for the golden/ diffs
the fix plan is built on.

This deliberately drives the *same* code the UI drives — `run_config_from_store`
to build the config and `_run_pipeline_thread` to execute it — rather than
re-implementing the stage order. A runner that took its own path could pass while
the app stayed broken.

`_run_pipeline_thread` is called directly (not via `_launch_pipeline_run`) so the
run is synchronous: the process exits when the pipeline is done, which is what
makes it usable from a script.

Usage:
    python scripts/run_pipeline.py --out runs/_fixture/current            # fixture
    python scripts/run_pipeline.py --real --out runs/_real/current        # real data
    python scripts/run_pipeline.py --stages qc,preprocess,analysis        # subset
    python scripts/run_pipeline.py --db-sources silva,pr2                 # subset
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

ALL_STAGES = ["qc", "preprocess", "analysis", "databases", "phylo"]

# The fixture and the real inputs describe the SAME two samples; only the read
# depth differs. Sample ids match the reference run so golden/ diffs line up.
FIXTURE_INPUTS = {
    "aptl64b_02": ("APTL64B", ROOT / "fixtures/APTL64B_R1.fastq.gz", ROOT / "fixtures/APTL64B_R2.fastq.gz"),
    "aptl64f_01": ("APTL64F", ROOT / "fixtures/APTL64F_R1.fastq.gz", ROOT / "fixtures/APTL64F_R2.fastq.gz"),
}
REAL_INPUTS = {
    "aptl64b_02": ("APTL64B", ROOT / "runs/projeto_1/20260715T151700Z/input/APTL64B_R1.fastq.gz",
                              ROOT / "runs/projeto_1/20260715T151700Z/input/APTL64B_R2.fastq.gz"),
    "aptl64f_01": ("APTL64F", ROOT / "runs/projeto_1/20260715T151700Z/input/APTL64F_R1.fastq.gz",
                              ROOT / "runs/projeto_1/20260715T151700Z/input/APTL64F_R2.fastq.gz"),
}


# The public test set of tests/data/public (plan task 0.4): every file in the repository,
# so a run on it can be repeated by anyone, in CI included. Built by
# scripts/build_test_data.py; MANIFEST.json there lists sources, seeds and checksums.
PUBLIC = ROOT / "tests" / "data" / "public"
PUBLIC_READS = PUBLIC / "reads"
PUBLIC_REFS = PUBLIC / "references"
PUBLIC_INPUTS = {
    "18s": {
        "marker": "18S",
        "primer_preset": "18S_V4_TAReuk",
        # Plan 1.5: the minimal NCBI SSU reference package joins SILVA and PR2.
        "db_sources": ["silva", "pr2", "pkg:NCBI-SSU-MINI"],
        # Plan 1.6: the spiked sample carries the cod host (scripts/build_test_data.py).
        "hosts": {"syn18s_spiked_02": "Gadus morhua"},
        "samples": {
            "syn18s_blank_01": ("SYN18S_BLANK", PUBLIC_READS / "SYN18S_BLANK_R1.fastq.gz", PUBLIC_READS / "SYN18S_BLANK_R2.fastq.gz"),
            "syn18s_spiked_02": ("SYN18S_SPIKED", PUBLIC_READS / "SYN18S_SPIKED_R1.fastq.gz", PUBLIC_READS / "SYN18S_SPIKED_R2.fastq.gz"),
        },
    },
    "coi": {
        "marker": "COI",
        "primer_preset": "COI_Leray_LoboR1",
        "db_sources": [],
        "samples": {},  # filled from MANIFEST.json, see _public_coi_samples()
    },
}
# Where the public references sit, in the variables core.config reads. Set before the
# pipeline modules are imported, and only for a public run.
PUBLIC_ENV = {
    "DB_SILVA_PATH": PUBLIC_REFS / "silva_mini.fasta.gz",
    "DB_SILVA_RANKS_PATH": PUBLIC_REFS / "tax_slv_ssu_mini.txt.gz",
    "DB_PR2_PATH": PUBLIC_REFS / "pr2_mini_mothur.fasta.gz",
    "DB_PR2_TAX_PATH": PUBLIC_REFS / "pr2_mini_mothur.tax.gz",
    "DB_TAXDUMP_PATH": PUBLIC_REFS / "taxdump_mini",
    "DB_PACKAGES_PATH": PUBLIC_REFS / "ncbi_ssu_mini",
}


def _public_coi_samples() -> dict:
    manifest = json.loads((PUBLIC / "MANIFEST.json").read_text(encoding="utf-8"))
    samples = {}
    for index, entry in enumerate(sorted(manifest["parts"]["coi"]["samples"], key=lambda e: e["sample"]), start=1):
        name = entry["sample"]
        samples[f"{name.lower()}_{index:02d}"] = (name, PUBLIC_READS / f"{name}_R1.fastq.gz", PUBLIC_READS / f"{name}_R2.fastq.gz")
    return samples


def build_stores(
    inputs: dict,
    out_dir: Path,
    stages: list,
    db_sources: list,
    run_id: str,
    vsearch_params: dict | None = None,
    marker: str = "18S",
    analysis_method: str = "vsearch",
    phylo_mode: str | None = None,
    hosts: dict | None = None,
    merger: str | None = None,
    merge_order: str | None = None,
    sample_types: dict | None = None,
) -> tuple:
    samples_data = {
        "samples": [
            {
                "internal_id": internal_id,
                "display_label": label,
                "r1_path": str(r1),
                "r2_path": str(r2),
                "mode": "PE",
                "marker": marker,
                "selected": True,
                "is_control": False,
                "sample_type": (sample_types or {}).get(internal_id, "sample"),
                "group": None,
                "host": (hosts or {}).get(internal_id),
            }
            for internal_id, (label, r1, r2) in inputs.items()
        ]
    }
    project_data = {"project_name": "projeto_1", "analysis_method": analysis_method}
    run_config_data = {
        "run_id": run_id,
        "output_dir": str(out_dir),
        "enabled_stages": {stage: (stage in stages) for stage in ALL_STAGES},
        "analysis_method": analysis_method,
        "db_sources": db_sources,
        # primer_preset is deliberately left unset so the run exercises the real
        # default ("auto" -> resolved from the 18S marker). Pinning it here would
        # hide exactly the bug that made the reference run keep its primers.
        "vsearch_params": dict(vsearch_params or {"threads": 4}),
    }
    if phylo_mode:
        run_config_data["phylo_mode"] = phylo_mode
    if merger:
        # Plan 2.1: default VSEARCH; "pear" to compare (scripts/compare_mergers.py).
        run_config_data.setdefault("pear_params", {})["merger"] = merger
    if merge_order:
        # Plan 2.3: merge before or after quality trimming.
        run_config_data.setdefault("pear_params", {})["order"] = merge_order
    return project_data, samples_data, run_config_data


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--real", action="store_true", help="use the full-depth inputs instead of fixtures/")
    parser.add_argument("--public", choices=sorted(PUBLIC_INPUTS), help="use the public test set of tests/data/public")
    parser.add_argument("--method", choices=["vsearch", "dada2"], default="vsearch", help="OTU (vsearch) or ASV (dada2) branch")
    parser.add_argument("--phylo-mode", choices=["fasttree", "raxml", "hybrid"], default=None, help="default: the app's (hybrid)")
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--stages", default="qc,preprocess,analysis,databases")
    parser.add_argument("--db-sources", default="silva,pr2,bold,ncbi,custom")
    parser.add_argument("--keep", action="store_true", help="do not wipe the output dir first")
    parser.add_argument("--merger", choices=["vsearch", "pear"], default=None, help="paired-end merger (default: the app's, VSEARCH)")
    parser.add_argument("--no-primer-check", action="store_true", help="start even if the reads do not carry the primers (plan 2.5)")
    parser.add_argument("--merge-order", choices=["trim_first", "merge_first"], default=None, help="quality trimming before or after merging (plan 2.3)")
    parser.add_argument(
        "--sample-type",
        action="append",
        default=[],
        metavar="ID=TYPE",
        help="mark a sample as a control (plan 1.7): TYPE is field_blank, extraction_blank, pcr_blank, negative_control or positive_control",
    )
    parser.add_argument(
        "--min-unique-size",
        type=int,
        default=None,
        help="vsearch --minuniquesize: 1 (default) keeps singletons as OTU seeds, 2 does not",
    )
    parser.add_argument(
        "--reuse-from",
        choices=["auto", "Preprocess", "Analysis", "Databases", "Phylo", "never"],
        default="never",
        help="take stages from an earlier run beside --out (plan 3.2): auto takes every stage that is the same; a stage's name repeats from it",
    )
    args = parser.parse_args()

    from core.models import SAMPLE_TYPES

    sample_types = {}
    for item in args.sample_type:
        internal_id, _, sample_type = item.partition("=")
        if sample_type not in SAMPLE_TYPES:
            parser.error(f"--sample-type {item}: TYPE must be one of {', '.join(SAMPLE_TYPES)}")
        sample_types[internal_id] = sample_type
    stages = [s.strip() for s in args.stages.split(",") if s.strip()]
    db_sources = [s.strip() for s in args.db_sources.split(",") if s.strip()]
    marker, primer_preset = "18S", None
    hosts = {}
    if args.public:
        import os

        spec = PUBLIC_INPUTS[args.public]
        inputs = spec["samples"] or _public_coi_samples()
        marker, primer_preset = spec["marker"], spec["primer_preset"]
        hosts = spec.get("hosts", {})
        # Only the public references, whatever .env says: the run must not depend on
        # files outside the repository.
        db_sources = [source for source in spec["db_sources"] if source in db_sources or source.startswith("pkg:")]
        label = f"PUBLIC {args.public}"
        feature_set = "otu" if args.method == "vsearch" else "asv"
        default_out = ROOT / f"runs/_public_{args.public}_{feature_set}/current"
    else:
        inputs = REAL_INPUTS if args.real else FIXTURE_INPUTS
        label = "REAL" if args.real else "FIXTURE"
        default_out = ROOT / ("runs/_real/current" if args.real else "runs/_fixture/current")
    out_dir = Path(args.out or default_out)

    for internal_id, (_, r1, r2) in inputs.items():
        for path in (r1, r2):
            if not path.exists():
                print(f"FAIL  missing input for {internal_id}: {path}")
                print("      (build the fixture first: python scripts/make_fixture.py)")
                return 1

    if out_dir.exists() and not args.keep:
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.public:
        import os

        # The Databases stage writes its caches beside the reference (the decompressed
        # FASTA, the SINTAX conversion, the amplicon-reduced copy, the sha256). On the
        # public set that would write into tests/data, and every later run would reuse
        # those caches instead of exercising the code that builds them. Each public run
        # therefore works on its own copy of the references, inside its run folder.
        references = out_dir / "_references"
        references.mkdir(exist_ok=True)
        for variable, path in PUBLIC_ENV.items():
            copy = references / path.name
            if path.is_dir():
                shutil.copytree(path, copy, dirs_exist_ok=True)
            else:
                shutil.copy2(path, copy)
            os.environ[variable] = str(copy)

    # A FIXED run_id, not a timestamp: the output path must be stable so that
    # diffing this run against golden/ is a plain directory diff.
    run_id = out_dir.name

    from ui.callbacks_progress import _run_pipeline_thread
    from ui.runtime_state import run_config_from_store

    vsearch_params = {"threads": 4}
    if args.min_unique_size is not None:
        vsearch_params["min_unique_size"] = args.min_unique_size
    if primer_preset:
        vsearch_params["primer_preset"] = primer_preset

    project_data, samples_data, run_config_data = build_stores(
        inputs, out_dir, stages, db_sources, run_id, vsearch_params, marker=marker, analysis_method=args.method,
        phylo_mode=args.phylo_mode, hosts=hosts, merger=args.merger, merge_order=args.merge_order,
        sample_types=sample_types,
    )
    run_config_data["reuse_from"] = args.reuse_from
    run_config = run_config_from_store(project_data, samples_data, run_config_data)
    run_config.run_id = run_id
    run_config.output_dir = out_dir

    print(f"run_id     : {run_id}")
    print(f"inputs     : {label}")
    print(f"out_dir    : {out_dir}")
    print(f"stages     : {','.join(stages)}")
    print(f"db_sources : {','.join(db_sources)}")
    print("-" * 60, flush=True)

    if not args.no_primer_check and "preprocess" in stages:
        from preprocess.primer_check import run_problems

        problems = run_problems(run_config)
        if problems:
            print("STOP " + "\n     ".join(problems))
            return 2

    started = time.time()
    _run_pipeline_thread(run_config, run_config_data, out_dir / "progress.json")
    elapsed = time.time() - started

    progress = json.loads((out_dir / "progress.json").read_text())
    print("-" * 60)
    for stage, status in (progress.get("stages") or {}).items():
        print(f"  {stage:12} {status}")
    overall = progress.get("overall", "?")
    print(f"\noverall: {overall}  ({elapsed:.1f}s)")

    # Surface errors here rather than making the caller open progress.json.
    errors = [line for line in (progress.get("log_lines") or []) if line.get("level") == "ERR"]
    if errors:
        print(f"\n{len(errors)} error line(s):")
        for line in errors[:15]:
            print(f"  ERR {line.get('msg')}")

    from core.failures import as_text, run_failures

    failures = run_failures(progress, out_dir)
    if failures:
        print("\n" + as_text(failures))

    return 0 if overall not in ("failure", "failed") else 1


if __name__ == "__main__":
    raise SystemExit(main())
