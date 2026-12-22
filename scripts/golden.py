#!/usr/bin/env python
"""Freeze a closed stage's output, and diff later runs against it.

This is the inter-stage contract from the fix plan. Once a stage is closed its output
is frozen here; every later change re-runs the pipeline and diffs against these files.
If a number from a CLOSED stage moves, that is a regression and the work stops until
it is explained.

What gets frozen is the stage's *contract* — the tables downstream stages and the
reader actually consume — plus checksums for the bulk outputs (FASTQ/FASTA), which are
too large to copy but whose identity still has to be pinned. A changed checksum is a
changed input to the next stage, and that is exactly what must not happen silently.

Golden sets are namespaced by dataset: the fixture and the real data legitimately
produce different numbers, and comparing one to the other would be meaningless.

Usage:
    python scripts/golden.py freeze preprocess --from runs/_real/current --dataset real
    python scripts/golden.py check  preprocess --from runs/_real/current --dataset real
    python scripts/golden.py check  all        --from runs/_real/current --dataset real
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GOLDEN = ROOT / "golden"

# Per stage: the exact files to copy (the contract) and the bulk files to checksum.
STAGES = {
    # QC is the first per-sample stage to enter the net; its CONTRACT is still per-stage
    # (the metrics tables the reader consumes), which is what golden.py freezes. The
    # per-sample FastQC .zip/.html are deliberately NOT checksummed: they embed archive
    # timestamps and a FastQC version banner — non-content that changes every run, the
    # same trap as table.biom's date — and they are intermediate, not the contract.
    "qc": {
        "copy": [
            "qc/metrics/qc_length_distribution.csv",
            "qc/metrics/qc_overview.csv",
            "qc/metrics/qc_per_base_quality.csv",
            "qc/metrics/qc_module_status.csv",
        ],
        "checksum": [],
    },
    "preprocess": {
        "copy": ["preprocess/metrics/read_tracking.csv", "preprocess/metrics/assembled_length_distribution.csv"],
        "checksum": ["preprocess/*/merge/*.assembled.fastq", "preprocess/*/pear/*.assembled.fastq"],
    },
    "analysis": {
        # Feature-set-adaptive: freeze() skips absent files, so a VSEARCH/OTU run freezes
        # the otu/* paths and a DADA2/ASV run the asv/* paths — one spec, either method,
        # under its own dataset (the fixture is otu; fixture_asv is dada2). DADA2 removes
        # chimeras internally, so there is no asv chimera_stats to mirror.
        "copy": [
            "analysis/pooled/otu_table.tsv",
            "analysis/pooled/otu_id_map.csv",
            "analysis/otu_matrix.csv",
            "analysis/metrics/otu/chimera_stats.csv",
            "analysis/metrics/otu/alpha_diversity.csv",
            "analysis/metrics/otu/rank_abundance.csv",
            "analysis/metrics/otu/feature_occupancy.csv",
            "analysis/dada2/asv_table.tsv",
            "analysis/dada2/asv_abundance.csv",
            "analysis/metrics/asv/alpha_diversity.csv",
            "analysis/metrics/asv/rank_abundance.csv",
            "analysis/metrics/asv/feature_occupancy.csv",
        ],
        "checksum": ["analysis/pooled/otus.fasta", "analysis/dada2/asv_sequences.fasta"],
    },
    "taxonomy": {
        # otu (fixture/real) and asv (fixture_asv) resolve by the same absent-guard.
        # SOURCE ASYMMETRY, on purpose: the ASV set is SILVA+PR2 only — SINTAX is seeded and
        # the two-run determinism gate passed, so it freezes clean. The OTU set still carries
        # NCBI, whose public remote is not reproducible; that is INHERITED DEBT from before
        # the determinism discipline was tightened (the QC/DADA2 gates), NOT a precedent. It
        # survives only because golden checks the fixed run dir, not a fresh run. The
        # run_config in each run's progress.json makes the source difference legible.
        # taxonomy_hits.csv is contracted here because it is the supervisors' deliverable, and
        # taxonomy_summary.csv alongside it: one row per feature carrying the consensus call and
        # the best hit of EACH evidence family (alignment identity, SINTAX confidence) in
        # SEPARATE columns — no cross-metric winner. It is written by the pipeline and rendered
        # as-is by the UI, so screen and download cannot diverge (one source, two consumers).
        "copy": [
            "databases/otu/taxonomy_consensus.csv",
            "databases/otu/source_assignments.csv",
            "databases/otu/source_status.csv",
            "databases/otu/conflict_report.csv",
            "databases/otu/taxonomy_hits.csv",
            "databases/otu/taxonomy_summary.csv",
            "databases/otu/metrics/taxonomic_resolution.csv",
            "databases/otu/metrics/detections.csv",
            "databases/otu/spine_map.csv",
            "databases/otu/metrics/host_features.csv",
            "databases/otu/metrics/host_check.csv",
            "databases/otu/metrics/sample_info.csv",
            "databases/otu/metrics/parasites_by_group.csv",
            "databases/otu/metrics/parasites_by_fish.csv",
            "databases/asv/taxonomy_consensus.csv",
            "databases/asv/source_assignments.csv",
            "databases/asv/source_status.csv",
            "databases/asv/conflict_report.csv",
            "databases/asv/taxonomy_hits.csv",
            "databases/asv/taxonomy_summary.csv",
            "databases/asv/metrics/taxonomic_resolution.csv",
            "databases/asv/metrics/detections.csv",
            "databases/asv/spine_map.csv",
            "databases/asv/metrics/host_features.csv",
            "databases/asv/metrics/host_check.csv",
            "databases/asv/metrics/sample_info.csv",
            "databases/asv/metrics/parasites_by_group.csv",
            "databases/asv/metrics/parasites_by_fish.csv",
        ],
        "checksum": [],
    },
    "export": {
        # Feature-set-adaptive by the same absent-guard as analysis/taxonomy: the databases
        # stage writes the export per set, so an OTU run freezes the otu/* paths (asv absent)
        # and an ASV run the asv/* paths (otu absent) — one spec, either method. The asv export
        # was produced by fixture_asv all along but travelled UNcontracted until now; 3 features
        # are enough (export is a deterministic transform of the frozen taxonomy, no aligner
        # floor), so it freezes against the existing fixture_asv. table.biom is checksummed, not
        # copied, on both sides — its wall-clock ``date`` is non-content (see _VOLATILE_JSON_FIELDS).
        "copy": [
            "databases/otu/phyloseq/tax_table.tsv",
            "databases/otu/phyloseq/otu_table.tsv",
            "databases/otu/phyloseq/sample_data.tsv",
            "databases/otu/taxa_tables/taxa_table_class.csv",
            "databases/otu/taxa_tables/taxa_table_genus.csv",
            "databases/otu/taxa_tables/taxa_table_species.csv",
            "databases/asv/phyloseq/tax_table.tsv",
            "databases/asv/phyloseq/otu_table.tsv",
            "databases/asv/phyloseq/sample_data.tsv",
            "databases/asv/taxa_tables/taxa_table_class.csv",
            "databases/asv/taxa_tables/taxa_table_genus.csv",
            "databases/asv/taxa_tables/taxa_table_species.csv",
        ],
        "checksum": ["databases/otu/table.biom", "databases/asv/table.biom"],
    },
    "phylo": {
        # The last stage into the net. Its trees ARE byte-reproducible: MAFFT (with
        # --threadit 0: its multithreaded iterative refinement was NOT deterministic on the
        # 252 COI OTUs of the public set, DEVLOG 2026-12-18) and FastTree are deterministic
        # and RAxML-NG is pinned by seed=42, so two runs produce identical alignment and trees
        # (measured). What churns — the *.log files (wall-clock, thread
        # scheduling) and *.rba binary caches (embedded timestamp/version) — is non-content,
        # the same trap as FastQC's zip banner and table.biom's date, so it is NOT frozen.
        #
        # OTU-ONLY, and legitimately so. The fixture_asv set has 3 ASVs and the aligner floor
        # is 4 tips, so phylo cannot run there — the asv/* paths never exist and freeze()'s
        # absent-guard skips them, exactly as it does for a source a run did not produce. This
        # is the ASV-vs-aligner gap named explicitly: the golden pins what the OTU/HYBRID path
        # exercises and leaves the ASV set and the FAST/ROBUST-only modes UNexercised.
        #
        # The tree lives under its runner's subdir (raxml/, fasttree/), never flat in the set
        # dir — the readers were resolving phylo/<set>/tree.nwk and finding nothing; these are
        # the real on-disk paths, and the reader now resolves the same ones (ui.feature_sets).
        "copy": [
            "phylo/otu/mafft/aligned.fasta",
            "phylo/otu/mafft/reversed_asvs.csv",
            "phylo/otu/fasttree/tree.nwk",
            "phylo/otu/raxml/raxml.raxml.support",
            "phylo/otu/raxml/raxml.raxml.bestTree",
            "phylo/otu/raxml/raxml.raxml.bestModel",
        ],
        "checksum": [],
    },
}
ORDER = ["qc", "preprocess", "analysis", "taxonomy", "export", "phylo"]


# Artifacts that embed generation metadata which is NOT content. BIOM carries a
# wall-clock ``date``, so its bytes change on every run while the table it holds does
# not — which made ``table.biom`` permanently undiffable and its checksum guaranteed to
# fail on any re-run. That is the exact defect conflict_report.csv had: a file that
# changes without its content changing cannot be diffed, so a real change would hide in
# the churn. It went unnoticed because Phase 4's two-run proof covered the nine COPIED
# contract files; table.biom is checksummed, not copied, and was never in that diff.
#
# Fixed here rather than in write_biom on purpose: the date is TRUE and downstream tools
# expect it. Making the output lie about when it was written, to keep a checker quiet,
# is the wrong trade for a platform whose whole argument is that its outputs are honest.
# So the field stays in the file; it just does not count as content.
_VOLATILE_JSON_FIELDS = {".biom": ("date",)}


def _md5(path: Path) -> str:
    volatile = _VOLATILE_JSON_FIELDS.get(path.suffix)
    if volatile:
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            pass  # not the JSON we expected — hash the raw bytes and let it differ loudly
        else:
            if isinstance(payload, dict):
                for field in volatile:
                    payload.pop(field, None)
                canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
                return hashlib.md5(canonical.encode("utf-8")).hexdigest()
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _checksum_lines(run: Path, patterns: list[str]) -> list[str]:
    lines = []
    for pattern in patterns:
        for path in sorted(run.glob(pattern)):
            if path.is_file():
                lines.append(f"{_md5(path)}  {path.relative_to(run)}")
    return lines


def freeze(stage: str, run: Path, dataset: str) -> int:
    spec = STAGES[stage]
    dest = GOLDEN / dataset / stage
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)

    copied = 0
    for rel in spec["copy"]:
        src = run / rel
        if not src.exists():
            print(f"  --    {rel} (absent, not frozen)")
            continue
        target = dest / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, target)
        copied += 1
        print(f"  ok    {rel}")

    lines = _checksum_lines(run, spec["checksum"])
    if lines:
        (dest / "CHECKSUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"  ok    CHECKSUMS.txt ({len(lines)} file(s))")
    (dest / "PROVENANCE.txt").write_text(f"stage: {stage}\ndataset: {dataset}\nsource: {run}\n", encoding="utf-8")

    if not copied:
        print(f"FAIL  nothing frozen for {stage} — did the stage run?")
        return 1
    print(f"\nfrozen: golden/{dataset}/{stage}/  ({copied} file(s))")
    return 0


def check(stage: str, run: Path, dataset: str) -> int:
    dest = GOLDEN / dataset / stage
    if not dest.exists():
        print(f"  SKIP  {stage:11} not frozen yet")
        return 0

    problems = []
    for rel in STAGES[stage]["copy"]:
        golden_file, new_file = dest / rel, run / rel
        if not golden_file.exists():
            continue
        if not new_file.exists():
            problems.append(f"{rel}: MISSING from the new run")
        elif golden_file.read_bytes() != new_file.read_bytes():
            problems.append(f"{rel}: CONTENT CHANGED")

    checksums = dest / "CHECKSUMS.txt"
    if checksums.exists():
        expected = dict(
            (line.split("  ", 1)[1], line.split("  ", 1)[0])
            for line in checksums.read_text(encoding="utf-8").splitlines()
            if "  " in line
        )
        for rel, digest in expected.items():
            path = run / rel
            if not path.exists():
                problems.append(f"{rel}: MISSING from the new run")
            elif _md5(path) != digest:
                problems.append(f"{rel}: CHECKSUM CHANGED")

    if problems:
        print(f"  FAIL  {stage:11} {len(problems)} regression(s) against golden/{dataset}/{stage}")
        for problem in problems:
            print(f"          {problem}")
        return 1
    print(f"  PASS  {stage:11} identical to golden/{dataset}/{stage}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["freeze", "check"])
    parser.add_argument("stage", choices=[*ORDER, "all"])
    parser.add_argument("--from", dest="run", type=Path, required=True)
    parser.add_argument("--dataset", default="real")
    args = parser.parse_args()

    if not args.run.exists():
        print(f"FAIL  run dir does not exist: {args.run}")
        return 2

    if args.action == "freeze":
        if args.stage == "all":
            print("FAIL  freeze one stage at a time — that is the point of the plan")
            return 2
        return freeze(args.stage, args.run, args.dataset)

    stages = ORDER if args.stage == "all" else [args.stage]
    print(f"non-regression: {args.run} vs golden/{args.dataset}/")
    failed = sum(check(stage, args.run, args.dataset) for stage in stages)
    print(f"\n{'REGRESSION' if failed else 'no regressions'}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
