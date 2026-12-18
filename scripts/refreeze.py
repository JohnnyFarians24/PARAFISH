#!/usr/bin/env python
"""Re-run the pipeline on the public test set and re-freeze its golden outputs.

The public golden (golden/public_*) is what the regression test compares a fresh run
against, cell for cell (tests/test_public_regression.py). When a change is SUPPOSED to
alter results, this script regenerates those files. The diff it leaves in golden/ goes into
a pull request of its own, reviewed line by line and explained in the DEVLOG: a re-freeze
is a claim that every changed number is correct, not a way to make a red test green.

Usage:
    python scripts/refreeze.py                 # every public dataset
    python scripts/refreeze.py --only 18s_otu  # one of them
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# name -> (run_pipeline arguments, stages frozen, golden dataset)
DATASETS = {
    # No phylo since plan 2.1: VSEARCH does not merge the Derogenes pair that PEAR
    # misassembled (227 + 106 bases of a 452 bp insert), so the set has 3 OTUs and a tree
    # needs 4. Phylo comes back with task 2.2, when the unmerged Derogenes and
    # Bothriocephalus pairs become features. Until then the HYBRID path (RAxML) is covered
    # by the static fixture golden only.
    "18s_otu": (["--public", "18s", "--method", "vsearch", "--stages", "qc,preprocess,analysis,databases"],
                ["qc", "preprocess", "analysis", "taxonomy", "export"], "public_18s_otu"),
    "18s_asv": (["--public", "18s", "--method", "dada2", "--stages", "qc,preprocess,analysis,databases"],
                ["qc", "preprocess", "analysis", "taxonomy", "export"], "public_18s_asv"),
    # FastTree only: RAxML-NG on the ~250 COI OTUs takes about five minutes, half the CI
    # budget. The hybrid path (RAxML included) was exercised by 18s_otu until plan 2.1 (see
    # above). This way the FAST mode is covered too.
    "coi_otu": (["--public", "coi", "--method", "vsearch", "--stages", "qc,preprocess,analysis,phylo", "--phylo-mode", "fasttree"],
                ["qc", "preprocess", "analysis", "phylo"], "public_coi_otu"),
}


def run_dataset(name: str, out_root: Path) -> Path:
    arguments, _, _ = DATASETS[name]
    # The run id is the folder name, so every run of a dataset is written under ".../current"
    # and its outputs carry the same id whatever the parent folder is.
    out = out_root / name / "current"
    command = [sys.executable, str(ROOT / "scripts" / "run_pipeline.py"), *arguments, "--out", str(out)]
    print("$", " ".join(command), flush=True)
    subprocess.run(command, cwd=str(ROOT), check=True)
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--only", choices=sorted(DATASETS), action="append")
    args = parser.parse_args(argv)

    with tempfile.TemporaryDirectory(prefix="parafish_refreeze_") as temp:
        for name in args.only or sorted(DATASETS):
            out = run_dataset(name, Path(temp))
            _, stages, dataset = DATASETS[name]
            for stage in stages:
                subprocess.run(
                    [sys.executable, str(ROOT / "scripts" / "golden.py"), "freeze", stage, "--from", str(out), "--dataset", dataset],
                    cwd=str(ROOT),
                    check=True,
                )
                # golden.py records the run folder, here a temporary one; name the dataset
                # instead, so a re-freeze that changes nothing leaves no diff.
                provenance = ROOT / "golden" / dataset / stage / "PROVENANCE.txt"
                provenance.write_text(f"stage: {stage}\ndataset: {dataset}\nsource: scripts/refreeze.py --only {name}\n", encoding="utf-8")
    print("\nChanged golden files (review every line before committing):")
    subprocess.run(["git", "status", "--short", "--", "golden/"], cwd=str(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
