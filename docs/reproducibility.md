# Reproducibility

**Run record.** Each run stores its parameters, the version of each tool read from the
  installed programs, the SHA-256 checksum of each local reference and the Git commit.
- **Fixed seeds.** SINTAX runs with `--randseed 42` on a single thread (with several threads
  the seed alone does not give identical results), RAxML-NG with seed 42 and rarefaction
  with seed 0.
- **Pinned parameters.** The parameters that change the scientific result are fixed by
  tests.
- **Golden outputs.** `golden/` holds frozen outputs of each stage for small reference
  datasets; `scripts/golden.py` compares a run with them.
- **Consistency checks.** `scripts/verify.py <run_dir>` checks that files written by
  different stages agree (read totals, cluster sizes, rank tables, source status).

What the record cannot fix: GenBank, BOLD and NCBI Taxonomy are queried at run time, so only
the date of the query is recorded; the DADA2 error model and the PERMANOVA permutations are
not seeded; and a different VSEARCH release can change abundances and SINTAX confidences.
A fixed environment, such as the Docker image, is needed for identical results on another
machine.
