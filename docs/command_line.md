# Without the browser

The `parafish` command does without the browser what the interface does, with the same engine, so
the outputs are the same and the interface shows the runs it makes. In Docker it is already there
(`docker compose exec parafish parafish check`); in a clone, with the environment active:
`pip install --no-deps -e .`

| Command | What it does |
|---|---|
| `parafish check` | Programs and versions, references, disk and memory. Ends with an error if a program is missing |
| `parafish run my_run.toml` | Starts the run described in the file and shows its log |
| `parafish check my_run.toml` | Also checks that run: files, primers in the reads, disk |
| `parafish export <run folder>` | Writes the run file of a run that exists |
| `parafish methods <run folder>` | Writes `methods.md` and `references.bib` of a run |
| `parafish db fetch`, `list`, `verify`, `build` | Installs and checks the references (see *Reference databases*) |
| `parafish serve`, `parafish worker` | The interface (only for this machine, unless `--host` or `PARAFISH_HOST` says otherwise) and the queue's worker |

**The run file.** Only the reads are needed; what is not said is what Setup has when nobody touches it:

```toml
[run]
project = "my_project"
method = "vsearch"               # vsearch (OTUs), dada2 (ASVs) or both
db_sources = ["silva", "pr2"]    # also bold, ncbi, "pkg:<name>"

[reads]
folder = "my_reads"              # relative to this file
# sheet = "samples.xlsx"         # which files each sample has (columns sample_id, r1, r2)

[vsearch]                        # settings, by the names in PROVENANCE.txt
primer_preset = "18S_V4_TAReuk"
```

**Save run file** (Results) gives this file for a finished run, with every sample and every setting
written out, to repeat it on another computer or a cluster: change the paths of the reads and start it.
A name that is not known stops the run with a suggestion; it is never ignored. `examples/` has a
minimal file and the four Guadiana assays (public data, BioProject PRJNA1334324).

Useful options of `run`: `--dry-run` (check and stop), `--limit 3` (only the first samples),
`--threads`, `--out`, `--queue` (leave it to the worker) and `--reuse-from auto` (keep the stages an
earlier run already made; it also continues a run that was stopped). The exit code is 0 when the run
succeeded. Settings of the machine (`RUNS_DIR`, references, time limits) come from `.env` in the
current folder or in the clone, or from the file named in `PARAFISH_ENV_FILE`.

For developers:

- `scripts/run_pipeline.py` runs the development datasets (`fixtures/`, or the full-depth
  inputs with `--real`). These reads are not in the repository.
