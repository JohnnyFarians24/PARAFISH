# Developer guide

How the code is organised, how to run the tests, and what to touch to add a program or a reference. The `DEVLOG.md`
of the repository has the reason for each decision, newest first.

## Set it up

The programs come from Conda and the Python packages from `requirements.lock`, all with checksums:

```bash
git clone https://github.com/JohnnyFarians24/PARAFISH.git && cd PARAFISH
conda-lock install --name parafish conda-lock.yml && conda activate parafish
pip install --require-hashes -r requirements.lock
pip install --require-hashes -r requirements-dev.lock
pip install --no-deps -e .
parafish check && parafish serve          # http://127.0.0.1:8050
```

It is developed on Linux, or WSL2 on Windows. In Docker, `docker compose build` makes the same environment.

## How it is organised

| Folder | What it has |
|---|---|
| `qc/`, `preprocess/`, `analysis/`, `databases/`, `phylo/` | The five stages: one module for each program (`*_runner.py`), and the tables made from its output (`*_metrics.py`) |
| `core/` | What the stages share: configuration, models, the queue and its worker, the run file, the command line, failures, exports, methods text |
| `ui/` | The pages (`ui/pages/`), their callbacks (`ui/callbacks_*.py`), the figures (`ui/plots.py`) |
| `golden/` | The tables a run of the public test set has to give, byte by byte |
| `scripts/` | Maintenance: test data, golden tables, the release archive, licences, this documentation |

**A run, from the button to the tables.**

1. The page, or `parafish run`, makes a request: samples, settings and sources. `core/run_file.py` makes the same request
   from a file, so both ways use one engine.
2. `core/run_queue.py` puts it in a queue (SQLite, in the runs folder). `core/worker.py` takes it and starts
   `core/run_job.py` in a process of its own.
3. `_run_pipeline_thread`, in `ui/callbacks_progress.py`, runs the stages in order. It is the only engine, although it is
   in `ui/` for historical reasons.
4. Each stage writes its files and a record in `progress.json`. The pages read only these files, so an old run opens as a
   new one does.

**Rules the code keeps.**

- The abundance table is never filtered. What is left out of a figure or a report is marked in another table.
- A source that failed is never shown as one that found nothing.
- What the interface says about a run comes from its record, not from what Setup shows now.
- Every step that fails says so in `core/failures.py`'s words: what, why, what to do.

## Tests

```bash
python -m pytest -m "not tools and not network"              # seconds to minutes, no programs needed
PARAFISH_REQUIRE_TOOLS=1 python -m pytest -m "not network"   # all, with the programs
ruff check .
```

Tests that run programs are marked `tools`, and are skipped where the program is missing, unless
`PARAFISH_REQUIRE_TOOLS=1` is set. GitHub runs everything on each push; `docker-validation` also builds the image and
runs the tests inside it.

The complete set runs the pipeline on `tests/data/public` (1.7 MB): two COI samples of the Guadiana, reduced to 2,000 pairs
each, and the synthetic 18S reads of the [tutorial](tutorial.md), with small SILVA and PR2 references.
`scripts/build_test_data.py` makes it again from the public sources, listed in its `MANIFEST.json`.

### When the golden tables change

A run of the public set has to give the tables in `golden/public_*`, byte by byte. If a change is meant to alter them:

```bash
python scripts/refreeze.py               # or --only 18s_otu
git diff golden/                         # every number that changed needs a reason
```

Put that difference in a pull request of its own, with the reason of each change in the `DEVLOG.md`. If you did not expect a
change, it is an error to find, not a table to refreeze.

## Add a program

Take `preprocess/cutadapt_runner.py` as the model.

1. **The program itself:** its version in `environment.yml`, then regenerate the locks (below), and its path in `core/config.py`.
2. **A runner:** a function that receives the files and the settings, runs the program and returns a `StepOutput`. Commands are lists,
   never text for a shell. Keep the program's own log, and use `tool_failure` for the message.
3. **The engine:** call it in its stage in `ui/callbacks_progress.py`, and record its version in `_recorded_tool_versions`.
4. **Its settings:** a default in `RunConfig` (`core/models.py`), a field in `ui/pages/page_setup.py`, its line in
   `ui/callbacks_repeat.py`. A setting that only affects a later stage goes in `_LATER_SETTINGS` of `core/stage_reuse.py`.
5. **What it owes:** its article in `core/citations.py`, its sentence in `core/methods_text.py`, its licence with
   `scripts/licences.py`, and the failures it can have in `core/failures.py`.
6. **Tests:** its output on a small file, and what happens when it fails.

## Add a reference

**A new set of sequences needs no code:** [build a package](references.md#build-a-reference-package). To let everyone install it with
`parafish db fetch`, add an entry to `databases/reference_store.py`, with its address, checksum and licence.

**A new kind of source** (another service or classifier) is a module in `databases/` that gives, for each feature, the lineage and
the identity or the confidence. Join it to the others in `databases/taxonomy_runner.py`:

- `SOURCE_SUPPORTED_MARKERS` says which markers it can have. For the others it is *not applicable*.
- It ends as `ok`, `no_hits`, `failed` or `skipped`, with the reason, in `source_status.csv`.
- A remote service keeps its answers through `databases/remote_cache.py`, and is not reused by itself in a later run.
- An alignment votes only at the ranks its identity supports; the rules are in `databases/consensus.py`.

## Change a package or a version

After a change to `environment.yml` or `requirements.txt`, make the locks again and put them in the same pull request, with
`docker/env-manifest.txt`, which `scripts/env_manifest.sh` writes from inside the new image:

```bash
pip install uv conda-lock
uv pip compile requirements.txt --python-version 3.13 --python-platform x86_64-manylinux_2_28 --generate-hashes -o requirements.lock
uv pip compile requirements-dev.txt -c requirements.lock --python-version 3.13 --python-platform x86_64-manylinux_2_28 --generate-hashes -o requirements-dev.lock
conda-lock lock -f environment.yml -p linux-64 --lockfile conda-lock.yml
```

Another version of VSEARCH, DADA2 or a reference can change the results: run the complete tests before anything else.

## Change this documentation

The pages are the Markdown files of `docs/`. The tables of settings and primers and the list of errors are written from the code:

```bash
python scripts/build_docs.py                    # after changing a setting, a primer pair or an error
pip install --require-hashes -r docs/requirements.lock
mkdocs serve                                    # http://127.0.0.1:8000
```

A test fails when a page is not what the code says. GitHub publishes the site at each change of `main` (*dev*) and at each version.

## Release a version

1. Change the version in `pyproject.toml` and write the `DEVLOG.md`.
2. After the merge, create the tag: `git tag v1.2.0 && git push origin v1.2.0`. It has to be the same version.
3. GitHub builds and tests the image, publishes it as `ghcr.io/johnnyfarians24/parafish:1.2.0`, and prepares a **draft** release with the
   installation archive. `latest` moves too, unless it is a test version (`-rc3`).
4. Read the draft and publish it.
