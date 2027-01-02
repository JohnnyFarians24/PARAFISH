# Installing PARAFISH on the laboratory server, and a first analysis

This guide is for a shared Linux machine (the group's workstation or server) on which
several people will run PARAFISH from their own browser. It takes about an hour, most of
it downloads. Commands are run in a terminal on the server; replace `<user>` and paths
where needed.

**Shorter way.** From version 1.2.0-rc3 on, the image is published and steps 2 and 5 need no clone and no build: do
[install.md](install.md) instead of them, and use this guide for the references of the group (step 3), the
folders (step 4) and the first analysis (step 6).

**On a pen drive.** For a server with a slow connection, or with little disk to build an image, see
[Everything on a pen drive](#everything-on-a-pen-drive), at the end.

## 1. What the machine needs

- Linux (Ubuntu 20.04 or newer) or Windows with WSL2, x86-64.
- Docker 24 or newer with Docker Compose 2.24 or newer (`docker --version && docker compose version`).
  Your user must be in the `docker` group (`groups` lists it; otherwise ask the administrator
  for `sudo usermod -aG docker <user>` and log in again).
- RAM: 16 GB for 18S runs with SILVA + PR2; 32 GB or more for large COI runs against a big
  BOLD package. The Setup page shows a **Machine resources** panel before each run.
- Disk: about 10 GB for the references, plus 2–3× the size of the FASTQ files per run.

## 2. Get a fixed version of the code

Use a tagged version, not `main`, so that everyone on the machine runs the same code and
the results can be cited:

```bash
git clone https://github.com/JohnnyFarians24/PARAFISH.git ~/parafish
cd ~/parafish
git tag --list            # pick the newest, e.g. v1.2.0-rc3
git checkout v1.2.0-rc3
```

## 3. Put the references in place

Everything lives under one folder, `HOST_DB_ROOT` (here `/data/parafish_dbs`):

```bash
export HOST_DB_ROOT=/data/parafish_dbs
mkdir -p $HOST_DB_ROOT/silva $HOST_DB_ROOT/pr2 $HOST_DB_ROOT/taxdump $HOST_DB_ROOT/packages $HOST_DB_ROOT/refs $HOST_DB_ROOT/bold_db $HOST_DB_ROOT/blast_db
mkdir -p /data/parafish_runs                 # the runs (HOST_RUNS_DIR): Docker would make it as root
```

SILVA, PR2 and the NCBI taxonomy are installed by one command once the application is running
(step 5): `docker compose exec parafish parafish db fetch`. It needs no path in `.env`. On a server
without internet, bring the files on a pen drive, copy them to a folder under `$HOST_DB_ROOT/refs`,
for example `pen`, and use `parafish db fetch --from /data/refs/pen`:

- `SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz`, its `.md5`, and `tax_slv_ssu_138.2.txt.gz` (arb-silva.de, Exports)
- `pr2_version_5.1.1_SSU_mothur.fasta.gz`, `..._mothur.tax.gz` and `..._dada2.fasta.gz` (PR2 GitHub releases)
- `taxdump.tar.gz` and `taxdump.tar.gz.md5` (ftp.ncbi.nlm.nih.gov/pub/taxonomy/)

References already in place from an earlier installation, with their paths in `.env`, go on working.

**BOLD.** On the thesis server the BOLD snapshot of 2026-10-06 was exported with
`bold_to_fasta.py` to `~/bold_local/bold_coi.fasta` and `bold_coi_taxonomy.tsv`. A package
is built from that export in one command (Python 3 with the repository's requirements, or
inside the container, step 5):

```bash
cd ~/parafish
# whole BOLD (10 M records; needs a lot of disk and RAM to search):
python scripts/build_reference_package.py bold --export ~/bold_local/bold_coi \
    --version 2026-10-06 --marker COI --out $HOST_DB_ROOT/packages/bold_coi
# or fish and their parasites only (faster, enough for fish and parasite work):
python scripts/build_reference_package.py bold --export ~/bold_local/bold_coi \
    --version 2026-10-06 --marker COI --name BOLD-COI-FISH \
    --taxon Actinopterygii --taxon Elasmobranchii --taxon Petromyzonti \
    --taxon Platyhelminthes --taxon Nematoda --taxon Acanthocephala \
    --out $HOST_DB_ROOT/packages/bold_coi_fish
```

Without the export, a BOLD public data package (`BOLD_Public.<date>.tsv`, downloaded from
boldsystems.org after a free login) works the same way with `--tsv` instead of `--export`.

## 4. Configure

```bash
cd ~/parafish
cp .env.example .env
```

In `.env` the paths are the ones **inside the container** (they match `docker-compose.yml`).
Check these two:

```
DB_PACKAGES_PATH=/data/packages
RUNS_DIR=/data/runs
```

and tell Compose where the folders are **on the server**, in the same `.env` (these two are
read only by Compose, never by the app):

```
HOST_DB_ROOT=/data/parafish_dbs
HOST_RUNS_DIR=/data/parafish_runs
HOST_READS_DIR=/data/sequencing
```

`HOST_READS_DIR` is the folder holding the sequencing runs (FASTQ). It is mounted read-only
and is what **Samples → From a folder on the server** browses (`PARAFISH_DATA_ROOTS=Reads=/data/reads`
in `.env`): the files are read where they are, so runs of any size never pass through the
browser, whose upload is for small sets (a few hundred MB). Nothing outside the folders in
`PARAFISH_DATA_ROOTS` can be opened from the page. That includes the **host reference sequences**
of Setup: put that FASTA in one of these folders too. A path outside them is not used, and
`docker compose logs parafish` shows it.

## 5. Build and start

```bash
cd ~/parafish
docker compose build --build-arg PARAFISH_COMMIT=$(git rev-parse HEAD) \
    --build-arg PARAFISH_UID=$(id -u) --build-arg PARAFISH_GID=$(id -g)
docker compose up -d
docker compose exec parafish parafish db fetch    # SILVA, PR2 and the NCBI taxonomy (once)
docker compose exec parafish parafish check       # programs, references, disk and memory
docker compose logs -f parafish        # Ctrl+C leaves it running
```

The interface is at `http://localhost:8050` on the server itself; other computers reach it after
the step **Who can open it**, below. The first run with the taxdump spends about
30 s building the taxonomy index, and the first COI run with a BOLD package builds its
BLAST database once (minutes to an hour for the whole of BOLD); both are reused afterwards.

Two services start: **parafish** (the interface, served by gunicorn with several
processes; `docker compose logs parafish` shows each request) and **worker** (it runs the
analyses).
The interface only queues a run when you press Start; the worker runs it in a process of
its own, `PARAFISH_MAX_RUNS` at a time (`.env`, 2 by default), and the others wait in the
queue (the Progress page shows their position). **Cancel run** stops a queued or running
analysis together with the programs it started. Follow the analyses with
`docker compose logs -f worker`.

Restarting or updating the interface (`docker compose restart parafish`) does not touch a
running analysis. Restarting the **worker** stops the analyses it is running; they are
recorded as interrupted and can be started again. Update the worker when nothing is
running (`docker compose exec worker python -c "from core import run_queue; print(run_queue.runs(states=['running']))"`).

A run does not start when the disk cannot hold it: the Progress log says how much it needs
and how much is free (Setup shows the estimate beforehand). A MiCOI run of 38 samples takes
about 8 GB; with **Delete intermediate files when the run succeeds** (Setup) it keeps under
1 GB.

Stop everything with `docker compose down`; `docker compose up -d` starts it again. Runs,
the queue and the projects are kept in the runs folder on the server, so stopping the
containers loses nothing.

**Who can open it.** As installed, only the server itself. For the group, turn on HTTPS and the
login: [docs/admin/https_and_backups.md](admin/https_and_backups.md) (four lines in `.env` and one
command per person). For one person, an SSH tunnel is enough: `ssh -L 8050:localhost:8050
<user>@<server>`, then `http://localhost:8050` on their own computer.

## 6. First analysis (quick start)

1. **Project**: create a project with a clear name (one per study or sequencing run).
2. **Samples**: open the run's folder in **From a folder on the server** and press **Load**
   (or, for a small set, upload the FASTQ pairs, `_R1`/`_R2`). Then, in **Sample sheet**, drop the
   laboratory's sample sheet (Excel or CSV; **Download a template** shows the columns) and
   write once what each host code means (`APTL = Trisopterus luscus`, ...); check the
   preview and press **Apply**. The sheet's sample type marks the blanks (field,
   extraction, PCR) and any positive control (mock community or spike): features found
   mostly in the blanks are flagged as contaminants and are not counted as detections.
   The type can also be set per sample in the table. **Group samples by** turns a column
   (Season, site, individual...) into the groups of the ordination and PERMANOVA.
   If the sheet has the columns `r1` and `r2`, open the folder but do not press **Load**: drop
   the sheet and press **Make the samples**.
3. **Setup**:
   - **Primers**: choose the preset of the assay (18S V4 TAReuk; COI mlCOIintF/LoboR1;
     COI FishATL_Cocktail2; ...) or type the primers. A run whose reads do not carry the
     primers does not start, and the message says which samples fail.
   - **Method**: OTUs (VSEARCH) by default.
   - **Sources**: 18S: SILVA + PR2 (+ the NCBI SSU package if installed); COI: the BOLD
     package. GenBank remote is optional and slow.
   - **Preprocess**: the defaults are right for Illumina 2 × 250/300 (pairs merged first,
     then filtered by expected errors).
4. **Progress**: press **Start Pipeline**. Closing the browser does not stop the run.
5. **Results**: composition (the host is left out by default), detections, ordination,
   downloads. **Download all** gives a ZIP with every table and a `PROVENANCE.txt` that
   records versions, parameters and reference checksums — keep it with the results.

If something fails, Progress says what happened, the probable cause and what to do. If that does
not solve it, press **Download support package** there and send the ZIP to whoever maintains
PARAFISH: it has the settings and the logs, and no reads or sequences.

Reading the taxonomy: `databases/otu/taxonomy_consensus.csv` gives, per feature, the
deepest rank the sources agree on and that an alignment supports (species needs ≥97%
identity, genus ≥95%, family ≥90%). `Consensus_Support` says how many sources back it.
Features named `JOTU…` come from read pairs that could not be merged (long amplicons such
as those of digeneans and cestodes) and are scored on the bases that were read.

## 7. Updating

```bash
cd ~/parafish && git fetch --tags && git checkout <new tag>
docker compose build --build-arg PARAFISH_COMMIT=$(git rev-parse HEAD) && docker compose up -d
```

Results of earlier runs stay where they are; their `PROVENANCE.txt` names the version that
produced them.

Back up the runs and the settings:
[docs/admin/https_and_backups.md](admin/https_and_backups.md#5-backups).

Every few months, build once with `docker compose build --no-cache` (and the same
`--build-arg`), even with no new version: it brings the security fixes of the system packages.
The analysis tools keep the same versions.

## Everything on a pen drive

On a computer where PARAFISH already runs, in its folder (`PEN` is the folder of the pen drive):

```bash
docker save parafish:latest | gzip > PEN/parafish_image.tar.gz
docker compose exec parafish python scripts/release_bundle.py --image parafish:latest --out /tmp/pen
docker compose cp parafish:/tmp/pen/. PEN/
mkdir -p PEN/refs && cp -r data/dbs/refs/. PEN/refs/
```

On the server, which needs Docker and nothing else:

```bash
docker load -i PEN/parafish_image.tar.gz
tar xzf PEN/parafish-*.tar.gz -C ~ && cd ~/parafish
cp -r PEN/refs/. data/dbs/refs/
printf 'PARAFISH_UID=%s\nPARAFISH_GID=%s\n' "$(id -u)" "$(id -g)" > .env
docker compose up -d --pull never
docker compose exec parafish parafish check        # ends with "Ready"
```

Then open `http://localhost:8050` and press **Load example**, to see it work before using your own reads.
