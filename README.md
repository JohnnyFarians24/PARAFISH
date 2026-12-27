# PARAFISH

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25124840.svg)](https://doi.org/10.5281/zenodo.25124840)
[![tests](https://github.com/JohnnyFarians24/PARAFISH/actions/workflows/tests.yml/badge.svg)](https://github.com/JohnnyFarians24/PARAFISH/actions/workflows/tests.yml)
[![docker-validation](https://github.com/JohnnyFarians24/PARAFISH/actions/workflows/docker.yml/badge.svg)](https://github.com/JohnnyFarians24/PARAFISH/actions/workflows/docker.yml)

**PARAFISH** is an open-source web platform for the bioinformatic analysis of DNA
metabarcoding data, built for surveys of fish and their parasites. It runs the whole
workflow from a graphical interface in the browser: quality control, primer removal and
read processing, OTU (VSEARCH) or ASV (DADA2) inference, taxonomic assignment against
several reference sources combined in a marker-aware consensus, phylogeny and diversity.

Every run records its parameters, tool versions, reference checksums and code version, and
the platform is distributed as a Conda environment and a Docker image.

PARAFISH was developed for the MSc dissertation *Development of a Cross-Platform Graphical
Interface for Bioinformatic Analysis of Metabarcoding Data* (João Faria, Master's in
Bioinformatics, University of Minho, 2026; supervisors João Carneiro and Teresa Rito).

---

## Pipeline overview

The interface has ten pages, in the order of an analysis.

| # | Page | Tools | What it does |
|---|---|---|---|
| 1 | **Project** | | Creates and selects the project that holds samples and runs |
| 2 | **Samples** | | Upload, paired-end detection from `_R1`/`_R2`, sample sheet (host, type, tissue, individual, site, date, groups) |
| 3 | **Setup** | | Marker, primers, method, reference sources, tree mode, and a memory preflight |
| 4 | **QC** | FastQC | Per-file quality reports, read depth and FastQC module status |
| 5 | **Preprocess** | cutadapt, Trimmomatic, VSEARCH | Primer removal, quality trimming, read merging, reads kept per step |
| 6 | **Analysis** | VSEARCH (OTUs), DADA2 (ASVs) | Feature table, chimera statistics, alpha diversity, ordination |
| 7 | **Databases** | SINTAX, BLAST, BOLDigger3 | Per-source assignments, consensus, evidence, conflicts, findings by fish (Excel) |
| 8 | **Phylo** | MAFFT, FastTree 2, RAxML-NG | Alignment and tree with branch support |
| 9 | **Progress** | | Starts the run and shows a live per-stage log |
| 10 | **Results** | | Read funnel, per-stage summary, composition, downloads with provenance |

The pipeline runs `qc → preprocess → analysis → databases → phylo`. The OTU and ASV branches
can run separately or together; their results are never merged into one table.

**Marker-aware sources.** Before a reference source is queried, PARAFISH checks whether it
applies to the marker of the run (SILVA and PR2 for 18S, BOLD for COI, MIDORI2 for COI, 12S
and 16S, GenBank and user references for any marker). A source that cannot contain the marker is reported as *not
applicable* instead of as a source that found nothing.

**Evidence with every assignment.** Alignment identity and classifier confidence are kept
in separate columns, each consensus row lists the sources that named a taxon, how many
of them support the consensus rank, and a reliability grade, and conflicts between sources
are listed in their own report.

**A coherent consensus.** Every source call is translated to the NCBI Taxonomy
(`DB_TAXDUMP_PATH`). An alignment votes only at the ranks its identity supports (97%
species, 95% genus, 90% family). The consensus is the deepest rank on which the voting
sources agree, walking down from the top, and its whole lineage is NCBI's lineage of that
taxon, never a mix of names from different sources.

**Reference packages.** A local reference (the NCBI SSU database, MIDORI2, a lab
library) is a folder with `sequences.fasta.gz`, `taxonomy.tsv.gz` (`id`, kingdom to
species, NCBI `taxid`) and a `manifest.json` (name, version, date, source, licence, markers,
checksums). It is offered only for the markers it declares, BLASTed from a database built
once and rebuilt only when its checksum changes, and its best hit votes in the consensus
like any alignment (by taxid on the NCBI spine). When several species match equally well, the
vote is the rank they share, and `Warnings` names them. Build one with
`parafish db build` (`bold`, `from-tsv`, `ncbi-blastdb`, `midori2`).

**The host, declared.** Each sample can name its host species (Samples table), one by
one or from the lab's sample sheet (Excel/CSV), whose host codes are translated by a
dictionary written once (`APTL = Trisopterus luscus`); a preview shows what will be filled
and why before anything is written. Features
whose consensus falls in the host's lineage, down to its class at least, or that match host
sequences given in Setup (97% identity), are marked as host (`host_features.csv`) and left
out of the composition and the ordination by default. When the most abundant feature of a
sample belongs to another family than the declared host's, the results page says so
(`host_check.csv`). Without a declared host, a fixed list of vertebrate names is used.

---

## Requirements

- **Docker** 24.0+ and **Docker Compose** 2.24+ (`docker compose`)
- **About 5 GB** of disk for the image (4.8 GB when built)
- **Disk for the reference databases**, which are not in this repository: SILVA about
  0.8 GB, PR2 about 0.3 GB, and optional local copies of BOLD (about 7 GB) or NCBI nt
- **Memory:** the dissertation runs were made on a laptop with **3 GB** available to WSL2
  and to Docker, including a single run of 141 samples. 8 to 16 GB is recommended for
  several reference sources or large feature sets.

### Memory, in practice

The largest memory cost is SINTAX, which holds about 3× the reference FASTA in memory
(about 2.5 GB for the full SILVA file). PARAFISH therefore reduces SILVA and PR2 to the
amplified region of the run before classification: with the 18S V4 primers, SILVA goes
from 510,495 sequences (788 MB) to 54,207 (25 MB) and PR2 from 240,201 (343 MB) to
170,678 (76 MB). The reduced files are cached and reused.

The Setup page checks the free memory before a run and says which sources will be reduced
or skipped. The largest peak measured in the evaluation was 2.6 GB.

---

## Installation

**To use it:** download the archive of a version from the
[releases page](https://github.com/JohnnyFarians24/PARAFISH/releases), extract it and run `docker compose up -d`. Nothing is
built and the code is not needed: [docs/install.md](docs/install.md) (from version 1.2.0-rc3 on).

**To change it, or to build the image yourself:**

```bash
git clone https://github.com/JohnnyFarians24/PARAFISH.git
cd PARAFISH
cp .env.example .env
# edit .env if needed (see Configuration); nothing in it has to change to start
mkdir -p data/runs data/reads data/config data/dbs/{silva,pr2,bold_db,blast_db,taxdump,packages,refs}
docker compose build --build-arg PARAFISH_COMMIT=$(git rev-parse HEAD)
docker compose up
```

The `mkdir` comes first because Docker makes the folders that are missing as root, and PARAFISH could
then not write to them (`parafish check` says so and gives the command that corrects it).

Then open <http://localhost:8050>.

Every run records the version and commit of the code and, when it was made with a published image, the image's
digest. Passing `PARAFISH_COMMIT` writes the code version into the record of every run; without
it, the record shows the commit as `unknown`. Build from a **clean clone**: the Dockerfile
copies the working directory, so local runs, test data or reference caches would end up in
the image.

The image is built from `mambaorg/micromamba` on Debian 12, pinned by digest. It installs
the tools from `conda-lock.yml` and the Python packages from `requirements.lock`, both with
checksums, so every build of a commit gets exactly the same environment. After a change to
`environment.yml` or `requirements.txt`, regenerate the locks with the commands below and
commit them in the same pull request, together with `docker/env-manifest.txt`, which
`scripts/env_manifest.sh` writes from inside the new image.

```bash
pip install uv conda-lock
uv pip compile requirements.txt --python-version 3.13 --python-platform x86_64-manylinux_2_28 --generate-hashes -o requirements.lock
uv pip compile requirements-dev.txt -c requirements.lock --python-version 3.13 --python-platform x86_64-manylinux_2_28 --generate-hashes -o requirements-dev.lock
conda-lock lock -f environment.yml -p linux-64 --lockfile conda-lock.yml
```

A version tag (`v1.2.0`) publishes the image, after the checks below pass, as
`ghcr.io/johnnyfarians24/parafish:1.2.0` (and `latest`, unless it is a test version such as `-rc3`), and prepares a draft
release with the installation files. The tag has to be the version in `pyproject.toml`.

The image is built and tested on GitHub by the `docker-validation` workflow, which checks
its environment against `docker/env-manifest.txt`, lists the tool versions inside it, runs
the test suite inside it and checks that the interface answers over HTTP. The app runs as
an unprivileged user with UID and GID 1000, so files written to `RUNS_DIR` belong to the
usual first user on Linux and WSL; if yours differ, add
`--build-arg PARAFISH_UID=$(id -u) --build-arg PARAFISH_GID=$(id -g)` to the build.

```bash
docker compose down          # stop
docker compose up            # restart without rebuilding
```

Run state lives in `RUNS_DIR` on the host, so restarting the container does not lose a
run. `docs/install_lab_server.md` has the step-by-step setup for a shared server.

### Tool versions in the image

| Tool | Version | Tool | Version |
|---|---|---|---|
| Python | 3.13 | VSEARCH | 2.32.0 |
| FastQC | 0.13.0 | DADA2 (R 4.5) | 1.38.0 |
| cutadapt | 5.2 | BLAST+ | 2.17.0 |
| Trimmomatic | 0.39 | MAFFT | 7.526 |
| PEAR (optional, not in the image) | 0.9.11 | FastTree | 2.2.0 |
| BOLDigger3 | 3.0.3 | RAxML-NG | 2.0.3 |

---

## Reference databases

The databases are **not distributed with this repository**. One command downloads, checks and
installs them, and runs find them without editing `.env`:

```bash
mkdir -p data/dbs/refs                                   # once, or $HOST_DB_ROOT/refs
docker compose exec parafish parafish db fetch           # SILVA, PR2 and the NCBI taxonomy
docker compose exec parafish parafish db fetch ncbi-ssu midori2   # others, by name
```

| Name | What | For | Licence |
|---|---|---|---|
| `silva` | SILVA 138.2 SSU NR99 and its rank file | 18S | CC BY 4.0 |
| `pr2` | PR2 5.1.1 | 18S | MIT |
| `taxdump` | NCBI Taxonomy, the latest | names of all sources | public domain |
| `ncbi-ssu` | NCBI's curated SSU eukaryote set, as a package | 18S | public domain |
| `midori2` | MIDORI2 GB273, mitochondrial sequences of GenBank, as three packages: `MIDORI2-COI`, `MIDORI2-12S`, `MIDORI2-16S` | COI, 12S, 16S | CC BY 4.0 |

`ncbi-ssu` and `midori2` are optional: they appear in Setup as sources of their own and take part
only in the runs that choose them. Without Docker the command is `parafish db fetch`.

- Every file is checked against the checksum in PARAFISH or the one its publisher gives, and
  nothing is installed half-way. A download that stops goes on from there, also when the command
  is run again.
- `parafish db list` and the **References** page show versions, dates and licences;
  `parafish db verify` checks that the files did not change since.
- **A computer without internet:** `parafish db fetch --from FOLDER` takes the files, already
  downloaded, from a folder or a pen drive, and checks them the same way.
- They go to `PARAFISH_REFS_DIR` (`/data/refs` in the image, `~/.local/share/parafish/refs` outside
  it), in one folder per version. A path written in `.env` always wins.

**Files placed by hand** still work: put them under one folder of the host, set `HOST_DB_ROOT` to it
and write the paths in `.env`. `docker-compose.yml` mounts
`${HOST_DB_ROOT:-./data/dbs}/silva`, `/pr2`, `/bold_db` and `/blast_db` read-only and
`/taxdump`, `/packages` and `/refs` writable (their indexes are built beside them) inside the
container; `HOST_RUNS_DIR` is the host folder of the runs. A step-by-step installation on a
shared laboratory server, with a first analysis, is in `docs/install_lab_server.md`.

### SILVA 138.2 SSU NR99 (local)

```bash
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
# recommended: the rank file, so SILVA also gives phylum to genus
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/taxonomy/tax_slv_ssu_138.2.txt.gz
# place both under $HOST_DB_ROOT/silva/
```

SILVA lineages do not say which level is a phylum, a class or a genus. **Without the rank
file, SILVA contributes only the domain and the species to the consensus.** With
`DB_SILVA_RANKS_PATH` set, each level gets the rank SILVA declares for it. SILVA's ranks can
differ from NCBI's (for fish, *Actinopterygii* in SILVA and *Actinopteri* in NCBI), so a
run that combines both can list naming differences as conflicts.

### PR2 5.1.1 (local)

```bash
wget https://github.com/pr2database/pr2database/releases/download/v5.1.1/pr2_version_5.1.1_SSU_mothur.fasta.gz
wget https://github.com/pr2database/pr2database/releases/download/v5.1.1/pr2_version_5.1.1_SSU_mothur.tax.gz
# place under $HOST_DB_ROOT/pr2/
```

### GenBank (remote, optional)

Disabled by default (`ENABLE_NCBI=False`). Searches run through the NCBI BLAST URL API
against `core_nt`, the default nucleotide database of web BLAST, with megablast, in
requests of up to 100 sequences spaced by at least 10 s. Set `ENTREZ_EMAIL` so that NCBI
Taxonomy can fill the lineage; `NCBI_API_KEY` raises the rate limit. A refused or
unanswered search is reported as a failure, never as an absence of hits. A local BLAST
database can be used instead (`PARAFISH_NCBI_LOCAL_DB=1` and `DB_BLAST_PATH`).

### When a remote service fails

What NCBI and BOLD answer is kept as it arrives, for 30 days, in `RUNS_DIR/remote_answers.sqlite`. If the
connection is lost, or the service stops answering, the run says how many sequences were answered:
**Repeat this run** from Databases asks only about the others. A new run of any project also uses the
answers kept for the same sequence, source and settings.

- The databases grow, so the results say when kept answers were used and from which days
  (`source_status.csv`, `ncbi_search.json`, `bold_search.json`). **Ask NCBI and BOLD again** (Setup,
  Databases, advanced) asks about everything today.
- A failed request is tried again after a growing wait. A search that fails in the end is a failure,
  never "no matches", and its partial answers do not enter the results.
- Only one run at a time asks each service; the others wait and their log says so.
- Setup shows about how long each service will take and which local reference does the same.

### BOLD (remote, or a local copy)

The remote route queries the BOLD identification engine through BOLDigger3. It needs no
account; `BOLD_USERNAME` and `BOLD_PASSWORD` are only forwarded when set. BOLD applies to
COI only. The remote service is slow on large inputs: in the evaluation it took
25 h 48 min for 4,767 OTUs when run alone and failed when several runs queried it at once.

For COI work, a **local copy of BOLD** is faster and can be dated: the public snapshot
downloaded with BOLDcurator and exported to FASTA, given to PARAFISH as a user reference
and searched with BLASTN, took 14.7 minutes for the same 4,767 OTUs. Files over 500 MB must
be given as a path when the pipeline runs from the command line.

### Your own reference

- A **plain FASTA** becomes a BLAST database. The best hit of each feature is reported with
  identity and coverage in a separate comparison table and a taxon × sample matrix; these
  results stay **outside the consensus**.
- A **SINTAX-formatted FASTA** (headers with `;tax=`) is classified with SINTAX and enters
  the consensus with SILVA and PR2.

---

## Configuration (`.env`)

Copy `.env.example` to `.env` and edit it. Every variable is read by `core/config.py`.
The same `.env` serves runs with and without Docker: inside the container, paths that exist only on the
computer are not used (`parafish check` lists them), and the runs always go to `HOST_RUNS_DIR`.

### Database paths

| Variable | Meaning |
|---|---|
| `PARAFISH_REFS_DIR` | Where `parafish db fetch` installs. The paths below are only for files placed by hand |
| `DB_SILVA_PATH` | SILVA FASTA (`.fasta` or `.fasta.gz`) |
| `DB_SILVA_RANKS_PATH` | Optional SILVA rank file (`tax_slv_ssu_<release>.txt[.gz]`) |
| `DB_TAXDUMP_PATH` | Optional NCBI taxdump (folder with `names.dmp`/`nodes.dmp`, from https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz). Every source's names are translated to NCBI Taxonomy (`spine_map.csv`, `spine_*` columns of `source_assignments.csv`) and conflicts are judged on that common lineage. Converted once to an SQLite file beside it (about 0.5 GB, 30 s) |
| `DB_PACKAGES_PATH` | Optional reference packages (folders with a `manifest.json`, or folders of them, separated by `:`). Each package appears in Setup as a source of its own and joins the consensus like NCBI; see *Reference packages* below |
| `DB_PR2_PATH`, `DB_PR2_TAX_PATH` | PR2 mothur FASTA and taxonomy |
| `DB_BOLD_PATH` | BOLD working directory |
| `DB_BLAST_PATH` | Local BLAST database prefix |
| `GLOBAL_DB_ROOT` / `DB_ROOT` | Root under which the databases live |
| `BLASTDB` | Directory with NCBI `taxdb`, for local BLAST taxonomy names |

### Sources

| Variable | Default | Meaning |
|---|---|---|
| `ENABLE_SILVA` | `True` | SINTAX against SILVA |
| `ENABLE_PR2` | `True` | SINTAX against PR2 |
| `ENABLE_BOLD` | `True` | Remote BOLD through BOLDigger3 (COI only) |
| `ENABLE_NCBI` | `False` | Remote GenBank search |
| `ENTREZ_EMAIL` | empty | Identifies you to NCBI and enables lineage retrieval |
| `NCBI_API_KEY` | empty | Raises the NCBI rate limit |
| `BOLD_USERNAME`, `BOLD_PASSWORD` | empty | Optional, forwarded to BOLDigger3 when set |

### Scientific parameters

Each of these is fixed by a test in `tests/test_scientific_parameter_pins.py`, so a change
cannot pass silently.

| Parameter | Default |
|---|---|
| Clustering identity (VSEARCH) | 0.97 |
| Minimum abundance of a unique sequence (`PARAFISH_MIN_UNIQUE_SIZE`) | 1 (singletons kept, so rare taxa are not discarded; 2 is better for large COI assays) |
| Reads without a primer (`PARAFISH_DISCARD_UNTRIMMED`) | discarded |
| SINTAX confidence cutoff | 0.8 |
| Identity a SINTAX name needs: species / genus / family (Setup) | 97 / 95 / 90 % against reference sequences of that taxon, from a global alignment to the same reference; below it the call moves up a rank (`<source>_identity.tsv` shows each decision) |
| Read merger | VSEARCH `--fastq_mergepairs` (minimum overlap 10 bp, at most 10 differences, staggered reads allowed) |
| Trimmomatic `MINLEN` | 50 |
| Shortest and longest fragment, without primers | 200 and 500 bases; the 12S and 16S primer pairs change them (table below) |
| Single-end reads | cut to one length: the longest at which 95% of the reads that can pass the filter still do (`single_end_length.json`); not when they hold the whole fragment, were merged before, or are ITS |

### 12S and 16S of fish

These are the **mitochondrial** genes. (The 16S of bacteria is another gene: PARAFISH has no reference
for it.) Choosing the primer pair sets the length limits, which would otherwise discard every read.

| Primer preset | Fragment | Reference |
|---|---|---|
| `12S_MiFish_UE`: MiFish-U and MiFish-E, mixed (Miya et al. 2015) | 170 bases, limits 120 to 300 | `MIDORI2-12S` |
| `12S_Riaz_V5` (Riaz et al. 2011) | 106 bases, limits 60 to 200 | `MIDORI2-12S` |
| `16S_Berry_Fish`: Fish16SF/D and 16s2R (Berry et al. 2017) | 200 bases, limits 100 to 350 | `MIDORI2-16S` |
| `16S_ArBr`: 16Sar and 16Sbr (Palumbi et al. 1991) | 575 bases, limits 200 to 750 | `MIDORI2-16S` |

- Reads longer than the fragment run into the other primer; they are cut there.
- The two reads of a pair do not meet over the 575 bases of `16S_ArBr`: load only the R1 files.
- These primers also amplify other organisms (crustaceans, algae, bacteria): in the Guadiana water samples
  fewer than half of the reads were given to a fish. Bacteria are not in MIDORI2 and stay without a name.
- A species that is missing from the reference is given the name of its closest relative there if the two
  are at least 97% identical. Check that unexpected species live where the sample was taken.
- Close species often have the same short fragment: *Anguilla anguilla* and *A. rostrata* are equal in the
  106 bases of `12S_Riaz_V5`. They are then named as the genus.

### Runtime

| Variable | Default | Meaning |
|---|---|---|
| `RUNS_DIR` | `/data/runs` | Where runs are written; persists across restarts |
| `KEEP_INTERMEDIATES` | `0` | Keep intermediate FASTQ/FASTA |
| `NCBI_TIMEOUT_SEC` | `1800` | How long to wait for the answer to each request (100 sequences) |
| `PARAFISH_REMOTE_CACHE_DAYS` | `30` | Days the answers of NCBI and BOLD are kept; `0` keeps none |
| `BLAST_TIMEOUT_SEC`, `MAKEBLASTDB_TIMEOUT_SEC` | `900`, `1800` | Local BLAST timeouts; raise them for large references |
| `BOLDIGGER_TIMEOUT_SEC` | `900` | BOLD is given up after this time without a new answer, however long the whole search takes |

Tool paths (`FASTQC_PATH`, `VSEARCH_PATH`, `MAFFT_PATH`, and so on) can be overridden for
use outside Docker. The top bar shows a `Tools n/m` badge naming any missing tool.

---

## Running an analysis

1. **Project**: create or select a project.
2. **Samples**: upload or select FASTQ files (`.fastq`, `.fq`, gzipped or not). Assign
   groups and set each sample's **Type**: sample, field, extraction or PCR blank, or
   positive control. The blanks are the reference of the contamination screen (decontam's
   prevalence method); every control is kept out of diversity and prevalence. All of this
   can come from the lab's **sample sheet** (Excel or CSV; a template is on the page): host,
   sample type, tissue, individual, site, date and any other column (Season...), each of
   which can become the group used by the ordination and PERMANOVA. With the columns `r1` and
   `r2` (and `marker`), the sheet also **makes the samples**: it says which files each one has,
   so their names do not have to follow a pattern. The files are looked for by name among the
   uploaded ones and in the server folder that is open, with its sub-folders. A row with a
   mistake (a file that does not exist, or that two samples use) is shown and not made.
3. **Setup**: choose the primer preset (18S V4, three COI pairs, or one of 12S or 16S) or type the primers, the
   method (OTUs, ASVs or both), the reference sources and the tree mode (fast, robust or
   hybrid). Read the **Machine resources** panel before starting.
4. **Progress**: press **Start Pipeline** and follow the log.
5. **Results**: read funnel, per-stage summary, composition, ordination and downloads.

Closing the browser does not lose a run: every page rebuilds its state from the run
directory on disk.

---

### Trying another reference or setting

**Repeat this run** (Results) opens Setup with the settings of the run on the page. Change what you
want to try and press Run: the stages before are taken from the earlier run and not repeated. With
"from Databases", trying other sources takes only Databases and the tree.

Setup does the same by itself (**Stages already made**): a stage is taken from an earlier run of the
project when the reads, the settings, the versions of the tools and PARAFISH's code are the same, all
compared by checksum. This is also how an interrupted run goes on: start it again with the same
settings and the stages it had finished are kept.

- When in doubt, the stage runs. Updating PARAFISH or a tool repeats what depends on it.
- NCBI and BOLD are asked again, since their answers change, unless you choose "Repeat from Phylo".
- The earlier run is not changed, and can be deleted afterwards. The new one is complete by itself.
- The log, Results and `PROVENANCE.txt` say which stages were taken and from which run.
- If the intermediate files of the earlier run were deleted, Databases can still be repeated, but
  Analysis needs Preprocess again.

### When a run fails

Progress, Results and the page of the stage show each failure with what happened, the probable
cause and what to do. An amber entry is a warning: part of the stage failed and the rest was
kept. An error PARAFISH does not recognise says so and names the log to read.

**Download support package** (Progress) gives a ZIP for whoever maintains PARAFISH: the failures,
the run's record and settings, the versions, the machine's memory and disk, and the tools' logs.
It has no reads, sequences, tables of results, sample metadata values or passwords. It does have
the names of samples, files and folders. Its `README.txt` says how to start the same run again.

## Outputs

Everything goes to `RUNS_DIR/<project>/<run_id>/`, and **Download all** on the Results page
packages it as a ZIP with a plain-text `PROVENANCE.txt`, the methods text and its citations.

| Output | Path (`<set>` = `otu` or `asv`) |
|---|---|
| Provenance: sources, marker, primers, method, parameters, tool versions, reference checksums, code version | `PROVENANCE.txt` in the ZIP |
| Methods text for a paper, and its citations for Zotero, Mendeley or LaTeX | `methods.md`, `references.bib` in the ZIP, on the Results page, or `parafish methods <run folder>` |
| Abundance matrix | `analysis/otu_matrix.csv` |
| Representative sequences | `analysis/pooled/otus.fasta`, `analysis/dada2/asv_sequences.fasta` |
| Consensus taxonomy | `databases/<set>/taxonomy_consensus.csv` |
| Per-feature summary with the evidence of each source | `databases/<set>/taxonomy_summary.csv` |
| All hits, with identity, coverage and confidence | `databases/<set>/taxonomy_hits.csv` |
| Per-source assignments, conflicts, source status | `databases/<set>/source_assignments.csv`, `conflict_report.csv`, `source_status.csv` |
| For R, QIIME 2 and Python: BIOM with taxonomy and sample data, sequences, tree, tables, R script | `export/<set>/` |
| Taxa tables per rank | `databases/<set>/taxa_tables/` |
| Detections, host features, host check per sample | `databases/<set>/metrics/detections.csv`, `host_features.csv`, `host_check.csv` |
| Alignment and trees | `phylo/<set>/mafft/`, `phylo/<set>/fasttree/`, `phylo/<set>/raxml/` |
| Reads kept per sample and step | `preprocess/metrics/read_tracking.csv` |

Counts are exported raw; rarefying is left to the analyst.

**Going on in another program.** `export/otu/` and `export/asv/` have all of a run under the same names, and the
Results page downloads them with *For R, QIIME 2 and Python*.

| Program | How |
|---|---|
| R | In the folder, `source("load_phyloseq.R")` makes the phyloseq object `ps`, with taxonomy, sample data, sequences and tree |
| Python | `biom.load_table("table.biom")` |
| QIIME 2 | `qiime tools import --type 'FeatureTable[Frequency]' --input-format BIOMV100Format --input-path table.biom --output-path table.qza` |

The tree is left out of `ps`, with a message, when it does not have every feature (those under 100 bases are not
aligned): phyloseq would drop the others without saying so. `databases/<set>/table.biom` and `phyloseq/`, from earlier
versions, are still written for the scripts that use them.

**The methods text** is written from the record of the run, never from what Setup shows now: the programs
and references that took part, with their versions, settings and articles. What was skipped or failed is not in it.
Under *Check before publishing* it says what is missing or needs a look (a version that was not recorded, a
reference that failed, few bootstrap trees). It covers the analysis only; sampling, DNA extraction, PCR and
sequencing are yours to add.

---

## Command-line use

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

---

## Reproducibility

- **Run record.** Each run stores its parameters, the version of each tool read from the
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

---

## Tests

```bash
pip install -r requirements-dev.txt
python -m pytest -m "not tools and not network"   # fast, no external tools
PARAFISH_REQUIRE_TOOLS=1 python -m pytest -m "not network"   # full, with the .venv and the tools on PATH
```

Tests that run external tools (cutadapt, VSEARCH, BLAST+, Trimmomatic, R/DADA2) are
marked `tools` and are skipped when the tool is missing, unless `PARAFISH_REQUIRE_TOOLS=1`
is set, which turns a missing tool into a failure. GitHub Actions runs the fast set and the
full set with the Conda environment on every push and pull request.

The full set re-runs the whole pipeline on a small **public test set** in
`tests/data/public` (1.7 MB): two MiCOI samples of the Guadiana dataset reduced to 2,000
read pairs each, and synthetic 18S V4 reads of a fish host and three fish parasites built
from SILVA records, with minimal SILVA and PR2 references. Every table each run produces
must be byte-identical to `golden/public_*`. `scripts/build_test_data.py` rebuilds the set
from its public sources (listed, with checksums and licences, in `MANIFEST.json`). When a
change is meant to alter results, `python scripts/refreeze.py` regenerates the golden
outputs; that diff goes into a pull request of its own.

---

## Evaluation (summary of the dissertation)

- Two runs of a 38-sample COI assay gave byte-identical OTU tables (4,767 OTUs, 3,687,759
  reads), and the interface and the command-line driver gave identical results.
- On a published ichthyoplankton dataset from the Guadiana estuary, PARAFISH recovered 94%
  and 87% of the fish species reported for the two COI assays.
- A local copy of BOLD agreed with the remote service on 93.9% of the eligible species
  comparisons and took 14.7 minutes instead of 25 h 48 min.
- A survey of 141 18S tissue samples from 71 fish (14.2 million read pairs) ran in a single
  run of 81 minutes inside the Docker image on a 3 GB laptop.

---

## Known limitations

- **Tested only on Linux:** a server, WSL2 on Windows, and the Docker image. Native
  Windows and macOS installs were not tested.
- **References over 500 MB** cannot be uploaded in the browser: put them in one of the data
  folders of the server (`PARAFISH_DATA_ROOTS`) and pick them in Setup.
- **One run at a time.** With the worker, as in the Docker Compose installation, the others wait in
  a queue.
- **One primer pair per run**, so primer cocktails are only partly supported.
- **A FASTA uploaded in Setup** is still compared with BLAST outside the consensus; to
  make a local reference count, build a reference package instead.
- **Long amplicons:** pairs whose reads cannot overlap are joined end to end with 10 N
  between them and become features of their own (`JOTU…` / `JASV…`, type "joined" in the
  tables). Their sequence is not continuous: the middle of the amplicon was never read, so
  their identity is computed over the read bases only, and UCHIME does not check them for
  chimeras.
- **PEAR** is no longer in the image: its licence (CC BY-NC-SA 3.0) forbids commercial use.
  To use it, install it yourself (`micromamba install -c bioconda pear=0.9.11`) and pick
  PEAR as the merger in Setup.
- **Species names from SINTAX** can be given at low identity when the true species is
  missing from the reference; check them against the identity of the best BLAST hit.
- **A consensus rank named by a single source is accepted** by the default rule (`lca`),
  marked in `Consensus_Support` (for example `1/3`) and in `Warnings`. The `strict` rule
  accepts only ranks every source names. Without an NCBI taxdump (`DB_TAXDUMP_PATH`) the
  names above family cannot be compared across references, so only family, genus and
  species are checked there.
- **Everyone who logs in sees everything.** HTTPS and a login come from a proxy
  ([how to turn it on](docs/admin/https_and_backups.md)); without it the page opens only on the
  machine itself. Projects have no owners. See [SECURITY.md](SECURITY.md).
- **No input data in the repository.** The Guadiana reads are public (PRJNA1334324); the 18S
  data used in development belong to the Blue Bioeconomy Pact project and are not published.

---

## License

Released under the MIT License. See [LICENSE](LICENSE). The programs in the Docker image and the reference
databases have licences of their own: [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) lists them and what they ask
for. Setup shows the ones of the databases chosen, and the methods text of a run the ones it used.

## Citation

Please cite the dissertation and this repository, and cite the underlying tools according
to their own publications: FastQC, cutadapt, Trimmomatic, VSEARCH (and PEAR, if used), DADA2, SINTAX,
BLAST+, BOLDigger3, MAFFT, FastTree 2, RAxML-NG, SILVA, PR2, MIDORI2, BOLD and scikit-bio. The
`references.bib` of each run has the ones it used.

> Faria, J. F. F. (2026). *Development of a Cross-Platform Graphical Interface for
> Bioinformatic Analysis of Metabarcoding Data*. MSc dissertation in Bioinformatics,
> University of Minho.

To cite the software itself, use the Zenodo record (this DOI always resolves to the latest release):

> Faria, J. F. F. (2026). *PARAFISH* [Software]. Zenodo.
> https://doi.org/10.5281/zenodo.25124840

## Acknowledgements

The metabarcoding data analysed during development were generated within the Innovation
Pact, Project No. C644915664-00000026, "Blue Bioeconomy Pact".

Bug reports and feature requests: [GitHub Issues](https://github.com/JohnnyFarians24/PARAFISH/issues).

