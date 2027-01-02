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
| 2 | **Samples** | | Upload, paired-end detection from the names (`_R1`/`_R2`, Illumina's `_R1_001`), sample sheet (host, type, tissue, individual, site, date, groups) |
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

**Reference packages.** A lab library, a BOLD snapshot, MIDORI2 or the NCBI SSU set can be a local
reference that votes in the consensus like the others, with its version, licence and checksums.

**The host, declared.** Each sample can name its host species, one by one or from the lab's sample sheet
(Excel/CSV). Its features are marked as host and left out of the composition and the ordination.
When the most abundant feature of a sample belongs to another family than the declared host's, the
results page says so.

---

## Documentation

**<https://johnnyfarians24.github.io/PARAFISH/>**, one for each version. The same pages, in this repository:

| Page | For |
|---|---|
| [Install](docs/install.md), [Windows, macOS and Linux](docs/operating_systems.md) | Installing it, and on which systems it was tried |
| [Tutorial](docs/tutorial.md) | A first run, page by page, with reads that come with PARAFISH |
| [Running an analysis](docs/running.md), [Settings of a run](docs/parameters.md) | Your own samples |
| [Reading the results](docs/results.md), [What a run writes](docs/outputs.md) | How far to trust a name, and every output file |
| [Reference databases](docs/references.md) | SILVA, PR2, MIDORI2, BOLD, GenBank, and how to use your own |
| [Without the browser](docs/command_line.md) | The `parafish` command and the run file |
| [When something fails](docs/troubleshooting.md) | Every error, its cause and what to do |
| [Laboratory server](docs/install_lab_server.md), [HTTPS and backups](docs/admin/https_and_backups.md), [`.env`](docs/configuration.md) | Whoever looks after a server |
| [Developer guide](docs/developer.md) | The code, the tests, adding a program or a reference |
| [Reproducibility](docs/reproducibility.md), [Limits](docs/limits.md) | What is recorded, what was measured, what it does not do |

---

## Requirements

- **Docker** 24.0+ and **Docker Compose** 2.24+ (`docker compose`)
- **About 5 GB** of disk for the image (4.8 GB when built)
- **Disk for the reference databases**, which are not in this repository: SILVA about
  0.8 GB, PR2 about 0.3 GB, and optional local copies of BOLD (about 7 GB) or NCBI nt
- **Memory:** the dissertation runs were made on a laptop with **3 GB** available to WSL2
  and to Docker, including a single run of 141 samples. 8 to 16 GB is recommended for
  several reference sources or large feature sets.

SINTAX holds about 3 times the reference in memory, so SILVA and PR2 are first reduced to the amplified region. Setup checks the
free memory before a run and says what will be reduced or skipped. The largest peak measured in the evaluation was 2.6 GB.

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
# edit .env if needed (docs/configuration.md); nothing in it has to change to start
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

The image is built from `mambaorg/micromamba` on Debian 12, pinned by digest, with the tools of `conda-lock.yml` and the
Python packages of `requirements.lock`, both with checksums. The app runs as an unprivileged user with UID and GID
1000; if yours differ, add `--build-arg PARAFISH_UID=$(id -u) --build-arg PARAFISH_GID=$(id -g)` to the build. The
[developer guide](docs/developer.md) says how to change the environment and how a version is released.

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

## References

They are **not distributed with this repository**. With PARAFISH running:

```bash
docker compose exec parafish parafish db fetch           # SILVA, PR2 and the NCBI taxonomy
docker compose exec parafish parafish db fetch midori2   # COI, and 12S and 16S of fish
```

---

## Tests

```bash
python -m pytest -m "not tools and not network"              # fast, no external tools
PARAFISH_REQUIRE_TOOLS=1 python -m pytest -m "not network"   # full
```

The full set runs the whole pipeline on a small public test set and compares every table, byte by byte, with `golden/`. See the
[developer guide](docs/developer.md#tests).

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

