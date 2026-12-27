# Installing PARAFISH X.Y.Z

Nothing is built and the code is not needed: Docker downloads the published image, which was tested
before it was published.

The [documentation](https://johnnyfarians24.github.io/PARAFISH/) has the steps for Windows, macOS and Linux, which
systems it was tried on, and a tutorial.

## What the computer needs

- Linux, or Windows with WSL2 (run the commands in the WSL terminal), or macOS.
- Docker 24 or newer with Docker Compose 2.24 or newer: `docker --version && docker compose version`.
- About 5 GB of disk for the image and 2 GB for the references, plus 2 to 3 times the size of your reads.
- 8 GB of memory, better 16. It works with less, with fewer references.

**Macs with an Apple processor (M1 and later).** The image is for Intel and AMD processors, and Docker
emulates one: turn on *Use Rosetta* in Docker Desktop's settings. Analyses are slower; by how much was
not measured. The programs exist for ARM, but on 27 December 2026 the versions PARAFISH uses
could not be installed together there.

## Install and start

Download `parafish-X.Y.Z.tar.gz` from the
[releases page](https://github.com/JohnnyFarians24/PARAFISH/releases), then, where you want it:

```bash
tar xzf parafish-X.Y.Z.tar.gz && cd parafish
printf 'PARAFISH_UID=%s\nPARAFISH_GID=%s\n' "$(id -u)" "$(id -g)" > .env
docker compose up -d                              # the first time it downloads the image
docker compose exec parafish parafish db fetch    # SILVA, PR2 and the NCBI taxonomy, once
docker compose exec parafish parafish check       # ends with "Ready"
```

Open <http://localhost:8050>. Put the reads in `data/reads` and load them in **Samples**, *From a folder on
the server*, or upload small sets in the browser. The runs are kept in `data/runs`.

`docker compose down` stops it and `docker compose up -d` starts it again; nothing is lost.

## Settings

`.env` holds the settings; `.env.example` explains each one. The most useful are where the data are:

```
HOST_READS_DIR=/data/sequencing      # the reads, which are never changed
HOST_RUNS_DIR=/data/parafish_runs    # make the folder yourself first
HOST_DB_ROOT=/data/parafish_dbs      # with refs/ and packages/ inside, made by you first
```

For other computers to open the page, with HTTPS and a login:
[HTTPS and backups](https://github.com/JohnnyFarians24/PARAFISH/blob/main/docs/admin/https_and_backups.md).

## Update

Extract the new version over the old one, in the same place. `.env` and `data/` are not in the
archive's files, so they stay:

```bash
tar xzf parafish-NEW.tar.gz && cd parafish && docker compose up -d
```

Each run records the image it was made with, by its digest, in `PROVENANCE.txt` and in the methods text. To repeat a
run with the image it had, put that line in `.env` as `PARAFISH_IMAGE=...` and run `docker compose up -d`.
