# Reference databases

A reference decides which names are possible: a species that is not in it cannot be found.

| Marker | Use | Also |
|---|---|---|
| 18S | `silva` and `pr2` | `ncbi-ssu`; GenBank over the internet |
| COI | A BOLD package, or `midori2` | BOLD and GenBank over the internet, slower |
| 12S, 16S of fish | `midori2` | GenBank over the internet |

`taxdump`, the NCBI taxonomy, is for every marker: it gives one name to what each reference calls differently.

## Install them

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
shared laboratory server is in [Laboratory server](install_lab_server.md).

## SILVA 138.2 SSU NR99 (local)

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

## PR2 5.1.1 (local)

```bash
wget https://github.com/pr2database/pr2database/releases/download/v5.1.1/pr2_version_5.1.1_SSU_mothur.fasta.gz
wget https://github.com/pr2database/pr2database/releases/download/v5.1.1/pr2_version_5.1.1_SSU_mothur.tax.gz
# place under $HOST_DB_ROOT/pr2/
```

## GenBank (remote, optional)

Disabled by default (`ENABLE_NCBI=False`). Searches run through the NCBI BLAST URL API
against `core_nt`, the default nucleotide database of web BLAST, with megablast, in
requests of up to 100 sequences spaced by at least 10 s. Set `ENTREZ_EMAIL` so that NCBI
Taxonomy can fill the lineage; `NCBI_API_KEY` raises the rate limit. A refused or
unanswered search is reported as a failure, never as an absence of hits. A local BLAST
database can be used instead (`PARAFISH_NCBI_LOCAL_DB=1` and `DB_BLAST_PATH`).

## When a remote service fails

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

## BOLD (remote, or a local copy)

The remote route queries the BOLD identification engine through BOLDigger3. It needs no
account; `BOLD_USERNAME` and `BOLD_PASSWORD` are only forwarded when set. BOLD applies to
COI only. The remote service is slow on large inputs: in the evaluation it took
25 h 48 min for 4,767 OTUs when run alone and failed when several runs queried it at once.

For COI work, a **local copy of BOLD** is faster and can be dated: the public snapshot
downloaded with BOLDcurator and exported to FASTA, given to PARAFISH as a user reference
and searched with BLASTN, took 14.7 minutes for the same 4,767 OTUs. Files over 500 MB must
be given as a path when the pipeline runs from the command line.

## Your own reference

- A **plain FASTA** becomes a BLAST database. The best hit of each feature is reported with
  identity and coverage in a separate comparison table and a taxon × sample matrix; these
  results stay **outside the consensus**.
- A **SINTAX-formatted FASTA** (headers with `;tax=`) is classified with SINTAX and enters
  the consensus with SILVA and PR2.

## Reference packages

A package is a local reference that votes in the consensus like the others. It is a folder with three files:

| File | What it has |
|---|---|
| `sequences.fasta.gz` | The sequences. The identifier is the first word of each header |
| `taxonomy.tsv.gz` | `id`, `kingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species`, `taxid`, with these names in the first line. Cells may be empty; with the NCBI `taxid`, names cannot be confused |
| `manifest.json` | Name, version, date, source, licence, markers and the SHA-256 of the other two |

It is offered only for the markers it declares, and searched by BLAST, in a database built once. Its best match votes, at
the ranks its identity allows. When several species match equally well, the vote is what they share, and `Warnings` names them.

### Build a reference package

`parafish db build` makes the folder and its `manifest.json`. From your own sequences, with a table of their taxonomy as above:

```bash
docker compose exec parafish parafish db build from-tsv \
    --name MY-FISH --version 2027-01 --marker 12S \
    --fasta /data/reads/my_fish.fasta --taxonomy /data/reads/my_fish.tsv \
    --source "Sequences of our laboratory" --licence "not public" \
    --out /data/packages/my_fish
```

The paths are those inside the container: `/data/reads` is `data/reads`, and `/data/packages` is `data/dbs/packages`.
Set `DB_PACKAGES_PATH=/data/packages` in `.env` and run `docker compose up -d`; the package is then in **Setup**, among the reference databases.

| Kind | From |
|---|---|
| `from-tsv` | Your sequences and taxonomy |
| `bold` | A BOLD public data package (`--tsv`), or an export of BOLDcurator (`--export`). `--taxon` keeps only some groups |
| `midori2` | A MIDORI2 FASTA of another marker or version |
| `ncbi-blastdb` | A BLAST database of NCBI, with the taxonomy |

[Laboratory server](install_lab_server.md#3-put-the-references-in-place) has a complete example for BOLD. Data of BOLD can be shared under
CC BY-SA 4.0, with credit and the same licence.
