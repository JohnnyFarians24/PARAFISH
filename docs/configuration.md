# Settings of the machine (`.env`)

Nothing here has to change to start. `.env.example` explains each setting; copy it to `.env`, change the lines you need and run
`docker compose up -d` again.
The same `.env` serves runs with and without Docker: inside the container, paths that exist only on the
computer are not used (`parafish check` lists them), and the runs always go to `HOST_RUNS_DIR`.

## Folders of the computer, with Docker

| Variable | Default | Meaning |
|---|---|---|
| `HOST_READS_DIR` | `data/reads` | The reads. They are only read, never changed |
| `HOST_RUNS_DIR` | `data/runs` | The runs, the projects and the queue |
| `HOST_DB_ROOT` | `data/dbs` | The references, with `refs/` and `packages/` inside |
| `PARAFISH_IMAGE` | the image of the version | Another published image, for example to repeat an old run |
| `PARAFISH_UID`, `PARAFISH_GID` | `1000` | Who owns the files PARAFISH writes: `id -u` and `id -g` |
| `PARAFISH_MAX_RUNS` | `2` | How many runs at the same time |

Make the folders yourself before the first start: Docker would make them as root, and PARAFISH could not write in them.

## Database paths

| Variable | Meaning |
|---|---|
| `PARAFISH_REFS_DIR` | Where `parafish db fetch` installs. The paths below are only for files placed by hand |
| `DB_SILVA_PATH` | SILVA FASTA (`.fasta` or `.fasta.gz`) |
| `DB_SILVA_RANKS_PATH` | Optional SILVA rank file (`tax_slv_ssu_<release>.txt[.gz]`) |
| `DB_TAXDUMP_PATH` | Optional NCBI taxdump (folder with `names.dmp`/`nodes.dmp`, from <https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz>). Every source's names are translated to NCBI Taxonomy (`spine_map.csv`, `spine_*` columns of `source_assignments.csv`) and conflicts are judged on that common lineage. Converted once to an SQLite file beside it (about 0.5 GB, 30 s) |
| `DB_PACKAGES_PATH` | Optional reference packages (folders with a `manifest.json`, or folders of them, separated by `:`). Each package appears in Setup as a source of its own and joins the consensus like NCBI; see [Reference packages](references.md#reference-packages) |
| `DB_PR2_PATH`, `DB_PR2_TAX_PATH` | PR2 mothur FASTA and taxonomy |
| `DB_BOLD_PATH` | BOLD working directory |
| `DB_BLAST_PATH` | Local BLAST database prefix |
| `GLOBAL_DB_ROOT` / `DB_ROOT` | Root under which the databases live |
| `BLASTDB` | Directory with NCBI `taxdb`, for local BLAST taxonomy names |

## Sources

| Variable | Default | Meaning |
|---|---|---|
| `ENABLE_SILVA` | `True` | SINTAX against SILVA |
| `ENABLE_PR2` | `True` | SINTAX against PR2 |
| `ENABLE_BOLD` | `True` | Remote BOLD through BOLDigger3 (COI only) |
| `ENABLE_NCBI` | `False` | Remote GenBank search |
| `ENTREZ_EMAIL` | empty | Identifies you to NCBI and enables lineage retrieval |
| `NCBI_API_KEY` | empty | Raises the NCBI rate limit |
| `BOLD_USERNAME`, `BOLD_PASSWORD` | empty | Optional, forwarded to BOLDigger3 when set |

## Runtime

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
