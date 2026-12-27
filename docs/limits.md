# Limits, and what was measured

## Known limitations

- **Tried only on some systems:** [Windows, macOS and Linux](operating_systems.md) says which.
- **References over 500 MB** cannot be uploaded in the browser: put them in one of the data
  folders of the server (`PARAFISH_DATA_ROOTS`) and pick them in Setup.
- **Runs wait in a queue.** With Docker Compose, two run at the same time (`PARAFISH_MAX_RUNS`) and the others
  wait. Without the worker, only one runs.
- **One primer pair per run**, so primer cocktails are only partly supported.
- **A FASTA uploaded in Setup** is still compared with BLAST outside the consensus; to
  make a local reference count, [build a reference package](references.md#build-a-reference-package) instead.
- **Long amplicons:** pairs whose reads cannot overlap are joined end to end with 10 N
  between them and become features of their own (`JOTU…` / `JASV…`, type "joined" in the
  tables). Their sequence is not continuous: the middle of the amplicon was never read, so
  their identity is computed over the read bases only, and UCHIME does not check them for
  chimeras.
- **PEAR** is no longer in the image: its licence (CC BY-NC-SA 3.0) forbids commercial use.
  To use it, install it yourself (`micromamba install -c bioconda pear=0.9.11`) and pick
  PEAR as the merger in Setup.
- **Species names from SINTAX** can be given at low identity when the true species is
  missing from the reference: [Reading the results](results.md#why-a-species-name-can-be-wrong).
- **A consensus rank named by a single source is accepted** by the default rule (`lca`),
  marked in `Consensus_Support` (for example `1/3`) and in `Warnings`. The `strict` rule
  accepts only ranks every source names. Without an NCBI taxdump (`DB_TAXDUMP_PATH`) the
  names above family cannot be compared across references, so only family, genus and
  species are checked there.
- **Everyone who logs in sees everything.** HTTPS and a login come from a proxy
  ([how to turn it on](admin/https_and_backups.md)); without it the page opens only on the
  machine itself. Projects have no owners. See [SECURITY.md](https://github.com/JohnnyFarians24/PARAFISH/blob/main/SECURITY.md).
- **No input data in the repository.** The Guadiana reads are public (PRJNA1334324); the 18S
  data used in development belong to the Blue Bioeconomy Pact project and are not published.

## Memory, in practice

The largest memory cost is SINTAX, which holds about 3× the reference FASTA in memory
(about 2.5 GB for the full SILVA file). PARAFISH therefore reduces SILVA and PR2 to the
amplified region of the run before classification: with the 18S V4 primers, SILVA goes
from 510,495 sequences (788 MB) to 54,207 (25 MB) and PR2 from 240,201 (343 MB) to
170,678 (76 MB). The reduced files are cached and reused.

The Setup page checks the free memory before a run and says which sources will be reduced
or skipped. The largest peak measured in the evaluation was 2.6 GB.

## Evaluation (summary of the dissertation)

- Two runs of a 38-sample COI assay gave byte-identical OTU tables (4,767 OTUs, 3,687,759
  reads), and the interface and the command-line driver gave identical results.
- On a published ichthyoplankton dataset from the Guadiana estuary, PARAFISH recovered 94%
  and 87% of the fish species reported for the two COI assays.
- A local copy of BOLD agreed with the remote service on 93.9% of the eligible species
  comparisons and took 14.7 minutes instead of 25 h 48 min.
- A survey of 141 18S tissue samples from 71 fish (14.2 million read pairs) ran in a single
  run of 81 minutes inside the Docker image on a 3 GB laptop.
