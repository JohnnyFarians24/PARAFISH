# DEVLOG

## 2027-01-02 — Four faults that could spoil a run, and a first run that is easier

Found by using the platform in Chrome as someone new would. None is in the calculations: they are in the pages and in how the names of
the files are read.

**Before, and now.**

- **Names given by Illumina.** `Fish1_S1_L001_R1_001.fastq.gz` and its `R2` became two single-end samples. They are now one paired
  sample, `Fish1`. Lanes other than L001 stay in the name, so each lane is a sample.
- **A finished run was written over.** Pressing *Start Pipeline* again used the same folder. Each start now makes a new run. Two clicks
  within 3 seconds are one.
- **Host, type, group and selection were lost** when a project was opened with *Load*, or on another computer. They are now kept in the project at every
  change. In projects made before today, they are read from their newest run.
- **The buttons *Run QC*, *Run Preprocess*, *Run Analysis*, *Run Databases* and *Run Phylo*** were an older way of running: the primers stayed in the reads
  and the run was not recorded. They are gone, with the 630 lines behind them. One stage, or some, can still be chosen in
  *Setup*, with the modes *One* and *Special*.

**Also.**

- *Load example* loads the two samples of the tutorial, with their host. It used to make an empty project. The tutorial is three steps shorter.
- Setup says which references chosen are not installed, and how to install them. If none can be used, the run does not start; it used to fail at
  the fourth stage.
- A file that is not FASTQ is left out, with the reason. A file without its pair is marked `no R2` or `no R1`.
- A run without samples, or without Setup, does not start.
- After a reload, Progress shows the run in progress.
- Warnings are yellow and errors red, and long ones wrap. They were all grey.
- COI and ITS are only read as markers when they are not part of a word: "Coimbra" was read as COI.
- If BOLD cannot be reached, the run says so and goes on after about 3 minutes for each set of sequences. It used to be silent for 15 minutes each.
- When the names of the files do not say the marker and no primers are chosen, the message says where to choose them. It said "This is a OTHER run".
- The server guide says how to install from a pen drive, without building or downloading anything.

**Runs to look at again.** Those started with one of the five buttons (they have no `progress.json`), those with Illumina names that show
`SE`, and those started a second time from Progress. All others give the same as before.

**Checks.** 1492 tests pass, 6 skipped. The golden tables are unchanged. The names of the 262 COI files of the thesis and those of the Guadiana are read exactly as before.
The tutorial was followed in Chrome, in queue mode: 35 seconds from *Start Pipeline* to the end, and the same `otu_matrix.csv` (MD5 `ab8ca83c...`) as by the old path.

Two samples of the thesis, COI, with 20,000 pairs of reads each: 94% and 97% of the reads have the primers, and they give 167 OTUs and 65 ASVs in one minute.
Without BOLD, the run goes on to the tree. To name them, a COI reference on the computer is needed: `parafish db fetch midori2`.

**Left to do.** To join the lanes of one sample, to change the marker in the table, and to run the path in Chrome in CI.

## 2026-12-27 — The nine updates of Dependabot, in one

Dependabot opened nine pull requests (#3 to #11). Each changed `requirements.txt` or the workflows, but not the locks, so none could
be accepted as it was. This does the same as all of them, with the locks, `docker/env-manifest.txt` and `docker/licences.tsv`.

- **Dash 4.4.1 → 4.5.2** is the only package that changes in the image. The other four only raise the oldest version accepted, to
  the one already in the locks.
- **GitHub's actions:** checkout 7.0.1, setup-python 7.1.0, upload-artifact 7.0.2, setup-micromamba 3.2.1. Each commit was compared with
  the tag of the project it comes from.
- Dependabot now makes one pull request for the actions and one for the packages, instead of one for each.

**Checks.** 1456 tests pass, 6 skipped, the golden tables unchanged. The tutorial was done in Chrome with both versions of Dash: the same
`otu_matrix.csv`, and the pictures of every page equal except for times and the name of the run. The last letters of a
name typed very fast in the sample table no longer swap: 0 of 32 attempts, 4 of 32 before.

## 2026-12-27 — Plan 5.1: a documentation site

**Before.** The documentation was one README of 642 lines, with the installation, every setting, every output and the tests one
after the other. There was no tutorial, nothing on how far to trust a result, and the lists of settings were kept by hand.

**Now.** A site with 17 pages, made by MkDocs from `docs/`, with one version for each release and *dev* for `main`. The README has 200
lines and points to it. The same files can be read on GitHub.

- **Tutorial.** The whole path with the synthetic 18S reads that are in the image, with pictures of a real run and the numbers it
  gives. It ends by comparing the names with what was put in the samples, including the one that must stay without a name.
- **Reading the results.** Consensus, support, reliability, host, detections, controls, and why a species name can be wrong.
- **Windows, macOS and Linux.** The steps for each, and a table of what was tried, when and with what result. Only what someone
  did is there as working: no Mac, and no Windows without WSL, was tried. The rest of plan 4.5 is to fill that table. The tutorial gives the
  same `otu_matrix.csv` from the page and from the command line, so its MD5 is the test.
- **Never different from the code.** The settings with their defaults, the primer pairs and the list of errors are written by
  `scripts/build_docs.py` from Setup, the run file and `core/failures.py`. A test fails if a page is out of date, or if a new
  setting has no explanation.
- **Developer guide.** How a run goes through the code, adding a program or a reference, refreezing, releasing.

**Also.** Setup said that a typed primer was removed by counting its bases. It is found by its sequence, and now it says so.

**Checks.** 1456 tests pass, 6 skipped (1412 before). They check every link between pages, every picture and the generated parts; the `docs`
workflow builds the site on each push and fails on a broken link. Publishing was rehearsed in a copy of the repository: first
*dev*, then a version, then *dev* again. The image check copies the tutorial's reads out of the image, as the page says. The pages were opened in Chrome, light,
dark and at the width of a phone.

**Left to do.** Turn on GitHub Pages for the branch `gh-pages`, which exists after the first merge. A person from outside doing the
tutorial alone is plan 5.6.

**To keep in mind.** Material for MkDocs ends on 5 May 2027; its authors made a successor, Zensical, that reads the same `mkdocs.yml`.

## 2026-12-27 — An edit in the sample table was stored for the wrong value

**Before.** The callback of the sample table received the values of every cell and took the first one, whichever cell had
changed. Any edit outside the first row stored the value of the first row:

- unticking the second sample did not leave it out of the run;
- a type, group or host written in the second row was lost, or replaced by the one of the first row.

The table in Setup had the same ids as the one in Samples, so no edit made there was kept, in any row.

**Now.** The value comes with the cell that changed, and each table has its own ids.

**Which runs it touches.** Runs started from the page after editing the table by hand, in any row but the first or in Setup.
Runs from a run file or the command line, and what a sample sheet fills in, do not go through that code. The selection has
been wrong since the first version, the other columns since they exist. To check a run, compare its samples, types, groups
and hosts with what was meant: they are in `progress.json`, in the folder of the run.

**Checks.** 1412 tests pass, 6 skipped (1384 before). The new ones send what the browser sends, for each column, row and
table: 22 of the 28 fail on the old code. Tried in Chrome too, with two samples, in both tables. Found by doing the tutorial of
plan 5.1, where the host of the second sample did not stay.

**Seen, not changed.** Typing faster than a person usually does (60 ms a key or less) can swap the last letters in these
fields: Dash puts the cursor back after each key. What is shown is what is stored.

## 2026-12-27 — Plan 4.1: the image is published, and named by its digest; version 1.2.0-rc3

**Before.** Everyone cloned the repository and built the image, for several minutes. Two people with the same version could have
different images, and a run did not say which one made it.

**Now.** A version tag makes GitHub build the image, run every check on it and only then publish it, as
`ghcr.io/johnnyfarians24/parafish:<version>`. A draft release gets `parafish-<version>.tar.gz` (`scripts/release_bundle.py`): the
Compose files naming that image by its digest, the HTTPS proxy's files, the instructions and the empty folders for the
data. `docker compose up -d` in it starts PARAFISH; there is no code and nothing to build (`docs/install.md`).

- A tag that is not the version in `pyproject.toml` fails before the build. A published version is never replaced, and a
  test version (`-rc3`) does not become `latest`.
- Every run records the image Compose started, in `PROVENANCE.txt`, the methods text and the support package. A container cannot
  know its own digest, so it is Compose that says it: an image built here has none, and its commit identifies it.
- The files belong to the user who installs it (`PARAFISH_UID` in `.env`), without building the image for that user.
- In a clone nothing changes: Compose builds. `.env` is no longer obligatory.

**Checks.** 1384 tests pass, 6 skipped (1368 before). The Docker check installs the archive in a folder without the code, as a user who is not
1000, runs the public 18S reads and finds the image in the record. **Not run yet:** the publication itself, which only a tag starts.

**Macs with Apple processors.** Every program has a build for ARM, but the versions PARAFISH uses cannot be installed together
there: on 27 December 2026 conda could not reconcile R's, BLAST's and RAxML-NG's libraries. The image is for Intel and AMD, and
Docker emulates them. How much slower that is was not measured, for lack of a Mac.

## 2026-12-27 — Plan 7.4: the licences of what is not PARAFISH's

**Before.** The licences of the references were in the README and the code, those of the programs nowhere, and the image was
built without the licence texts: `micromamba clean` deletes the package cache, which is where they are.

**Now.** `THIRD_PARTY_LICENSES.md` has the programs, the code adapted from decontam, the references and the test data, each with
the page or file that states its licence. `docker/licences.tsv` has all 337 packages of the image, made by
`scripts/licences.py`. The image keeps the texts in `$MAMBA_ROOT_PREFIX/share/third-party-licences/`.

- **BOLD.** Its page of data packages (23 October 2026) says CC BY-SA 4.0: the data can be passed on, with credit and under the
  same licence. That answers the question of issue #68. The COI test reference that issue asks for is still to be made.
- Setup shows the licence of each source chosen and what it asks for; the methods text, of each one the run used.
- `decontam_prevalence` is a translation of decontam's code, which is Artistic-2.0. The code and the file now say so.

**Checks.** 1368 tests pass, 6 skipped, 4 of which run in the CI job `formats` (1347 before). A test fails if a package of either lock has no licence, or one that forbids commercial
use. The build of the image fails if the texts are not in it.

**Not opened from here:** the Zenodo record of MIDORI2 and the page of BOLD. The file says how each was read.

## 2026-12-27 — Plan 5.5: a run in the formats R, QIIME 2 and Python read

**Before.** The BIOM table had no sample data, the phyloseq script did not load the tree or the sequences, and none of
it existed without the Databases stage. The Results page linked the script without the tables it needs.

**Now.** Every run ends by writing `export/otu/` and `export/asv/` (`core/standard_export.py`): BIOM with taxonomy and
sample data, the same two as tables, the sequences, the tree with the names of the features, and a short script that
puts it all in one phyloseq object. Without Databases the taxonomy is empty; without Phylo there is no tree.

- They are in the ZIP of the run, and alone in a new button of Results, which also makes them for older runs.
- phyloseq drops without a word the features a tree does not have. The script keeps them all, leaves the tree out and
  says so. It matters for 12S V5, whose fragments of about 106 bases can fall under the 100 the alignment asks for.
- `databases/<set>/table.biom` and `phyloseq/` stay as they were, for scripts that use them.

**Also.** In every table, the row under the mouse turned white with light text, and could not be read. It is now a shade lighter.

**Checks.** 1347 tests pass, 2 skipped (1333 before), and 4 more in R. A new CI job, `formats`, installs phyloseq 1.54.2 (not in
PARAFISH's own environment) and compares features, samples, counts, taxonomy, sequences and tree with the run, also with one
sample and with one feature. The Guadiana 12S run opened in R with its 10,106 OTUs, 39 samples and 2,362,306 reads.
The QIIME 2 command of the README was not run: QIIME 2 is not installed here.

**Left to decide.** Darwin Core, for GBIF and OBIS. It needs what a run does not know (coordinates, sampling method,
who identified), so it is a decision about what the sample sheet should ask.

## 2026-12-27 — Plan 5.4: the methods text and the citations of a run

**Before.** Results had a block to paste into a paper, made of a list of settings. It took them from the browser
and the versions from the programs installed now, so it could describe something other than what ran. After a
new run it also stayed at "No run." until the page was reloaded.

**Now.** `core/methods_text.py` writes the text from the record of the run: the reads, OTUs, ASVs, taxonomy,
detections and trees, with the version, the settings and the article of each program and reference. It is in the ZIP
(`methods.md`, `references.bib`), on the Results page, and from `parafish methods <run folder>`.

- Only what ran is in it. A reference that failed or was skipped is in the notes, with the reason. DADA2 alone
  does not use the trimmed and merged reads, so then the text does not mention them.
- What a run did not record is written as `[not recorded]` and noted, never filled in.
- The notes also say: changed code, few bootstrap trees, a tree that changed method, searches on servers whose
  database changes, the licence of each reference package.

**The record** has four things more: the version of PARAFISH, the Trimmomatic adapters, whether reads without
primers are discarded, and the BLAST limits of the reference packages.

**Citations.** 29 works in `core/citations.py`, checked against PubMed (four against the publisher's page or a library
catalogue). PARAFISH is cited by the DOI of all its versions with the version that ran; the DOI of one version exists
only after its release, so a note asks for it.

**Checks.** 1333 tests pass, 2 skipped (1225 before). A record where no two settings have the same value is changed one
setting at a time, and the text has to change with it; every number in the text has to be in the record. The
three public runs are described with nothing missing. In Chrome, the text appears when the run ends and both files download.

**The Guadiana fish samples with the real MIDORI2 GB273** (PRJNA1334324, 39 samples of 12S MiFish and 37 of 16S; the
test of plan 2.7 had used RefSeq). Species with 10 reads or more, OTUs / ASVs / both:

| Marker | Reads in OTUs | Fish reads | OTUs | ASVs | Both methods |
|---|---|---|---|---|---|
| 12S | 2,362,306 | 52.9% | 47 | 45 | 44 |
| 16S | 2,081,104 | 52.2% | 54 | 57 | 53 |

The two markers share 29 of the 68 species found by both methods. The main ones are those of the estuary: *Sardina
pilchardus*, *Pomatoschistus microps*, *Engraulis encrasicolus*, *Solea senegalensis*. Some names need a look before they are
believed, since the reference may lack the local species: *Himantura leoparda*, *Parapristipoma trilineatum* (12S). In 16S the
anchovy stops at the genus: *E. encrasicolus* and *E. eurystole* have the same sequence there.

## 2026-12-27 — Plan 5.2, the rest: the sample sheet makes the samples; version 1.2.0-rc2

**Before.** The sheet described samples that were already loaded. Which files belong to a sample was guessed
from their names (`_R1`/`_R2`), and the sheet was matched to the result by name too.

**Now.** With the columns `r1` and `r2`, each row says which files its sample has, and gives its type, host,
tissue and the other fields directly (`core/sheet_samples.py`). On the Samples page a preview shows every
sample, and the mistakes with their row: a file that is not there (with the closest name), one used by two
samples, a pair with one file twice, an unknown marker. Those rows are not made and the button says how many.
In a run file, `sheet = "samples.xlsx"` in `[reads]` does the same, and there any mistake stops the run.

**Files.** They are found by name, so a path written on another computer also serves. A full path is used only if
it is in a folder PARAFISH may read. The columns of other programs are accepted (`fastq_1`, `forwardReads`...).
The marker is no longer kept as one of the sheet's fields: it is the sample's marker.

**Checks.** 1225 tests pass, 2 skipped (1207 before). In Chrome, three rows with one wrong file gave two samples, which
were still there after a reload. The sheet of the 141 samples of the thesis has no file columns; a sheet of
that size and shape (a total and a sheet per host) was made for the test.

## 2026-12-27 — MIDORI2 is checked by the files inside its zip

**MIDORI2.** Its publisher's list of checksums has the 1,745 files of the release, not the zips that Zenodo
distributes, so the check of plan 3.4 refused every download. The SHA-256 of the three files used (CO1, srRNA
and lrRNA, of the list of 9 September 2026) are now in PARAFISH and compared with the ones in the zip. A package
whose names were not understood is refused too: its runs would name nothing and look finished.

**A runs folder that cannot be written.** Docker makes the mounted folders that are missing, as root, and
PARAFISH could not write its runs. The README makes them first, and `parafish check` gives the command that
corrects an installation that has the problem.

**Also.** `parafish check` no longer shows a Biopython warning that does not apply.

**Checks.** 1207 tests pass, 2 skipped (1202 before). On a real installation, SILVA, PR2 and the NCBI taxonomy were
downloaded and matched their checksums, and every program was found in the container.

**Not checked.** The three MIDORI2 files themselves: their site is not reachable from the machine this was written on.

## 2026-12-27 — A `.env` made for runs without Docker works in the container too

**The problem.** Found on the first real installation of 1.2.0-rc1. `docker compose` hands `.env` to the container.
One written for runs without Docker has paths of the computer (`/home/me/Trimmomatic-0.39/...`): Trimmomatic
and BLAST were "not found" although the image has them, SILVA was looked for where it is not, and `RUNS_DIR`
was a folder inside the container, so the runs would be lost when it is replaced.

**The fix.** In the container, path variables that point to nothing there are not used, and the programs of the
image and the installed references are (`core/config.py`). A path under `/data` that does not exist is still
reported, since that is a mistake. `docker-compose.yml` always writes the runs to the mounted folder.
`parafish check` lists what was left out.

**The first install of MIDORI2.** SILVA was downloaded and matched its publisher's checksum. MIDORI2 was
downloaded and refused: its name was not found in the publisher's file of checksums. That file is now read in
any usual layout, and the message shows how it begins when the name is not there.

**Tests.** 1202 tests pass, 2 skipped (1191 before). The Docker workflow runs `parafish check` with such paths.
A test of the references failed when its file was run alone; fixed.

**Not checked.** MIDORI2's own file of checksums: its site is not reachable from the machine this was written on.

## 2026-12-26 — Plan 2.7: 12S and 16S of fish, and reads of one side only

**Markers.** 12S and 16S are markers now, and mean the mitochondrial genes. Four primer pairs: MiFish-U/E and
Riaz V5 (12S), Berry's Fish16S and 16Sar/16Sbr (16S). SILVA no longer applies to 16S: its 16S is that of
bacteria. The help for ITS and 28S named SILVA and PR2, which do not have them either; corrected.

**Lengths.** The limits of 200 and 500 bases would have discarded every MiFish read (170 bases). Choosing a
primer pair sets the limits of its fragment, in Setup and in run files, unless they were typed. A run that
would lose every read for its length does not start and says why.

**Fragments shorter than the reads.** cutadapt also looks for the primer of the other end and cuts there. Such
reads are not truncated to one length by DADA2, and pairs that fail to merge are not joined.

**One side only.** Single reads ended at different places, so equal fragments counted as different sequences.
They are now cut to one length, chosen from their qualities. DADA2 was also being given the quality-trimmed
reads in single-end runs, against its setting; fixed.

**Equal matches.** A reference package named the first of several equally good matches, as if the sequence could
tell them apart. It now names the rank they share, and `Warnings` lists them. This applies to every package,
so some names from COI and 18S packages will move up a rank.

**MIDORI2.** `parafish db fetch midori2` installs three packages (COI, 12S, 16S) from the same download. An
installation that has only COI is completed by the same command. The package `MIDORI2` is now `MIDORI2-COI`.

**The primer check before a run** looks at the first 70% of each primer. It refused at least 8 of the 76 real samples of
the Guadiana whose reads end the primer differently and which cutadapt accepts.

**Checks on real reads** (BioProject PRJNA1334324), named with 7,700 chordate mitochondrial genomes of RefSeq:

| Assay | Samples | Reads in OTUs | OTUs / ASVs | Reads given to fish (OTUs) | Fish species, 10 reads or more (OTUs) |
|---|---|---|---|---|---|
| 12S MiFish-U/E | 39 | 2,362,306 | 10,106 / 4,088 | 47% | 25 |
| 16S Fish16S | 37 | 2,081,104 | 940 / 1,088 | 43% | 23 |

18 species are in both, and sardine is the most abundant named species of both. R1 alone against the pairs, 10 MiCOI samples:
98.7% of the reads of the paired ASVs and 99.4% of those of the paired OTUs are in features the R1 files find
too. In reads simulated from 40 fish with the four primer pairs, 4 to 11 names of each run were wrong before the
change to equal matches, and none after it.

**Tests.** 1191 tests pass, 2 skipped (1159 before). Golden outputs unchanged. A small set of real fish genes
(RefSeq, public domain) was added to the tests.

**Not checked.** The real MIDORI2 file: its site is not reachable from the machine this was written on. RefSeq has
few species, so some names above are the closest relative of a species it lacks (*Argyrosomus amoyensis*, from
the Pacific, is one); the names for the validation report have to come from MIDORI2.

## 2026-12-26 — Plan 3.6: remote searches that go on from where they failed

**Answers are kept.** Each answer of NCBI and BOLD is saved as it arrives, by sequence, source and settings
(`databases/remote_cache.py`), for 30 days. A search asks only about what has no answer. A failure used to
lose everything; now the message says how many are answered, and repeating from Databases asks the rest. Kept
answers are dated in the results, and Setup can ask for all of them again.

**BOLD.** BOLDigger3 is used as it is. Its answers are read while it works, and in a later run its own table
is written beforehand with the known ones, so it asks for the others and finishes on all of them. With
nothing left to ask it needs no internet. The time limit (`BOLDIGGER_TIMEOUT_SEC`, 900 s) now counts from
the last answer: as a limit for the whole search it ended every large one.

**GenBank.** Each request has its own time limit, and a failed one is tried twice more with a growing wait. An
answer cut short, or a web page instead of a result, is now a failure; before, the first counted as "no
hits" for the missing sequences and the second ended the stage with a crash.

**Also.** One search at a time per service, across runs and containers; the others wait and say so. The run's
log shows how many sequences are answered. Setup estimates the time from this project's last run and names
a local reference for the same marker.

**Checks.** 1159 tests pass, 2 skipped (1138 before). Golden outputs unchanged. With the real BOLDigger3 against
a local server that is cut after two of three requests: the second run asked only for the missing sequences,
and its table equals that of an uninterrupted search. A real NCBI search of the public OTUs, cut on purpose
after 2 of 5 sequences, was resumed with 3 questions; repeating it took none.

**Not checked.** The real BOLD: its site is not reachable from the machine this was written on. The estimate for
NCBI (3 minutes per 100 sequences) comes from few searches; BOLD's is the one measured in the dissertation.
The optional route `NCBI_REMOTE_METHOD=blastn` keeps no answers.

## 2026-12-26 — Plan 3.4: references installed by one command

**What it does.** `parafish db fetch` downloads, checks and installs SILVA 138.2 (with the rank file that
new users did not know they needed), PR2 5.1.1 and the NCBI taxonomy; `ncbi-ssu` and `midori2` by name.
Each goes to its own folder per version with a `manifest.json` (`databases/reference_store.py`), and runs
find them without a path in `.env`. A path in `.env` still wins, so existing installations do not change.
`db list`, `db verify` and a **References** page show what is there and what a run will use.

**Checksums.** PR2's are pinned in the code. SILVA, NCBI and MIDORI2 are compared with the checksum their
publisher puts beside the file. A file that does not match is not installed and what was there stays. A cut
download goes on from where it stopped. `--from FOLDER` installs from a pen drive with the same checks.

**MIDORI2.** Optional and off: it takes part only in COI runs that choose it. It was not used in the
dissertation. Its site gives the licence as CC BY 4.0, and the releases moved to Zenodo (GB273, September
2026). 12S and 16S wait for plan 2.7.

**Also.** `parafish db build` is the package builder, now in `databases/package_builder.py`; the old script
still works. It reads MIDORI2's SINTAX headers too. `setup_databases.sh` was removed. In a new `.env`
the reference paths are commented out.

**Checks.** 1138 tests pass, 2 skipped (1120 before). Golden outputs unchanged. Installed for real from here:
PR2, the NCBI taxonomy and the NCBI SSU package (8,784 sequences). With small copies of the files on a local
server: an empty machine, one command, and a run with SILVA, PR2 and the taxonomy without any setting.

**Not checked.** SILVA and MIDORI2 were not downloaded for real: their sites are not reachable from the
machine this was written on. MIDORI2's file layout and headers follow its documentation.

## 2026-12-26 — Plan 3.3: the `parafish` command and the run file

**The command.** `parafish run`, `check`, `export`, `serve` and `worker` (`core/cli.py`), installed with
`pip install --no-deps -e .` or present in the image. A run started this way writes the same request as
the Start button and uses the same engine. SIGTERM (what a cluster sends) or Ctrl-C marks the run as
interrupted, and `--reuse-from auto` continues it.

**The run file.** One TOML file describes a run (`core/run_file.py`). Written by hand it needs only the
reads; saved from a run ("Save run file" on Results, or `parafish export`) it holds every sample and
setting. A name or value that is not known is an error with a suggestion. `examples/` has a minimal file
and the two Guadiana assays.

**Bug found: the tree mode chosen in Setup was ignored.** Setup sent "fast" and "robust" and the run
knows these modes as `fasttree` and `raxml`, so both became `hybrid`, since the first version. Every run
started from the page made both trees; its record says `hybrid`, which is what was done. "Fast" now really
skips RAxML-NG and "Robust" really skips FastTree. Runs from the command line were not affected.

**Removed.** `run_guadiana.py` (now `examples/guadiana_*.toml`), `run_coi_bold_demo.py`, and four shell
scripts that only printed a line. `run_blind18.py` was not in the repository. `run_pipeline.py` stays: the
golden outputs and the tests use it.

**Also.** Starting PARAFISH from any folder no longer leaves `projects/`, `uploads/` and `databases/`
there. The `.env` of the clone is read from any folder.

**Checks.** 1120 tests pass, 2 skipped (1079 before). Golden outputs unchanged. A run configured through the
Setup callback with changed settings, exported and run again by the command, has the same keys in every
stage (inputs, settings, versions and code) and the same tables, byte for byte. A file with only the reads
gives exactly what an untouched Setup gives. The same in Chrome, with the file downloaded from Results. The
built package, installed in an empty folder away from the clone, served the interface and ran the public
18S reads.

**Not done.** The Guadiana runs were not repeated with the new files: the reads are not on this machine.
The package puts folders with common names (`core`, `ui`) in the environment, so it needs one of its
own. `parafish db` is plan 3.4.

## 2026-12-26 — Plan 3.2: a run takes the stages that would come out the same

**What it does.** Trying another reference no longer repeats the whole run. `core/stage_reuse.py`
gives each stage a key: a checksum of its inputs, its settings, the versions of its tools and
PARAFISH's own code, chained from Preprocess to Phylo. The keys are recorded in `progress.json`. A new
run of the same project copies the finished stages whose key is equal, from the run that spares the
most. Setup has the choice "Stages already made"; Results has "Repeat this run", which opens Setup with
the settings that run recorded. An interrupted run is continued the same way.

**When in doubt, the stage runs.** A setting counts for every stage unless it is listed as belonging to
a later one, and a test checks that no stage's code names a setting listed so. Reads and references
are compared by content. A stage that failed, or had a problem that the reads do not explain, is not
taken; one with, say, a blank left without reads is taken with its warning. NCBI and BOLD are asked
again unless the person chooses otherwise. Any change to the code of the stages repeats them.

**The earlier run is not touched.** Files are copied; only the intermediate files that nothing writes to
again (the list of plan 3.7) are hard links, which take no disk. The record of the new run points to its
own copies, so the old run can be deleted. The log, Results and `PROVENANCE.txt` say which run each
stage came from, the one that made it even after several repeats.

**Checks.** 1079 tests pass, 2 skipped (1035 before). Golden outputs unchanged. On the public 18S set,
with OTUs and with ASVs, changing only the sources ran only Databases and Phylo (2.2 s instead of
8.0 s with OTUs); every table, sequence file and tree was byte for byte that of a complete run, and the
first run's files were unchanged. The same held repeating from Analysis with a sample now declared a
blank. Four faults put in the code on purpose were each caught. In Chrome: a run with settings that are not the
defaults, the page reloaded, "Repeat this run", PR2 removed, and a second run that took three stages.

**Limits.** Runs made before this version have no keys, so nothing is taken from them. The gain on a
real data set was not measured. `scripts/run_pipeline.py` repeats everything unless `--reuse-from` is given.

**Also.** Two entries of the README's limitations (uploads, no queue) described how it was before plans 3.1
and 3.5.

## 2026-12-26 — Plan 4.3 (code): HTTPS, a login, and backups

**The proxy.** `docker-compose.https.yml` puts Caddy in front of the interface: HTTPS, and a name
and password per person before anything is served. The certificate can be the university's, one
Caddy makes itself, or Let's Encrypt. `scripts/proxy_user.sh` adds, changes, removes and lists
people; it keeps a bcrypt hash and never puts the password in a command line. The application gets
the person's name, which is now in its access log, and not the password.

**Changed default.** Port 8050 was open to the whole network without a login. It now answers only
the machine itself. Other computers use the proxy or an SSH tunnel; `PARAFISH_BIND=0.0.0.0` in
`.env` brings the old behaviour back.

**Also.** Requests that change something are refused (403) when they come from another site, since
the browser would add the login by itself. `PARAFISH_UID` and `PARAFISH_GID` can be set in `.env`,
not only as build arguments. `docs/admin/https_and_backups.md` covers certificates, people, backups
and restoring.

**Checks.** 1035 tests pass, 2 skipped (1028 before). In docker-validation, with the real containers:
401 without a login, with a wrong password and after removing the person; 200 with the right one; 403
from another site; `http://` redirected; port 8050 closed to the network. In Chrome through the
proxy: an upload, a full run with the queue and the worker, the 25 result links, the ZIP, and a 26 MB
upload in parts.

**Not done.** Projects still have no owners: everyone who logs in sees everything (a decision for
the group). The login does not block repeated guesses. The installation on the laboratory server
and the tutorial by someone new, which close task 4.3, need the server.

## 2026-12-26 — Plan 3.8: errors with a cause and an action, and a support package

**Errors.** `core/failures.py` reads what a run recorded and gives, for each failure, what
happened, the probable cause and what to do. It is shown on Progress, Results and the page of the
stage, and printed by `scripts/run_pipeline.py`. It works on old runs too. The same failure in
several samples is one entry; a failure in a stage that still delivered results is a warning; a
consequence comes after its cause. An error no rule recognises says that the cause is not known.

**Support package.** `core/support_package.py`: failures, record, settings, versions, machine and
logs in one ZIP. Only logs and two small status files are taken, and all text is cleaned of
sequences, passwords and metadata values (MAFFT writes the alignment in its own log). For three
failures (length filter, wrong primers, unknown preset) a test starts a run again from the
package's request and gets the same failures. Runs started without the worker now keep
`run_request.json` as well.

**Found by provoking twelve real failures** (killed and failing programs, full disk, damaged and
missing reads, missing references, wrong primers) with the public 18S reads:

- **A killed classifier was reported as "ran and found nothing".** When the system killed SINTAX
  for lack of memory, `source_status.csv` said `no_hits` for SILVA or PR2: the empty table it left
  counted as output. It now says `failed`, with the reason. Check that file in old runs where a
  local source has `no_hits` for every feature.
- **One damaged FASTQ ended the whole run.** Now that sample fails and the others go on. Setup also
  finds it before the run; before, its Run button did nothing.
- **A selected source whose file was missing was left out without a word.** It is now an error in the log.
- **The programs' own words were lost:** "No space left on device" was recorded as an exit code.
  The last line each program wrote is now part of the message and its output is in the log.
- **MAFFT's failures were always blamed on memory.** Now only when there is evidence.
- **After a crash the stage stayed "running".** It is marked failed, and the traceback is kept.

**Checks.** 1028 tests pass, 2 skipped (993 before). Golden outputs unchanged. In Chrome: a damaged
file stopped in Setup, a run with failures explained on Progress, Analysis and Results, also at phone
width, and the package downloaded. A package of a full run was searched for pieces of its reads: none.

## 2026-12-26 — Plan 4.4: the image without critical vulnerabilities

The first Trivy report of the image (HIGH and CRITICAL, only those with a fix), and the same
scan after this change, both from docker-validation:

| Where | Before | After | What was done |
|---|---|---|---|
| MAFFT's `dash_client` | 31 (1 critical) | 0 | left out of the image |
| Debian packages | 20 | 0 | `apt-get upgrade` when the image is built |
| urllib3 1.26.20 | 6 | 6 | accepted: BOLDigger3 cannot use 2.x (`.github/pip-audit-ignore.txt`) |
| setuptools 70.3.0 | 1 | 1 | false alarm, see below |
| Total | 58 | 7 | |

- `dash_client` is only run by `mafft --dash`, which asks a remote server for structural
  alignments. PARAFISH never uses that option, and a test fails if that changes.
- The base image is pinned by digest, so its Debian packages were those of the day it was
  published. With the upgrade they depend on the day of the build. The analysis tools do not:
  they come from `conda-lock.yml` and `requirements.lock`, and `docker/env-manifest.txt` did not
  change. An image already built gets no fixes: the server guide says to rebuild every few months.
- The setuptools installed is 84.2.1. The 70.3.0 is the copy of `pkg_resources` inside pip, listed
  in pip's own inventory; the flaw is in `PackageIndex`, which that copy does not have.

**The check.** docker-validation now fails on a critical vulnerability with a fix
(`scripts/image_vulnerabilities.py`), when the image changes and every week. High ones are
reported. The job summary has one line per place instead of Trivy's list of every package, and
the totals are shown on the run's page. If the scan cannot run, that is a warning.

**Checks.** 993 tests pass, 2 skipped (988 before). The image was built on GitHub, and its test
suite, web page, queue and worker passed there.

## 2026-12-26 — Plan 4.4: names, paths, archives and downloads checked; dependencies audited

**What was open.** Each of these was reproduced on `main` (c63a993) before changing anything:

| Request | Before | Now |
|---|---|---|
| A download callback given the path of a file outside the runs | the file's content | nothing (204), logged |
| A RAR holding a link to a file of the server | that file, as a sample | the link is ignored |
| A tar renamed `.rar`, with the same link | that file, as a sample | not opened |
| `/runs/queue.sqlite` (also the projects and unfinished uploads) | 200 | 404 |
| A run's ZIP, when its record names a file outside the run | the file is in the ZIP | left out |
| Project id `../../x` | saved outside the projects folder | refused |

**Paths from the browser (`core/path_guard.py`).** Dash keeps the samples, the run folder and
every table's path in the browser, and some fifty places opened what came back. The check is
on the request, before any callback: a path must lie, links followed, in the runs, the
projects, `PARAFISH_DATA_ROOTS` or a configured reference. Another one is replaced by a path
that cannot exist or be created, and logged. The request itself is not refused: a browser
remembers old projects, and one sample in a folder no longer configured must show as a
missing file, not break every page.

**This changes one thing for users:** the host reference sequences (Setup) must be in a data
folder. Setup says so when they are not, instead of ignoring them hours later. The command
line is not affected.

**Uploads.** One rule for names (`upload_name`), used by both uploads and the custom
references. A ZIP or RAR through the page is refused before it is read if it unpacks to more
than half of the free memory, and a ZIP sent in parts if it would leave less than 1 GB of
disk. A sample's id is always one folder name. The extraction helpers of `core/utils.py`,
used by nothing, are gone.

**A run could delete other runs.** The cleanup after each run kept only the newest folder of
`<runs>/runs`, from an old layout with a `runs` folder per project. In the current layout that
folder is the project named "runs", which lost every run but its last. The step is removed:
no run deletes another.

**Dependencies.** The `security` workflow runs pip-audit on the locks when they change and
weekly. Today it finds 8 known vulnerabilities in 2 of the packages, all accepted with a
reason in `.github/pip-audit-ignore.txt`:
- urllib3 1.26.20 (7): fixed only in 2.x, which BOLDigger3 3.0.3 cannot use (through pyppeteer);
- tables 3.11.1 (1): no fixed version; nothing here opens HDF5 files.

The image is scanned by Trivy in docker-validation, as a report. It could not be tried before
the first CI run (its database is not reachable from the development environment), so it does
not fail the workflow yet. It is the release binary checked by SHA-256, not the GitHub Action,
whose tags were replaced with malicious code in March 2026.

**Checks.** `tests/test_security.py` (25 tests); with each of six protections removed in turn,
at least one fails. In Chrome, against gunicorn, the public 18S reads were run from the page
twice: from a server folder in one process, and uploaded, with the queue and the worker. All five
stages succeeded, the 25 result links answered, the 101 tables were identical between the two,
and the guard refused nothing. The golden outputs did not change.

Still open: there is no login (plan 4.3). `SECURITY.md` and the server guide say to keep the
page inside the laboratory network.

## 2026-12-22 — Plan 3.7: disk checked before a run, intermediate files deleted after it, FastTree for large trees

**Disk (`core/disk.py`).** A run that runs out of disk dies hours in, with an error that says
nothing about disk. The run now estimates what it will write and stops at once when the disk
cannot hold it. The message gives how much is needed, how much is free and how much to free.
- **The estimate** is from the reads uncompressed, since merging, filtering and dereplication
  write uncompressed FASTQ and FASTA. The uncompressed size of each gzip file is estimated from
  its first megabyte, and remembered per file.
- **The factors** come from three real runs: preprocessing 0.85, the VSEARCH branch 0.75 and
  DADA2 0.4 of the uncompressed reads, plus 1 GB.

| Run | Estimate | Real |
|---|---|---|
| 141-sample 18S survey | 24.4 GB | 24.3 GB |
| MiCOI | 9.7 GB | 8.0 GB |
| FishATL_Cocktail2 | 7.4 GB | 6.2 GB |

The 18S reads compress 18-fold and the COI reads 6.6-fold, so the gzip size alone would have
been wrong by three times. The check runs in the engine, for the interface, the worker and the
command line alike. Setup shows the estimate next to the RAM and says ahead of time when a run
will not start. `PARAFISH_DISK_CHECK=0`, or `disk_check: false` in the run, switches it off.

**Intermediate files.** A new Setup option, "Delete intermediate files when the run succeeds"
(off by default), removes them when the run succeeds:
- what goes: the reads after each step (primer-trimmed, trimmed, merged) and the pooled
  sequences behind the OTU table (filtered, derep, cluster maps, DADA2's copies);
- what stays: the tables, OTU/ASV sequences, metrics and logs;
- a link to reads used in place is removed as a link; the user's files are never touched;
- after a failure everything stays, to look into it.

On the FishATL run (a hard-linked copy) it removed 313 files and freed 5.7 GB: 6.2 GB became
0.57 GB. The run log says how much was freed.

**Large trees.** Above `fast_above` features (1,000 by default, set in Setup → Phylogeny, 0 =
never), a hybrid or robust tree is built with FastTree alone. The switch is written to the run
log and the result's metrics. The ML tree of the 4,767 thesis MiCOI OTUs took 7 h 20 min. With
the defaults, the 5,029 OTUs of the MiCOI run made today got their alignment and tree in
**7 min 12 s** on 2 cores, which meets the plan's "MiCOI Phylo in under an hour".

`tests/test_disk_and_time.py` covers the size estimate, the stages and branch, a refused run
(the engine stops before writing anything), the switch, what is deleted and kept, and links.
## 2026-12-22 — Plan 4.2: gunicorn in the image

The container ran `python app.py`, the Flask development server: one process, no request
timeouts, and Werkzeug's own warning not to use it in production. The image now runs
`gunicorn --config gunicorn.conf.py wsgi:server`.

- **`wsgi.py`** builds the same app as `app.py` and keeps the error overlay on (a crashed
  callback stays visible; Werkzeug's debugger stays off). It runs the startup reconciliation,
  now `app.reconcile_at_startup()`, shared with `main()`.
- **It renders the page once in every process.** Dash registers the scripts it may serve while
  it renders the first page. With two gunicorn processes, a browser asked one process for a
  script the other's page listed, and got "dash is not a registered library". The page then
  never loaded: this happened in the first browser test.
- **`gunicorn.conf.py`** reads its settings from the environment:
  - the number of processes (`PARAFISH_WEB_WORKERS`, 2) applies only with the worker
    (`PARAFISH_RUN_MODE=queue`). Without it a run lives in a thread of the web process and the
    guard against two runs is per process, so there is one process;
  - threads (8), timeout (600 s, for the plain upload and the large tables), logs to stdout;
  - the health check asks `/health`.
- `gunicorn==23.0.0` is added to `requirements.txt` and the hashed lock (uv, `gunicorn` alone
  added) and to the image manifest.
- `python app.py` stays for development on one's own computer.

**Checked in a real browser** against gunicorn with two processes in queue mode: the upload cut
after 24 MB and resumed, and the server folder loaded, as with the development server. There
were no errors in the log. `tests/test_production_server.py` checks the settings, the image
command, and that a fresh process has the scripts registered before any page.

## 2026-12-22 — Plan 3.1: runs outside the web process, through a queue

**Why.** The pipeline ran in a thread of the Dash process. So:
- only one run could be active;
- a crash or a restart of the interface killed the run;
- a run started from the command line looked interrupted, because the app took every run for its own.

On the shared Braga server (32 cores) this wasted the machine.

**How.** With `PARAFISH_RUN_MODE=queue`, which docker-compose sets:
- **Start only queues.** The interface writes the run's request into the run folder
  (`run_request.json`: the project, samples and run-configuration stores) and a row into
  `queue.sqlite` beside the runs (`core/run_queue.py`).
- **A worker runs the requests** (`python -m core.worker`, the new `worker` service). It takes them
  oldest first, up to `PARAFISH_MAX_RUNS` at once, and starts each as its own process in its own
  process group: `python -m core.run_job <run folder>`. That process rebuilds the run from the
  request exactly as the Start button does and runs it with the same engine.
- **SQLite, not a service.** Its locking makes taking a request atomic, and a laboratory has
  nothing extra (Redis, Celery) to keep running.
- **A run's state comes from its heartbeat.** Every run, whoever started it (the worker, the
  app, `scripts/run_pipeline.py`), writes its PID, host and the time to progress.json every 10 s.
  A run that beat in the last minute, with its process still there on the same machine, is
  alive. At startup the interface no longer marks such a run interrupted, which was the
  command-line case.
- **Every write to progress.json is atomic** (a temporary file renamed over it), now that one
  process writes and another reads.
- **Cancel run** (Progress page) cancels a queued run at once. For a running one, the worker
  sends SIGTERM to the whole process group (the run and the VSEARCH, cutadapt or R it started),
  then SIGKILL after 10 s. The run is recorded as cancelled, and its running stages too.
- **After a restart, the worker adopts runs that still beat** and records them when they end.
  A run whose process is gone is recorded as interrupted.
- **The Progress page shows a queued run's position.**
- **Projects** (and the custom references uploaded into them) move to
  `PARAFISH_PROJECTS_DIR` (`/data/runs/_projects` in Compose), which both containers see and
  which survives a rebuild. Before, they were inside the container.

Without the variable, as on a personal computer, the run stays in a thread of the app, as before.

**Checks.**
- `tests/test_run_queue.py`:
  - two runs side by side with a third waiting;
  - a failed run recorded as failed;
  - Cancel stopping the run and the program it started;
  - a queued run cancelled before it starts;
  - a new worker adopting a live run and dropping a dead one;
  - a run with a fresh heartbeat left alone by the startup reconciliation, and a stale one
    marked interrupted;
  - the worker running the real engine on the public 18S reads with no interface.
- Through the page's own callbacks (HTTP), three runs were queued (positions 1, 2 and 3), and a
  local worker with `PARAFISH_MAX_RUNS=2` ran them to success.
- The docker-validation workflow starts both services, queues a run of the public reads,
  restarts the interface while it runs, and requires the run to finish.

## 2026-12-22 — Plan 3.5: reads and references from folders of the server; uploads in parts that resume

**Why.** dcc.Upload carries every file through the page as base64, in memory, in one request.
Firefox gave up at about 150 MB, an interrupted upload started over, and references over 500 MB
only went in from the command line. So the Guadiana run never ran whole from the interface.

**Server folders (`core/data_roots.py`, Samples → "From a folder on the server").**
- The administrator lists the folders PARAFISH may read in `PARAFISH_DATA_ROOTS`, e.g.
  `Reads=/data/reads`. In Docker, `HOST_READS_DIR` is mounted there read-only.
- The page browses those folders, and **Load** turns the FASTQ files of one folder into samples
  that point at the files where they are. Nothing is copied or written.
- Every path is resolved (`..` and symbolic links included) and must lie inside one of the
  folders. A link leading out is neither listed nor read.
- In Setup, a reference FASTA in those folders can be chosen as the custom database, of any
  size, read in place. Its BLAST database is still built in the run folder.

**Uploads in parts (`core/chunked_upload.py`, `assets/chunked_upload.js`).** For files on the
user's own computer:
- The page sends each file in 8 MB parts to `POST /upload/part`.
- The server appends a part only if it starts where the file on disk ends, so a part sent twice
  or out of order is not written.
- Each failed part is retried five times, with a growing wait.
- If the upload stops (network, closed laptop), choosing the same files again resumes from
  `GET /upload/received`. The batch id is derived from the names, sizes and dates, so it finds
  the parts already sent.
- Only FASTQ and ZIP names are accepted, reduced to their last component. ZIPs are read as a stream.

**Checked in a real browser** (Chrome with Playwright, the app served as in production):
- Two 28 MB FASTQ files were cut off after three parts (24 MB): "Upload stopped… choose the same
  files again". Choosing them again resumed at byte 25,165,824. Both files arrived identical
  (MD5) and became one sample.
- A server folder was opened and loaded: "Loaded in place from the server", and the samples
  point at the original files.

**The Guadiana COI run from the interface.** The hard-linked FASTQ files of both assays were put
in a data folder. Each assay was loaded through the page's own callbacks over HTTP (folder
list, navigation, Load), and the stores they returned were run with the engine the Run button
starts.

| Assay | Samples | Pairs | Kept to the OTU table | OTUs | Time (2 cores) |
|---|---|---|---|---|---|
| MiCOI (corrected, see below) | 38 | 4,118,991 | 3,814,221 (92.6%) | 5,029 | 29 min |
| FishATL_Cocktail2 | 38 | 2,874,725 | 1,934,447 (67.3%) | 83,133 | 39 min |

All 76 samples went from a server folder to OTU tables with no file passing through the browser.
FishATL carries its off-target products (plan 2.4), so fewer of its pairs reach the table.

*Correction, same day.* The MiCOI run first written here (4,193,485 pairs, 90.2%, 18,242 OTUs,
66 min) was asked for primer preset "MiCOI", which does not exist: it is the assay's name, and its
preset is "COI_Leray". PARAFISH took the unknown name for "no primers", removed none, and the
primer check let it through. With the primers left on, their degenerate positions split each
haplotype into several OTUs: 18,242 instead of 5,029. The numbers above are from the run repeated
with COI_Leray; 5,029 OTUs is close to the thesis' 4,767. Since this fix, an unknown preset is
refused before the run, and the run itself stops with the list of known presets.

Both assays ran QC, preprocessing and analysis. The taxonomy stage waits for the BOLD COI package,
which is built on the laboratory server.

`tests/test_data_roots.py` tests that paths outside the folders are refused (`..`, absolute,
links, no folder configured). `tests/test_chunked_upload.py` tests parts in and out of order,
resuming, names, ids and the size limit.

## 2026-12-22 — Plan 5.3: findings by fish (thesis Table 19, made by the platform)

The thesis built Table 19 with scripts outside the platform: parasite groups, OTUs, reads, best
match and identity, and positive fish over fish sampled per host. The new "Findings by fish" card
on the Databases page builds that table from the run's own tables, and so does
`databases/parasite_report.py`.

**What the table shows.** One row per taxonomic group at the chosen rank (family by default), with:
- features, reads, the consensus names and the closest reference sequences with their identity;
- positive fish over fish sampled, overall and in one column per host, or per any field of the
  sample sheet (Season, site...);
- the tissues the group was found in;
- how deep the consensus went, as S/G/F/O/C/P/K counts;
- the reliability.

A second table lists each fish and group: samples, tissues sampled, reads, tissues positive.
Both download as one Excel file, with a sheet saying how they were made.

**What counts.**
- Only detections (1.7): the read thresholds and contaminants apply.
- The host features (1.6) and the controls are left out.
- Samples of the same host and individual are one fish (5.2). A sample with no individual counts
  as a fish of its own, and the table says how many such samples there are.
- A feature not resolved to the chosen rank is kept, in a group named after its deepest rank,
  for example "Rhabditida (family unresolved)".
- The identity comes from the global alignments the identity floor already runs (1.2): the best
  hit over every source. The consensus has no identity for SINTAX sources.

**Files the run writes.**
- `metrics/sample_info.csv`: host, type, individual, tissue, site, date, group and the other
  fields, so the table can be rebuilt from disk at any rank and column.
- `parasites_by_group.csv` and `parasites_by_fish.csv`, at family and by host.
- These three are in the golden sets now: the public 18S set gives *Hysterothylacium*,
  *Bothriocephalus* and *Derogenes* in the spiked sample.

**The 141 survey samples** (merge-first run, Samples.xlsx for individual and Season):
- 73 fish are counted: APTL /17, GBMM /23, SIMM /29, SAC /4. GBMM has 2 more than the thesis'
  21, because GBMM21F_B and GBMM21F_N have no individual in the sheet.
- The anisakid group is "Rhabditida (family unresolved)": 9 OTUs, 31,892 reads, 38 fish. Its
  closest references are *Anisakis* (100.0), *Cucullanus robustus* (98.9) and *Ascarophis
  arctica* (98.9). The thesis gave 37 fish.
- Myxozoans appear as "Bivalvulida (family unresolved)" (15 fish), plus Kudoidae and
  Parvicapsulidae.
- Human (21 fish), plants and yeasts appear too. The table lists everything that is not the
  host. Telling fish parasites from the rest needs the curated list of plan 6.5.
- The tissue column stays empty: the sheet has no tissue column. The tissue letter in the
  sample names is not read, because its meaning is the laboratory's.

## 2026-12-22 — Plan 5.2: the sample sheet gives the type, tissue, individual, site, date and groups

The host import (1.6) read only a sample and a host column. The same sheet now gives:
- **the sample type**, in English or Portuguese: "amostra", "branco de extração", "branco de PCR",
  NTC, mock, "controlo positivo"...;
- **tissue, individual, site and date**, under their usual headers (also "Nº peixe", "Local",
  "Data"...);
- **any other named column** (Season, Group...), kept as a field of the sample under its own name.

The words are in `core/sample_sheet_headers.json`.

**How it is applied:**
- Rows of several sheets (a TOTAL sheet and one per host) are merged per sample.
- When two rows give a field different values, that field is reported and not applied.
- An unknown type or a date that is not a date is a problem of that field only.
- Dates become ISO (day first for 04/05/2023).
- A sample the sheet calls a blank gets no host.
- The preview lists every change and problem per sample, and one Apply writes hosts and details.
- **Group samples by** sets every sample's group from a field. The group is what the ordination,
  PERMANOVA and grouped tables already use.
- The fields are carried in the run's samples and added to the phyloseq `sample_data.tsv` as
  columns, after the sample type.
- **Download a template** gives the columns to fill in.

**On the thesis Samples.xlsx (18S):** the workbook has five sheets: TOTAL 18S, and APTL, GBMM,
SIMM and SAC with a "Nº PEIXE" column. Of the 141 FASTQ pairs, 139 get Season and individual
with no problem reported, and grouping by Season gives Spring 50, Fall 40, Winter 35, Summer 15.

The two left are GBMM21F_B and GBMM21F_N, two sequencings of the same piece (21F). No row names
them, and they are reported as "not in sheet" instead of guessed.

**Not done here:** sample rows that create the samples from r1/r2 paths on the server. They
need plan 3.5 (files without the browser); file columns are read and ignored until then.

## 2026-12-22 — Plan 2.6: DADA2 reads the primer-trimmed reads, truncated where their quality says; pseudo-pooling as an option

**Why.** The thesis ASV branch kept 75.0% of the MiCOI pairs against 87.9% for the OTUs (4.3). It
gave DADA2 the Trimmomatic output and no truncation (truncLen 0/0). Two effects add up:
- Trimmomatic leaves reads of every length, and DADA2's filterAndTrim is a quality filter of its own.
- Untruncated, maxEE = 2 over a whole 275-base read drops the pairs with a poor tail. The tails
  that pass carry errors into the overlap, where mergePairs allows no mismatch.

**What changed.**
- `dada2_params["input"]`: "primer_trimmed" (default) reads the cutadapt output; "quality_trimmed" keeps the old behaviour.
- With truncLen 0/0 on a paired run, `trunc_auto` (default on) chooses the lengths from 10,000
  sampled pairs: those that keep the most pairs with both reads under maxEE while the two reads
  still span the amplicon with 20 bases of overlap. Among lengths keeping 99% of that, it takes the
  longest, then the most even split.
- The amplicon is the longest merged length (preprocess stage) that holds at least 0.01% of the
  reads. It is not a percentile: in the 141-sample 18S survey the 99th percentile is 389 bases,
  while about 5,000 reads are 440 long.
- The choice is in `trunc_lengths.json` and the run log. `quality_profile.csv` holds the
  per-position quality of the sample.
- `dada2_params["pool"]`: "false" (default) or "pseudo". This is dada(pool = "pseudo") done one
  sample at a time: a second pass uses the variants found in 2 or more samples as priors.
- Setup has a dropdown for each of the two options.

**MiCOI, Guadiana, 8 samples (1,061,070 pairs after primer removal):**

| DADA2 input, truncation | Filtered | Merged | Kept | ASVs |
|---|---|---|---|---|
| Trimmomatic, none (the thesis) | 94.9% | 81.1% | 80.1% | 2,091 |
| Trimmomatic, 211/165 | 87.4% | 86.9% | 83.0% | 3,157 |
| Primers only, chosen 226/178 (new default) | 94.5% | 93.4% | **89.9%** | 2,958 |
| Primers only, 211/165 | 95.3% | 94.8% | 90.3% | 3,291 |
| the same, pseudo-pooling | 95.3% | 94.9% | 90.5% | 3,314 |

- Truncation makes most of the difference: merging goes from 81% to 93%.
- With the primer-trimmed input, filterAndTrim no longer drops the reads Trimmomatic shortened.
- Pseudo-pooling adds 0.2% of reads and 3% of ASV x sample presences, and takes 20% longer. It
  stays off by default.
- More reads bring more ASVs. 15% of the new ASVs are 1 mismatch away from a variant at least
  10 times more abundant, against 7% before. On COI these may be haplotypes or errors; nothing
  in these data tells them apart.

**Positive control (18S, APTL64B with the four spikes at 1%, and unspiked APTL64F):**

| | *H. reliquens* | divergent copy | *Derogenes* | *Bothriocephalus* | spurious neighbours | kept |
|---|---|---|---|---|---|---|
| thesis (Trimmomatic, none) | 947 | 934 | **lost** | 938 | 0 | 93.1% |
| new default (primers only, 226/198) | 908 | 887 | 899 | 907 | 0 | 89.9% |

Every spike now comes back as its exact sequence, and no ASV within 15 mismatches of a spike
appears that is not one. *Derogenes* was lost before. The cost on 18S is 3% of reads: the 2 x 256
reads have no length to spare for the 389-base amplicon. To span it, the lengths must stay close
to the full reads, and maxEE then drops 10% of the pairs.

**Public set.** The same five ASVs with the same names, 3-4% fewer reads (golden 18s_asv re-frozen).

**Still in #32:** species recovered on MiCOI needs the BOLD package. The Analysis page could plot
quality_profile.csv.

## 2026-12-22 — Plan 1.7, parts 2 and 3: sample types, and decontam's prevalence method

**Sample types.** Each sample now has a type, chosen in the Samples table (the "Control" tick box
becomes a "Type" list): sample, field/filtration blank, extraction blank, PCR blank, other
negative control, positive control. The blanks are the reference of the contamination screen.
A positive control (a mock community or a spike) is left out of it: counted as a blank, the
parasites it carries would look like contamination. Every control is kept out of diversity,
prevalence and the grouped comparisons, as before. A run saved with the old tick box opens with
that sample as "other negative control". The type is recorded in detections.csv and in the
phyloseq sample_data.tsv (new last column). The CLI takes `--sample-type ID=TYPE`.

**decontam.** The Fisher test was close to decontam's prevalence method but not the same. It had
no mid-p correction, no prop.test branch, and it scored features found in a single sample. It
is replaced by a line-by-line port of decontam 1.30.0's isContaminantPrevalence with method
"auto". The port runs R's prop.test with continuity correction, falls back to a mid-p Fisher
test when prop.test would warn, gives 0.5 to a feature present in every sample, does not score
one present in fewer than two samples, and first drops samples without reads. A port and not
an R call: the lock and the image need no new package, and the check is fast. To show it is the
same method, decontam itself scored all 5,246 presence tables for 1-12 blanks against 3-141
samples (`scripts/decontam_reference.R`, decontam 1.30.0, R 4.5). The port matches every score
to 1e-12, and `tests/test_decontam.py` keeps that file. Its only mismatch is one table where
both give 0.1 at the threshold and differ in the last bit.

A contaminant is listed in contaminants.csv (new column: the test used) and is not a detection
anywhere (detections.csv: "contaminant (decontam score …)"). The abundance table is not changed.
The threshold is `contaminant_threshold`, 0.1 by default (decontam's), and can be set in Setup.

**Synthetic blank (the plan's test).** Three blanks carry a reagent feature, which is also in
2 of 20 samples. It is flagged, and the host (every sample) and a parasite (5 samples, also
in the mock) are not. Treating the mock as a blank would put the parasite in the controls.

**On the thesis survey.** The thesis had no blanks, so blanks were added to the real 141-sample
merge-first table (870 OTUs). Each blank holds what laboratory blanks typically hold: the human
OTU4, which is in 28 of the 141 fish samples; *Malassezia* OTU26, a skin fungus, in 10; and,
in one blank, 8 reads of the dominant host OTU. R's decontam and the port flag the same OTUs:

| Blanks | Flagged | Host OTU1 |
|---|---|---|
| 1 | *Malassezia* (0.039) | 0.49, kept |
| 2 | *Malassezia* (0.003), human (0.021) | 0.98, kept |
| 4 | *Malassezia* (3e-5), human (0.001) | 1.00, kept |

With one blank, the human 18S, in a fifth of the samples, cannot be told from a real signal.
Two blanks are the least for a run of this size. The human reads in 28 fish-tissue samples are
also exactly what blanks would have caught.

**Still in #25:** Neogobius/Hypostomus on the Guadiana (needs the BOLD package), the sample type
from a column of the sample sheet, LULU and the expected-taxa list (both optional).

## 2026-12-22 — Installing on the laboratory server: guide, Compose volumes, FishATL preset

For the first user outside the thesis (a PhD student, on the group's machine).
`docs/install_lab_server.md` walks through prerequisites, references, `.env`, build,
start, a first analysis and updates; `docs/setup_docker.md` points to it.

Two deployment bugs found writing it. `docker-compose.yml` mounted neither the NCBI
taxdump nor the reference packages, so in the container the taxonomic spine (1.3), the
host lineage (1.6) and the BOLD package (1.5) were silently absent; both are now mounted,
writable because the spine index and each package's BLAST database are built beside them.
And Compose read `DB_ROOT`/`RUNS_DIR` from the same `.env` the app reads, where the app needs
the container paths: the host folders are now `HOST_DB_ROOT`, `HOST_RUNS_DIR` and
`HOST_CONFIG_DIR`, read by Compose only. A setup that relied on the old `DB_ROOT` mount
default (`./data/dbs`) is unchanged.

Primer preset `COI_FishATL_Cocktail2`: the degenerate pair the Guadiana runs used, which
keeps more pairs than the cocktail's six primers (2026-12-22, plan 2.4).

## 2026-12-22 — Plan 2.5: the primers are checked before a run starts; plan 2.4 measured, and refuted

**2.4, measured first.** The thesis put the 14.7% of FishATL_Cocktail2 pairs lost at primer
removal on the single degenerate pair, which misses the third reverse primer of the
cocktail. The cocktail is PCR 2 of Costa et al. 2025 (Neotropical Ichthyology 23:e250005,
Table 2): forward 219F, 217F, 214F; reverse FishR1, FishR2, FishR7 (Ward et al. 2005,
Jennings et al. 2019). cutadapt over the 38 runs (3,370,427 raw pairs, `-e 0.1`, pairs
with both primers kept): the degenerate pair 2,874,725; the pair plus FishR2 2,875,049
(+324, 0.01%); the six primers of the article 2,814,389. The pairs lost are not primed by
the missing primer: their R2 starts with the 5' part of FishR1 or FishR2 followed by
something else (`TAGACTTCTGGGTGGCCAAAG` + `TAACGCTCC...`), off-target or primer-dimer
products that no primer list would rescue. Lists of primers stay possible later; the
FishATL_Cocktail2 runs keep the degenerate pair, which is the better of the three.

**2.5.** `preprocess/primer_check.py`: before a run starts (Setup's Run button, and
`scripts/run_pipeline.py` unless `--no-primer-check`), the first 1,000 pairs of every
sample are read and the share carrying the run's primers counted with cutadapt's rule for a
5' primer (IUPAC, ≤10% mismatches, within the first 15 bases, or the read starting inside
it with ≥60% of it, as cocktails do). Below 50% of the pairs (`primer_check_min_pct`, 0
switches it off) the run does not start and the message names the samples. A COI run left
on "auto" (no standard COI pair) does not start either; an explicit "no primers" is obeyed.

Measured (pairs with both primers, first 1,000): every one of the 141 18S samples passes
with TAReuk (lowest 58.9%, SIMM100M), every MiCOI run with mlCOIintF/LoboR1 (lowest 92.5%),
every FishATL_Cocktail2 run with its pair (lowest 63.4%); swapped, MiCOI reads with the
FishATL primers give 0% and FishATL reads with the MiCOI primers 0%, and the 18S reads
with COI primers 0%: blocked.

## 2026-12-21 — Plan 1.5: the BOLD package builder

`scripts/build_reference_package.py bold` builds a COI-5P reference package from either
source the lab has: the export of the BOLDcurator snapshot made on the thesis server
(`bold_to_fasta.py`: `<prefix>.fasta` + `<prefix>_taxonomy.tsv`; snapshot 2026-10-06,
10,338,715 unique sequence x taxonomy records) or a BOLD public data package
(`BOLD_Public.<date>.tsv`, one specimen per row; only `COI-5P` rows). Sequences are cleaned
by the thesis export's rules (U→T, IUPAC only, no end Ns, ≥100 bp, half A/C/G/T); one
record per sequence and lineage. `--taxon` (repeatable, any rank) keeps the lineages that
name one of them: the whole of BOLD is 10 M records and needs ~40 GB of RAM to export, while
a fish-and-parasites package (Actinopterygii, Elasmobranchii, Petromyzonti, Platyhelminthes,
Nematoda, Acanthocephala) fits a workstation.

Open nomenclature is no species: `core.utils.is_open_nomenclature` ("Gadus sp.", "cf.",
"aff.", a BIN or a code as the epithet, one word only) joins the placeholder rule in every
package builder.

Not built here: BOLD's portal answers scripts with a Cloudflare challenge and the snapshot
lives on the thesis server, so the package is built where the export is. The manifest says
that redistribution is assumed allowed pending BOLD's answer (issue #68).
## 2026-12-21 — Plan 2.3 closed: joined lengths chosen by expected errors, and pairs merged first by default

**The problem left open.** Merged before trimming, the unmerged pairs reached the joined
path at full length; the 20th percentile of their lengths cut them at 228 + 229 bp and the
expected-error filter (maxee 1 over the joined read) dropped a third of the digenean and
cestode pairs of the positive control.

**Strategies tried** (positive control 1%, on the unmerged pairs of a merge-first run;
Derogenes / Bothriocephalus pairs kept, APTL64F spikes):
- percentile of lengths (the rule then): 228 + 229 bp, 550 / 578, 0;
- Trimmomatic-like window on the unmerged pairs, then the percentile: 28 + 21 bp, 924 / 927
  (the percentile falls on the many poor host pairs: lengths too short to classify);
- each half truncated at 0.5 expected errors, then the percentile: 31 + 28 bp, 922 / 929;
- lengths maximising pairs x read bases: 210 + 180 bp, 749 / 758;
- lengths keeping the most pairs under maxee among those with ≥250 read bases: 130 + 120
  bp, 885 / 892 (trim first, same rule: 884 / 886; the old percentile: 888 / 891).

**Rule kept** (`analysis/vsearch_runner.choose_join_lengths`, in the spirit of FIGARO,
Weinstein et al. 2019): from a fixed-seed reservoir of 10,000 unmerged pairs, the
cumulative expected errors of every read; among forward/reverse lengths giving at least
250 read bases (or the old percentile's total, if smaller), those keeping ≥99% of the most
pairs under the run's `--fastq_maxee`; of these the longest, and of equally long the most
even split (a 58-bp half aligned badly and cost the public cestode its species). With
perfect qualities it is the old percentile. `info["lengths_by_expected_errors"]` records it.

**Positive control, full runs** (reads at 1% / 0.1% / 0.01%, APTL64F always 0):

| | Derogenes | Bothriocephalus | H. reliquens | divergent copy |
|---|---|---|---|---|
| trim first | 894 / 89 / 10 | 893 / 88 / 9 | 828 / 76 / 6 | 798 / 85 / 9 |
| merge first | 885 / 88 / 10 | 887 / 89 / 9 | 844 / 76 / 6 | 814 / 86 / 9 |

All named as before (the three to species, the copy at the genus).

**Survey, 141 samples, merged first** (against trimmed first): 13,894,096 pairs merged
(12,259,503), 300,416 left unmerged (1,141,956); 11,449,246 reads in the table
(11,260,789, +1.7%); 533 + 337 joined features (468 + 295); host 99.6% of the reads and
host_check ok in 141 samples either way. Parasite groups hold or gain: nematodes 32,828
reads (32,361), Myxozoa 3,152 (3,086), copepods 174 (168), Apicomplexa 65 (62),
Platyhelminthes 13 reads in 6 features (11 in 4: *Grillotia erinaceus* in APTL274
intestine, a trypanorhynch in APTL181 muscle, a trematode read in APTL83, and in APTL64
muscle *Diclidophora denticulata* plus two more monogenean features). (This survey run
used the first version of the length rule, without the 99% and the even split.)

**Default.** `pear_params["order"]` is now `merge_first` when the run uses the OTU branch
alone: FishATL_Cocktail2 +25% filtered reads (+15% in the amplicon's window), MiCOI +4%,
18S survey +2%, and the positive control intact. A run with the ASV branch keeps the
trimming: DADA2 reads the same files and, with no truncation length, its expected-error
filter dropped 3% of the public 18S ASV reads untrimmed. Merged first, the pass-through
pairs carry Trimmomatic's file names (symlinks) so every consumer finds them.

**Golden re-frozen** (`scripts/refreeze.py`, all three public sets). public_18s_otu: 4,050
→ 4,200 reads in 5 features (host 3,427, nematode 193, divergent copy 191, Derogenes 194,
Bothriocephalus 195; species-level reads 3,871 → 4,009); public_coi_otu: 258 → 260 OTUs,
3,463 → 3,615 reads; public_18s_asv unchanged. Read tracking: trimmed = input when merged
first.

## 2026-12-21 — Plan 2.3: merge first is an option; on Guadiana, PEAR against VSEARCH (2.1) and the MD5s (0.5)

**0.5.** The 38 MiCOI runs of PRJNA1334324 downloaded from ENA: all 76 FASTQ have the MD5
ENA publishes (`fastq_md5` of the read_run report).

**Method.** One preprocessed run per data set (current code: cutadapt with the run's
primers, then Trimmomatic), and four ways from there to a filtered read, all with the
merge parameters of the platform and VSEARCH's `--fastq_maxee 1 --fastq_minlen 200`; then
the reads of each way pooled, dereplicated (min unique size 2), clustered at 97% and
checked with `--uchime3_denovo`:
A Trimmomatic + VSEARCH (the default), A' Trimmomatic + PEAR (the thesis), B merge the
primer-trimmed pairs with VSEARCH, then filter, C cutadapt `-q 20,20 -m 50`, then VSEARCH.

| Data | Pairs after primers | A filtered | A' filtered (PEAR) | B filtered (merge first) | C (cutadapt) |
|---|---|---|---|---|---|
| FishATL_Cocktail2, 38 runs | 2,874,725 | 1,589,368 | 1,623,653 | 1,991,579 (+25.3%) | 1,992,320 |
| MiCOI, 38 runs | 4,111,581 | 3,705,311 | 3,728,843 | 3,856,241 (+4.1%) | 3,859,845 |
| 18S survey, 141 samples | 14,194,512 | 11,270,227 | — | 11,458,906 (+1.7%) | 11,472,211 |

On FishATL_Cocktail2 (about 420 bp, 2 x 300 bp) Trimmomatic drops 19% of the pairs and
VSEARCH merges 68.6% of the rest (the thesis: 70.0%); merged first, 82.2% of the pairs
merge, close to the 83.7% of the original study. The thesis' hypothesis holds. Part of the
gain is off-target: in the 410–439 bp window of the amplicon B keeps 14.8% more reads than
A, and reads of 200–270 bp, nearly absent from A, are 8% of B (nine of the most abundant
B-only OTUs have no megablast hit in core_nt; several are low-complexity). OTUs (non
chimeric): 13,565 → 20,733 on FishATL_Cocktail2, 3,090 → 3,150 on MiCOI; chimeric OTUs
4.7% → 3.6% and 21% → 22%. cutadapt quality trimming before merging gives B's numbers:
trimming is not what loses the pairs, trimming *before* merging is.

**2.1 on Guadiana.** PEAR keeps 2.2% (FishATL_Cocktail2) and 0.6% (MiCOI) more filtered
reads than VSEARCH, and 2.6% and 0.6% more OTUs. Small against the licence; the decision
of 2.1 stands. Species recovered stay to be compared once a COI reference package exists.

**The joined path is the catch.** On the positive control (1%), merged first: the nematode
OTUs gain (844 and 814 reads against 828 and 798), but the digenean and the cestode lose a
third (549 and 578 against 888 and 891); at 0.01% 7 and 8 against 10 and 9. Untrimmed, the
unmerged reads are joined at full length (228 + 229 bp instead of 138 + 100) and the joined
read fails the expected-error filter over its whole length; quality-trimming the unmerged
pairs afterwards with cutadapt did not change it (tested, not kept).

**Decision.** `pear_params["order"]`: `trim_first` (default, unchanged) or `merge_first`
(Setup: Preprocess → Order; `run_pipeline.py --merge-order`). Merged first, a paired sample
skips Trimmomatic and `trim_skipped.json` says so; the read tracking counts it. The default
moves when the joined path chooses its lengths by expected errors instead of by the 20th
percentile of read lengths, so that merging first stops costing the long amplicons.

## 2026-12-21 — Host: the sources' own calls count, when no consensus column can hold them

**Why.** In the 141 survey samples the host OTU (95.6% of reads) is 100% identical to
FR874430, the teleost record plan 1.4 left without a species. SILVA then says only
*Actinopterygii*, which NCBI ranks as a superclass, PR2 only the domain, and the consensus
stops at *Chordata*. The host rule wanted class or deeper: OTU1 was not marked, and
`host_check` wrote "no consensus family" for all 141 samples.

**What.** `databases/host.py`: a feature whose consensus does not contradict the host is
also marked when every source's call, as a taxon on the NCBI spine
(`source_assignments.csv`, `spine_taxid`), lies on the host's own NCBI path and one of
them below the host's phylum (reason `source taxa`). Chordata alone is not enough, and one
source off the path (a flatworm call) is enough to say no. `host_check` calls a dominant
feature marked this way `ok`.

**Survey, re-checked.** 215 host features, 99.6% of the reads; `host_check` ok for 141 of
141 samples. Plan 1.6 asked for a "family differs" warning on the SAC samples; it no
longer appears, and that is the right outcome: the thesis warning came from the reference
naming the black scabbardfish host *Labrus bergylta*, a name the identity floor (1.2) now
refuses. The SAC host OTU is now a ray-finned fish, which is what the declared host is.
The warning itself is still tested (`test_the_sac_case_warns_...`).

## 2026-12-21 — The thesis survey and positive control, re-run on the current code

**Data.** The 141 18S tissue samples of the thesis (282 FASTQ, 14,313,323 pairs: the
same inputs as the October run `blind_18s`, checked against its cutadapt counts), hosts
read from the lab's `Samples.xlsx` through `core/sample_sheet.py` (141/141 matched), SILVA
138.2 + PR2 5.1.1 with the rank file and the full NCBI taxdump, VSEARCH OTUs, min unique
size 1, 2 threads: 68 min. The in silico positive control was rebuilt with the thesis
method (amplicons of U94376, AJ287511 and AJ228776 cut from SILVA, tag and primer of a
real APTL64B read in front, its qualities and errors drawn from them; 1%, 0.1% and 0.01%
of APTL64B's 101,190 pairs per taxon, with a 5% divergent copy of the nematode), each level
run with the unspiked APTL64F.

**Positive control (thesis Table 17 → now).** All four spikes are found at every level and
none in APTL64F. *H. reliquens*: 828/1012, 76/101, 6/10 reads, named to species. The
divergent copy: its own OTU, kept at the genus (the thesis named it *H. reliquens*; plan
1.2 met on real reads). *Derogenes varicus*: 888/1012, 89/101, 10/10 reads, and
*Bothriocephalus scorpii*: 891/1012, 87/101, 9/10, both as joined features named to
species (PEAR had merged 1 and 0 pairs; plan 2.2 met on real reads).

**Survey.** Trimming as before (13,401,459 pairs, 94.4%); VSEARCH merges 12,259,503
(91.5% of the trimmed; PEAR 12,289,370, 91.7%); 11,260,789 reads in the table (79.3%, thesis 79.9%);
468 OTUs and 295 joined features (1,088 reads). New: a trypanorhynch cestode, *Grillotia
erinaceus* (JOTU22, 4 reads, intestine of APTL274, both sources), another trypanorhynch in
APTL181 muscle (4 reads), a trematode read in APTL83 intestine, and the monogenean
*Diclidophora denticulata* (2 reads, APTL64 muscle, 98.2%). Plan 1.2: the names under 97%
are gone (*Terranova caballeroi* at 94.2% and 95.8% now order and genus, *Parvicapsula
unicornis* at 96.2%, 91.9% and 87.1% now genus or order); those above stay (*Kudoa
thyrsites* 99.7%, *Sphaeromyxa longa* 98.6%). Plan 1.4: no consensus species is an
environmental name.

**Two bugs the run found, fixed here.**
- Joined features never had an identity. Their unread middle is one long internal gap,
  so under VSEARCH's default identity every JOTU fell under the search's 70% and the floor
  moved each SINTAX call up to the order. `run_identity_search` now searches them apart with
  `--iddef 0` (matches over the query's length) and `read_hits` scores them on read bases
  as before. Positive control: Derogenes and Bothriocephalus go from order to species; the
  survey's JOTUs at genus or species from 1 to 32. The public golden set does not move: its
  synthetic pairs overlap the whole insert, so there is no unread middle.
- The host's congeners. SILVA and PR2 have no pouting, so a pouting host OTU is named
  *Gadus morhua*, and the lineage rule, comparing the genus too, left it unmarked (seen on
  4 APTL samples run alone). With the host's family known, names below family are no
  longer compared.

**Open, not fixed here.**
- On the pooled 141 samples the host OTU (95.6% of reads) is only *Chordata*: it is 100%
  identical to FR874430, which plan 1.4 rightly left without a species, so SILVA stops at
  *Actinopterygii*; NCBI ranks that as a superclass, which no consensus column holds, and
  PR2 has only the domain for that record. The host rule (class or deeper) then marks 28
  minor host features but not OTU1, and `host_check` writes "no consensus family" for all
  141 samples, so the SAC warning of plan 1.6 cannot appear. Next: let the host rule and
  `host_check` use the spine taxon of each source (Actinopterygii lies on the host's path).
- "Vertebrata" fills the phylum column of 15 features: SILVA's rank file calls it a
  phylum and the spine finds it ambiguous (a red-alga genus has the same name).
- The joined path cuts every pair at the 20th percentile of the unmerged reads; on this
  run that is about 119 bp a side, because most unmerged pairs are short, poor host reads.
- The RAM preflight said the safe limit was about 55 samples; 141 ran in 7.6 GB.
- Placeholder species ("Apicomplexa sp.", "Colpoda sp.") still reach the consensus.

## 2026-12-21 — Hosts from the sample sheet (plan 1.6 / 5.2, brought forward)

**Why.** Declaring the host per sample (1.6) meant typing it 131 times for the COI survey,
while the lab's `Samples.xlsx` already has it, as codes (APTL, GBMM, SIMM, SAC).

**What.** `core/sample_sheet.py` (pure functions) and a "Host species" card on the Samples
page (`ui/host_import.py`):
- reads `.xlsx`/`.xls` (every sheet) and `.csv`/`.tsv`/`.txt` (delimiter sniffed, UTF-8
  with or without BOM, then Latin-1); finds the sample and host columns by header, in
  English or Portuguese (`core/sample_sheet_headers.json`); numbers as text (64, not
  64.0); non-breaking spaces removed; empty rows skipped;
- matches rows to the loaded samples by exact name (marker tokens such as `_COI`, case,
  spaces, `-`, `_`, `.` ignored), then by host code + fish number + tissue letter, with
  gills G = B; a row that fits two samples is "ambiguous", rows giving one sample two
  hosts are a "conflict", and neither is applied;
- turns codes into species with a dictionary written once (`APTL = Trisopterus luscus`,
  kept in the browser; codes found in the sheet and not defined are added as lines to
  fill); several host columns are tried in order (Host, then Host.1);
- with the NCBI taxdump configured, a species must exist there, and the closest name of
  the same genus is suggested ("Merluccius merlucius ... did you mean Merluccius
  merluccius?");
- controls (blank, negative, mock, NTC...) get no host; a host typed before is kept unless
  "Replace hosts already typed" is on;
- shows a preview with a status per sample before anything is written, and applies only
  what it marks "fill" or "replace". "Apply to selected" sets one species (or code) on the
  ticked samples.

**On the survey's own sheet** (262 rows over 5 sheets, 131 COI samples): all 131 matched,
including `154G` -> APTL154B, `G21B` -> GBMM21B, `I11B` -> SIMM11B, `SAC-9P` -> SAC9P. 15 tests
cover each failure mode.

**Seen on the way (not fixed here).** With about 60 or more samples loaded, the Samples
page takes 15 to 45 s before its upload zones appear: the async Upload components render
only once the sample table's callbacks settle. Worth a look with the UI tasks.

## 2026-12-19 — Plan task 2.2: a path for pairs that do not overlap

**OTU branch** (`analysis/vsearch_runner.py`, `run_joined_path`). The pairs the merger left
(`unassembled_fwd/rev`, kept since 2.1) are cut to one forward and one reverse length per
run (the 20th percentile of the unmerged reads; shorter pairs are counted and left out, so
the spacer always falls in the same place) and joined R1 + 10 N (Q40) + revcomp(R2). They
go through the same quality filter (minimum length scaled to the joined read). A joined
read whose forward half matches a merged OTU (identity threshold, 95% of the half) belongs
to that amplicon and leaves the path (its pair failed on errors in the overlap, not on
length). The rest are dereplicated and clustered apart (`--qmask none`, or dust masking
lowercases the spacer; no UCHIME, whose parent/child model assumes continuous sequences),
relabelled JOTU1..., mapped back per sample and appended to `otus.fasta` and
`otu_table.tsv`, so taxonomy, detections, host marking and phylo see them.

**ASV branch** (`analysis/dada2_runner.py`). `mergePairs(..., minOverlap = 12,
returnRejects = TRUE)`; a rejected pair whose best overlap had fewer than 12 matching
bases did not overlap at all and is taken from `mergePairs(justConcatenate = TRUE)`
(Callahan et al., 2016); a pair that overlapped with mismatches stays rejected. ASVs with
the 10-N spacer are JASV1... (`dada2_params["join_unmerged"]`, on by default).

**Everywhere.** `core.utils.is_joined_feature` (JOTU/JASV). The consensus `feature_type`
reads "OTU (joined)" / "ASV (joined)". The identity floor (1.2) scores a joined feature on
its read bases only (`read_base_identity`: spacer and gaps left out; VSEARCH counted the N
as matches and the unread middle as one long gap). Tree tips keep the feature ids (JOTU1
in the tree, not OTU5). `read_tracking.csv` gets `joined_reads`, apart from the merged
reads.

**Found on the way: the cut reference lost the parasites.** SILVA's Bothriocephalus
scorpii has 4 mismatches in the 18-mer TAReuk reverse site and Derogenes varicus 3, so at
cutadapt `-e 0.15` both were dropped from the 18S cut reference and SINTAX could not name
the organisms the public set spikes in. `_extract_amplicon` now makes a second pass at
0.25 on the records the first could not cut (linked, required primer pair; length bounds
applied after both passes). FILTER_FORMAT_VERSION v2, so cached references are rebuilt.

**Numbers, public set.**

| | OTU branch (VSEARCH join) | ASV branch (justConcatenate) |
|---|---|---|
| Unmerged / non-overlapping pairs | 578 | 2 unique pairs |
| Joined, after length cut | 399 (179 too short) | — |
| Back to a merged OTU | 23 | — |
| Reads in joined features | 370 | 390 |
| Joined features | 2 (JOTU1 Derogenes 183, JOTU2 Bothriocephalus 187) | 2 (JASV1 Bothriocephalus, JASV2 Derogenes) |
| Named | both to species (Derogenes 3/3, Bothriocephalus 2/2) | both to species |
| New detections in the blank | none | none |

Both approaches meet the criterion (digenean and cestode reach a feature, assigned at
least to the right class; nothing new in the sample without spikes), so each branch keeps
its own: the VSEARCH join for OTUs, justConcatenate for ASVs. The 18S OTU set has 5 OTUs
again and freezes phylo (HYBRID, RAxML) again. On the COI set the path yields 6 single-read
JOTUs from the 116 unmerged pairs (64 go back to their OTU); below the 3-read detection
threshold, they are noise, not detections.

**Pending in #28.** The thesis positive control (digenean 452 bp, cestode 520 bp) on the
real data; whether SINTAX through the spacer holds on the full references.

## 2026-12-18 — Plan task 2.1: VSEARCH merges, PEAR leaves the image

**Why.** PEAR is CC BY-NC-SA 3.0 (no commercial use; H-ITS's academic terms require
publishing data and analyses) and the MIT image redistributed it.

**What.** `preprocess/merge_runner.py`: `run_merge` runs VSEARCH `--fastq_mergepairs` by
default, PEAR when `pear_params["merger"] == "pear"` (Setup -> Preprocess -> Merger).
Same files (`<sample>.assembled.fastq`, unmerged forward/reverse kept for 2.2) and the same
counts in `merge_stats.json` (pairs, assembled, not assembled, discarded = overlapped but
rejected for length/Ns/EE). VSEARCH: minimum overlap and lengths from the PEAR fields,
`--fastq_maxdiffs` 10 (new Setup field), `--fastq_maxns` from PEAR's `-u`,
`--fastq_allowmergestagger` (Leray COI: 2x300 reads overrun a 313 bp amplicon; the overhang
is cut, as PEAR did), `--fastq_qmax 42`. Output in `preprocess/<sample>/merge/`; the step
keeps its "pear" slot in the stored outputs so older runs still read. PEAR removed from
environment.yml and conda-lock.yml (leaf package; content hash recomputed with conda-lock
4.1.0's own function, which reproduces the previous hash on the previous file).
`scripts/compare_mergers.py` compares two runs (or the public sets) as a Markdown table.

**Comparison, public set** (same reads, same parameters otherwise):

| | 18S PEAR | 18S VSEARCH | COI PEAR | COI VSEARCH |
|---|---|---|---|---|
| Merge rate (%) | 86.5 | 86.5 | 96.9 | 96.8 |
| Merged reads | 3697 | 3695 | 3516 | 3513 |
| OTUs | 4 | 3 | 252 | 252 |
| Reads in the table | 3683 | 3680 | 3459 | 3457 |
| Species in the consensus | 3 | 2 | 0 (no reference) | 0 |

COI: every read VSEARCH merged is byte-identical to PEAR's, and the 252 OTU sequences are
identical; PEAR merged 3 more pairs (313 bp). 18S: the 4th OTU, *Derogenes varicus* (1
read), exists only with PEAR, and it is a misassembly: the pair is 227 + 106 bases of a
452 bp insert, which cannot overlap; PEAR returned a 314 bp "merge", VSEARCH refuses
("too few kmers found on same diagonal"). That one read was what 1.5's NCBI SSU package
named at 97.8% over 72% of its length. **Decision: VSEARCH by default.** It loses nothing
real here, and its only difference from PEAR was a false merge.

**Consequences.** The public 18S OTU set has 3 OTUs, and a tree needs 4: 18s_otu no longer
freezes phylo (golden/public_18s_otu/phylo removed); it comes back with 2.2, when the
unmerged Derogenes and Bothriocephalus pairs become features. The HYBRID (RAxML) path keeps
its static fixture golden. Re-freeze: 18S and COI preprocess/analysis/taxonomy/export, COI
phylo (OTU order shifts by a few reads: VSEARCH's merged qualities move 1-3 reads across
the EE filter).

**Pending in #27.** The same table on MiCOI, FishATL_Cocktail2 and faneca 18S
(`scripts/compare_mergers.py --runs <PEAR run> <VSEARCH run>`), and the image rebuilt
without PEAR.

## 2026-12-18 — Plan task 1.5 (without BOLD): reference packages as consensus sources

**Format** (`databases/reference_package.py`). A folder with `sequences.fasta[.gz]`,
`taxonomy.tsv[.gz]` (`id`, kingdom..species, `taxid`) and `manifest.json` (name, version,
date, source, licence, markers, optional primers, sha256 per file). Names of the built-in
sources are refused. `DB_PACKAGES_PATH` (folders, `:`-separated) is scanned; each package is
a Setup option (`pkg:<name>` in `db_sources`). A package whose markers do not include the
run's is `not_applicable`, as SILVA/PR2/BOLD. Its BLAST database is built into
`.parafish_cache/blastdb.<sha12>` after checking the sequences' checksum against the
manifest, removed when the checksum changes, and refused when the file changed behind the
manifest. blastn megablast, one HSP per reference, at least 50% query coverage (a 98% match
over 15% of an OTU was a conserved stretch). The best hit per feature is an alignment record
(identity floors apply) carrying the reference's taxid; `translate_record` now joins the
spine by taxid when the taxdump knows it (placeholder names and calls deeper than their
names fall back to the name).

**Consensus changes found on the way.** (1) Below the family floor an alignment no longer
votes at all: a 78% hit over 58% of the cod OTU, to a digenean of the package, put the host
under Platyhelminthes and vetoed SILVA and PR2's 2/2 species. (2) Best_Identity /
Best_Source / Reliability cite the best alignment among the sources that support the
consensus, not any hit. (3) The spine SQLite gets an index on names(taxid) (format v2, the
v1 file is removed): lineage lookups scanned 6 M rows, so a package of 8,784 sequences took
over 10 minutes to build; now 27 s.

**Builders** (`scripts/build_reference_package.py`): `ncbi-blastdb` (any NCBI BLAST database
+ taxdump: SSU_eukaryote_rRNA of 2022-12-05 gives 8,784 sequences, 1 taxid unknown to the
taxdump), `midori2` (BLAST-format headers `ACC###root_1;Name_taxid;...`: written from the
documented format, not yet run on a real MIDORI2 file because www.reference-midori.info is
not reachable from here), `from-tsv` (any FASTA + table), `bold` (waits for #68).

**Public set.** `ncbi_ssu_mini`: the 15 sequences of six digenean/cestode families of the
NCBI SSU database (no Hysterothylacium or Gadus there). The public 18S run uses it with SILVA
and PR2: OTU4, the single digenean read SILVA left at Azygiida, is now Derogenes varicus
(97.8%, the species the set spiked in), flagged 1/3; the cod OTU keeps 2/2 with its 78%
package hit listed in the hits table and the conflict report only.

**Pending in #23.** BOLD package (#68); MIDORI2 on a real file; E1 (5 MiCOI samples) with
a COI package showing composition; the Guadiana fish comparison (47/50, 55/63).

## 2026-12-18 — Plan task 1.6: the declared host, marked and set apart

**What.** `Sample.host` (Samples table, "Host" column; kept through the store, trimming and
the run record). `databases/host.py`: a feature is host when its consensus lineage agrees
with the declared host's NCBI lineage at every rank both name and reaches class or deeper
(no parasite of a fish is a fish; a bare "Eukaryota" or "Chordata" is not enough), or when
it aligns to the user's host sequences (Setup, FASTA path; vsearch usearch_global 97%, both
strands). Without a taxdump the host's lineage is its binomial, so only genus and species
decide. `metrics/host_features.csv` lists the marked features with the reason
(lineage / sequence). `metrics/host_check.csv`: per sample with a declared host, the
feature with most reads, its share, its consensus family, and "family differs" with a
warning when that family is not the host's (thesis 5.4.4: the scabbardfish named *Labrus
bergylta*). The results page shows those warnings above the composition.

**Views.** The composition (now excluding the host by default) and the ordination drop the
marked features when the run declared a host; otherwise the old name list (every chordate,
the diet included) still applies.

**Public set.** The spiked 18S sample declares Gadus morhua: OTU1/ASV1 marked by lineage,
host check "ok" (Gadidae, 80% of the reads). New golden files only; nothing else changed.

**Pending in #24.** The SAC samples of the 141: declare Aphanopus carbo and check that the
warning appears without intervention. The sample sheet (5.2) will fill the host in bulk.

## 2026-12-18 — Plan task 1.1: a coherent consensus on the common spine

**What.** `databases/consensus.py` replaces the three consensus rules. Every source call is
a vote: its lineage in the NCBI spine (1.3) when every call of the feature was translated,
otherwise as the source wrote it. An alignment (NCBI, BOLD) votes only at the ranks its
identity reaches (1.2's floors, 97/95/90; `{}` disables), so a 92% BLAST hit votes for the
family and above and no longer vetoes or adds a genus. SINTAX calls arrive already moved up
by 1.2. The ranks are walked from the top down; the walk stops at the first rank where the
votes that name one disagree. The agreed taxon's whole lineage is taken from one vote that
names it, so on the spine it is NCBI's lineage of that taxon. lca: every vote that names
the rank agrees. strict: every vote names it and agrees, so its support is always n/n.
majority: one taxon named by more than half of all votes; the others are set aside below.
A binomial also names its genus (as BLAST hits already did). Without the spine only family,
genus and species are compared (the upper names of different references are not
comparable) and the deepest upper rank the votes agree on is the fallback.

**New columns.** `Consensus_Support` ("1/2": votes naming the consensus taxon / votes cast)
and, when the consensus rank rests on one of several sources, `Warnings` = "genus from a
single source (PR2, 1/2)". The Setup labels of the three rules say what each one does.

**Tests.** The thesis cases on the public taxdump (now also Micromesistius poutassou, Sus
scrofa and Homo sapiens: 865 taxa): cod host with blue whiting from GenBank -> Gadidae with
NCBI's lineage, 3/3 (majority keeps Gadus morhua, 2/3); mammal OTU with a GenBank-only
species -> taken, but 1/3 and flagged; public OTU4 (#19) -> never a fish under
Platyhelminthes. A property test over 400 random combinations of real NCBI taxa (x3 rules)
checks that every consensus lineage is the spine's lineage of its deepest taxon; another,
without the spine, that the lineage is always one source's own. Both property tests fail
when the lineage is assembled from several votes; the thesis cases fail with the old
bottom-up acceptance.

**Public re-freeze.** Lineages now NCBI's: Vertebrata/Actinopterygii -> Chordata/Actinopteri
with Gadiformes/Gadidae filled; Nematozoa/Ascaridida -> Nematoda/Rhabditida with
Raphidascarididae filled; OTU3/ASV2 genus Hysterothylacium flagged 1/2 (PR2 only), OTU4
order Azygiida flagged 1/2 (SILVA only). No call changed rank. taxa_table_class follows
(Actinopteri), and the tree labels.

**Pending in #19.** Re-run the faneca and the 141 samples with the full taxdump and look at
how many consensus ranks are single-source.

## 2026-12-18 — Plan task 1.3: a common taxonomic spine (NCBI Taxonomy, local taxdump)

**What.** With `DB_TAXDUMP_PATH` set, every source call is translated to an NCBI taxid
(`databases/taxonomy_spine.py`). The taxdump (3.47 M nodes, 6.07 M names in the dump of
2026-12-18) is converted once, streaming, into SQLite beside it: 519 MB, 33 s here, no
memory to speak of afterwards (scientific names, synonyms, equivalent names, GenBank
synonyms and "includes"; authorities, acronyms and common names left out, which took the
file from 756 MB to 519 MB). Lookups: scientific name first, then the secondary classes;
a homonym goes to the candidate whose NCBI lineage shares the most names with the source's
own lineage, and if that is not unique it stays "ambiguous" (Morus: Eukaryota alone matches
both the bird and the plant, Eukaryota + Chordata only the bird); a species missing from
NCBI goes through its genus ("genus of binomial"); merged taxids follow their replacement.
The spine's kingdom slot holds NCBI's domain, so NCBI's kingdom (Metazoa, Fungi) is never
compared with SILVA/PR2's Eukaryota.

**Where it shows.** `spine_map.csv` (one row per source name: taxid, NCBI name and rank,
how it matched) and four `spine_*` columns in `source_assignments.csv`, the source's own
name untouched beside them. The conflict report compares the spine lineage when every call
of a feature was translated, and the names as written otherwise. Without a taxdump nothing
changes (same columns, same comparison) and the Setup preflight says so when two or more
references are selected. The run record fingerprints the taxdump (names.dmp).

**Measured on real names (full taxdump).** Gadus morhua (SILVA and PR2 spellings) -> 8049;
Hysterothylacium reliquens -> 59258 with family Raphidascarididae, order Rhabditida, phylum
Nematoda; SILVA's "Ascaridida" -> synonym of the infraorder Ascaridomorpha (6249); Nassarius
reticulatus -> Tritia reticulata (1934738), so the thesis synonym pair is one taxon.

**Public set.** A minimal taxdump (843 taxa: every taxon named in a lineage of the minimal
SILVA and PR2, homonyms included, plus ancestors; 160 KB; NCBI Taxonomy is public domain)
joins tests/data/public, and the public runs use it. It gives the same translations as the
full dump. Re-freeze: `source_assignments.csv` gains the four columns and `spine_map.csv`
joins the contract; no consensus, count or conflict changed (SILVA+PR2 had no conflict to
remove). The conflict cases (Metazoa/Eukaryota, synonyms, a real disagreement, one
untranslated call) are pinned by tests on a hand-built taxdump.

**One bug the public set could not see, caught by the existing suite:** without a taxdump
the assignment rows carried spine keys the file had no columns for. Fixed: the columns are
added only with a spine.

**Still in #21:** the acceptance check (faneca SILVA+PR2+GenBank: only the 4 host OTUs left
in the conflict report) needs that run's NCBI results; Entrez remains the lineage source
for NCBI hits (the plan keeps it as the alternative; moving the NCBI lineage to the local
taxdump is a follow-up). The consensus itself moves to the spine in task 1.1.

## 2026-12-18 — Plan task 1.7, part 1: a detections table with thresholds, beside an untouched abundance table

`databases/<set>/metrics/detections.csv` lists every feature x sample with reads: reads,
sample total, relative abundance, deepest consensus rank and taxon, whether it counts as a
detection and, if not, why. Thresholds: `detection_min_reads` (default 3) and
`detection_min_relative_abundance` (default 0, off), in Setup and in the run record. The
abundance table is never altered (tested byte for byte).

**Why these defaults.** 3 reads removes the 1-2 read detections, 58 of the 167 parasite
detections in the 141 survey samples. The relative floor stays off: the thesis positive
control detected the nematode spiked at 0.01% with 8 reads of about 100,000, and a 0.01%
floor would remove exactly that true detection. Whether 3 reads removes *Neogobius* and
*Hypostomus* from the Guadiana (the plan's acceptance check) needs the full runs on the server.

**Public set.** OTU4, the single merged digenean read, is listed with 1 read and "fewer than 3
reads"; every other feature is a detection. detections.csv joins the taxonomy golden contract
(new files only; nothing else changed in the re-freeze).

**Still in #25:** sample types beyond `is_control` (they come with the sample sheet, 5.2),
replacing the Fisher test with decontam's prevalence method (needs `bioconductor-decontam` in
the locked environment, a lock change of its own), LULU and the expected-taxa list (optional).

## 2026-12-18 — Plan task 1.2: a SINTAX name needs an alignment behind it

**Why.** SINTAX's confidence is the share of k-mer bootstraps that predict the same taxon:
stability, not closeness. In the thesis the 5%-divergent copy of *H. reliquens* got the
species name at 0.86 to 1.00, and 7 of the 11 species names of the 141 survey samples sat
under 97% identity; that identity was measured outside the platform.

**What.** After each SINTAX source (SILVA, PR2, a SINTAX user reference) the features are
aligned globally against the same reduced reference (`vsearch --usearch_global`, id 0.70,
up to 100 accepted hits, both strands, one thread). A call keeps a rank only if the best
identity to reference sequences OF THAT TAXON reaches the floor: species 97, genus 95,
family 90, the values the reliability grid already uses. Below it the call moves up to the
deepest rank that passes; a failed rank takes the deeper ones with it; ranks above family
are not touched. When SILVA has no rank file (species but no genus) and the species fails,
the genus of the binomial remains if it passes. The bootstrap shown becomes the one SINTAX
gave the rank that remains. Every decision is in `<source>_identity.tsv` (called taxon and
best identity per rank, kept rank, decision) and the floors are in the run record
(`parameters.vsearch.identity_floor`). Setup: the hidden, unread "Species threshold" field is
now live and visible, with genus and family next to it. A failed search is logged and leaves
the calls unchecked, never silently "kept".

**Public set, measured.** OTU1/ASV1 (host) and OTU2/ASV3 (nematode): 100% to the called
species, kept. The divergent copy (OTU3/ASV2): PR2 called the genus at 95.0% identity, kept
at genus, as the plan requires; the mini reference never gave it the species name, so the
thesis over-classification itself is pinned by a unit test (95.2% -> genus) and by a real
VSEARCH test on a 5%-divergent sequence (95.0%). OTU4, the single merged digenean read that
PR2 named *Gadus morhua* at 0.95: no *Gadus* sequence above 70% identity, so the name goes and
the consensus is `Platyhelminthes;Trematoda;Azygiida`, the fish removed from under the
flatworm. Re-freeze diff: OTU4 only (consensus, hits, summary, assignments, tax table,
genus/species tables, resolution: species 3 -> 2 features, 3504 -> 3503 reads, order 0 -> 1).
No ASV changed.

**Not done in this PR, still in #20:** the per-marker calibration of the floors (leave one
species out on SILVA cut to V4 and BOLD cut to the Leray fragment, report in
docs/validation/), and the check on the 141 samples that none of the 7 sub-97% species names
survives, which needs the server data.

## 2026-12-18 — Plan task 1.4: species names cleaned before they reach a reference; the rank file is warned about

**What changed.** The SILVA conversion now (a) removes the common name SILVA appends to an
organism ("Gadus morhua (Atlantic cod)" -> "Gadus morhua"; 7,138 of the 510,495 NR99 records
carry one), and (b) drops the species rank of an environmental name and keeps the lineage
above it (298,703 NR99 records are named that way). PR2 and SINTAX-format user references
follow the same rule (the user's file is never touched: the run classifies against a
cleaned copy in its own folder). `SINTAX_FORMAT_VERSION` v4 -> v5, so every cached reference
is rebuilt. The Setup preflight warns when SILVA is selected without its rank file, or with
`DB_SILVA_RANKS_PATH` pointing to a missing file. The placeholder word list now has one
definition (core.utils), which databases.ncbi_lineage re-exports.

**FR874430, measured.** It is the only teleost record in SILVA 138.2 NR99 with an
environmental name ("uncultured marine picoeukaryote", lineage down to Teleostei), the record
the thesis blames for the host at the domain. Added to the public minimal reference by
accession. After the change it enters the reduced SINTAX reference as
`d:Eukaryota,p:Vertebrata,c:Actinopterygii`, no species. **What I could NOT show here:** the
thesis failure itself. The synthetic host is a verbatim *G. morhua* amplicon, and with or
without the rank file, with or without FR874430, it is called *G. morhua* at confidence 1.00;
the record never competes. The plan's acceptance check, the host OTU of the 141 samples below
the domain, needs those data on the server.

**Public golden re-frozen, one commit of its own, every changed line reviewed:** the host
species loses "_(Atlantic_cod)" in consensus, hits, summary, source assignments, the phyloseq
tax table, the species table and the MAFFT header map; the species table merges the host row
with OTU4's (now both "Gadus_morhua", 1,467 + 1 reads); BIOM checksums follow. source_status
says 215 of 333 SILVA sequences after the primer cut instead of 216 of 332: FR874430 is now
taken by accession, so it no longer uses a slot of the seeded Teleostei sample, which shifted
which 40 relatives were drawn. No count, OTU or ASV changed.

**Evidence for task 1.1, from the same diff:** OTU4, the single merged digenean read, has the
consensus lineage `Platyhelminthes;Trematoda;Azygiida;;Gadus;Gadus_morhua`: a fish genus and
species under a flatworm class, the incoherent LCA the plan describes (genus and species
copied from one source, the ranks above from another).

## 2026-12-18 — Plan task 0.4: a public test set, and a regression that re-runs the pipeline. It found a MAFFT non-determinism on its first day.

**The set (tests/data/public, 1.7 MB, rebuilt by `scripts/build_test_data.py`).**
- COI: SRR35620923 and SRR35620912 (Guadiana, MiCOI, April 2022, downstream and middle;
  BioProject PRJNA1334324), 2,000 pairs each, same reads in R1 and R2, seeded.
- 18S: synthetic pairs by the method of the thesis positive control, on public material only.
  Amplicons cut from SILVA 138.2 NR99 between the TAReuk binding sites: *Gadus morhua*
  (host, 376 bp insert), *H. reliquens* U94376 (380), a 5%-divergent copy of it, *D. varicus*
  AJ287511 (452) and *B. scorpii* AJ228776 (520): the same lengths as in the thesis.
  Qualities copied from the public COI reads, errors drawn from them, 2 x 256 bp.
  SYN18S_SPIKED = 1,600 host + 200 of each of the four; SYN18S_BLANK = 2,000 host.
- **Deviation from the thesis material, and why:** the Guadiana reads carry no inline tag, and
  without one the digenean fragment (490 bp) overlaps by 22 bp and MERGED (146 reads in its
  OTU). The thesis reads had a tag, which is what kept the overlap under PEAR's 10 bp. Each
  synthetic sample now has one fixed 8 bp tag per strand (fragment 506 bp, 6 bp overlap), and
  the run reproduces Table 16/17: nematode at species (SINTAX 0.84), divergent copy in its own
  OTU, the digenean down to ONE merged read (named *Gadus morhua*, confidence 0.95, which is
  its own finding) and the cestode at zero.
- References: SILVA records of the four genera plus up to 40 of each parent level (332
  records), the SILVA rank file reduced to those lineages, and the 15 PR2 records of the four
  genera. SILVA is CC BY 4.0 (release 138 on), PR2 is MIT; both checked at the source and
  recorded in MANIFEST.json. **No COI reference yet:** BOLD's data packages state no licence
  that I could find, so no BOLD excerpt is redistributed until that is confirmed; the COI
  runs stop before Databases.

**The regression.** `scripts/refreeze.py` runs three datasets from the raw reads
(18s_otu: all five stages, hybrid tree; 18s_asv: DADA2 to Databases; coi_otu: to Phylo with
FastTree only, since RAxML-NG on its 252 OTUs took five minutes) and freezes them as
`golden/public_*`. `tests/test_public_regression.py` re-runs them and requires every
contracted table byte-identical, treats a stage that is not frozen as a failure (golden.py
`check` reports SKIP and exits 0 for that, the looks-alive shape), and checks that every
input in the manifest is in the repository. About one minute in total.

**What it found at once: MAFFT is not deterministic with threads.** Same input, three runs,
two different alignments of the 252 COI OTUs (and trees). The strategy `--auto` picks for that
size is FFT-NS-i, and the MAFFT manual says the multithreaded iterative refinement can differ
between runs and prescribes `--threadit 0`. Added to both MAFFT calls; then five consecutive
runs of the whole regression gave identical bytes. The claim in golden.py that MAFFT is
deterministic held only for small inputs.

**Two more findings, left for Phase 1 with their evidence:** SILVA's common names leak into
the consensus species (`Gadus_morhua_(Atlantic_cod)`), and SILVA carries records of other
organisms labelled with the fish name (an *Actinomyces* "Gadus morhua").

**Tests that skipped for lack of local runs now run.** The restore and ASV tests that read
runs/_real or runs/_fixture_asv, the results-summary anchor on golden/real and the Downloads
test on runs/_fixture now use the public runs (`conftest.public_run`, generated once per
session) and the public golden. They are marked `tools`: the tools job runs them, the unit job
deselects them. Unit job: 16 skips down to 2. Those two (`test_taxonomy_summary`) are not a
data problem: the builder they replay no longer receives the abundance columns added in Task
4c, which is what their "pending re-freeze" note says; they need a rewrite, not data.

## 2026-12-18 — Plan task 0.5: seeds, the full Aitchison distance, the tool locale, and what the run record was missing

Six small fixes from the post-thesis plan, one commit each, each with a test seen failing
on the old code first.

- **DADA2 seed.** `set.seed()` immediately before every `learnErrors(randomize = TRUE)`,
  from `dada2_params["seed"]` (default 42, the RAxML-NG value), passed as the script's 12th
  argument and recorded with the other DADA2 parameters.
- **PERMANOVA on the full Aitchison distance.** Measured before changing: the Aitchison
  PERMANOVA and the distance download were both rebuilt from the two plotted components.
  On a 12-feature fixture where PC1+PC2 hold under 95% of the variance, pseudo-F and the
  exported distances differed from the full CLR distance. `ordinate()` now carries the
  full distance matrix; a result without one is not tested on its coordinates. Both
  PERMANOVAs are seeded (42) and report the seed.
- **Tool locale.** There is no central executor (subprocess calls are spread over the stage
  runners), so the locale is pinned where all of them meet: `core.config` sets `LC_ALL`,
  `LC_NUMERIC` and `LANG` to `C.UTF-8` on import, and every child inherits it. `C.UTF-8`
  rather than the plan's `C`, so that accented file names still decode; numbers, dates and
  collation are those of C. The Trimmomatic parser keeps accepting both separators.
- **FastTree version.** Its banner says "FastTree Version 2.2.0" (capital V) and the
  pattern was case-sensitive: every run recorded "unresolved". Now read from `-expert`,
  case-insensitively; checked against the bioconda 2.2.0 binary of conda-lock.yml.
- **Uncommitted code.** `git_tree_state()` records clean / modified (count and first 20
  paths) / unknown (no git, as in the image) in progress.json and PROVENANCE.txt.
- **Database state.** Each NCBI search writes `ncbi_search.json`. The URL API XML has no
  release date, so it records what it does carry (database, BLAST version, sequences and
  letters searched) plus the time of the search; a local database records
  `blastdbcmd -info`, which has the date. A local BOLD named after a BOLD snapshot
  (`BOLD_Public.DD-Mon-YYYY`) carries the snapshot name next to its sha256.
- **The `_01`/`_02` question: confirmed, fixed.** `parse_sample_names` numbered the groups
  in upload order with one counter; uploading F before B swapped the ids. Now numbered by
  the alphabetical order of the files. Stored runs keep their ids.

**Not yet verified:** the plan's acceptance criterion for 0.5, two ASV runs of the full
MiCOI assay in the same image giving tables with the same MD5, needs the server and the
data; it is the first check to run on the next session there. No OTU sequence or count
changes. What can change: ASV read counts (at the 0.5% level the thesis measured, once, as
the unseeded model is replaced by the seeded one), the Aitchison PERMANOVA and distance
download (they now use the full distance), and sample ids of files uploaded in
non-alphabetical order.

## 2026-08-03 — PT→EN across the code: the (B) class I feared does not exist here, and the two real ones were atomic. Two golden-bound strings enter the existing re-freeze.

The fear going in was the identifier-shaped string: `if status == "concluído"`, a pandas
column named `fonte`, a dict keyed in Portuguese. Translating one of those breaks logic in
SILENCE, and `golden.py check` would not catch it (it diffs frozen files, never re-runs).
So the work started as a measurement, not an edit: every non-ASCII and Portuguese string
literal classified as **(A) visible to a user** or **(B) consumed as an identifier**, with
the (B) list reported before anything was touched.

**Measured, and the answer moved the risk down.** The codebase had already separated key
from label everywhere: **zero Portuguese dict keys**, **zero Portuguese CSV/TSV column
headers** (checked header-by-header across every frozen golden file and every `*_COLUMNS`
constant), and every status/enum value already English — `ok`, `no_hits`, `failed`,
`skipped`, `not_applicable`, `success`, `partial`, `running`, `pending`. `STATUS_LABELS`
and `STATUS_SUFFIX` are display maps keyed by those English values. Dropdown `label`s were
Portuguese and their `value`s English, and every comparison is on the value. The `if status
== "concluído"` shape does not occur once.

**Exactly two real (B)s, both atomic**, and both translated for that reason rather than
deferred by the general rule:

- The **Downloads table** (`callbacks_results_summary`): four column ids (`artefacto`,
  `ficheiro`, `tamanho`, `estado`), the cell value `"disponível"`, and a DataTable
  `filter_query` comparing one against the other. Producer and consumer sit 20 lines apart
  in one function with no persistence — and `.capitalize()` makes those ids the VISIBLE
  headers, so leaving them was leaving Portuguese on the delivery page.
- The `"Não classificado"` sentinel, assigned and compared three lines later, two
  occurrences project-wide.

**The two golden-bound strings, and why translating them costs almost nothing.** The
`detail` column of `source_status.csv` is the only Portuguese in the entire golden (three
datasets). Verified before touching it that **no code reads it** — `verify.py` reads only
`source` and `status` ([verify.py](scripts/verify.py) check (e)), `_sintax_ran` decides on
`status`, and the UI renders `detail` as text. So this is (A) prose living inside a frozen
file, not a (B). Same for the `sintax_status` cell values (`no SINTAX assignment`, `SINTAX
not run — see source_status.csv`), which post-date the freeze and enter at the re-baseline.
Both are **added to the existing re-freeze obligation** rather than creating a new one: that
golden has been known-stale since Task 4a and its re-freeze is already scheduled on the RAM
machine, so this is one more line on a debt already being paid, not new debt. Recorded in
[[parafish-golden-refreeze-obligation]] next to `taxonomy_hits`/`taxonomy_summary`.

**Seven batches, suite + `golden.py check all` after each with `__pycache__` cleared.** The
replacement tool refused to write a batch unless every literal matched exactly once (or an
explicitly declared count) — it stopped two batches dead on an ambiguous string rather than
half-applying them, which is the failure mode that would have made a red hard to attribute.
Twenty-two test assertions moved from Portuguese to English text: every one of them a
substring check on a message this work deliberately rewrote, none an assertion weakened. One
message was re-worded rather than the assertion changed — `"0 OTUs"` had to stay contiguous,
because that assertion is about the count, not the phrasing.

**The anti-regression test found what seven greps had not.** `tests/test_ui_language.py`
walks string CONSTANTS via the AST (so a Portuguese comment or docstring — which no user
ever sees — does not fail the suite, and a Portuguese label cannot hide behind one) and
matched 11 further strings my keyword greps had missed, including `'Nº amostras'` and
`'Escolhe um stage...'`. It also produced two FALSE positives, both now documented in the
test and deliberately excluded from the word list: `com` (matches every `github.com` URL)
and `define` — an English imperative, as in "Define TRIMMOMATIC_JAR_PATH in the
environment". A detector that cries wolf gets its assertion weakened by the next person.

**Both new tests seen red for the right reason.** The language test against the stashed
pre-translation tree: 30 097 characters of offenders. The wiring test does NOT assert
English — it asserts the three ends agree — so it passed on the old Portuguese code, as it
should. It was proven instead by mutation: rename the column id to `state` and leave the
`filter_query` reading `{status}`, and it fails naming both sides. That half-rename is the
real risk B1 carried, and it renders perfectly while greying out nothing — looks-alive,
does-nothing, the shape this project keeps meeting. 581 pass, 2 skipped; golden green on all
three datasets throughout.

## 2026-07-30 — PROVENANCE.txt: the measurement dissolved the old task and found the real one — the supervisor's ZIP shipped results without the recipe.

The item was "docs promise a PROVENANCE.txt, no run emits it." Measured before building, and
BOTH halves were stale: the README no longer promises one (the overview that did was cleaned
up), and the machine-readable recipe now lives in progress.json (`_run_provenance`: db_sources,
markers, min_unique_size, primers, branch, ncbi_mode — written at init, tested). So there was
no lie to fix and no content to collect. The fourth "known item" to change shape when measured.

**But the measurement found the real gap.** `build_run_zip` — the per-run ZIP a supervisor
downloads — bundles outputs and metric tables and NOT the recipe. Neither progress.json nor
the run_config reaches it (its signature never even received the config). A supervisor opening
the ZIP had the tables without which sources, marker, or parameters produced them. Same
principle as sintax_status: the explanation has to travel with the deliverable, not stay in
the app (where a full reproducibility block was already rendered, for the screen only).

**Rendered, not re-collected.** `render_provenance` renders the run_config block progress.json
already carries — a legible view of the single source, so it can never drift from it — into a
person-readable `PROVENANCE.txt` written into the ZIP. "Fontes: SILVA, PR2, NCBI · Marcador:
COI", not a JSON dump (the machine-readable copy already exists; a re-dump would add nothing).
Sourced from the persisted block, not the session store, so it survives a restored session; a
run made before provenance was recorded degrades to an honest "receita não registada" note
rather than a blank.

**Versions, honestly.** Reproducibility is which VSEARCH/BLAST, not only which parameters. A
version resolver already existed inline in the Results block; extracted to `_resolve_tool_versions`
(one resolver, so screen and ZIP can never disagree) and fed to the render. Resolved from the
pipeline's CONFIGURED binaries, not $PATH. When none resolve, the file declares the gap
("lacuna conhecida") instead of looking complete — a supervisor must not read parameters
without versions as the whole recipe.

Five tests: the recipe axes are human-readable (not JSON), missing versions/recipe are
declared, and the file enters the ZIP CARRYING the axes — seen to fail against the pre-fix ZIP
(`PROVENANCE.txt` absent, red for the right reason). 576 pass. No golden (progress.json and the
ZIP are not frozen layers). With this, the small items measurable here are closed; what remains
is all RAM-machine: the multi-source run, the golden re-freeze, and the ASV-data proofs.

## 2026-07-30 — The Analysis "Consensus" card was another looks-alive-does-nothing, found by measuring a side observation instead of filing it.

While measuring whether `_update_analysis_stats` was open (it was closed — the store is
faithfully repopulated on restore, the `update_qc_stats` shape again), a side observation
surfaced: the "Consensus" stat card read `outputs.taxonomy` from the **analysis** store.
The instinct is to note it and move on. Measured instead — and it was a crossed wire.

The card has an explicit `if consensus exists: "ready"` branch — positive intent to light
up. But the consensus is a **Databases**-stage output; the three store writers keep the
analysis and databases stores separate, and the analysis record's `taxonomy.consensus` is
always None. So the `"ready"` branch was **structurally unreachable**: the card could only
ever show "runs in Databases stage", even with a consensus sitting on disk. Looks-alive,
does-nothing — the seventh-plus instance in this project.

**The trap inside the fix.** Wiring it to the databases store is not enough: the db record
has TWO shapes, and the flat top-level `taxonomy.files` does **not** carry the consensus at
all (measured: its files are the sintax/blast/status logs) — only `taxonomy_by_set[set]`
does. A naive read of one shape would light for OTU and stay dead for feature sets — trading
an unreachable branch for a half-reachable one, which is worse because it looks like it
works. Fixed by reusing the canonical `_find_consensus_csv` (per-set → disk → flat), across
both feature sets. Seen to fail against the old read for the exact reason (consensus on disk
+ db_record repopulated, card still "—"); the flat-shape path is covered too. 571 pass.

Filed here because the lesson is the method, not the card: this defect did not jump out —
it was found because a side observation during a measurement was measured rather than
shelved. The next one may not be visible at all.

## 2026-07-30 — Task 4f: the empty SINTAX columns explain themselves, at the table the reader opens — both surfaces.

The summary's `sintax_source`/`sintax_taxon`/`sintax_confidence` columns are empty for
every feature in any run where no SINTAX source contributed — a COI/BOLD-only run, or one
where SILVA/PR2 were killed out-of-memory. Empty columns with no explanation read as a
broken tool. The columns were already always present (fixed `SUMMARY_COLUMNS`); the missing
piece was the *why*, reachable where the reader actually looks.

**Measured before deciding where the explanation lives.** Two surfaces: the in-app rendered
table (`_render_feature_summary`) and the downloaded CSV (`_download_summary`, a raw
`send_file` the supervisor opens in Excel). A `_source_status_panel` already existed — but
in a *different* section (`_render_db_visuals`), which the reader of the summary never
connects to the empty columns. Of the three placements the user named, the README was ruled
out (a separate file nobody associates); of the other two, a CSV header comment was
disqualified by measurement — PARAFISH re-reads its own summary with `pd.read_csv` and has
byte-exact golden proofs, so a comment line would corrupt the round-trip. That left a
status column (travels with the CSV, parses cleanly, survives the read-back) and an in-app
caption (seen by whoever prepares and sends the file). The user chose BOTH — the two
surfaces have two different readers.

**CSV, for the supervisor:** a trailing `sintax_status` column, per feature — `ok` when the
feature has a k-mer call, `sem atribuição SINTAX` when SINTAX ran but this feature got none,
and `SINTAX não corrido — ver source_status.csv` when no SINTAX source ran at all. The
verdict is read from the *reconciled* `source_status` — the one place that already
distinguishes a crashed source from one that found nothing (a `failed`/`skipped`/
`not_applicable` source did NOT run; only `ok`/`no_hits` count). Never recomputed from a
proxy. **In-app, for whoever sends it:** when the whole SINTAX column is empty, a caption
plus the `source_status` panel now render inline at the summary table — the "why" and the
deliverable on one screen, not a panel two sections away.

Five tests pin the contract (all seen to fail against the stashed old builder, cache
cleared): the column is last and always present, the three verdicts, and that `_sintax_ran`
reads the status report rather than guessing. 566 pass, 5 skipped. Golden: the summary gains
a column in all three datasets — added to the one Task-4 re-baseline, not re-frozen mid-task;
the UI half needs no golden.

## 2026-07-30 — Task 4b+4d+4e: the deliverables identify features by `feature_id`, show identity/coverage to 2 decimals, and spell the class rank `class` — and the measurement corrected the task.

Three cosmetic-sounding corrections to the taxonomy deliverables, in one pass: rename the
id column `ASV_ID` → `feature_id` (4b), round `identity`/`coverage` to 2 decimals (4d), and
spell the class rank `class` instead of the Python-safe internal key `class_` (4e).

**The measurement refuted my own end-of-4c note ("same files, low risk").** `ASV_ID` is
not a taxonomy-local column — it is the feature identifier across the WHOLE pipeline:
the abundance matrix (`--otutabout` / the DADA2 R writer), the phylo mapping
`reversed_asvs.csv`, the five taxonomy tables, and ~15 hand-written test fixtures. And
**no reader's fallback chain contained `feature_id`** — so a writer-only rename would have
broken every downstream reader in silence. That is exactly the `class_`-vs-`class` class of
bug the user named, but spread across 20 files instead of 2. So this was a scope decision,
not a mechanical edit, and it went to the user.

**Scope A (chosen): the taxonomy deliverables only.** The five tables key on `feature_id`;
every reader OF those files learned `feature_id` while keeping `ASV_ID` as a fallback, so a
run stored before the rename still loads. The abundance matrix, the DADA2 R output and the
phylo mapping KEEP `ASV_ID` — they are not taxonomy deliverables, and the internal join is
by feature-id VALUE (unchanged "OTU1"…), never by column name, so nothing downstream breaks.
Scope B (rename the identifier pipeline-wide, including the R script) was measured and
declined: larger blast radius, no user-facing gain, since the internal key name is invisible.

**4e is a value transform, not a header rename.** `class_` never was a header — it leaks
into cells via `deepest_rank`, which returns the internal `TAXONOMY_LEVELS` key. A
`_display_rank` helper maps it to `class` at the point it reaches the `rank`
(source_assignments, hits) and `conflict_levels` (conflict_report) cells; the lookup key
stays `class_`, so the taxon still resolves. **4d** rounds through a `_round2` helper that
passes empty/non-numeric cells straight through — a SINTAX record with no identity keeps an
empty cell, never `0.00`.

**Discipline.** Five new tests pin the three contracts; four were seen to FAIL against the
stashed old builder (cache cleared), the fifth is a regression guard on the empty-cell path
(passes on both by design, and says so). The existing assertions that read the builder
output by `ASV_ID`, or asserted a raw-decimal identity, were updated to track the rename and
the rounding — an assertion following a deliberate contract change, not a weakening; the
input FIXTURES written with `ASV_ID` were left as-is, and now double as a backward-compat
proof that the tolerant readers still accept an old run. 561 pass, 5 skipped.

**Golden: accumulates into the same one re-baseline, NOT re-frozen mid-Task-4.** 4b+4d+4e
changes all five deliverables in all three datasets. The frozen files, made by old code,
still carry `ASV_ID` + raw decimals + `class_`; `golden.py check` stays green-and-stale
because it diffs stored-run vs frozen (both old) and never re-runs the pipeline. The
obligation now lists 4b+4d+4e, and its FIRST line is the re-enable-first rule: the
re-baseline is not done until the two suspended `SummaryGoldenTests` are un-skipped and
passing — a re-frozen golden with tests still suspended is the debt the note exists to stop.

## 2026-07-24 — Task 4c: the taxonomy tables carry read counts and order by them, from the ONE abundance source, with hits kept grouped.

The supervisors asked for "the best OTUs"; the deliverable had no read counts, so there
was no way to rank them or see which mattered. Both taxonomy tables now carry `reads` and
`sample_pct` and are ordered by descending abundance.

**Two things confirmed before touching anything, per instruction.**

*The single source.* Abundance is read from `otu_matrix.csv` — the `--usearch_global
--otutabout` mapping table that DEVLOG 'Single source of abundance truth' (2026-07-16)
established as canonical and that every other abundance-derived table already uses.
`_feature_abundances` reads it through the same `_load_matrix` loader; nothing is
recounted. Ordering the deliverable therefore introduces no second accounting — the exact
Phase-2 failure this guards against. Verified on the real matrix: OTU1 154 152 reads
(99.95%), the tail 2–12 reads each, grand total 154 223.

*The grouping.* `taxonomy_hits` is 1064 rows over 9 features (OTU1 alone has 151 ranked
hits). "Order by abundance" is by FEATURE, each feature's hits kept contiguous and their
`hit_rank` order intact — sorting the 1064 rows loose by abundance would shatter the
grouping that makes the table readable. Measured and pinned by a test
(`test_hit_rank_order_is_preserved_within_a_feature`).

`reads` and `sample_pct` sit right after `feature_type` in both tables; `sample_pct` is
rounded to two decimals at birth (a new column written clean, not left raw for 4d). Both
builders take the abundance dict as an optional arg (default empty → unordered, blank
cells, no crash), so the existing callers and tests keep working. Read once in
`run_taxonomy_pipeline` and shared, so hits and summary cannot disagree on which OTU is
biggest. Seven unit tests, seen to fail on old code (cache cleared first).

**Golden, per the accumulation strategy (user, 2026-07-24): NOT re-frozen mid-Task-4.**
4c changes `taxonomy_hits` AND `taxonomy_summary` in ALL THREE datasets (unlike 4a,
`fixture_asv` IS affected here — new columns + reordering, even though its ASV run has no
alignment rows). The whole of Task 4 accumulates into one re-baseline. Consequence: two
in-suite byte-exact golden proofs (`SummaryGoldenTests`) now fail, because they assert the
builder reproduces the PRE-4c frozen `fixture_asv` summary. Suspended with `@unittest.skip`
tied to the obligation — NOT weakened: the byte-exact contract returns intact once the
golden is regenerated, and re-enabling them (plus feeding the helper the ASV abundance
matrix so it reproduces the abundance-ordered summary) is part of the re-freeze. Added to
[[parafish-golden-refreeze-obligation]].

## 2026-07-24 — Task 4a: confidence stops carrying the bitscore. Fix + unit-proven; golden for two files is KNOWN-STALE pending the real run (documented, not silent).

`taxonomy_hits.csv` reported the BLAST bitscore in its `confidence` column — an alignment
score in the hundreds sitting under a header a reader takes for a [0,1] probability. A
reviewer reads 616 as strong confidence. Measured: 1046/1046 NCBI rows in the real golden,
649/649 in the fixture, `confidence == bitscore` exactly.

**Scope measured before touching anything, both files, per instruction.** The bug was in
`taxonomy_hits` ONLY — `taxonomy_summary` was already fixed in an earlier session and has no
`confidence` column at all: it carries `align_identity` and `sintax_confidence` as SEPARATE
columns, the same discriminator applied there. So this was the one place the cross-metric
contamination survived.

**Root cause, one line:** `_normalize_source_row` filled `confidence` with
`_first_nonempty(row, "confidence", "SINTAX_bootstrap", "bootstrap", "bitscore")`. The
`bitscore` fallback is the contamination — a SINTAX row has a real confidence/bootstrap,
an alignment row has neither, so it grabbed the bitscore. Removed the fallback: an
alignment source now leaves `confidence` empty (the discriminator: alignment sources do not
have a confidence; do not fill the cell with another metric), while SINTAX keeps its
bootstrap. The bitscore is untouched in its OWN column.

**Proof.** `tests/test_taxonomy_summary.py::ConfidenceIsNotBitscoreTests` — alignment row →
empty, SINTAX row → preserved, and end-to-end through `_build_hits_rows` the bitscore still
appears in the bitscore column while confidence is empty. Seen to fail on the old code with
`'717' != ''` (cache cleared first, per [[parafish-mutation-testing-pycache]]).

**KNOWN-STALE golden, and why it cannot be closed here.** The fix changes two frozen
deliverables — `taxonomy_hits.csv` and `source_assignments.csv` — in **fixture (649+4 rows)
and real (1046+9)**; `fixture_asv` is unaffected (its ASV run was SINTAX-only, zero
alignment rows). Re-freezing them means regenerating them, which means re-running the
databases stage, which re-runs NCBI BLAST — unreachable from this box, and `blast` local is
None. So `golden.py check` stays GREEN on these two files while the code no longer produces
them: the exact green-and-stale trap the golden-limitation entry named. It is recorded here
and in memory instead of left silent. **The obligation: re-freeze `taxonomy_hits` and
`source_assignments` for fixture and real on the new machine, as part of the multi-source
real run that regenerates everything anyway** (see [[parafish-multisource-consensus-unproven]]).
Until then, a green golden on those two files means nothing — the unit test is the guarantee.

Decision to commit now rather than defer 4a whole: the fix is correct and unit-proven, the
re-freeze was always tied to the real run, and a documented known-stale is honest where a
silent one is not. (User call, 2026-07-24.)

## 2026-07-24 — DIAGNOSTIC SESSION (no code changed): the mutation sweep, the three-axis status metric, and the multi-source consensus that has never actually run.

No code was written this session. It was a measurement of where the platform stands, and
the measurement moved the map — downward, as this project keeps finding when it finally
looks.

**The mutation sweep. Five scientific parameters, each changed, the full suite re-run,
restored. The question was not "does a test fail" but WHICH test, because not every red
protects the value.**

| Parameter | Value | One-source mutation | COORDINATED (all sources) | Pinned? |
|---|---|---|---|---|
| clustering identity `id` | 0.97 | **GREEN** | GREEN | **NO** |
| `sintax_cutoff` | 0.8 | red (divergence guard only) | **GREEN** | **NO** |
| PEAR `min_overlap` | 10 | red (divergence guard only) | **GREEN** | **NO** |
| `minlen` | 50 | red (divergence + value) | RED | yes |
| `MIN_UNIQUE_SIZE` | 1 | red (divergence + value + behaviour) | RED | yes |

The clustering identity 0.97 is the least protected of all, worse than
`MIN_REFERENCE_LENGTH` ever was: **three** literal sources (`models.py:138`,
`vsearch_runner.py:294` and `:440`), a Setup control that is a *Slider* and so escapes
even the single-source divergence guard (which only scans `dcc.Input`), and zero tests on
the value. Changed 0.97 → 0.90 and the suite stayed 543-green. This is the parameter the
entire feature count rests on — whether two OTUs collapse — and it is unpinned three times
over.

The `sintax_cutoff` and `min_overlap` reds are weaker than they look: they come ONLY from
the divergence guard, which catches the two sources drifting apart, not a wrong value.
Proven — changed `sintax_cutoff` in BOTH the page and `models.py` together (how a user
actually edits a default) and it went fully green. Only `minlen` and `min_unique_size`
are genuinely value-pinned, and both were touched THIS week, which is why they have value
tests. The rule confirms itself: the pinned parameters are the ones we edited; the ones
untouched for months are the exposed ones.

**Why this is the gravest incarnation of the pattern.** The Methods section of the paper
will state these numbers as the basis of reproducibility. Today, anyone — me, the user, a
supervisor — can change the clustering threshold or the singleton floor and the suite goes
green, so the Methods would silently cease to describe what the code does with nothing to
announce the divergence. Same shape as `verify.py` check (f) (coherence is not
correctness) and `golden.py check` (a faithful diff of two stale files); this is the third
instrument, and it sits under the paper's central claim.

**DECIDED — next session, before Task 4a: the five pins.** One test per parameter fixing
the literal value, each seen to fail by mutating the value, exactly as `MIN_REFERENCE_LENGTH`
now is. Start with 0.97. A day's work, and it closes the gap the paper's reproducibility
rests on. Then resume 4a → 4c → (4b+4d+4e).

**Inventory, measured against the code, in three categories that do NOT coincide.**

*Code correction (known bugs to close):* Task 4 confirmed fully intact — `confidence ==
bitscore` in 1046/1064 rows of the real golden, column still `ASV_ID` with no
`feature_id`, no abundance column. The five (really three) unpinned parameters. The
`_param_label` tooltip sweep. All *ready now*. `min_overlap` 10→50 is blocked (golden
re-freeze + `_real` needs RAM + user decision). `_infer_marker_from_name` without a UI
control is a user decision.

*Unproven (code written, not exercised on real data):* the ASV **phylo** branch (golden
covers analysis/taxonomy/export, not phylo; `fixture_asv` has 3 tips, phylo needs ≥4); the
ASV ordination/map (same ≥4 blocker); BOLD's positive path (test exists but is SKIPPED
here — duckdb absent); Q2 host attribution (needs a run that finishes Databases — RAM);
**and the multi-source consensus, which has its own entry below.**

*Out of code:* the push is NOT done — 10 commits sit ahead of `origin/main`; clean-clone
reproducibility (README is ~1 setup line); the golden `--rerun` mode; the paper. Two
corrections to the remembered state, measured: `update_qc_stats` is implemented and wired
(`callbacks_qc.py:243`), not open; and the push is outstanding, not done.

**The three axes, honestly, each with the caveat that it dropped today:**
- **Correctness** (known bugs closed): **~70%.** Was ~80% this morning; the sweep opened
  three holes. Task 4 (six items) is entirely open.
- **Coverage** (all code exercised on real data): **~50%.** The weakest axis and the most
  hardware-blocked. This is where the real work hides.
- **Product** (docs, clean-clone reproducibility, validation for others): **~30%.** Mostly
  *ready to start* rather than blocked — it just has not been begun.

## 2026-07-24 — PAPER-CRITICAL, and stated plainly: the multi-source consensus SILVA+PR2+NCBI has NEVER run with enough RAM. Not "a branch to exercise" — the feature the paper presents as its novelty.

Confirmed explicitly, because it is easy to file this next to the other unproven branches
and it does not belong there. Everything that has run the multi-source taxonomy consensus
has run it on **fixtures** or on **single-source** configurations. The path where SILVA,
PR2 and NCBI are all live at once, their assignments reconciled into one consensus per
feature, has never executed on real data at full depth — it is what the OOM killer has
been terminating on the 2.8 GB box all along.

That path is the central contribution of section 2.6 of the paper. Its first real
execution will be on the new machine, and **there is no possible submission before that
run exists and the user has looked at its output.** Not because a test is red — because
the thing being written about has not yet happened. This is the single item that most
separates "the code is written" from "the platform does what the paper claims", and it is
gated purely on hardware with sufficient RAM.

## 2026-07-24 — RULE: changing a test's FIXTURE is not changing its ASSERTION. And a floor with no boundary test has no proven value.

**The rule, because the question will come up again.** Task 3 added sequence validation
to the custom-DB upload, and three existing `DetectKindTests` broke: they used a 4 bp
`ACGT` body as a placeholder while `detect_fasta_kind` read only headers. The bodies were
grown to 80 bp and the tests passed again — which is the shape of the worst habit in
testing, so it needs to be told apart from it explicitly.

> **If the ASSERTION changed, suspect it. If only the INPUT changed and the assertion
> still demands the same thing, it was the fixture that was wrong.**

Here the assertions (`kind == "blast"`, `kind == "sintax"`) are untouched. What changed is
that the input became something a user could actually upload: a 4 bp subject can never
produce a blastn hit — the word size is 11, and megablast's is 28 — so the fixture was
exercising a scenario that cannot occur. It passed only because no validation existed;
once validation existed, 4 bp stopped being valid input at all. Weakening an assertion
lets the bug through; correcting an impossible fixture does not.

**And the reverse, which the review caught and I had not done.** The new floor
(`MIN_REFERENCE_LENGTH = 50`) had exactly one test, using an 8 bp sequence. The constant
could have been 10 or 100 and it would still have passed: **the floor had no proven
value, and the `<` versus `<=` choice was unproven.** It surfaced only because growing
those fixtures raised the question of where the boundary actually is.

Added: 49 rejected / 50 accepted, gaps excluded from the count (padding a 49-base record
with dashes must not buy it past a floor that exists to guarantee alignable sequence).
**And a second, deliberately literal test pinning the value 50 itself** — because the
boundary test derives its inputs *from* the constant, so it proves the comparison and not
the number. Verified by mutation: with the constant moved to 100, the first version still
passed; with the value pin added, 11 tests fail.

**The generalisation, which is the part worth carrying out of here:**

> **If you change the value and nothing goes red, the value was never pinned — it was
> only being used.** A scientific choice must force a test to change.

That is a sharper instrument than it looks, because it is *executable*. The first
boundary test looked rigorous, was written deliberately, and was checked into a suite of
540 green tests — and it was measured to be worthless by the simplest possible experiment:
change the number, re-run, see nothing fail. A test derived from the constant it means to
protect can only ever prove the code is self-consistent, which is the same failure mode as
`verify.py` check (f) (coherence is not correctness) and as `golden.py check` (a faithful
comparison of two stale files). Third time this project has met that shape, now in three
different instruments.

**On the list, not now: run the same mutation experiment on every other scientific
parameter** — `MIN_UNIQUE_SIZE`, PEAR's `min_overlap`, the clustering identity (0.97),
`sintax_cutoff` (0.8), and `trimmomatic.minlen`. Change each, re-run the suite, and record
which ones the suite fails to notice. Any that stay green are in exactly the position
`MIN_REFERENCE_LENGTH` was in, and every one of them is a documented, deliberate decision
that someone could currently alter without meeting any resistance at all. The 0.97 is the
one to check first: it is the parameter this pipeline's entire feature count rests on.

## 2026-07-24 — DECIDED (Task 4f, ahead of the work): the SINTAX columns are ALWAYS present, even when no SINTAX source ran.

After Task 1, a COI run legitimately has SILVA and PR2 marked `not_applicable`, so the
three `sintax_*` columns are empty in the normal case rather than the exceptional one.
The options were to omit them when no SINTAX source participated, or to carry a reason in
the file.

**Neither: keep them, always.** These tables are a deliverable other people will process
with their own scripts, and a schema that changes shape between runs breaks every one of
them — silently, since a missing column reads as a missing value. Schema stability is
worth more than self-explanation.

The explanation is not lost, and does not need to live in this file: `source_status.csv`
already records `skipped` / `not_applicable` per source **with the reason**, and the
run_config records which sources were requested. What is missing is the *link* being
documented, not a column disappearing.

## 2026-07-24 — KNOWN PROPERTY OF THE NET: `golden.py check` never re-runs the pipeline. "No regressions" means the frozen files have not changed — NOT that the code still produces them.

Found while deciding whether raising PEAR's `min_overlap` was safe. It is not, and the
way it is not-safe is the point: the fixture holds 83 merges with sub-50 bp overlap and
`_real` holds 1 649 (2.0% each), so the change would alter real output — **and
`golden.py check` would have stayed green through it.**

`check` reads a stored run directory (`runs/_fixture/current`) and diffs it against
`golden/fixture/`. Both sides are artifacts frozen in the past. Nothing in the loop
executes the pipeline, so **no change to code or parameters can make this check fail by
itself.** It fails only when someone re-runs the pipeline into that directory first —
which the discipline assumes and the tool does not enforce.

**The consequence, stated so the phrase cannot be misread again:** "golden: no
regressions" in any entry of this log means *the frozen files still match the run that
was last written beside them*. It does **not** mean the current code reproduces them. A
parameter changed without a re-run leaves the contract describing a pipeline that no
longer exists, with nothing to announce it.

Sixth incarnation of "looks alive, does nothing" in this project, and **the first in the
verification instrument rather than in the code being verified.** Sibling of what check
(f) of `verify.py` closed: there, internal coherence was not enough — a table can agree
with itself and still be wrong about the run. Here, faithful comparison is not enough —
two files can match perfectly and both be stale.

Nothing was silently wrong because of this: the min_overlap change was NOT made, and the
MINLEN change was verified safe by measuring the frozen inputs directly (zero pairs under
200 bp in either dataset) rather than by trusting the green.

**On the list, not now: a `--rerun` verification mode** that executes the pipeline over
the fixture and diffs the result against the frozen files. Cheap on the fixture (seconds,
26 MB) and expensive on `_real`. That would give the fixture a strong guarantee and leave
`_real` with the current weak one — **and the difference between the two would be
documented instead of implicit**, which is most of the value.

## 2026-07-24 — trim-minlen resolved DOWN at 50, against the first instinct, because the measurement said 200 was the wrong instrument. min_overlap is the right one, and it is OPEN.

The second divergence found beside `min_unique_size`: Setup offered 50, `RunConfig` said
200, so a run's read-length floor depended on whether it started from the UI or the CLI.
The instinct — mine and the reviewer's — was to align UP at 200. The reasoning was sound:
the Leray amplicon is ~313 bp and reads are 2×300, so a read trimmed to 50 leaves only
~11 bp of overlap at the merge, and a merge with 11 bp of support produces a sequence
that does not exist. On a detection platform that presents as a novel taxon — a false
positive wearing the clothes of a discovery.

**Measured on the COI run, 200 costs six times what it buys:**

| | |
|---|---|
| merges lost to MINLEN=200 | **14 536 (8.00% of all merges)** |
| …that are valid 300–330 bp amplicons | **92.82%** |
| …whose shorter mate was 175–199 bp (missed by a hair) | 50.41% |
| merges with genuinely frail overlap (<50 bp) | **2 306 (1.27% of all merges)** |

The reasoning was right about the *risk* and wrong about the *lever*. MINLEN acts on a
single read **before the overlap is known**, so it cannot distinguish a 190 bp mate that
merges with 120 bp of support from a 50 bp mate that merges with 11 bp. PEAR's
`min_length` (200) does not catch the frail case either — a 50 bp read merging with a
274 bp read yields 313 bp and sails through. The parameter that measures exactly the
quantity of concern is PEAR's **`min_overlap`, still at 10**.

Aligned at 50. Safe for the golden and verified before the change: **zero** pairs in
either frozen dataset have a read under 200 bp, so 50 and 200 produce byte-identical
output there. `KNOWN_DIVERGENCES` is now empty and a test asserts it stays empty.

**Open, and deliberately not done here: raise `min_overlap` from 10 to ~50.** It would
remove the 2 306 frail merges and keep the 12 230 good ones. It is not a free change:
the fixture has 83 merges under a 50 bp overlap and `_real` has 1 649 (2.0% of each), so
it **re-baselines the golden**. `golden.py check` would not notice — it compares a stored
run against frozen files and never re-runs — so the golden would stay green while
silently ceasing to be reproducible from the code. Green-and-stale is worse than red, and
it is the same shape as the five "looks alive, does nothing" findings. A re-freeze is a
decision of its own, and `_real` needs hardware this box does not have.

**Also on the list, not now:** a fixed MINLEN is wrong on a multi-marker platform. It
should derive from the expected amplicon length, exactly as the marker now derives from
the primer preset — same shape, same solution.

## 2026-07-24 — The same bug, fixed once already, in the CONSUMER instead of the SOURCE. Third recurrence of this pattern, and the first with documentary proof the earlier fix failed for that reason.

`min_unique_size` had four definitions. Three said 1 — `core/config.py`
(`PARAFISH_MIN_UNIQUE_SIZE`, with the measurements behind the choice), `core/models.py`
(delegating to the constant, explicitly commented as "not a literal here"), and
`.env.example`. The fourth, `ui/pages/page_setup.py`, hard-coded `value=2` into the
field, and the callback takes the field whenever it is non-empty — which it always is.
**Every UI run clustered at 2 while the project's documented, deliberate default was 1.**

**The part that makes this worth its own entry is the comment already sitting in
`ui/callbacks_setup.py`:**

> Empty control -> the configured default, not a literal typed here. This line's
> hardcoded 1 disagreed with the runner's hardcoded 2, so the policy depended on the
> entry point.

This bug was already found once, and already fixed once. The fix was applied **where the
value is read** — the callback learned to fall back to the constant — and the source that
was producing the wrong value, the page's `value=2`, was left alive. So the fallback
never fired (the field is never empty) and the same defect came back by another path.

Third recurrence of this pattern in this project (the phylo guard, the two
`latest_run_dir`, this), and the first where we can prove the earlier repair failed
*because of where it was applied*. **The transferable lesson: fixing at the point of
consumption leaves the source alive and guarantees the recurrence by a different route.
The two `latest_run_dir` were collapsed onto one primitive, not taught to agree — that is
the shape that holds.** `tests/test_setup_defaults_single_source.py` now parses the page
and fails if ANY Setup field disagrees with its `RunConfig` default, which closes the
class rather than this instance.

## 2026-07-24 — A defect class of its own: the interface teaching the OPPOSITE of the documented policy.

The "Min unique size" help text on the Setup page read:

> Singletons are overwhelmingly sequencing error and produce spurious OTUs. Set to 1 to
> keep them.

`core/config.py` says the opposite, and says it from measurement: the reads a floor of 2
uniquely discards are *not* sequencing errors — those sit within 3% of an abundant
sequence and get absorbed by clustering either way. What a floor of 2 discards is the
read that is globally unique AND >3% from everything else, **which is the exact profile
of a rare novel parasite** — the organism this platform exists to detect. The reference
run measured 1 and 2 producing identical output, with clustering time as the only real
cost.

So the field was not merely defaulted wrong. It was **arguing** for the wrong value, in
the user's own words, at the moment of choosing. A user who read that tooltip and acted
on it would raise the floor and delete the rare signal — and would believe they were
following the platform's advice while doing it. A wrong default is a bug; a wrong default
with documentation defending it is a bug that recruits the user against their own study.

Logged separately because the fix is separate: correcting `value=2` to `MIN_UNIQUE_SIZE`
does nothing about a tooltip that will still be read. Both were changed. Worth a sweep of
the other `_param_label` texts against what the code actually does — not done here.

## 2026-07-24 — Task 5 (measurement) + the bug it exposed: min_unique_size was 2 in every UI run, and the 90→112 rise is RECOVERY, not fragmentation.

**The prediction was wrong, and the reason is worth more than the prediction.** Cutting
the primers was expected to REDUCE the feature count: OTU1 and OTU2 differed only in the
primer regions and should have collapsed. Measured, OTU1 vs OTU2 have exactly **11
differences, all 11 inside the primers** (positions 2, 5, 8, 17, 20 and 344–359 — the
degenerate W/Y sites of mlCOIintF/jgHCO2198), bodies **100.00% identical**, global
identity 96.99% against a 97% threshold. They DID collapse — the new run's OTU1 *is*
that shared body, and across the 90 old OTUs this was the only pair to merge (90 → 89
distinct bodies). That is −1. The total went **+22**.

**What actually drives 90 → 112 is dereplication, and it is recovery.** Uniques fell
7 120 → 1 653 while the largest unique rose **284 → 139 938 reads**: before the cut, the
dominant sequence was shattered across thousands of "uniques" that differed only at the
primer's degenerate positions — synthesis noise, not biology. With `min_unique_size = 2`
in force, **45 365 of 179 061 filtered reads (25.3%) were discarded as singletons**;
after the cut, 8 087 (4.5%). **+37 195 reads entered clustering.** Real low-abundance
variants that had been scattered below the singleton floor now sum to ≥2 and seed their
own OTUs. The rise is not new fragmentation — it is variants the primer noise had been
destroying, coming back.

**Two hypotheses tested and REJECTED, both mine.** (1) A mixture of trimmed and
untrimmed reads causing new splitting: lengths got *more* homogeneous, not less (modal
band 90.3% → **96.40%**, and 365−313 = 52 = the two primers exactly). Untrimmed
survivors are **335 reads, 0.19%**. (2) A propagated-taxonomy estimate of host features
in the new run: I produced the number (4), then found it was an artifact of my own
fixed-offset 26/26 matching, which only reconstructs the body of OTUs in the modal band
— 21 of 112 matched, exactly the 21 in that band. **Withdrawn, not reported as a
result.** Q2 (host attribution, 61/90 before) stays OPEN: the new run was OOM-killed
during Databases and has no NCBI/BOLD taxonomy at all. It needs a run that finishes.

**The bug the measurement exposed, unlooked-for.** That `min_unique_size = 2` should not
have been there. The project decided **1** deliberately — a rare parasite is present as
few reads, and a floor of 2 deletes exactly that profile — and implemented it as
`PARAFISH_MIN_UNIQUE_SIZE` with default 1 (core/config.py), delegated properly by
core/models.py, documented as 1 in .env.example. But
**`ui/pages/page_setup.py` hard-coded `value=2` into the field**, and
`callbacks_setup.py` takes the field's value whenever it is non-empty — which it always
is. A fourth source, the only one anybody was reading. The phylo guard and the two
`latest_run_dir` again: two places defining one value, and the one nobody knew about
winning silently. The comment already sitting in callbacks_setup.py ("this line's
hardcoded 1 disagreed with the runner's hardcoded 2, so the policy depended on the entry
point") shows this exact bug was fixed once — in the callback, not in the page.

Collapsed onto `MIN_UNIQUE_SIZE`, and the field's help text — which still asserted
"singletons are overwhelmingly sequencing error" — replaced with what was actually
measured. `tests/test_setup_defaults_single_source.py` now parses the page and fails if
ANY Setup field disagrees with its RunConfig default, so the class is closed and not
just this instance.

**A second divergence, measured and NOT fixed:** `setup-trim-minlen` offers 50 where
`trimmomatic_params.minlen` is 200. Same shape, but which floor is right is a scientific
call, so it is recorded in `KNOWN_DIVERGENCES` with a test pinning both values — it
cannot drift further unnoticed, and it is on the list rather than decided by me.

**`--discard-untrimmed` enabled** (`PARAFISH_DISCARD_UNTRIMMED`, default on). The
argument is provenance, not signal: a read cutadapt could not trim cannot be shown to be
an amplicon of the targeted region, and a paper should be able to claim every feature
derives from a verified amplicon. Costs ~7.7% of INPUT reads (92.32% carried the forward
primer) but only 0.19% of what reaches clustering — expect read_tracking's input→trimmed
drop to widen by ~7.7 points, which is the flag working. Independent of
`min_unique_size = 1`: one keeps genuinely rare amplicons, the other removes material
that is not a verified amplicon at all.

**One regression caught in the making.** `--pair-filter=any` is rejected outright by
cutadapt in single-end mode, so the first version made the whole step fail and fall back
to untrimmed passthrough — primers silently KEPT, the exact opposite of the intent.
Caught by the existing `test_degenerate_primer_is_removed_from_every_read`, which failed
with `primers_removed 0.0 != 1.0`. The flag is now paired-end only.

522 tests pass (+8). Golden: no regressions on fixture, fixture_asv, real.

## 2026-07-24 — Task 1 (post-run COI series): the marker came from the FILE NAME, and "OTHER" was not inert — SILVA was cut with COI primers and the nothing it found was reported as an honest no_hits.

**The finding that matters is not the wrong marker. It is what the wrong marker made the
pipeline DO.** A COI/Leray run on samples named `aptl64b_01` resolved to marker `OTHER`,
because the marker was inferred solely from a regex over the FASTQ file stem
(`_infer_marker_from_name` looks for `coi`/`18s`/`its` tokens; that name carries none) and
the **primer preset — the one explicit statement the user makes about what was amplified —
was never consulted.** There was no preset→marker map anywhere; only the inverse
(`MARKER_DEFAULT_PRESET`), and only for 18S.

I expected `OTHER` to be inert — a missing value that would disable the marker filter.
Measured, it was the opposite. `marker_filter_applies("OTHER", Leray)` returned **True**:
`OTHER` is absent from `MARKER_LINEAGE`, so it fell past the lineage branch into the "has
primers" branch, which only asks whether two primer strings are set and cutadapt exists.
`build_marker_reference` skipped its own documented unknown-marker guard for the same
reason. **So the run took the COI Leray primers to SILVA and PR2 — small-subunit rRNA
references — and spent minutes cutting them to a "COI amplicon" that cannot exist there.**

**This is not dead code pretending to be alive.** That was the shape of the previous five
findings, and it is the wrong lens here. This is a *meaningless operation producing a
result-shaped output*: cutadapt ran, succeeded, wrote a filtered reference, and VSEARCH
loaded it and returned assignments-of-nothing. Every layer reported success. The empty
result then reached `source_status` wearing the word `no_hits` — which says "these taxa are
not in SILVA", a claim about biology, when the truth was "SILVA was asked a question it
cannot parse, using a reference we destroyed on the way in". **Had that shredded reference
returned even one spurious assignment, nothing in the run would have flagged it and I would
have believed it.** The danger was never the wasted minutes; it was that the output was
indistinguishable from a real one.

**Applicability was one-directional, and in the wrong phase.** `SOURCE_SUPPORTED_MARKERS`
held exactly `{"BOLD": {"COI"}}` — a COI source on an rRNA run was `not_applicable`, an rRNA
source on a COI run was not. And the decision lived in `_reconcile_source_status`, called at
line 1471, *after* the filter (1293/1321) and the SINTAX load. Adding SILVA/PR2 to the map
alone would have bought nothing: a post-mortem label with the minutes already spent. The
rule needed a second seat, before the work; reconciliation stays as the net for sources that
actually ran.

**Fixed:** `PRESET_MARKER` beside `PRIMER_PRESETS` (with a test that the key sets match, so a
new preset cannot be added marker-less); `resolve_run_marker()` — preset first, file names as
fallback, disagreement logged but not fatal; `marker_is_known()` treating `OTHER` and `""`
alike as "we could not tell", guarding both `marker_filter_applies` and
`build_marker_reference`; `SOURCE_SUPPORTED_MARKERS` gaining SILVA `{16S,18S}` and PR2 `{18S}`
(both shipped releases are SSU); `_marker_incompatible()` gating SILVA/PR2/BOLD before any
work.

**Two design decisions, both reruns of lessons this log already carries.**
`RunConfig.marker` is serialized but **never read back as input** — it is re-derived on every
load. A marker frozen before the preset changed would be a second source of truth
disagreeing with the first, which is the same failure the two `latest_run_dir` collapse (Task
7) was about. And `_not_applicable` emits **no `key` and no `raw`**: those are precisely the
fields `_reconcile_source_status` judges a source by, and a verdict about the *marker* must
not be re-litigated by machinery that judges *results*. Without a key the entry passes
through untouched, which is what makes it final.

**Addendum — the readout that agreed with nothing.** Checked whether Setup has a marker
control. It does not; it has a marker *display* — the `Marker` column of the sample table.
It rendered the literal **`NONE`**, because `sample.get("marker", "OTHER")` never fires its
default (the key exists holding `None`) and `str(None).upper()` is `"NONE"` — a value the
pipeline never assigns. A reader takes `NONE` for "not filled in yet", not for "resolved to
OTHER and about to act on it", which is why a COI run could be configured with nothing on
screen contradicting it. The DB-recommendation badge was worse: with samples on screen it
said *"Upload samples to see database recommendations"*, because every marker resolved to
`OTHER`, `OTHER` was discarded, and the empty set was reported as an empty upload. Both are
now fed by `resolve_run_marker` — the column shows the run's effective marker (COI, titled
with where it came from), and the badge names the marker and its recommended sources.

**Left open, deliberately.** `_infer_marker_from_name` still stands, and is still the only
source when no preset is chosen. There is no marker selector anywhere in the UI, so a run
configured without a preset falls back to a regex over file names **with no way for the user
to correct it** — the column now displays that guess honestly, but display is not control.
Logged, not fixed: it is a separate question from the one measured here.

502 tests pass (+14). Golden: no regressions on fixture, fixture_asv, real — baseline
confirmed green before the work started, so "no regressions" means something.

## 2026-07-23 — Tasks 1 & 5 (post-run UI series): dropdowns — the Task 1 diagnosis was REFUTED by the DOM; the real control is a native button.

**The refutation, stated plainly.** Task 1 "fixed" illegible dropdowns by styling react-select
classes (`.Select-*` v1, then `.Select__*` v5, then a `.Select div/span` catch-all). Measured now
against the real DOM and the installed bundle: **dcc.Dropdown in this Dash (4.1) is NOT react-select.**
It is a native `<button class="dash-dropdown">` (`dash/dcc/async-dropdown.js`, embedded
`src/components/css/dropdown.css`). Every react-select rule the theme carried matched NOTHING. The
cause named in Task 1 was CSS that never applied; the premise was inferred from a version number
("Dash 4 → react-select v5") instead of measured against the DOM; and so **two rounds of correction
could not have had any effect** — the dropdowns were only ever readable/unreadable for reasons the
theme never touched. The automated check went green because it read the FILE and confirmed the
selectors were present — never that they matched anything rendered. Fifth incarnation of
"looks alive, does nothing", this time inside the fix itself.

**The real mechanism, measured.** The button's stylesheet is keyed on `--Dash-*` design tokens whose
defaults are a LIGHT theme (`--Dash-Fill-Inverse-Strong: #fff`), and `.dash-dropdown { color: inherit }`
takes the value's colour from the ancestor — so on our dark theme the value read light-on-white, and
the contextual inheritance is what made it intermittent (the one thing Task 1 got right about the
*mechanism*, even while wrong about the culprit rule). Fixed the intended way — Via A, redefining the
tokens — not by overriding the component's own rules with `!important`:
- `:root:root { --Dash-* : <theme vars> }` — 11 tokens mapped to `--bg-*`/`--text-*`/`--blue`
  (the accent, not the bundle's purple). `:root:root` (0,2,0) out-specifies the bundle's injected
  `:root` (0,1,0) so it wins regardless of async-load order, without `!important`.
- `button.dash-dropdown { color: var(--text-0) }` — the value colour pinned explicitly (0,1,1 beats
  the component's 0,1,0), because leaving `color: inherit` is the exact fragility this bug taught.
- A small block ADDING option hover/`[aria-selected]` backgrounds — states the component ships bare;
  commented as additions, not licence to override.

**The scope, measured not guessed.** The `--Dash-*` tokens are shared by slider/datepicker, but the
theme has NO slider/datepicker rules (so no double-source), and the slider consumes only
`--Dash-Spacing` (left at its default) — so a global `:root` themes the dropdown with no surprise
elsewhere. Global was correct precisely because there was nothing to collide with.

**The guard changed, and this is the point.** The old check verified our own file. The new one
(`tests/test_dropdown_theme_tokens.py`) asserts the theme's defined `--Dash-*` set COVERS the set the
INSTALLED bundle consumes — it reads `async-dropdown.js`, so it fails the day a Dash upgrade renames
or adds a token, which is the failure mode that cost these two sessions and which no CSS-content check
could catch. But **closure is the user's visual confirmation, not this test** — green here has meant a
readable dropdown once before and been wrong.

**Task 5 folds in — no population bug.** The Results `results-stage-selector` / `results-sample-selector`
were logged as "empty / not populated". They have options (confirmed visually); they READ empty
because the selected value rendered invisible — the same contrast defect, not a missing-options bug.
That note is closed: there is no population work, only this contrast fix.

## 2026-07-23 — Task 7 (post-run UI series): one run selector — Results and the Eixo B pages can no longer pick different runs.

**Measured, not assumed.** Two functions named `latest_run_dir`: `ui.runtime_state` (Eixo B page
fallback) was hardened in Task 6 to order by run_id and skip incomplete runs; `core.run_registry`
(Results, via `run_dir_for`) still ordered by **mtime** with **no completeness gate**. Same
responsibility written independently, one hardened and one not — the phylo-guard class. And a
concrete consequence, not just debt: with an OOM orphan as the newest run, Results picked the orphan
while the Eixo B pages picked the last finished run — two different runs in ONE session, worse than
either being wrong alone. `run_registry.latest_run_dir` is called only by `run_dir_for`, whose
session-`output_dir` branch already serves the active/in-progress run, so its `latest_run_dir` branch
is purely the cross-session fallback — the same question Eixo B asks.

**Duplicate on one axis, legitimately different on another.** They shared the SELECTION question
(newest run to restore) but ran different implementations of it (the bug). They differ legitimately
on SCOPE: Results falls back across all projects (a user who never opened Setup still sees their last
run — pinned by `test_the_run_is_found_with_no_ui_state_at_all`), Eixo B is project-scoped. So the
collapse was of the selection, not the scope: a single primitive
`core.run_registry.newest_complete_run(run_dirs)` (newest complete by run_id, skips orphans) that
BOTH `run_registry.latest_run_dir` and `ui.runtime_state.latest_run_dir` call. Like
`MIN_TREE_SEQUENCES`: one definition, two call sites, not two definitions kept in sync. The third
selector, `restore_run_state` (newest NON-interrupted, includes in-progress), was left alone — it
answers a different question (resume a live session vs fall back to finished tables), a legitimate
difference, not duplication.

**Check seen to fail.** `tests/test_run_dir_single_source.py`: with an orphan newest by run_id AND
mtime, Results and Eixo B chose different runs (RED); now both pick the finished run. An older run_id
with a bumped mtime no longer beats the true newest run_id (the mtime hazard, gone). Full suite 490
passed; `golden.py check all` clean on fixture, real, fixture_asv. This closes the divergence Task 6
opened when it hardened only one of the two.

## 2026-07-23 — Task 6 (post-run UI series): Startup reconciliation — an OOM orphan must not masquerade as the active run and blank the restore.

**Numbering, so the record does not lie.** This is Task 6 of the post-run UI series
(1 dropdowns illegible, 2 stage-badge lag, 3 single Start trigger, 4 "server did not respond"
diagnosis, 5 the Results selectors reading empty, 6 this). Task 5 was gated on a human visual pass
when 6 landed; it later proved to be the SAME dropdown contrast defect as Task 1 (the selectors have
options, the value just rendered invisible), fixed in the Tasks 1 & 5 entry above — not a population
bug. Tasks were worked 1→2→3→4→6 because 5 was blocked, not skipped. (The
`Task 3` / `T0–T4` entries elsewhere in this DEVLOG belong to the EARLIER UI-unification series, a
different numbering context.)

**The problem, measured.** A pipeline runs in a thread inside the Flask process, so a run left
`stages: {"Analysis": "running"}` on disk with no `done` is one whose process the OOM killer took
mid-flight — `runs/` already held 7 such orphans. `latest_run_dir` (shared by Project and the four
Eixo B pages) picked the newest run by run_id regardless of completion, so if the newest was an
orphan the disk-restore rebuilt the Eixo B pages from its half-written records and they came back
BLANK — indistinguishable, to anyone looking, from the Eixo B restore bug having regressed.

**Two protections.** (1) Startup reconciliation (`core.run_registry.reconcile_interrupted_runs`,
wired in `app.main`, not `create_app`, so the test suite never mutates real runs): a run that claims
`running` with no live thread is marked `interrupted` (stages `running→interrupted`), deliberately
NOT `done`. (2) `latest_run_dir` returns only a COMPLETE run (`done`, not interrupted); when a
project has none it returns `None` — the pages then show their honest empty-state, because a
"marked orphan" would give the same blank with more steps (its CSVs never finished); only `None`
distinguishes "nothing here" from "broken", and that distinction is the whole task.

**The mid-task refinement — a test that resisted the wrong change.** The first cut applied a blind
`done: true` gate to `latest_run_dir`, which `restore_run_state` reused. An EXISTING test,
`test_a_run_still_in_progress_restores_config_but_no_stage_records`, went red: a genuinely live run
(no `done`, not interrupted, has a thread) must come back as config-only so a fresh tab reconnects
the poller. The fix was to REFINE the design, not weaken the test: two consumers hold opposite needs
over the same word "incomplete", so each got its own selector — `latest_run_dir` is complete-only
(finished tables for the page fallback), `restore_run_state` selects the newest NON-interrupted run
(resumes a live run, excludes a reconciled orphan). This is the exact inverse of the 401-tests
episode: there the tests shared the code's wrong belief; here a test held the line against the wrong
change. A test that stops the wrong thing is the whole return on the net.

**Proof.** `tests/test_startup_reconciliation.py`: orphan→interrupted, finished run untouched, live
run never reconciled, `latest_run_dir` prefers the complete run and skips a newer orphan (RED against
the old max-by-run_id — it returned the orphan), `None` when only orphans, failed-but-finished still
restores, in-progress resumes config-only, reconciled orphan declined. Eixo B restore against golden
intact (`test_qc/preprocess/analysis/databases_restore`, `test_project_flow` — 17 passed). Full suite
485 passed; `golden.py check all` clean on fixture, real, fixture_asv.

**Left standing, and named (Task 7).** A SECOND `latest_run_dir` in `core/run_registry.py` still
orders by mtime — the same class as the phylo guard: two functions with one responsibility written
independently, one hardened and the other not. It now has a concrete consequence, not just debt:
Results (via `run_dir_for`→mtime) can show one run while the Eixo B pages (via runtime_state→
complete-only) show another — internal divergence within a session, worse than either being wrong
alone. Task 7 collapses them to a single source, after measuring whether they truly duplicate.

## 2026-07-22 — verify.py check (f) now reads provenance: a Linnean absence that was CHOSEN is not-applicable, one that DIED still fails.

**The decision from the previous entry, implemented.** Making verify ASV-aware surfaced `(f/asv)`
failing on `fixture_asv` (SILVA+PR2-only → no Linnean backbone). The call: (f) should draw the same
line (e) already draws — an alarm that fires on an absence the user CHOSE (no Linnean source
requested) trains them to ignore it, and then it stops guarding the case it exists for, a requested
Linnean source that DIED. So exempt "never requested", keep the alarm for "requested and absent".

**The implementation trap, and where recording db_sources at init pays off.** To tell "not requested"
from "requested and died", (f) must read what was ASKED FOR, not what arrived — and that only exists
because the run's requested sources are written to `progress.json`'s `run_config` at init.
`_requested_sources(run)` reads `run_config.db_sources`; the decision is: a Linnean source
CONTRIBUTED to the consensus → PASS (unchanged); else no Linnean requested (and the request is
recorded) → SKIP (config choice, not a failure); else (requested-but-absent, OR the request is
unrecorded) → FAIL. The PASS-on-contribution comes first, so the OTU fixture — whose `run_config` is
empty in progress.json but whose consensus NCBI really fed — stays PASS without depending on the
provenance at all.

**Seen to fail on BOTH sides.** Config choice: the committed (pre-provenance) verify FALSE-ALARMS —
`(f/asv)` FAIL on `fixture_asv` (db_sources=silva|pr2); the new code SKIPs it (`config choice, not a
failure`). Death: a scratch run with `ncbi` added to db_sources but absent from the consensus →
`(f/asv)` FAIL (`requested NCBI but no Linnean source fed…`), exit 1 — the guard preserved. Both
locked in `tests/test_verify_asv.py` (config-choice→SKIP, requested-died→FAIL, contributed→PASS,
unrecorded→FAIL fallback).

`verify.py runs/_fixture_asv/current` now exits 0 (5 passed · 0 failed · 2 skipped — (f/asv)
not-applicable and (g) the OTU-only reader probe); no false alarm on the committed fixture. OTU
unchanged. Full suite 452 passed; `golden check all` clean. This truly closes the verify prerequisite
before the data phase, which will run datasets with and without Linnean sources and needs (f) telling
the two apart from the first run.

## 2026-07-22 — verify.py made ASV-aware: the blind instrument now sees an ASV run, and the blindness was seen over a real defect first.

**The prerequisite of the data phase, closed.** verify.py's seven checks all read `databases/otu/`
and `analysis/pooled/otu_table.tsv`, so on an ASV run every one SKIPped and the run exited 0 — a
blind instrument goes quiet, it does not scream, so an ASV run's "verify passed" validated nothing.
Measured on `runs/_fixture_asv/current`: 0 passed · 0 failed · **7 skipped · exit 0**. That is the
"green pretending to prove" one layer up, in the tool that judges the pipeline.

**Mapped the six before touching any (the checks fragment, they are not uniformly blind).** (a) read
totals, (c) class table, (d) banned ranks, (e) source_status, (f) Linnean backbone — all
OTU-hardcoded but fully ASV-able (`databases/asv/*` and the DADA2 abundance table exist). (b)
id_map — ASV-able too: DADA2 writes `analysis/dada2/asv_id_map.csv` with an `asv_id,size` shape. Each
now takes a `feature_set` and resolves the set's own paths through small helpers
(`_abundance_table`, `_id_map`, `_db_dir`); `main()` runs them PER SET actually present
(`_present_sets`), labelling each `(d/asv)` etc. Two seams stay OTU-only ON PURPOSE: the chimera leg
of (a) — DADA2 removes chimeras internally, there is no ASV chimera_stats — and check (g), the
Results-reader probe, which is chimera-based (`clustered_read_total`) and resolves its own paths.

**The fail-first trap, and it is subtle — honoured.** A blind verifier does not error on an ASV
defect, it stays silent, so "seen to fail" here is NOT "verify errors" — it is: plant a real defect
in an ASV run and prove the OTU-blind verifier does not catch it, then that the ASV-aware one does.
Planted an invented Linnean rank (Craniata as a Class) into a scratch `databases/asv/
taxonomy_consensus.csv`. The OLD verify (git HEAD): `(d)` SKIP, 0 failed, **exit 0 — the defect
uncaught**. The NEW verify: `(d/asv)` FAIL, **exit 1 — caught**. The instrument that verifies the
instrument, itself seen to fail before being trusted. Locked in `tests/test_verify_asv.py`.

**A real finding surfaced the moment the blindness lifted: `(f/asv)` FAILs on `fixture_asv`.** Not a
verify bug — a truth. `fixture_asv` is SILVA+PR2-only (NCBI was excluded for determinism, its remote
being non-reproducible), and SILVA/PR2 backbones are not Linnean, so Phylum..Family are genuinely
empty and (f) — "a run whose only Linnean source is absent is coherent and useless" — correctly
fires. In a PRODUCTION ASV run with a Linnean source (the COI+BOLD demo had BOLD) it would pass.
**Decision left to the domain owner, not silently coded:** whether (f) should distinguish a Linnean
source that was never SELECTED (a config choice, `skipped`/`not_applicable` in source_status) from
one that ran and DIED — the way (e) already distinguishes them. (f) is deliberately cause-agnostic
today; softening it is a real semantic change and yours to make, so it is flagged, not made.
**[RESOLVED 2026-07-22 — see entry above: (f) now reads provenance and draws exactly this line.]**

`verify.py runs/_fixture_asv/current` now exits 1 for that true reason (the tool is manual, in no
CI gate, so nothing automated regresses). OTU unchanged: `runs/_fixture/current` still 7 passed ·
exit 0. Full suite 448 passed; `golden check all` clean on all three (verify.py is not part of the
golden). This closes the last no-data item — the ruler is sharpened before the data phase begins.

## 2026-07-22 — Group 2 closed: the ASV export is contracted against the existing fixture_asv, no new data.

**The map's shortest close, done: `export/asv` now travels proven.** The databases stage was already
writing `databases/asv/{phyloseq,taxa_tables,table.biom}`, but `golden.py`'s export stage froze only
the `otu` paths, so the asv export shipped uncontracted — a change to it would have gone uncaught.
Added the six asv paths (mirroring otu) plus `databases/asv/table.biom` to the export spec, which is
now feature-set-adaptive by the same absent-guard as analysis/taxonomy: an OTU run freezes otu/*
(asv absent), an ASV run asv/* (otu absent). No aligner floor here — export is a deterministic
transform of the frozen taxonomy — so 3 features sufficed and it froze against the EXISTING
`fixture_asv`, no new dataset.

**Check seen to fail first, then the pin proven to bite.** Before: `check export --dataset
fixture_asv` SKIPped — no export layer, the asv export unprotected. After freeze: PASS. Perturbing
`golden/fixture_asv/export/.../taxa_table_genus.csv` makes `check` FAIL (`CONTENT CHANGED`, the asv
path named), restoring makes it pass — so the newly-added asv paths are really checked, where nothing
checked them before. Adding asv to the spec did NOT regress otu: `check all` PASS on fixture, real
and fixture_asv (the absent-guard skips asv paths on an otu run). Full suite 445 passed (golden data
only, no code change).

**Self-feeding order holds.** This contracts what `verify.py` ASV-aware will verify next: with the
asv export now frozen, the ASV-aware verifier (the data-phase PREREQUISITE) has a real export layer
to check. Group 2 first (contract), verify.py after (verify) — the second has its object because the
first froze it.

## 2026-07-22 — MAP (audit, no fixes): the ASV branches written but proven only for OTU, grouped by what proves each.

**What this is.** Task 3: an inventory, not a correction. Nothing is fixed here — fixing a branch
that cannot be proven is writing against a check that does not fail, which this project refuses.
The deliverable is a map so that when an ASV dataset lands the proof is mechanical: each site with
the check that fails, waiting for its artifact.

**Reconcile first — most of the old LIVING LIST (below, 2026-07-1x) is already CLOSED.** That list
predates the ASV harvest. `fixture_asv` (3 ASVs) has since exercised the analysis metrics, the
taxonomy, AND the Eixo-A/B restore + right-set of the harvest callbacks (`_render_hits`,
`_render_consensus`, `_render_occupancy`, the six Analysis residual callbacks) — those rows are
done and green against `fixture_asv`. So 3 features was enough for everything EXCEPT what needs
more. What remains is below, grouped BY WHAT PROVES IT — the requirement differs per group and they
must not be merged.

**PREREQUISITE OF THE DATA PHASE — ✅ CLOSED (2026-07-22, see entry above): `verify.py` is now
ASV-aware.** The six checks run per feature set present, an ASV defect is caught (proven over a
planted banned rank), and the fix surfaced a real finding — `(f/asv)` fails on the SILVA+PR2-only
`fixture_asv` for lack of a Linnean backbone, a decision-point flagged for the domain owner. Kept
below as the record of why it gated the phase. **The blindness it describes was real:** `verify.py`
checks `analysis/pooled/otu_table.tsv`, `otu_matrix.csv` and `databases/otu/*` — all OTU-hardcoded —
so an ASV run passes through it WITHOUT BEING VERIFIED, and reports green while proving nothing. That
is the exact class this project has chased the whole way (a checker that cannot see the thing it
claims to check: `conflict_report.csv`, `table.biom`'s date, the phylo guard) — now sitting in the
instrument itself. **Make `verify.py` ASV-aware BEFORE trusting any green from an ASV run.** Until
then, an ASV run's "verify passed" is validation against a blind instrument, worth nothing. This
gates the whole data phase; it is not scheduled among the groups below, it comes before them.

**GROUP 1 — needs a fixture ASV with ≥4 features.** `fixture_asv` has 3 ASVs; FastTree's floor is
4 (`MIN_TREE_SEQUENCES`), so the whole phylo/asv branch cannot run against it. Written, resolves
`asv`, proven for `otu` only.

| site | where | proven only for otu by | what proves the asv branch |
|---|---|---|---|
| phylo per-set writer | `ui/callbacks_progress.py:867,885` (`phylo/<key>/`) | golden phylo freezes `phylo/otu/*` (`scripts/golden.py:134–139`) | run phylo on a ≥4 ASV set → freeze `golden/fixture_asv/phylo` |
| phylo readers (per-set→flat) | `ui/feature_sets.py` `phylo_dir` / `phylo_tree_path` / `phylo_artifact` | `tests/test_phylo_golden.py` asserts `phylo_tree_path(..,"asv")` is **None** (no asv tree exists) | same ≥4 set → the None assertion flips to a real tree; extend the test with an asv reconstruction |
| phylo UI/results readers | `callbacks_phylo._phylo_kpis`/`_render_annotated_tree`/`_mapping_csv`/`_phylo_metric_paths`; `callbacks_ordination` (~145); `callbacks_results_summary._phylo_card` + `_EXPORTS` phylo rows | all hardcode/resolve `otu`; no asv phylo artifact to render | ≥4 asv phylo output on disk → the same resolvers exercised for `asv` |

**GROUP 2 — ✅ CLOSED (2026-07-22, see entry above).** The asv export is now contracted in
`golden.py` and frozen against `fixture_asv`; `check all` PASS on all three datasets, the pin proven
to bite on an asv path. Left here for the record of what it was.

| site | where | gap | what proved it |
|---|---|---|---|
| ~~export/asv~~ ✅ | `databases/asv/{phyloseq,taxa_tables,table.biom}` | was: otu-only export spec, no contract | added the six asv paths + `databases/asv/table.biom` checksum; froze `golden/fixture_asv/export` (3 features sufficed; biom `date` handled by the volatile-field guard) |

**GROUP 3 — related asv gaps with a DIFFERENT requirement — do NOT bundle under "≥4".** Listed so
the data phase does not mistake them for phylo-class items.

| site | where | needs |
|---|---|---|
| `feature_set_comparison` | `analysis/feature_set_comparison.py`; UI `databases-feature-comparison` | a run with BOTH methods in one output dir (otu AND asv) — neither `fixture` (otu-only) nor `fixture_asv` (asv-only) has both. Needs a dual-method fixture, not a bigger ASV one |
| `_render_dada2_tracking`, `_update_analysis_stats` | `ui/callbacks_analysis.py:237,527` | still store-only (blank on restore) — the deferred-whole rows from the LIVING LIST below; provable with existing `fixture_asv` once their Eixo B restore is wired (session-restore axis, not the ≥4 axis) |

(`scripts/verify.py` was here too, but it is not a feature to schedule — it is the PREREQUISITE
above: the verifier itself is OTU-blind, so it gates the data phase rather than sitting in it.)

**Consumption order when the data lands.** FIRST the prerequisite: make `verify.py` ASV-aware, or
every ASV-run green below is validated against a blind instrument. THEN Group 2 (no dataset needed —
contract the asv export against the existing `fixture_asv`, the shortest close on the map). A
≥4-feature ASV dataset closes Group 1 in one harvest (run phylo, freeze `golden/fixture_asv/phylo`,
flip the `None` assertion). Group 3's remaining items each need their own distinct artifact and
should be scheduled separately, not folded into the ≥4 event.

## 2026-07-22 — update_qc_stats restored: the QC KPI cards reconstruct the RIGHT values from the golden qc, a third restore form.

**The last store-only callback, left out by shape not by axis, now closes the session-restore
gap.** `update_qc_stats` computed its four cards — Total samples, Pass rate, Mean reads, Mean GC —
straight from `store-qc-outputs`. On a reloaded session that store is empty even though the run is
on disk, so the cards blanked to "—" while every sibling QC callback (`_render_qc_plots`,
`_render_qc_sample_table`) already reconstructed from disk through `_qc_metric_paths`. Measured,
the scope was exactly this one callback — no duplicate re-claims these outputs, so it alone blanked.

**A third restore form: semantic, not path.** The two axes restore the store's SHAPE (Axis A) or
resolve an output path (Axis B). Here neither fits: the store's per-sample dict is not on disk, but
its NUMBERS are — `qc_overview.csv` carries `total_reads` and `pct_gc` per sample, and a sample only
reaches that table if FastQC produced parseable output for it, so the run pass rate the store would
show is total/total. `_qc_stats` reads the populated store first and, when it is empty, reconstructs
the same four values from the overview via the existing `_qc_metric_paths` (with its `latest_run_dir`
fallback). One `_format_qc_stats` formats both paths, so store and restore cannot diverge.

**Strong-form check, because QC is the fifth golden layer.** `tests/test_qc_stats_restore.py`
reconstructs a run dir from the COMMITTED `golden/fixture/qc` and asserts the restored cards are the
RIGHT values — 2 samples, 100% pass, 5,000 mean reads, 54% mean GC — not merely "not blank"; and that
the restore path reproduces the store path for the same run. Seen to fail first for the documented
reason (reconstruction disabled → "restored session blanked instead of reconstructing from disk"),
green after. Full suite 445 passed; the callback smoke test confirms the new 3-arg signature fires;
`golden.py check all` clean on fixture/real/fixture_asv.

## 2026-07-22 — The phylo input floor, unified at 4: the honesty bug the phylo session flagged, now closed at its source.

**The UI guard said two sequences were enough for a tree; the aligner said four.** FastTree —
which the default HYBRID and FAST modes both route through — refuses below four tips (an unrooted
tree needs four to be non-trivial). The UI guard was `seq_count < 2`, so a 3-tip run PASSED the
guard, ran QC + preprocess + analysis, and only failed downstream inside phylo with "mínimo: 4":
a false "you may proceed" of the "server did not respond" family, revealed only at the end. The
floor of 4 was measured, not guessed — `fixture_asv` has 3 ASVs and hits it (which is also why the
phylo golden is OTU-only).

**Fixed at the source of the divergence: one floor, not two numbers written independently.**
`MIN_TREE_SEQUENCES = 4` now lives once in `phylo/__init__.py`; the tree runner
(`fasttree_runner`) and BOTH UI guards — the manual button (`callbacks_phylo`) and the pipeline
(`callbacks_progress`) — read it through a shared `phylo_input_error()` helper, so the number the
user is refused at cannot drift from the number the aligner enforces. The guard message names the
real floor (4).

**Check seen to fail first, for the documented reason.** `tests/test_phylo_input_guard.py` pins
that a 3-tip input is refused AT THE ENTRANCE naming 4, that a sufficient input passes, and that
the guard floor EQUALS the aligner floor — all red on the old code (guard 2 vs aligner 4, and no
shared source), green after. A wiring check fails if either guard site re-hardcodes its own
number. Full suite 442 passed; `golden.py check all` clean on fixture/real/fixture_asv (the frozen
layers untouched — the guard only refuses inputs the aligner would have refused anyway).

## 2026-07-22 — Phylo into the golden net: the trees ARE byte-reproducible, the freeze is OTU-only by nature, and "árvore não encontrada" was a per-set path the reader never learned.

**Phylo was the last territory without a net, and it entered on the full discipline — witnessed
failure, fix, freeze, contract test — never freeze first.** The order was kept: the reader
failure was seen with real artifacts before a line changed, the writer/reader pair was made
consistent, and only THEN was the golden frozen.

**The gating measurement: phylo trees are byte-reproducible.** Ran `run_phylo` twice on the
fixture and diffed. MAFFT and FastTree are deterministic and RAxML-NG is pinned by
`phylo_params.seed=42`, so `aligned.fasta`, `fasttree/tree.nwk`, `raxml.raxml.support`,
`bestTree`, `bestModel`, `bootstraps` and `startTree` came back byte-identical. The only churn
is `*.log` (wall-clock, thread scheduling) and `*.rba` (binary alignment cache with an embedded
timestamp) — non-content, the same trap as FastQC's zip banner and `table.biom`'s `date`, so
NOT frozen. This is what let the golden freeze the TREES themselves, not merely derived tables.

**The bug the freeze was blocked on: the tree lives under its RUNNER's subdir, never flat in
the set dir.** The pipeline writer already wrote per-set (`phylo/<set>/`), but the readers
looked for `phylo/otu/tree.nwk` and `phylo/tree.nwk` — neither of which the writer ever
produced; the real tree is at `phylo/<set>/raxml/raxml.raxml.support` (or `fasttree/tree.nwk`).
So a completed tree read as "árvore não encontrada": two mismatches at once, per-set-vs-flat AND
runner-subdir-vs-flat-in-set. Fix: `ui/feature_sets.py` gained `phylo_dir`/`phylo_tree_path`/
`phylo_artifact` (the per-set→flat ladder that knows the runner subdirs), and every reader —
KPIs, tree viewer, mapping, metrics (`callbacks_phylo`), ordination (`callbacks_ordination`),
Results `_EXPORTS` + `_phylo_card` (`callbacks_results_summary`) — now resolves through them.
The manual-run button in `callbacks_phylo`, the one writer still writing flat, now writes
per-set like the pipeline.

**OTU-only, and by structure not oversight.** The freeze is `phylo/otu/` alone because
`fixture_asv` has 3 ASVs and the aligner floor is 4 tips ("Alinhamento com apenas 3 sequências
(mínimo: 4)") — the ASV set cannot exercise phylo at all. `freeze()`'s absent-guard skips the
`asv/*` paths exactly as it skips a source a run did not produce. Frozen for `fixture` (travels
with the repo) and `real` (local-only, `golden/real` stays gitignored); the pin was proven to
bite (perturb the support tree → `CONTENT CHANGED`, restore → PASS). `tests/test_phylo_golden.py`
anchors on the committed golden subtree (clean-clone-safe): the reader resolves the per-set
support tree, and the old flat paths are asserted absent. Full suite 437 passed / 1 xfailed;
`golden.py check all` clean on fixture and real, phylo correctly SKIP on `fixture_asv`.

**Closed here. What remains is two small corrections, then product scope — not fixes:**
- **The phylo guard is a honesty bug, of the family we chased all along.** The UI tells the
  user two tips suffice (`seq_count < 2`); the aligner refuses below four. A user with three
  sequences passes the UI guard, starts phylo, and the stage blows up INSIDE with "mínimo 4" —
  after waiting through QC, preprocess and analysis. That is a false "you may proceed" revealed
  only downstream, the "server did not respond" pattern exactly. The real number is MEASURED
  this session (`fixture_asv` at 3 hits the floor of 4), not guessed. Next session: move the
  guard to 4 with a check that refuses the 3-tip case AT THE DOOR instead of at the aligner.
- **`phylo/asv/` is written but never exercised.** The per-set branch added this session was
  proven for `otu` only — no fixture ASV with ≥4 sequences exists to run it. This is the 717
  lesson pointed at this session's OWN work: a golden proves what it exercises, and this one
  does not exercise ASV. The `asv` resolver and writer path exist and look right, in the same
  state the deferred callbacks were in before their anchor — written, plausible, unmeasured.
  Recorded here with its true nature: **`phylo/asv/` written but unexercised — needs a fixture
  ASV with ≥4 sequences to prove.** It proves for free the day a larger ASV dataset lands.
- **`update_qc_stats`** — the last small, unblocked item, still open. With it and the guard
  closed, the data layer and the UI are essentially complete.
- Beyond those, product scope, not correction: the ASV living-list awaiting a real ASV dataset,
  validation on varied data, the push once the supervisors sign off, and the Applications Note
  benchmark.

## 2026-07-21 — The per-feature taxonomy summary: a NEW deliverable, single-sourced, and a cross-metric bug caught in the building.

**One row per feature, both evidence families side by side, no blended score.**
`taxonomy_summary.csv` is now written by `run_taxonomy_pipeline` next to hits/consensus: per
feature, the consensus call (LCA taxon + rank + reliability), then the best ALIGNMENT hit
(source, taxon, identity) and the best SINTAX hit (source, taxon, confidence) in SEPARATE
columns. There is deliberately NO cross-metric winner — identity and bootstrap are different
scales, and collapsing them into one "best" is the Phase-3 bug. When the two families disagree
(fixture OTU3: NCBI says *Aspergillus flavus* at 96%, SILVA says *Gadus morhua*), the reader
sees both and decides; the table never hides the disagreement behind a single number.

**Single-sourced, the Phase-2 principle: the pipeline writes the file, the UI renders THAT
file, the download hands over THAT file.** New card on the Databases page reads
`taxonomy_summary.csv` as-is (no recompute) and the download button sends the file itself
(`dcc.send_file`), so screen and export are the same bytes — and both resolve through
`_resolve_output_dir` with a `store-project` fallback, so a reconstructed session does not blank
them (the restore discipline the harvest just established, applied to a new pair at birth).

**A cross-metric bug, caught by building the fixture OTU set and reading it.** The first cut
split the two families by "has a confidence value" — and every OTU came back with
`sintax_source=NCBI, sintax_confidence=717`. That 717 is NCBI's BLAST *bitscore*: the record's
`confidence` field falls back to bitscore for aligners (`_normalize_source_row`), so keying on
its presence mislabels an alignment as a SINTAX call. The honest discriminator is the one the
`best_alignment_record` docstring already states — SINTAX never aligns, so it carries NO
identity. `best_sintax_record` now excludes any record with an identity, and NCBI/BOLD are
cleanly on the alignment side only. The bug was invisible in fixture_asv (SINTAX-only, no
aligner to mislabel) and only surfaced on an OTU set with NCBI — the measure-against-the-real-
artifact lesson again: the ASV anchor alone would have frozen the mistake.

**Contracted in the golden for all three sets, and the pin proven to bite.** Backfilled the
summary into the frozen run dirs by reconstructing records from `source_assignments.csv` (a
1:1 serialization of `records_by_asv`) and running the SAME builder — verified byte-identical
to the raw-collector path for fixture_asv, so it is the pipeline's own output, not a second
implementation. `taxonomy_summary.csv` added to `golden.py`, frozen for fixture/real (otu) and
fixture_asv (asv); perturbing a run-dir summary makes `check` FAIL (`CONTENT CHANGED`),
restoring makes it pass. Strong proof in `tests/test_taxonomy_summary.py`: records collected
from the raw SINTAX results by the pipeline's own collectors, run through the builder,
reproduce `golden/fixture_asv`'s summary byte-for-byte. Full suite 429 passed / 3 skipped;
`golden.py check all` clean on all three.

**Harvest and derivation done. Remaining: phylo (no-network writer, check-fails-first
discipline) and `update_qc_stats`.**

## 2026-07-21 — ASV harvest CLOSED. The conclusion is about the list, not the code: every site shrank when measured, and always for the same reason.

**Four sites of blocked ASV work were on the registry; measured against the fixture_asv
anchor, all four came in smaller than filed — and the cause was identical each time.** The
entries were written before the anchor existed, so each was a guess at scope with no artifact
to check it against. The guess ran wide every time:

- **Analysis residual** — filed "six residual callbacks", was ONE resolver swap. Behind the
  six sat two resolvers; only `_analysis_metric_paths` carried the `otu` assumption,
  `_find_abundance_matrix` was already set-adaptive.
- **Occupancy** — filed deferred-whole "restore + right-set proof", was restore only. The
  selector already passed its value straight to `analysis_metrics_paths`; the right-set half
  was never broken.
- **Hits** — filed as an Eixo A right-set selector problem, was the Eixo B restore only.
  `_load_hits_frame` already threaded the set through `taxonomy_file`.
- **Consensus** — same as hits: filed right-set, was restore only.

**The through-line: a list written without the artifact that could verify it will overstate,
because it is recording fear, not measurement.** Three of the four had a set-honoring path
that was already correct — the registry called it broken because, blind, "the selector might
be wrong" is the safe thing to write down. Only the anchor could turn "might" into "is" or
"isn't", and every time it said "isn't". This is the same lesson as the fixtures (author's
fixture inherits author's belief) pointed at a work list instead of a test: the estimate and
the check must come from the same measured artifact, or the estimate is just the belief.

**So the discipline for the registry, recorded as the harvest's conclusion:** a list of
blocked work exists to keep the SITES in view — so none is silently dropped — and never as an
estimate of the effort each will take. Effort is unknowable until there is an anchor to
measure against; until then the only honest field is "blocked, and why", not "how big". Read
the registry as a map of where to look, not as a forecast.

**What the harvest delivered.** `fixture_asv` is now a five-layer anchor (qc, preprocess,
analysis, dada2, taxonomy); the six Analysis callbacks, occupancy, hits and consensus all
reconstruct from disk and honor the selected set, each proven byte-identical to golden with
its wiring seen to fail first. `_download_hits` got the single-source fix alongside hits — the
export reads the same reconstructed dir as the screen, so the two cannot diverge on a restored
session (the Phase-2 two-ledgers bug in its UI form).

**Not in the harvest — the two that remain, with their disciplines:**
- **The derivation** (next session) — one row per feature, NEW build not a restore. Design and
  site fixed: a file WRITTEN BY THE PIPELINE, contracted in the golden, UI rendering that file
  rather than recomputing. Columns: consensus taxon (LCA), best alignment hit (source, taxon,
  identity), best SINTAX hit (source, taxon, confidence) — SEPARATE, no cross-metric winner.
- **Phylo** — a no-network writer, and it gets the full new discipline: golden `check` fails →
  change the WRITER → check passes → only THEN freeze. Never freeze first.
- **`update_qc_stats`** — still open.

## 2026-07-17 — ASV harvest 3/3, step 2: hits/consensus restored — and, measured, the scope was restore only.

**The last two deferred callbacks, and the same finding as occupancy: the right-set half was
never broken.** `_render_hits` and `_render_consensus` were the two SELECTOR callbacks
`test_databases_restore.py` left out — proving they reconstruct the RIGHT set was the Eixo A
"otu-hardcoded" problem, unprovable without an ASV golden. With `golden/fixture_asv/taxonomy`
now frozen (step 1), I could finally measure, and the set-honoring was already correct:
`_load_hits_frame` / `_find_consensus_csv` thread `feature_set` straight through
`taxonomy_file`, which resolves `databases/<set>/…` and returns nothing when the set is absent.
The only real gap was the Eixo B restore — both callbacks read `output_dir` off the per-session
`store-run-config`, so a fresh tab blanked them. So the fix is the plain restore wiring, nothing
about the selector: `_resolve_output_dir(run_config_data, project_data)` + a `store-project`
State on each, and the same on `_download_hits` so the export cannot diverge from the screen on
a reconstructed session.

**Proven, strong form.** `tests/test_databases_hits_consensus_asv.py`: the reconstructed run
dir feeds the selected set's hits and consensus tables — asv byte-identical to
`golden/fixture_asv` (hits and consensus), and `otu` on an asv-only run yields nothing (the set
is honored, not defaulted). Wiring seen to fail first (both render callbacks did not declare
`store-project`), passing after; the two logic proofs pass either way, which is exactly the
occupancy result — the resolver was sound, only the callback could not see the project. Full
suite 423 passed / 3 skipped; `golden.py check all` clean on fixture, real and fixture_asv.

**Harvest done; the derivation is next, and it is a NEW build, not a restore.** One row per
feature carrying the consensus taxon (LCA), the best alignment hit and the best SINTAX hit in
SEPARATE columns — no cross-metric winner (the Phase-3 bug). Open decision, filed for its own
session: it must live as a file WRITTEN BY THE PIPELINE (contractable in the golden like
`taxonomy_hits.csv`, and the file is what the supervisors take), with the UI RENDERING that same
file rather than recomputing — one source, two consumers, the Phase-2 single-source-of-abundance
principle, so the screen table cannot diverge from the download.

## 2026-07-17 — ASV harvest 3/3, step 1: fixture_asv taxonomy frozen (SILVA+PR2), and taxonomy_hits contracted.

**Ran fixture_asv through databases and it fits the box.** qc→preprocess→analysis(dada2)→
databases with SILVA+PR2, ~37 s, no OOM (551 MB free after) — the marker-filtered references
(25 MB / 76 MB, already cached on disk) keep SINTAX inside RAM even at 2.8 GB. The stage wrote
`databases/asv/` with the full taxonomy contract, including `taxonomy_hits.csv`.

**Determinism gate before freezing, and it passed.** Two runs, byte-identical across all six
taxonomy contract files (consensus, source_assignments, source_status, conflict_report,
taxonomy_hits, taxonomic_resolution). SINTAX is seeded, so ASV taxonomy is a contract, not a
sample — safe to freeze, unlike the unseeded case that started this whole discipline.

**Sources: SILVA+PR2 only (option A), and the asymmetry is recorded as debt, not precedent.**
The OTU golden carries NCBI, whose public remote is not reproducible; it was frozen before the
QC/DADA2 determinism gates sharpened the rule, and survives only because golden checks a fixed
run dir. Freezing the ASV set clean (deterministic sources) rather than matching OTU's NCBI is
the disciplined choice; the `run_config` in each run's provenance makes the source difference
legible between the two. Noted in `golden.py` at the taxonomy spec.

**Deliverable contracted.** `taxonomy_hits.csv` is now frozen for both feature sets (otu in
fixture/real, asv in fixture_asv) — it is the supervisors' evidence table, so it enters the
net. `golden.py check all` clean: fixture, real (six layers) and fixture_asv (analysis +
taxonomy).

**Next in the harvest:** restore hits/consensus (Eixo B, measured = restore only), then build
the one-row-per-feature derivation over both sets — with the metric design decided: NO
cross-metric winner (that is the Phase-3 bug again). One row per feature carrying the consensus
taxon (LCA), the best alignment hit (source, taxon, identity) and the best SINTAX hit (source,
taxon, confidence) in SEPARATE columns, so a reader sees the call and whether the two evidence
families agree.

## 2026-07-17 — BOLD's positive path is not untested — it is BROKEN against the real output format. Reported, not fixed.

**The cheap pre-meeting probe found more than "never ran".** BOLD has produced zero
attributions in this project (COI-vs-18S marker mismatch every run), so `_read_id_engine_hits`
and `select_bold_top_hits` — the parse of a positive BOLDigger3 result — never executed, in
production or in any test (the existing BOLD tests feed already-parsed dicts and stub files,
skipping both). The task was to test them against a synthetic BOLDigger3-format result.

**Validating the synthetic against the REAL schema is what caught it.** The first synthetic
DuckDB used capitalised rank columns (`Phylum`..`Species`) and passed — but that was the code
agreeing with itself. The real BOLDigger3 3.x `id_engine_results` table (checked in
`golden_baseline/.../sanitized_input.duckdb`) emits the ranks in **lowercase**
(`phylum`..`species`). `select_bold_top_hits` looks them up via
`_BOLD_RANK_ORDER = ["Phylum".."Species"]`, finds none, and **blanks every rank** — a 99.5%
hit comes back with its `pct_identity` (read correctly, lowercase) but no taxonomy at all.
Verified directly: all six ranks empty for a 99.5% synthetic hit.

**So "BOLD functional" is broken, not merely unproven.** A real positive BOLD identification
would be silently stripped of its taxonomy. `_read_id_engine_hits` (the store reader) is
sound; the rank-collapse is the break, and it looks like a column-case fix — but it must be
proven against the real format, not a hand-capitalised fixture.

**Not fixed, per instruction.** `tests/test_bold_positive_parsing.py` records both halves
against the real lowercase schema: the reader passes; the rank-collapse is
`expectedFailure` (xfail — suite stays green) so the bug is pinned in code and flips to an
unexpected success the day it is fixed. For the supervisor conversation: the honest line is
"the reader works; the taxonomy parse is broken by a column-case mismatch and needs a fix
plus a real COI demonstration" — not "the path never ran".

**Separately, on the deliverable table:** `_download_hits` exports `{feature_set}_best_hits.csv`,
but it is the ranked EVIDENCE table filtered by the UI controls ("export what you're looking
at"), NOT a one-row-per-feature best-hit derivation. The name oversells it. The evidence
table is real and correct (per-feature × per-source, with `identity` and `confidence` in
SEPARATE columns — the Phase-3 metric distinction already honoured); the curated
best-per-feature derivation for supervisors does NOT exist yet and is a build, not a rename.

## 2026-07-17 — ASV harvest 2/3: occupancy's scope, measured, was restore only — not restore + set-proof.

**The registry is hypothesis, not inventory — occupancy narrowed too.** It was filed
deferred-whole as "Eixo B restore + right-set proof". Measured against the anchor, the
right-set half was never broken: `_render_occupancy` already passes its
`analysis-occupancy-set` selector value straight to `analysis_metrics_paths(dir, set)`. The
only real gap was the Eixo B restore — it read `output_dir` off the session store with no
`store-project` fallback, blanking on a fresh tab. So the fix is the plain restore wiring the
other pages got, nothing about the selector.

**Occupancy had no contract at all, so it got one.** `feature_occupancy.csv` was frozen for
no dataset — occupancy was never in the net. Un-deferring it, I froze `feature_occupancy.csv`
(otu for fixture/real, asv for fixture_asv) via the same absent-guarded analysis spec, so the
proof can byte-match and the metric now regresses like the rest.

**Proven.** `tests/test_analysis_occupancy_asv.py`: the reconstructed run dir feeds the
selected set's occupancy — asv byte-identical to `golden/fixture_asv`, and `otu` on an
asv-only run yields nothing (the set is honored, not defaulted). Wiring seen to fail first
(callback did not declare `store-project`), passing after. `golden.py check` clean on
fixture, real (five layers) and fixture_asv.

**Harvest remaining:** `_render_hits` + `_render_consensus` — the last, and the only one that
still needs a NEW frozen layer: run fixture_asv through databases, gate taxonomy determinism
(SINTAX seeded; decide sources, likely the OTU set for comparability, made visible by the
run_config in provenance), freeze `fixture_asv/taxonomy`, then prove. Its own session.

## 2026-07-17 — ASV harvest 1/3: the Analysis residual was ONE resolver, not six callbacks.

**The registry said "six residual callbacks"; the anchor let me check, and it was narrower.**
Behind the six selector-free Analysis callbacks sit two resolvers, and only one carried the
`"otu"` assumption:

- **Resolver A — `_analysis_metric_paths`** — hardcoded `"otu"`: on the fixture_asv run it
  returned `{}` (metrics/otu absent), blanking alpha / plots / upset. Fixed: resolve the
  feature set from what the run produced (`resolve_feature_set(None, outputs, output_dir)` —
  recorded sets, or a disk scan when the store is empty), then read `metrics/<set>/`.
- **Resolver B — `_find_abundance_matrix`** — was ALREADY set-adaptive by its fallback order
  (otu_matrix → otu_table → asv_abundance), so otu-table / sample-table already rendered ASV.
  Locked with a test, not changed — it was never otu-hardcoded. Claiming otherwise and
  "fixing" it would have been a change with no failing check under it.

So the residual is a one-line resolution swap on resolver A, and `chimera_stats` stays
OTU-only by nature (DADA2 removes chimeras internally) — resolver A correctly yields no
`chimera_stats_csv` on an ASV run, so `_render_chimera_stats` shows empty, which is right.

**Proven both directions against the anchor.** `tests/test_analysis_asv_residual.py`:
resolver A reconstructs `metrics/asv/alpha_diversity.csv` and `rank_abundance.csv` byte-for-
byte against `golden/fixture_asv` (seen failing as `{}` before the fix); resolver B locked to
`asv_abundance.csv`. The OTU restore stays green — `resolve_feature_set` returns `otu` for an
OTU run, so `test_analysis_restore.py` is unchanged. `golden.py check` clean on fixture, real
(five layers) and fixture_asv.

**Harvest remaining:** `_render_occupancy` (deferred-whole, unblocked by this same anchor —
next), then `_render_hits` + `_render_consensus` (need a frozen fixture_asv *taxonomy* layer,
their own session with its determinism gate on the taxonomy sources).

## 2026-07-17 — ASV golden frozen (fixture_asv). The harvest's anchor exists; DADA2 is deterministic, so it was safe to freeze.

**Determinism gate first, before freezing anything — the SINTAX lesson.** Two DADA2 runs
over the fixture produced byte-identical contract files (`asv_table.tsv`, `asv_sequences.fasta`,
`metrics/asv/alpha_diversity.csv`, `rank_abundance.csv`). DADA2's denoising is deterministic
here — no unseeded distribution to accidentally enshrine — so a frozen ASV golden is a
contract, not one sample of many. (If it had differed, freezing would have been blocked
until seeded, exactly as SINTAX was.)

**One spec, either method — `golden.py` made feature-set-adaptive by the absent-guard it
already had.** `freeze()` skips files that do not exist, so the `analysis` stage now lists
BOTH the otu/* and the asv/* contract paths: a VSEARCH run freezes the former (asv absent),
a DADA2 run the latter (otu absent). No branching, no second stage definition. DADA2 removes
chimeras internally, so there is deliberately no asv `chimera_stats` to mirror.

**Frozen as its own dataset, `fixture_asv`, and committed** (`.gitignore` un-ignores
`golden/fixture_asv/` beside `golden/fixture/`) so the ASV contract travels with the repo —
the feature-set-resolved readers can be checked on a clean clone, same reason `golden/fixture/`
is in. `golden.py check analysis --dataset fixture_asv` PASSES; the otu datasets (fixture,
real, five layers) are untouched — `no regressions`.

**This is the anchor, not the harvest.** With the ASV contract frozen, the next sessions are
pure consumers, each provable against it: (1) the six Analysis *residual* callbacks — swap
the `"otu"` constant for the resolved set, check they reconstruct `metrics/asv/*` on the
fixture_asv run; (2) the *deferred-whole* selector callbacks (`_render_hits`,
`_render_consensus`, `_render_occupancy`) — Eixo B restore + right-set proof. One per session,
each with its own failing-first check, all before phylo.

## 2026-07-17 — Viability probe: both unblocks run at fixture scale. The phylo finding is wider than the old note said.

**The question was never "can the 2.8 GB box do a real DADA2/phylo run" — it is "can it do
one over the fixture", and the answer to both is yes.** An ASV registry harvest needs *any*
ASV artifact, not a deep one; a phylo contract needs a small tree as well as a large one.

- **DADA2 on the fixture: runs.** Full qc→preprocess→analysis(dada2), `overall=success`,
  ~36 s, no OOM (516 MB free after). It already writes the per-set layout: `analysis/dada2/*`
  and **`analysis/metrics/asv/`** — the exact directory `analysis_metrics_paths(dir, "asv")`
  expects. So an ASV golden fits the existing pipeline with NO writer change. (One env note:
  Trimmomatic needs `TRIMMOMATIC_JAR_PATH` pointed at the repo jar off-Docker; not a blocker.)
- **Phylo on the fixture: runs.** MAFFT+FastTree+RAxML over the 4 fixture OTUs in 0.4 s. Cost
  in phylo is scale (thousands of sequences), and scale is not what the contract needs.

**The phylo finding corrects the registry note, and it is worse than "flat vs per-set".**
The writer puts the tree at `phylo/fasttree/tree.nwk` (flat, by tool). The disk reader
(`callbacks_phylo.py:530`) looks at `phylo/otu/tree.nwk` then `phylo/tree.nwk` — **neither
matches**. It is not that the reader wants per-set and the writer is flat; it is that the
tree's location diverges outright, and the writer has NO feature-set namespace at all, so an
OTU tree and an ASV tree would collide in one directory.

**Layout decided (for the later phylo session): per-set `phylo/<set>/`, tree at
`phylo/<set>/tree.nwk`, reader per-set-then-flat** (the `feature_sets.py` idiom, proven three
times). It aligns writer with what `:530` already reaches for, matches
`analysis/metrics/<set>/` and `databases/<set>/`, and dissolves the OTU/ASV collision. The
flat fallback is required: runs already on disk have flat `phylo/` and would stop rendering
without it.

**Order and a new discipline.** ASV harvest first — mechanical: DADA2 already writes
`metrics/asv/`, so it is freeze-and-prove with no pipeline-code change. Phylo after: it needs
a WRITER change, and phylo has no golden — the first write-side change with no net under it.
Mandatory order there: check seen failing (flat writer + per-set reader → tree not found) →
change the writer → check passes → only THEN freeze the golden over the new layout. Freezing
before deciding would enshrine the wrong thing — the QC lesson, restated.

## 2026-07-17 — UI Eixo B, page 4/4: QC reconstructs from disk. Eixo B complete across every page that had the bug.

**The last page, and the cleanest.** QC is pre-clustering and per-sample — no feature-set
concept, so no Eixo A entanglement at all; the whole disk-reconstructing surface is provable
now that the QC golden exists. Same Preprocess shape: `_qc_metric_paths` gains `project_data`
and a `latest_run_dir` fallback; two render callbacks now declare `store-project` —
`_render_qc_plots` (`qc_length_distribution.csv` / `qc_per_base_quality.csv`) and
`_render_qc_sample_table` (`qc_overview.csv`).

**One callback left out, by shape not by axis.** `update_qc_stats` is store-only by design:
it computes from the per-sample outputs dict in the store, not from a metrics CSV, and its
numbers (pass/fail, mean reads, mean GC) would need a semantic reconstruction from
`qc_overview.csv` / `qc_module_status.csv` — a third restore shape, not the metrics-path
read. Deferred and noted here (NOT in the ASV registry — QC has no feature sets; this is a
plain follow-up, unblocked, whenever). The stat cards stay blank on a cold load; the plots
and the sample table — the page's substance — reconstruct.

**Strong form.** `tests/test_qc_restore.py`: empty session stores + `store-project`, the
mechanism reconstructs and the bytes match golden for `qc_length_distribution.csv` and
`qc_overview.csv`; plus the wiring assertion. Seen failing, passing after. `golden.py check
all` fixture+real: five layers, `no regressions`.

**Eixo B is now complete** on every page that carried the session-restore bug —
Preprocess, Databases (selector-free), Analysis (selector-free), QC. What remains is not
Eixo B: the ASV registry (Eixo A, one harvest under an ASV golden) and phylo (no contract
yet — the last hole in the net).

## 2026-07-17 — QC golden frozen. The "degenerate length histogram" was never a defect — and the net now covers a fifth stage.

**The remembered defect does not exist, so there was nothing to freeze around.** An early
audit filed `qc_length_distribution.csv` as degenerate — "all reads in one bin at 256.0,
`mean_length=256` a placeholder, not measured" — and it sat on the cosmetic list. Before
freezing QC I checked it against a real run, because freezing a known-bad output would
enshrine the defect as contract — exactly what Phase 3 refused when NCBI died. It turned
out there is no defect:

- The raw reads ARE uniformly 256 bp — `5000/5000` in the fixture, `101190/101190` in the
  real input, measured straight off the FASTQ. FastQC itself reports a single bin
  (`Sequence Length Distribution: 256 → count`) and `Basic Statistics: Sequence length 256`
  (a single value, not a range). The one-bin histogram is the *truthful* picture of
  fixed-length reads, not a broken parse.
- `mean_length` is measured, not hardcoded: `qc/fastqc_parser.py` computes
  `Σ(length·count)/Σcount` over the parsed module, with `_midpoint` expanding any `"a-b"`
  range. The refactor that introduced `qc_metrics.py` / `fastqc_parser.py` rewrote the old
  parser and fixed this in passing; the audit note predates it.

So the planned sequence (fix → freeze → Eixo B) collapsed: no fix, freeze directly.

**What was frozen, and what was deliberately not.** QC is the first per-sample stage to
enter the net, but its CONTRACT is still per-stage — the four `qc/metrics/*.csv` the reader
consumes — so it fits `golden.py` unchanged. The per-sample FastQC `.zip`/`.html` are NOT
frozen: they carry archive timestamps and a version banner (non-content that churns every
run, the table.biom trap) and are intermediate, not contract. No QC metrics CSV embeds a
date, so the four are byte-stable. `golden.py check all` now runs five layers, fixture and
real, all PASS.

**One hole left in the net, not two.** QC was the only pipeline stage with no contract at
all — the same condition that blocks phylo. Freezing it leaves phylo as the single
remaining gap. The QC Eixo B restore now has a golden to prove against, next.

## LIVING LIST — Eixo A sites pending an ASV golden (append as each page leaves selector callbacks behind)

**What this is.** Every Eixo B page fixes the session-restore of its *selector-free*
callbacks (provable against the OTU golden) and LEAVES its *selector-driven* callbacks —
the ones whose correctness depends on the resolved feature set — because proving they
reconstruct the RIGHT set is the "otu-hardcoded" Eixo A problem, unprovable without an ASV
golden. Rather than hunt those sites page by page on the day the ASV golden lands, they are
collected here as they are left behind, so that day is a harvest, not an excavation.

**The unblock is a single event:** generate a complete ASV/DADA2 golden run (itself a
viability question on the 2.8 GB box — if it will not run, that is a finding about the
machine, not the code). Once it exists, every row below gets a golden-anchored check.

**Two categories, and they must not be merged — the ASV-day work on each is different:**

**A. Deferred-whole** — NOT touched this session, because the proof path runs through the
feature-set selector or through ASV-only territory. These still need their Eixo B restore
(the `store-project` + `_resolve_output_dir` wiring), deferred WITH the set concern rather
than applied unproven. ASV-day work: BOTH session-restore AND set-resolution, at once.

| left by | callback | reads | why whole-deferred |
|---|---|---|---|
| Databases (2/4) | `_render_hits` | best-hits table, per selected set | `databases-feature-set` drives it — right-set proof needs ASV golden |
| Databases (2/4) | `_render_consensus` | `taxonomy_consensus.csv`, per selected set | consensus is per-set, selector-driven |
| Analysis (3/4) | `_render_occupancy` | `occupancy_csv`, per selected set | the ONE feature-set selector (`analysis-occupancy-set`) |
| Analysis (3/4) | `_render_dada2_tracking` | DADA2 read-tracking | ASV-only, store-only, no `output_dir` path to reconstruct |
| Analysis (3/4) | `_update_analysis_stats` | store-recorded FASTA/consensus paths | distinct restore shape (file-paths-in-store, not metrics dir) + mixed OTU/ASV content — reapproach whole with ASV golden |

**B. Residual** — Eixo B restore DONE and PROVEN this session, but the code carries an
`"otu"`-assuming resolver (`_analysis_metric_paths`), so on an ASV run these reconstruct OTU
rather than ASV. This is a latent Eixo A bug inside Eixo-B-complete code — the restore is
right and green. ASV-day work: only swap the hardcoded `"otu"` for the resolved set and
confirm the already-proven restore stays green. Less work, different in kind.

| left by | callbacks | residual |
|---|---|---|
| Analysis (3/4) | `_render_chimera_stats`, `_render_alpha_diversity`, `_render_otu_table`, `_render_analysis_sample_table`, `_render_analysis_plots`, `_render_upset` | reconstruct via `_analysis_metric_paths` / `_find_abundance_matrix`, both OTU-first; swap `"otu"` → resolved set when the ASV golden exists |

## 2026-07-17 — UI Eixo B, page 3/4: Analysis reconstructs from disk. Two categories opened in the registry; QC still last.

**The complex page, the finer line — drawn before touching it.** Analysis is the widest
render surface and the first where the provable/deferred line was not obvious. Mapped it
first, as instructed. Two resolvers feed the selector-free callbacks, and both got the disk
fallback: `_analysis_metric_paths` (otu-assuming metrics helper) and `_find_abundance_matrix`
(otu-first abundance table). Added a local `_resolve_output_dir` (session store → run_id-
ordered `latest_run_dir`) and wired `store-project` into six callbacks: chimera, alpha,
otu-table, sample-table, plots, upset.

**A presentation selector is not a feature-set selector.** `_render_otu_table` carries
`analysis-abundance-mode` (relative/absolute) — an orthogonal presentation axis, not
OTU-vs-ASV. Classifying it by the word "selector" would have deferred a callback that is
fully provable. The only feature-set selector on the page is `analysis-occupancy-set`
(`_render_occupancy`), and that one is deferred. Distinguishing the selector that picks a
feature set (blocked) from the one that picks a display mode (harmless) is what avoids both
the false-block and the false-advance.

**The registry now carries two categories, kept apart on purpose** (see LIVING LIST above):
- *Deferred-whole* — Eixo B restore NOT done: `_render_occupancy` (feature-set selector),
  `_render_dada2_tracking` (ASV-only, no disk path), `_update_analysis_stats` (distinct
  restore shape — store-recorded FASTA paths, not a metrics dir — plus mixed OTU/ASV; would
  cost a third restore pattern for half a callback, so deferred whole).
- *Residual* — the six above: Eixo B DONE and proven, carrying an `"otu"` constant. ASV-day
  work is a constant-swap, not a restore. Merging the two categories would, on ASV-golden
  day, hide which callbacks need a from-scratch restore and which need one line changed.

**Strong form, three frozen anchors.** `tests/test_analysis_restore.py`: with empty session
stores and only `store-project`, the mechanism reconstructs and the bytes match golden for
`chimera_stats.csv`, `alpha_diversity.csv` and `otu_matrix.csv`; plus a wiring assertion over
all six against the real dependency graph. Seen failing on the tree, passing after.
`golden.py check all` fixture+real: `no regressions`. Suite `415 passed` (412 + 3). The
callback-smoke test firing every rewired callback proves the six new signatures do not break.

## 2026-07-17 — UI Eixo B, page 2/4: Databases reconstructs from disk — the selector-free tabs, kept clear of Eixo A.

**Same class as Preprocess, wider surface.** The Databases render callbacks all read
`output_dir` off `store-run-config` (session) and blank on a fresh tab. Fixed through one
shared helper, `_resolve_output_dir(run_config_data, project_data)` — session store first,
then `latest_run_dir` — used by `_database_metric_paths` and by the inline `run_output_dir`
sites. Seven selector-free render callbacks now declare `store-project`: resolution,
confidence, conflicts, contaminants, prevalence, feature-comparison, db-visuals.

**Deliberately split along the axis boundary.** The two callbacks that carry the
`databases-feature-set` widget — `_render_hits`, `_render_consensus` — are LEFT OUT. Their
Eixo B restore is the same wiring, but proving they reconstruct the *right* set is the
"otu-hardcoded" Eixo A problem, unprovable without an ASV golden. Keeping them out is what
lets this session's check touch only session-restore and never the selector. The proof
path (`_database_metric_paths` / `_taxonomy_file` at the plain `otu` default) has the
widget nowhere in it.

**Strong form, three frozen anchors.** `tests/test_databases_restore.py`: with empty
session stores and only `store-project`, the shared mechanism reconstructs and the bytes
match golden for `taxonomic_resolution.csv` (resolution) and `conflict_report.csv`
(conflicts); `source_assignments.csv` (confidence) is the third frozen table the same path
serves. Plus a wiring assertion over all seven callbacks against the real dependency graph.
Seen failing on the tree (blank `{}`, `store-project` absent), passing after.

**The shared hardening paid out, as predicted.** This page inherited the run_id-ordered
`latest_run_dir` for free — no new selection logic, no re-proof of the mtime trap; the
Preprocess session already closed it under all four pages.

`golden.py check all` fixture+real: `no regressions`. Suite `412 passed` (409 + 3). The
callback-smoke test firing every rewired callback with empty inputs is what proves the
seven new signatures do not `TypeError` in a browser.

## 2026-07-17 — UI Eixo B, page 1/4: Preprocess reconstructs from disk on a fresh session. QC held for last.

**The bug, in one sentence a user would recognise:** close the app, reopen tomorrow, land
on Preprocess — blank, though the run is on disk. The stage stores are per-session; the
three render callbacks read `output_dir` straight off `store-run-config` (session) and
returned `{}` when it was empty. This is the second half of the Results-page bug — the
disk path vs the store path — and the OTU golden already pins the numbers the page must
show, so the check could be the STRONG form, not merely "not blank".

**Two gaps, each seen to fail first.** LOGIC: `_preprocess_metric_paths` had no way to
reach disk — no `project_data`, no `latest_run_dir` fallback. WIRING: the three render
callbacks did not even declare `store-project`, so the callback could not reach the run
on disk once the helper could. Confirmed the wiring gap by reading the deps *before*
touching logic — the fix is a wiring change (add `State("store-project")` to three
callbacks), not internal logic, exactly the distinction that decides whether a fix is
four lines or a callback-graph change.

**The fix.** `_preprocess_metric_paths(preprocess_data, run_config_data, project_data)`
falls back to `latest_run_dir(project_data)` when the session `output_dir` is gone — the
disk path the Results page already takes. Three render callbacks now pass `store-project`.

**Discipline.** `tests/test_preprocess_restore.py`: strong-form (reconstructs AND the
`read_tracking.csv` bytes equal the frozen golden), plus a wiring assertion against the
real dependency graph, plus the adversarial run-selection case (below). Seen failing on
the tree (blank `{}`, `store-project` absent from deps), passing after. `golden.py check
all` fixture+real: `no regressions` on all four layers. Suite `409 passed` (406 + 3).

**Order for the remaining three, decided.** Databases → Analysis → **QC last**. QC last
because it has no golden, so its check can only be the weak form ("not blank") unless a
QC golden is generated or QC is treated apart (it is per-sample, not per-feature-set) —
a three-way decision that is easier once the Eixo B pattern is proven on two golden-backed
pages. Databases before Analysis to keep the axes clean: Analysis is where Eixo B meets
Eixo A (the feature-set-selector widgets are "otu-hardcoded" territory, unprovable without
an ASV golden), and Databases is the more contained Eixo B page.

## 2026-07-17 — Hardening: latest_run_dir picks the newest run_id, not the newest mtime. The restore's silent-corruption source, removed.

**Filed on its own, not under the Preprocess page, because it is shared and outlives that
page.** `ui.runtime_state.latest_run_dir` is how a fresh session finds the project's run
on disk — it feeds Preprocess's restore, and equally the Project-page restore
(`restore_run_state` → `callbacks_project`), and it will feed the other three Eixo B pages.

**What was wrong.** It selected `max(runs, key=mtime)`. mtime is not identity: a re-freeze,
a copy, or an editor touching a file inside an OLD run bumps that run's mtime above the
genuine newest, and the restore then silently rebuilds the page from the stale/junk run.
This is the bug that does not appear until the day you copy an old run — and then it is a
page reconstructed from the wrong data, green, with no error.

**The fix removes the source rather than patching the symptom.** Select `max(runs,
key=name)`. The directory name is the run_id — the UTC creation timestamp (`timestamp_slug`)
— which is immutable and whose lexical order IS chronological. There is nothing left to
corrupt.

**Proven, not asserted.** A decoy run with an OLDER run_id but a deliberately newer mtime:
mtime-max picked the decoy's garbage before the fix, the real run after. Seen to fail, seen
to stop. The run-listing that surfaced this (ten dirs under `runs/`, several test/junk)
also confirmed the OTHER half is safe by construction: `latest_run_dir` is scoped to the
project's own slug, so cross-project orphans cannot be picked at all — the check pins that
too, with a cross-project decoy that is correctly ignored.

## 2026-07-17 — Gate CLOSED: a run now records its own config in progress.json. Two config-different runs are distinguishable.

**The mandatory pre-UI gate is closed.** The open item from the fixture entry below
("the run should write its own `run_config`") is done, and it was done first because
until it closed, a golden diff could not tell a config change from a regression.

**The contract, mapped before touching code.** `progress.json` is written at init in
`_run_pipeline_thread` (`ui/callbacks_progress.py`) and carried only `run_id`, per-stage
records and logs. `serialize_run_config` existed in `ui/runtime_state.py` and captured
the config, but **was never called from the thread nor written to disk.** So the run
recorded status but not recipe.

**The fix (`ui/callbacks_progress.py`, +36).** A new `_run_provenance()` writes a
`run_config` block into progress.json **at init** — before any stage — so it survives a
run whose tools never ran (same principle as the init write itself): `db_sources`,
`min_unique_size`, `analysis_method`, `branch`, `markers`, `primers` (fwd/rev), `ncbi_mode`.

**It records the REQUESTED db_sources, not the post-existence-filter set** the Databases
stage computes. Deliberate, and documented in the docstring: the requested set is
deterministic at init and survives a crash; the resolved set is only known mid-stage.
Do not "upgrade" this to the resolved set later — it would move the block out of the one
place that is crash-proof.

**Discipline held.**
- Check seen FAILING on the tree without the init line, for the documented reason:
  `KeyError: 'run_config'` — the real progress.json had no recipe.
- Check PASSING with the fix. `tests/test_run_provenance.py` — anchored on the real
  artifact: it drives `build_stores` (the helper `run_pipeline.py` uses) and the real
  `_run_pipeline_thread`, every stage disabled so no tool is needed, then reads the
  progress.json the pipeline wrote and asserts two runs differing only in `--db-sources`
  are distinguishable. Not a hand-written fixture.
- Full suite `406 passed` (was 403 + 2 new + 1). `golden.py check all` on **fixture** and
  **real**: `no regressions` on all four frozen layers — expected, since progress.json is
  not a frozen file and the change touches no runner or stage output.

**Known item, named not fixed (per instruction).** No `PROVENANCE.txt` is produced by a
real run — only `golden.py freeze` writes one (stage/dataset/source), and `golden_baseline/`'s
was hand-written. Any doc or overview that lists `PROVENANCE.txt` as a normal run output
(the repo overview did) is describing something the pipeline does not emit; it will mislead
a user who goes looking for it. Decide later whether the run should emit its own PROVENANCE
or whether the docs should stop promising one. Not touched now.

## 2026-07-17 — Pre-commit audit: a 2.3 GB near-miss, and the commit order is inverted by the import graph

**Nothing committed. The audit found one thing that had to be fixed before any `git add`,
and three entanglements that make the planned commit sequence impossible as specified.**

### Clean

No credentials (every hit is a reference to an env var, a test placeholder, or docs — `.env`
is ignored and stays ignored). No absolute paths, no username, no personal email anywhere in
the candidate tree. `runs/`, `data/`, `fixtures/`, `golden_baseline/` all correctly ignored.

### The near-miss: `git add .` would have staged 2.3 GB

    databases/bold/BOLD_Public.03-Jul-2026.parquet   2.3 GB   matched by NO pattern
    pr2_version_5.1.1_SSU_mothur.tax                  32 MB   `.tax.gz` was ignored; `.tax` was not
    databases/ncbi/lineage_cache.json                 12 KB   a rebuildable cache

GitHub refuses files over 100 MB, and **no later commit undoes this** — git history is
permanent. Now ignored (`*.tax`, `*.parquet`, `*.snappy`, `databases/bold/`,
`databases/ncbi/`); verified the four `databases/*.py` modules stay visible. **2.3 GB → 872 KB.**

**The root cause is structural and is on the list, not fixed here: `databases/` is both a
Python package and the default DB_ROOT**, so multi-GB downloads land inside the source tree.
Code and data sharing one directory is how a single missed pattern becomes a 2.3 GB mistake.

### The commit order is inverted, and it is the architecture saying so

The planned sequence was machinery → pipeline layers → UI fix → rest of UI. Tested rather
than assumed:

1. **`scripts/run_pipeline.py:121-122` imports `ui.callbacks_progress` and `ui.runtime_state`.**
   The runner that produces every golden **is** the UI. So "machinery first, UI last" cannot
   work: no commit before the UI can execute a run, and therefore **no pipeline-layer commit
   is provable by its own golden until the UI lands.** This dependency is deliberate and
   correct — *"a runner that took its own path could pass while the app stayed broken"* — so
   the ordering must change, not the code.

2. **`scripts/verify.py:455` imports `analysis.results_summary`** (check (g)). It does not
   degrade — proven by hiding the module:

       ModuleNotFoundError: No module named 'analysis.results_summary'

   verify.py **crashes**, so checks (a)-(f) die with it. The instrument is broken until the
   UI-fix commit.

3. **The pipeline layers share files and cannot be split by stage.**
   `ui/callbacks_progress.py` drives all of them in one file (cutadapt/trimmomatic →
   preprocess, vsearch → analysis, taxonomy_runner + build_database_metrics → taxonomy/export,
   phylo_runner → phylo). `databases/database_metrics.py` serves taxonomy
   (`taxonomic_resolution`, `taxon_prevalence`) **and** export (`write_biom`,
   `write_phyloseq_bundle`, `taxa_tables_all_ranks`). One commit per pipeline layer would
   mean splitting files, not selecting them.

**Corrected order, following the import graph rather than the narrative:**

    1. .gitignore hygiene            — tiny, protects every later commit
    2. scripts/golden.py + golden/fixture/  — no project imports; diffs a run dir standalone
    3. core/ + the stage runners     — by directory (they cannot split by stage)
    4. ui/ + app.py + run_pipeline.py — the commit where a golden becomes reproducible
    5. verify.py + results_summary + tests/ — (g) imports cleanly; everything now provable

### Open, and blocking a PUSH rather than a commit

`origin` is **https://github.com/JohnnyFarians24/PARAFISH.git** and its visibility could not
be determined here (`gh` unauthenticated). `golden/fixture/` carries the supervisors' data:
two sample ids (`aptl64b_02`, `aptl64f_01`), per-sample read counts, and the genera *Gadus*,
*Aspergillus*, *Melanogrammus*. That is small and not human data, but **it is theirs, and
publishing is not mine to decide.** Committing is local and reversible; pushing to a public
remote is neither. Resolve visibility + the supervisors' consent before any push.

## 2026-07-17 — Making the contract travel: the fixture IS deterministic, and the repo is the real hole

**The task was "confirm the fixture golden is byte-stable, then commit it so the checks run
on a clean clone". The first half is now proven. The second half turned out to rest on a
premise that is false, and that is the finding.**

### The fixture is byte-stable — proven, not assumed

An **independent re-run** of the fixture pipeline, diffed against the frozen golden:

    preprocess  identical
    analysis    identical
    taxonomy    identical      <- --randseed 42 holds across runs, as designed
    export      identical

The taxonomy being byte-identical on a second run is the SINTAX fix doing exactly what it
was for. Two things had to be separated first, and both were worth the run:

**1. A false alarm that was really a missing recipe.** The first re-run showed four taxonomy
files "changed". They had not: every biological number was identical (OTU1 *Gadus* 100.000,
OTU2 96.667, OTU3 *Aspergillus* 95.918, OTU4 *Melanogrammus* 99.638; `Consensus_Sources`
`NCBI|PR2|SILVA` throughout). The only delta was **BOLD's presence** — the golden was frozen
from a `silva,pr2,ncbi` run and the re-run used `run_pipeline.py`'s default
`silva,pr2,bold,ncbi,custom`. Re-running with the golden's own sources: byte-identical.

**So: `progress.json` does not record `run_config` at all, and `PROVENANCE.txt` records only
stage/dataset/source.** The run does not record how it was made, and the golden freezes an
output whose recipe is nowhere. A config difference is therefore indistinguishable from a
regression, and nobody — including us — can know which invocation reproduces a frozen run.
**Open item, and it is the next one:** the run should write its own `run_config.json`, and
`golden.py freeze` should carry it into `PROVENANCE.txt`.

**2. A real non-determinism: `table.biom` embeds a wall-clock timestamp.**

    frozen : "date": "2026-07-17T08:24:45Z"
    re-run : "date": "2026-07-17T09:51:33Z"

Its checksum could therefore **never** pass a re-run. This is the same defect
`conflict_report.csv` had — *a file that changes without its content changing cannot be
diffed, so a real change hides in the churn* — and it survived because **Phase 4's two-run
proof covered the nine COPIED contract files; `table.biom` is checksummed, not copied, and
was never in that diff.** The net had a hole exactly where it stopped copying.

**Fixed in the checker, not the writer, and the asymmetry is deliberate.** `conflict_report`'s
ordering was meaningless, so the writer was fixed. The BIOM date is *true*, and downstream
tools expect it; making an output lie about when it was written to keep a checker quiet is
the wrong trade for a platform whose argument is that its outputs are honest. So `golden.py`
hashes BIOM **content** (the `date` field dropped, keys canonicalised) and the field stays in
the file. Seen to ignore only what it claims to:

    date changed        -> IGNORED (same digest)
    a count 3960->3961  -> CAUGHT
    a taxon fabricated  -> CAUGHT

### The real hole: the code is not in the repo either

`golden/` being gitignored was the *visible* half. Checking what a clone would actually get:

    UNTRACKED  scripts/golden.py            <- the freeze/check machinery: the whole net
    UNTRACKED  scripts/verify.py            <- all seven checks
    UNTRACKED  analysis/results_summary.py  <- the module this session fixed
    UNTRACKED  tests/test_results_summary.py
    UNTRACKED  databases/database_metrics.py
    UNTRACKED  ui/feature_sets.py           <- the resolver that was right all along
    UNTRACKED  core/run_registry.py
    ... 55 untracked .py files, 49 modified

**The last commit is the initial import.** So committing `golden/fixture/` alone would ship a
contract for code that is not there: a clean clone gets neither the golden, nor `verify.py`,
nor `golden.py`, nor the module under test. "The checks run on a clean clone" was blocked by
something one layer under the golden, and the gitignore was a symptom.

This is the same shape as every other finding in this log — the visible defect was a symptom
of one nobody had looked for — and it is the one that matters most, because **reproducible on
clone was the project's goal.** Ten sessions of making the numbers trustworthy do not survive
a clone that contains none of the instruments that made them so.

`.gitignore` now tracks `golden/fixture/` (176 KB, 26 files, no absolute paths, no dates, no
tool versions, no hostname — verified) and still ignores `golden/real/` (size, and it is real
data). That is necessary and nowhere near sufficient. **What to commit, and in what order, is
a decision left open rather than taken unilaterally:** 55 untracked files spanning work this
log has not audited is not a commit to make while nobody is looking.

State: verify **7/7** real · **7/7** fixture · golden **no regressions** on both datasets *and*
on an independent re-run · **403 pass, 1 skipped** (`duckdb` absent, pre-existing).

## 2026-07-17 — UI session 2: check (g) seen failing, then the layout migration. Phylo held back.

**The gate, executed in order.** Check **(g) the Results page reads this run** was written
first and **seen failing on the frozen real golden run**, before a line of the fix:

    FAIL  (g) the Results page reads this run
          - clustered_read_total -> None, chimera_stats says 154223
          - species_classified_total -> None, taxonomic_resolution says 12
          - dashboard[aptl64b_02].richness -> 0, alpha_diversity says 9
          - dashboard[aptl64f_01].richness -> 0, alpha_diversity says 2
          - dashboard pct_species is 0 for every sample, yet 12 reads reached species

    6 passed · 1 failed

(g) is deliberately unlike (a)-(f): they compare two files, it compares **a file to the code
that reads it** — the gap where a correct pipeline and a blank screen coexist.

**The migration.** `database_metrics_paths(databases_dir, feature_set="otu")` now mirrors
`analysis_metrics_paths` exactly — per-set dir first, flat second — and a new
`taxonomy_table_path` gives non-UI readers the on-disk half of what
`ui.feature_sets.taxonomy_file` does for the UI (`analysis/` must not import `ui/`). The six
`results_summary` paths and the three `callbacks_databases` sites now route through them.
`callbacks_databases.py:265` needed **no change at the call site**: it always passed the
stage dir, and the resolver was the thing that did not know about feature sets.

**Nothing bled backwards** — the risk of "unifying" a resolver five callers already used
correctly:

    golden check all --dataset real     preprocess · analysis · taxonomy · export   no regressions
    golden check all --dataset fixture  preprocess · analysis · taxonomy · export   no regressions
    verify real 7/7 · verify fixture 7/7 · 402 pass, 1 skipped

(The 1 skip is `duckdb` missing in this env, pre-existing and unrelated.)

**The tests were the other half of the bug, and fixing the code did not fix them.** After
the migration `tests/test_results_summary.py` still passed — *because the resolvers fall
back to flat, so the lying fixture kept working*. The test would have passed with or without
the fix: **zero power to detect the defect it was meant to cover.** Fixed by moving the
fixture to the layout the pipeline actually writes, and by adding `GoldenLayoutTests`, which
takes its tree from `golden/` instead of from the test author's typing:

- `test_reader_sees_the_frozen_run` — the reader must return the frozen numbers.
- `test_the_fixture_layout_matches_the_pipeline_layout` — the hand-written fixture is pinned
  against golden, so it cannot drift back into agreeing only with its author.

**Both were seen failing before being accepted**, per the rule:

    revert the migration  -> FAIL: AssertionError: None != 154223
    flatten the fixture   -> FAIL: fixture writes taxonomy_consensus.csv at
                             'databases/taxonomy_consensus.csv', the pipeline writes it at
                             ['databases/otu/taxonomy_consensus.csv']

**A limitation, named: `golden/` is gitignored.** The contract is not in the repo — it is
real run output and lives only on this machine. So `GoldenLayoutTests` **skips** in a fresh
clone or in CI, and a skip there is *not* a pass: it means the contract went unchecked. The
suite that runs everywhere is still the one that can only prove the code agrees with itself.
How the golden contract travels (a committed miniature? checksums? a CI fixture derived from
golden?) is now an open item, and it is the difference between this discipline holding for
the project and holding only on this laptop.

**Phylo: held back, and this is an ordering rule, not a preference.**

> **No page is assessed before its stage has a golden.** The step before reading the phylo
> callbacks is to produce a run that exercises the stage and freeze it.

`callbacks_phylo` has the same flat-vs-per-set shape (`:39`, `:49`) and was **left untouched**.
It looks identical to what was just fixed, and "structurally identical, therefore the same"
is precisely the inference that produced the 401 passing tests — the fixture represented the
disk *because it ought to*. A reader without a contract is an unverified reader, however much
it resembles a verified one. If the pipeline cannot produce a real phylo run on this data,
that is a finding **about the stage**, and better learned now than halfway through assessing
its page.

## 2026-07-17 — PRINCIPLE: a hand-written fixture can only prove the code agrees with itself

**This is a rule, not the write-up of one incident.** It is filed here because it governs
every one of the ~93 callbacks still to be assessed, and because the incident that produced
it is the most dangerous class of defect this codebase has produced so far.

> **A test whose fixture is built by hand by the test's author proves only that the code
> agrees with itself. A contract test anchors on the real artifact the previous stage
> produces.**

The Results page read `databases/taxonomy_consensus.csv`. The pipeline writes
`databases/otu/taxonomy_consensus.csv`. `tests/test_results_summary.py::_run_tree` builds
its fixture at **the path the code expects** — so the test and the code shared one false
belief about the layout and agreed with each other perfectly. **401 tests passed while the
page was blank.**

**Why this is worse than having no tests at all.** No tests is honest: you know that you do
not know. A test whose fixture is invented by the author of the test is a lie with a seal of
approval — the instrument you consult to find out whether something is broken is actively
confirming that the broken thing is intact. The suite was not wrong by accident; it was
structurally incapable of being right, because it never touched anything the pipeline wrote.

**The asymmetry that makes golden files the contract:** a hand-written fixture *can* share
the code's hallucination — the same person, holding the same wrong belief, wrote both. The
pipeline's real output *cannot*, because it was not written by whoever wrote the reader.
That is the entire argument, and it is the tests' version of Rule 2 (*coherence is not
quality*): a fixture and a reader agreeing proves coherence between two things that came
from one head.

**Operationally, for the rest of the UI work:** a check that reads a path or a key must get
it from `golden/`, not from a tree the check itself mkdir'd. Where a fixture is genuinely
needed (speed, edge cases), it must be **derived from a golden artifact**, never typed from
the reader's expectations.

**Third incarnation (2026-07-17), and it proves the rule is not about CSVs — it is about
who built the fixture.** The BOLD positive-parsing probe: a synthetic DuckDB, hand-built to
test `select_bold_top_hits`, used capitalised rank columns because that is what the parser
reads — and it PASSED. The code agreed with itself, in a binary fixture this time. Only
checking the synthetic against the REAL BOLDigger3 DuckDB (`golden_baseline/…`), whose ranks
are lowercase, exposed that the parser blanks every real rank. Same failure as the 401 tests
and `test_results_summary` — author's fixture inherits author's belief — now shown to apply
to a DuckDB as squarely as to a CSV path. The fixture must be derived from, or validated
against, the real artifact; its file format does not exempt it.

## 2026-07-17 — UI Phase, session 1 addendum: the layout drift is systemic, and the store is what hides it

**The question: are the six broken paths specific to Results, or the same flat-vs-feature-set
drift elsewhere?** Swept every stage-directory path construction in `ui/`, `analysis/`,
`databases/`, `phylo/`, `core/`. **It is systemic — one incomplete migration, not a Results
bug.** The pipeline moved to one directory per feature set (`databases/<set>/`,
`phylo/<set>/`, `analysis/metrics/<set>/`); the readers did not all follow.

**Migrated, and correct** — `ui/feature_sets.taxonomy_file`, `analysis_metrics_paths`,
`callbacks_ordination` (:65-67, :91, :146-148), `callbacks_results_summary` (:353-355,
:535-537, :544, :556), `callbacks_analysis` (:62, :103). All resolve per-set first, flat
second.

**Left behind, flat only** — ~11 read sites across three modules:

| module | sites | store primary? | observed |
|---|---|---|---|
| `analysis/results_summary.py` | 6 (:88 :104 :129 :162 :213 :259) | **none** | **blank on golden, proven** |
| `ui/callbacks_databases.py` | 3 (:129 :265 :275) | yes, correct | latent |
| `ui/callbacks_phylo.py` | 2 (:39 :49) | yes, correct | latent, **unproven** |

**The shape of the answer is the useful part: the blast radius is decided by whether a store
masks the fallback.** `callbacks_databases` and `callbacks_phylo` are structurally identical
— read `metrics_files` off the stage record first (which the pipeline writes correctly),
fall back to a flat disk path (which is wrong). `results_summary.py` is **the only consumer
that takes `output_dir` and goes straight to disk with no store to mask it.** That is the
entire reason Results is the blank page and the others are not. Same bug, different exposure.

**So "latent" must not be read as "safe".** The masking store is a `session` store, and
`core/run_registry.py` exists precisely because those stores go empty on restart, in a new
tab, and on arriving at a page without having watched the run go by (DEVLOG 2026-07-14, T3).
**Every masked site becomes a blank site in exactly the scenario the store is known to fail
in.** The mask is made of the thing already documented as evaporating. These are not three
severities; they are one bug and an F5.

**A hole in the net, named rather than assumed.** The phylo claim above is **by construction,
not by evidence**: the writer is `output_dir / "phylo" / key` (`callbacks_progress.py:830`,
`:848`), the reader is `phylo/metrics/`. It could not be tested, because **the golden covers
preprocess/analysis/taxonomy/export and not phylo** — the real golden run has no phylo stage,
and the only runs on disk carrying `phylo/` predate feature sets and therefore have the flat
layout the reader expects. So phylo has **no contract at all**, and the check that would prove
this cannot be written against today's golden. That gap is now the thing to fix before phylo
is assessed, and it is recorded as unproven rather than counted as a finding.

**Consequence for the plan:** the fix is one migration applied to ~11 sites through resolvers
that already exist and are already correct in five places — not four page-by-page repairs. But
the sequence is unchanged and the gate holds: **a golden-anchored check, seen failing on
today's tree for the documented reason, before any path is touched.**

## 2026-07-17 — Why the golden net exists: the unseeded SINTAX, restated as method

The previous entry files "SINTAX was unseeded" under a list of fixes. That is the wrong
shelf, and the misfiling matters more than the fix. **This is not a bug we corrected; it
is the reason the method exists**, and it is recorded here as such so that nobody later
reads the golden discipline as ceremony.

What was actually true before `--randseed 42`: **the classifications were not results, they
were samples from a distribution.** The same reads, against the same reference, on the same
machine, produced different numbers every run. Those bootstraps set `Reliability` and are
compared against `--sintax_cutoff`, so a taxon sitting near the threshold could be **called
on one run and absent on the next, from byte-identical data**. Not a rounding artefact in a
report — a taxon present or absent. On a parasite-detection platform, that is the finding
itself changing its mind.

**Every way we had of looking would have missed it, and this is the whole point:**

- *Reading the code* could not see it. The code was correct in the only sense reading can
  check: it did what it said it did. `--randseed` was not passed wrong, it was not passed.
- *Unit tests* could not see it. There is no assertion to write. Each run's output was
  individually well-formed, internally coherent, and plausible.
- *A single run* could not see it — and this is the trap. Every run looked **perfectly
  good**. The defect had no appearance. It existed only in the relationship *between* two
  runs, which is a place no individual run can look.

It took **two runs over identical input and a byte-level diff** — 0.99 against 0.98, one
cell, one CSV. Nothing cheaper would have worked, because nothing cheaper compares a run to
another run.

**The counterfactual, stated plainly.** Had this project closed on the strength of code
review, passing tests, and runs that looked right — which is what closing normally means —
we would have handed the supervisors a platform whose numbers **nobody could reproduce, us
included**. A reviewer re-running it would get different taxa near the cutoff and would be
right to conclude the platform was unsound. The golden net is what stands between a
scientific instrument and a generator of plausible numbers, and the distinction is invisible
from inside any single run. That is the cost it saved; that is why the discipline is not
optional.

The corollary now governs the UI work: **a check you have never seen fail is not a check,
it is a hope.**

## 2026-07-17 — UI Phase, session 1: the data contract, and the Results page reads a layout that does not exist

**Not "score the page" — map the contract.** The recurring failure mode of this platform is
store/format mismatch: one module writes a shape, another reads a different one, `dict.get`
returns nothing, and the miss is silent. That is exactly what `class_` vs `class` was
(DEVLOG 2026-07-16), and the golden files are now a frozen contract, so the first question
is not "is the dropdown pretty" but **"do the paths and keys the UI reads exist in the
golden?"** They largely do not.

**The finding, by evidence rather than by reading.** `analysis/results_summary.py` run
against the frozen real golden run (`runs/_real/current`), which classified 9/9 OTUs with a
full Linnean backbone:

    clustered_read_total     -> None
    species_classified_total -> None
    sankey stages            -> ['Raw', 'Trimmed', 'Merged']        <- Clustered/Classified absent
    dashboard aptl64b_02     -> richness 0, shannon 0.0, pct_species 0.0
    dashboard aptl64f_01     -> richness 0, shannon 0.0, pct_species 0.0
    target 'Gadus morhua'    -> detected_in '—', prevalence None, reliability '—'

**Every number Phases 3 and 4 fixed is missing from the Results page**, and the cod the
pipeline correctly identified reads as *not detected*. The back end is right and the user
sees nothing — the exact way a working platform is judged broken.

**Root cause: the feature-set directory level.** The pipeline writes one directory per
feature set (`callbacks_progress.py:730` -> `databases/<set>/`,
`analysis_metrics.py:576` -> `analysis/metrics/<set>/`). `results_summary.py` reads the flat
pre-feature-set layout. Six of its eight paths cannot exist:

| pipeline writes (verified in golden) | `results_summary.py` reads | |
|---|---|---|
| `preprocess/metrics/read_tracking.csv` | same | ✓ |
| `analysis/otu_matrix.csv` | same | ✓ |
| `analysis/metrics/otu/chimera_stats.csv` | `analysis/metrics/chimera_stats.csv` | ✗ |
| `analysis/metrics/otu/alpha_diversity.csv` | `analysis/metrics/alpha_diversity.csv` | ✗ |
| `databases/otu/taxonomy_consensus.csv` | `databases/taxonomy_consensus.csv` | ✗ |
| `databases/otu/source_assignments.csv` | `databases/source_assignments.csv` | ✗ |
| `databases/otu/metrics/taxonomic_resolution.csv` | `databases/metrics/taxonomic_resolution.csv` | ✗ |
| `databases/otu/metrics/taxon_prevalence.csv` | `databases/metrics/taxon_prevalence.csv` | ✗ |

The two that work are the two written before feature sets existed. **The bug is not a typo;
it is a module that never learned a layout change**, and it degrades silently because
`_read_rows` returns `[]` for a missing file, which is indistinguishable from an honest
empty result — *the same sin as blastn exiting 0*, one layer up.

**A second site, and its severity is lower — recorded honestly rather than punchily.**
`ui/callbacks_databases.py:265` (`_database_metric_paths`) calls
`database_metrics_paths(Path(output_dir) / "databases")` without the feature set. Against
the golden run that returns `{}`; with `databases/otu` it returns both tables.
(`database_metrics_paths` is the one resolver that is not feature-set-aware at all — its
caller must supply the level, and this caller does not.) **But this is only the fallback.**
The primary path reads `metrics_files` off the stage record, and the pipeline writes that
correctly — verified in the golden `progress.json`:

    "taxon_prevalence_csv": ".../databases/otu/metrics/taxon_prevalence.csv"   <- correct

and `restore_run_state` hands those records back to the stores. So the prevalence card
works whenever the store is populated or restorable, and the broken fallback is reached only
when neither holds. It is a latent bug, not a blank page — unlike `results_summary.py`,
which takes `output_dir` and goes to disk **every time, with no store path to mask it**.
That difference is why Results is blank and Databases is not.

**The correct resolvers already exist and are used elsewhere**, which is what makes this a
drift rather than an oversight: `ui/feature_sets.taxonomy_file` (per-set first, flat
fallback) and `analysis_metrics_paths` (same pattern) both resolve correctly against the
golden, and `callbacks_results_summary.py:353` hand-rolls the same two-step fallback
correctly. Four conventions, three right, one module left behind.

**Why 401 tests pass while the page is blank — the important part.**
`tests/test_results_summary.py::_run_tree` builds its fixture at
`databases/taxonomy_consensus.csv` and `analysis/metrics/alpha_diversity.csv` — **the flat
layout the code expects and the pipeline does not write.** The test and the code share one
false belief, and agree with each other perfectly. The suite was not testing the pipeline's
output; it was testing a directory the test itself invented. Nothing ever compared either to
a real run. **A fixture written from the code under test can only confirm the code under
test** — this is the tests' version of "coherence is not quality" (Rule 2), and it is why the
golden files, not a fixture, are the contract.

**Not fixed in this session, deliberately.** The fix is small (route the six paths through
the existing resolvers, pass the feature set at `callbacks_databases.py:265`) and the
tempting move is to make it now. But the check that proves it must first be seen **failing**
on the current tree — otherwise it inherits the exact defect just documented: a fixture
agreeing with the code. Sequence: a golden-backed check that fails on today's `results_summary`
for the reason above, then the fix, then the check passes. Only then is the dropdown worth
looking at.

## 2026-07-16 — Phase 4 (export) CLOSED without code changes. Plan 0-4 complete.

**The question was whether `taxa_table_class`'s column offset was still a bug or a symptom
of the taxonomy Phase 3 fixed upstream. It was a symptom — but there were two distinct
problems wearing the same face, and separating them mattered.**

1. **A real, independent bug**: `database_metrics.TAXONOMY_RANKS` spells the rank `class_`,
   `community_analysis` keyed on `class`, the `dict.get` returned `{}` in silence and every
   read fell into `Unclassified`. **Already fixed before this plan started**
   (`canonical_rank` / `_RANK_ALIASES`), with tests pinning it.
2. **The symptom the plan describes**: `taxa_table_class` reading `Unclassified, 100%`. Not
   an offset — `tax_table.Class` was *genuinely empty*, because no Linnean source reached
   the consensus. Phase 3 fixed it upstream.

**The decisive evidence is check (c) passing on `golden_baseline`** — the pre-Phase-3 run
with the broken taxonomy. `taxa_table_class` already agreed with `tax_table` there; both
said empty. Had the offset still existed, the two would have disagreed. Diagnosis by
evidence, not by reading the code.

**Audited the instrument, not just the output.** Check (c) only ever tested *class* — so
all seven ranks were verified by hand against `tax_table`: kingdom, phylum, class, order,
family, genus, species all agree, all totalling 154 223. The rest of Phase 4's targets hold
too: `phyloseq/otu_table.tsv` matches the canonical abundance (9 OTUs, 154 223);
`table.biom` carries 154 223 and the harmonised lineage with `s__` empty where the LCA found
no agreement — NA, not invented.

**Nothing to fix, so nothing was touched.** Frozen: `golden/{real,fixture}/export`.

**Phases 0, 1, 2, 3 and 4 are closed.** The two that closed without code changes (2 and 4)
did so because the work had already been done upstream — which is what the phase ordering
was for.

## 2026-07-16 — Two permanent rules, the megablast trade-off, and a non-determinism

These are **rules, not fixes for one run**. Both were learned from blastn; neither is
about blastn.

### Rule 1 — judge an external tool by its OUTPUT, not by its exit code

`blastn` exits **0** having printed `(Severe Error) ... CPU usage limit was exceeded` for
every query and written an empty result file. `check=True` therefore saw success, and the
refusal travelled to `source_status` as `no_hits` — the one thing that column exists to
prevent. An exit code is a claim the tool makes about itself; the output is evidence.

The other half, which a naive version of this rule gets wrong in the opposite direction:
**an empty output is not automatically a failure.** A filter that legitimately passes
nothing and a crash produce the same empty file. Only the tool's own error output tells
them apart:

    empty output + error signature  -> FAILURE (refused / died)
    empty output + clean run        -> a real, honest, empty result

"Empty means broken" would turn every honest absence into a false alarm — the original sin
wearing the opposite mask. `core/process.py` encodes both halves (`run_tool`,
`find_failure_signature`, `ToolResult.ok`) so the rule lives in one place.

Applied beyond NCBI to `databases/custom_db.py`, which is the **exact twin**: same blastn,
same `check=True`, same blindness — and a 0-byte `custom_blast_raw.tsv` was already on the
fix plan's list. The remaining `check=True` call sites (vsearch, cutadapt, PEAR,
Trimmomatic, MAFFT, FastTree, RAxML, FastQC) are audited but **not** blanket-converted:
that would be fixing by assumption, which this plan forbids. Each needs its own evidence
of how it fails, and `run_tool` is what they move to as that evidence arrives. Two already
handle the signal case (`taxonomy_runner`, `dada2_runner` check for negative return codes
= OOM killer), which is the same rule discovered independently.

### Rule 2 — coherence is not quality

The five checks test whether the files agree with **each other**. They all passed on a run
whose only Linnean source had died: nothing contradicted anything, every rank was honestly
empty, `5/5`. **A coherent run can be a useless run.** Check (f) asks the question the
other five structurally cannot — *did anything actually deliver the goods?* — and any
future check suite needs at least one of its kind. Coherence checks can only ever say "no
lie was told"; they cannot say "something true was said".

### The megablast trade-off — the concrete number

Remote (default): **`task=megablast`**, which seeds on a **28 bp exact match**. Our
`perc_identity` floor is **90%**, where mismatches fall roughly **every 10 bp** — so a 28 bp
exact seed is unlikely to exist in a genuinely divergent hit, and megablast **can miss a
parasite at ~90% identity that blastn would find**. This is the sensitivity we are paying
for reliability, stated so nobody has to rediscover it.

It is paid because the alternatives do not run at all — measured, same 9 OTUs, same day:

    -task blastn -word_size 11   -> REFUSED (SIGXCPU on all 9)
    -task dc-megablast           -> REFUSED (SIGXCPU on all 9)
    -task megablast              -> 123 hits, 9/9 OTUs, ~3 min

**Where the sensitivity lives instead:** `PARAFISH_NCBI_LOCAL_DB=1` -> `task=blastn,
word_size=11`, on our own CPU, where no public quota can refuse it. That is the only place
the ~90% divergent hit is findable. **Do not "optimise" the remote default to blastn or
dc-megablast — it does not fail slowly, it fails completely.**

### SINTAX was unseeded — the taxonomy was not reproducible

The most serious of the three, and the golden net is the only reason it was ever seen.
Two fixture runs over byte-identical input, everything else matching:

    OTU4,SILVA,species,Gadus_morhua_(Atlantic_cod),,,0.99,high     <- run 1
    OTU4,SILVA,species,Gadus_morhua_(Atlantic_cod),,,0.98,high     <- run 2

SINTAX bootstraps by randomly subsampling k-mers, and vsearch's `--randseed` **defaults to
0, meaning "seed from a random data source"**. We never passed it. So the pipeline's
classifications were samples from a distribution, not results: **the same reads against the
same reference gave different numbers every run.**

This is not cosmetic. Those bootstraps set `Reliability` and are compared against
`--sintax_cutoff` — so a taxon sitting near the threshold can be **called on one run and
absent on the next, from identical data**. A reviewer re-running the pipeline could not
reproduce our numbers, and neither could we. Now `--randseed 42` (`SINTAX_RANDSEED`); any
fixed non-zero value would do, the point is that it is not 0.

Worth noting what this says about the method: a 0.99-vs-0.98 flicker in one cell of one CSV
is invisible to any amount of reading the code, and no test would have caught it — the code
was "correct" in the sense that it did what it said. It took two runs of identical data and
a byte-level diff.

### `conflict_report.csv` was non-deterministic

Caught by the golden discipline doing its job: two fixture runs over identical data, every
other taxonomy file byte-identical, and `conflict_report.csv` with the same rows shuffled.
`_build_conflict_report` walked `records_by_asv` in insertion order — i.e. the order the
sources happened to answer in — while the consensus beside it used
`sorted(records_by_asv.items())`. Now both sort. A file that changes without its content
changing cannot be diffed, which means nobody would notice it changing for a reason that
*did* matter.

### For the list (not now): the Linnean dependency is invisible

Removing SILVA/PR2 from `LINNEAN_SOURCES` was right — forcing their non-Linnean backbones
into Phylum/Class is what invented `Phylum=Opisthokonta`. The consequence to own: **the
Linnean backbone now rests on NCBI alone.** Without NCBI reachable there is no
Phylum..Family at all, and today a user discovers that from a failed run rather than being
told up front. Check (f) fails loudly, which is the floor, not the fix — the report/UI
should say it before the run, not after.

## 2026-07-16 — The NCBI refusal was our request, not NCBI's mood

**I blamed the server without auditing the request. The audit says the request was
wrong.** Same 9 OTUs, same query, same day, against remote `nt`:

    -task blastn -word_size 11   -> REFUSED, SIGXCPU on all 9      <- what we were sending
    -task dc-megablast           -> REFUSED, SIGXCPU on all 9
    -task megablast (default)    -> 123 hits, 9/9 OTUs, ~3 min

`word_size 11` against all of nt is a full blastn search — the most expensive thing you
can ask of a shared public quota, which is precisely what that quota exists to refuse.
Nobody chose this: `NCBIConfig.word_size` defaulted to 11 while `task` was never set, so
the search had blastn's cost under megablast's name. Remote now asks for `megablast` and
lets the task pick its own seed length.

**The rate-limit hypothesis was wrong too, and worth recording.** The requests were
already batched: `-query` is the whole multi-FASTA and blastn submits it as ONE job. The
nine identical errors are NCBI rejecting each query *inside* one job, not nine requests.
One run makes one request; retries are now the only way we could approach NCBI's
"once per 10 s", hence spaced growing backoff (30 s, 120 s, give up) rather than an
immediate retry — and giving up returns a **failure with the reason**, never a silent zero.

**blastn exits 0 when NCBI refuses it.** This is the load-bearing finding. It prints
`(Severe Error) ... SIGXCPU` for every query, writes an empty result file, and returns
**exit code 0** — so `check=True` never fires, `run_blast` returned `success=True,
hit_count=0`, and `taxonomy_runner` faithfully translated that into `no_hits`. The
refusal entered the system wearing the word for an honest absence. `run_blast` now reads
its own stderr for refusal signatures and fails loudly. Reconciliation's 0-byte rule was
catching this only by accident, downstream.

**Sensitivity, honestly.** megablast seeds on a 28 bp exact match; at ~90 % identity
(our `perc_identity` floor) mismatches fall every ~10 bp, so it *can* miss a divergent
parasite that blastn would find. dc-megablast is the textbook answer for that and the
public quota refuses it. So: remote (the default, per the supervisors' decision) uses
megablast because it is the only search that completes, and the **local db is where the
sensitive search is affordable** — `PARAFISH_NCBI_LOCAL_DB=1` opts in and gets
`task=blastn, word_size=11`, on our own CPU.

**Local BLAST is now opt-in and off by default.** It used to be selected automatically
whenever the files happened to be on disk, which silently swapped the source out from
under a run. The public remote nt is the source a reviewer can reproduce without our
filesystem; the local db is the emergency exit for when NCBI is down.

**Sixth check, mandatory: (f) a Linnean backbone reached the consensus.** The other five
test whether the files agree with each other, and they all passed on the run where NCBI
was refused — nothing contradicted anything, every rank was honestly empty, 5/5. That is
the one way this suite could mislead, so the question is now asked directly. On the
refused run:

    FAIL (f)  no Linnean source fed any feature's consensus (saw: PR2|SILVA) · NCBI=failed
              — Phylum..Family cannot be filled by SILVA/PR2, whose backbones are not Linnean

SILVA and PR2 are excluded from `LINNEAN_SOURCES` on purpose: their backbones are not
Linnean (PR2 has Supergroup/Division/Subdivision), and forcing them into those columns is
what invented `Phylum=Opisthokonta` in the first place.

## 2026-07-16 — Phase 3 (taxonomy) CLOSED and frozen

**NCBI cooperated with a well-behaved batched request.** `NCBI,ok` on the real dataset,
141 867 bytes of hits, `blast_no_hit.txt` **empty** — every OTU matched. The refusal was
never NCBI's mood; it was our `word_size 11` (see the entry above). Real dataset, 6/6:

    (a) read totals agree            all 11 sources = 154 223
    (b) otu_id_map.size              9/9 OTUs match
    (c) taxa_table_class             5 classes match
    (d) no invented middle ranks     no Opisthokonta/Amorphea/Obazoa/Craniata
    (e) source_status                NCBI=9 · PR2=9 · SILVA=9
    (f) Linnean backbone             NCBI · 9/9 features with Phylum..Family

The table this was all for:

    OTU1  Eukaryota  Chordata    Actinopteri      Gadiformes         Gadidae             Gadus
    OTU4  Eukaryota  Ascomycota  Eurotiomycetes   Eurotiales         Aspergillaceae      Penicillium coffeae
    OTU5  Eukaryota  Ascomycota  Dothideomycetes  Pleosporales       Massarinaceae       Pseudosplanchnonema phorcioides
    OTU6  Eukaryota  Chordata    Actinopteri      Gadiformes         Gadidae             Melanogrammus
    OTU7  Eukaryota  Arthropoda  Insecta          Lepidoptera        Saturniidae         Saturnia pavonia
    OTU8  Eukaryota  Chordata    Mammalia         Rodentia           Gliridae            Glis glis
    OTU9  Eukaryota  Ascomycota  Dothideomycetes  Mycosphaerellales   Mycosphaerellaceae  Nothopassalora personata

Every rank from Phylum to Family was empty before this; `taxa_table_class` said
`Unclassified, 100%`. It now resolves five real classes. `Consensus_Sources` is
`[NCBI|PR2|SILVA]` on all nine features — PR2 was harmonised, not replaced, and the table
says so rather than asking to be believed. Species stays empty where the LCA found no
agreement (OTU1/OTU2: *Gadus* genus, no species) — NA, not invented.

**Frozen:** `golden/{real,fixture}/taxonomy`. Golden rule held throughout — `preprocess`
and `analysis` PASS on both datasets; Phase 3 moved no number upstream. Tests: **399 pass**.

**Phases 0, 1, 2 and 3 are closed. Phase 4 (export) is next**, and its inputs are now a
frozen contract.

## 2026-07-16 — Phase 3 (taxonomy): the fixes, before NCBI would run on the real data

**The fabricated attribution — one line, and it explains the wrong species.**
`best_alignment_record` skipped records whose identity was `None`. BOLD writes its
non-identifications with `similarity = 0.0` — which is not `None`, so they scored; and
since SILVA/PR2 are SINTAX and carry no identity at all, BOLD's non-answer was the *only*
scoring record. Hence `Best_Source=BOLD, Best_Identity=0.0` on all 7 features while BOLD
had identified nothing and the species on the row had come from SILVA. **The consensus was
citing, as its evidence, the one source that had no evidence.** A record that named no
taxon, or aligned at 0, is not a hit.

**`Consensus_Sources`, a new column, because "PR2 was harmonised, not dropped" should be a
fact and not a promise.** `Best_Source` names the strongest *alignment*, so a SINTAX source
can never hold it once a BLAST source is present — SILVA and PR2 decided calls while being
invisible in the output. The column lists the sources that actually fed each feature's LCA.
On the fixture: `[NCBI|PR2|SILVA]` for every feature, `Best_Source=NCBI` at 100 %, 96.7 %,
95.9 %, 99.6 %.

This also killed a **false positive in my own check**: verify (e) had been asserting that a
source with assignments must reach the consensus, measured via `Best_Source` — so it
flagged "SILVA never reached the consensus", which is normal, not a bug. Participation is
now read from `Consensus_Sources`; attribution from `Best_Source`. Two questions, two
columns.

**Status honesty, second pass.** `_reconcile_source_status` only ever judged sources
claiming `ok`. NCBI labels itself `ok if hits > 0 else no_hits` up front, so a BLAST killed
server-side arrived already saying `no_hits` and was waved through — **a failure wearing
the words of an honest absence**, which is the exact sin this column was rewritten to stop.
It now judges every source that ran (only `skipped` is exempt), against assignments, marker
compatibility, and raw output. The real run now reads `NCBI,failed` off its 0-byte result
instead of `no_hits`. Also added: `not_applicable` for a marker the source cannot carry
(BOLD indexes COI; on 18S its 0/7 is not an absence, it is a question it could not answer).

**Linnean ranks, on the fixture, with NCBI alive:**

    OTU1  Eukaryota  Chordata    Actinopteri     Gadiformes  Gadidae         Gadus
    OTU3  Eukaryota  Ascomycota  Eurotiomycetes  Eurotiales  Aspergillaceae  Aspergillus
    OTU4  Eukaryota  Chordata    Actinopteri     Gadiformes  Gadidae         Melanogrammus

Phylum..Genus were empty for every feature before this. Species stays empty where the LCA
found no agreement — NA, not invented. No Opisthokonta, no Craniata.

**A limitation worth naming: verify.py passes 5/5 on the real run where NCBI died.** The
checks test *coherence*, not *quality*. A run with no Linnean source is perfectly coherent
and perfectly useless for Phylum..Family. The checks cannot be the only thing anyone looks
at, and `source_status` saying `failed` is what carries that signal.

**Open, and it is a platform question, not a bug:** the Linnean backbone currently depends
on a flaky remote service that rate-limits us. SILVA and PR2 were made to work locally by
cutting the reference to the marker + primers (788 MB -> 25 MB); the same trick is the
obvious candidate for a local BLAST subset, and would make Phase 3 reproducible instead of
dependent on NCBI's mood.

Tests: **396 pass**. Golden rule holds: `preprocess` and `analysis` PASS on both datasets —
Phase 3 moved no number upstream.

## 2026-07-16 — Singleton policy: retain, and it dissolves the second accounting

**Decision: `min_unique_size` defaults to 1 — singletons may seed OTUs.** Configurable via
`PARAFISH_MIN_UNIQUE_SIZE`; `core.config.MIN_UNIQUE_SIZE` is the one place it is decided.

**Why, precisely.** "Singletons are sequencing error" is folklore, and it is wrong about
the reads a floor of 2 actually discards. An error-derived read sits within 3% of the
sequence it is an error of, so 97% clustering absorbs it into that OTU whatever the floor
— it never seeds anything. What a floor of 2 *uniquely* discards is the read that is
globally unique AND >3% from everything else. That is not the error profile; it is the
rare-novel-taxon profile. On a parasite-detection platform that is the most expensive
false negative available, and it is unrecoverable after the fact. Time is the cheap
variable; a missed parasite is not repurchasable.

**This is not hypothetical — the fixture had one.** `aptl64b_02`, floor of 2:

    filtered 3969 -> mapped 3968, unmapped 1     (3 OTUs)
    filtered 3969 -> mapped 3969, unmapped 0     (4 OTUs)   <- floor of 1

That one read was globally unique and >3% divergent, so the floor barred it from seeding
and it then matched no OTU: it left the pipeline without appearing anywhere. With the
floor at 1 it founds OTU4 and gets counted and classified. The real dataset happened to
have zero such reads — the cost was luck, not design.

**The unexpected dividend: the two accountings collapse into one.**

    floor 2:  sum(size)=154 223   sum(cluster_size)=151 466   gap = 2 757
    floor 1:  sum(size)=154 223   sum(cluster_size)=154 223   gap = 0

With nothing excluded from clustering, the clustering count *is* the mapping count. The
147 010-vs-157 527 class of bug — the reason this whole plan exists — stops being
something we document and becomes structurally impossible. `cluster_size` stays as a
column: at floor 1 it is a tautology, at floor 2 it is the diagnostic.

**Cost, honestly:** clustering time, 57 s -> 247 s on the real run (4.3x), because 4 232
uniques are clustered instead of 1 475. A large host-dominated study may legitimately buy
that back with a floor of 2 — which is why this is a config parameter and not a code edit.
`read_tracking.csv` now carries `unmapped_reads`, so whatever the floor costs shows up as
a number instead of vanishing. That visibility is what makes the choice safe to expose.

**One default, not three.** It was hardcoded in `core/models.py` (2), re-hardcoded as a
fallback in `vsearch_runner` (2), and defaulted to 1 in the Setup page — so the "policy"
depended on which entry point you came in through. All three now read `MIN_UNIQUE_SIZE`.

**Correcting my own claim from the previous turn.** I reported the two floors as producing
"identical output". They do not, and I had compared aggregates (OTU count, read total)
rather than file contents. What is actually true: the *set of 9 OTU sequences* is
identical and the *multiset of abundances* is identical
(`[2,2,2,2,4,4,12,43,154152]`, total 154 223). What changed is `cluster_size` (converged
to `size`) and the OTU **ids**, permuted among equal-abundance ties because vsearch orders
by cluster size. Biology unchanged; labels and one column moved.

**And a method error.** I froze `golden/*/analysis` at the end of the previous session
*before* Phase 2's second deliverable — this policy — had been decided, then read the
resulting diff as a regression. It was not: it was the approved change landing on a
premature freeze. Analysis is re-frozen under the decided policy. The signal that
mattered was `preprocess`, which passed untouched. **A stage is not frozen until every one
of its deliverables is closed, not merely its checks.**

Tests: **392 pass**. `golden.py check all`: preprocess + analysis PASS on both datasets.

## 2026-07-16 — Phases 0 (safety net), 1 (preprocess) and 2 (analysis) closed

**The plan this follows was written against an older tree, and most of it was already
done.** Rather than take its word for it, Phase 0 built the net that answers the question
empirically. Result: on `golden_baseline` (the pre-fix reference run) four of the five
checks already passed. Phase 2's close criteria — `otu_id_map.size` == its otu_table row
sum, `chimera_stats.total_reads` == the otu_table total — hold at 157 527. Phase 4's
"column offset in the class collapse" was already fixed (`canonical_rank`). What the plan
called Phase 1's root cause ("integrate cutadapt before dereplication") was not the bug
either; see the previous entry.

**Phase 0 — four deliverables, all confirmed with real output.**

- `scripts/make_fixture.py` — 5 000 read-pairs/sample. seqtk is not installed; this
  samples with a fixed seed and *one* index set applied to both mates. Sampling the mates
  independently yields a fixture that silently fails to assemble; verified R1/R2 read ids
  are identical and the gzip output is byte-stable across rebuilds.
- `golden_baseline/` — the 120-file pre-fix run, kept out of `runs/`.
- `scripts/run_pipeline.py` — the pipeline had **no entry point outside the Dash UI**, so
  no run was reproducible. This drives the same `run_config_from_store` +
  `_run_pipeline_thread` the app drives, synchronously, to a fixed run id. A runner with
  its own stage order could pass while the app stayed broken. Fixture: **20 s**. Real: **57 s**.
- `scripts/verify.py` — the five checks, PASS/FAIL/SKIP (a SKIP is not a pass: a run
  without the Databases stage must not look like a clean bill of health).

**The net had a hole, and closing it found the biggest remaining bug.** Check (e)
originally walked `source_status`'s own rows, so a source that ran and was then dropped
entirely was *invisible* — it passed 5/5 on a run that names the wrong species. Judging
each source against its raw output on disk instead:

    FAIL (e)  NCBI: ran (blast_result.tsv, 9083 bytes) but is absent from source_status
              CUSTOM: ran (custom_blast_raw.tsv, 0 bytes) but is absent from source_status

`blast_result.tsv` holds 68 hits: OTU1 and OTU2 both *Micromesistius poutassou* at
99.296 % and 99.766 %. NCBI ran, produced exactly the right answer, and nothing consumed
it — while the consensus reports *Gadus morhua* from SILVA. The previous entry assumed
NCBI "is not being exercised here"; it was. **This is why phylum..family are empty** —
NCBI is the only Linnean source. That is Phase 3, and it is now the top of the list.

**Phase 1 — the primer fix, confirmed by a run rather than by reading the code.**

| | baseline | after |
|---|---|---|
| OTUs carrying TAReuk454FWD1 | **7/7** | **0/9** |
| OTU1 / OTU2 | 80 800/13 405 and 1 244/62 016 — one fish split in two | **collapsed**: OTU1 = 79 761 + 74 391 |
| `reads_with_primer` | empty | 99.98 % / 100 % |

The columns were never "unfilled": cutadapt passed through, so there was nothing to fill.
Same root cause as the split OTU.

**The ~22 k reads with no trace were the quality filter.** Not derep, not chimeras. It
runs in the *Analysis* stage, and `build_preprocess_metrics` only ever walked
`preprocess/`, so the waterfall stopped at "assembled" and the loss was never mentioned:

    assembled 179 605 − filtered 157 537 = 22 068   (+10 unmapped = 22 078)

`read_tracking.csv` now spans the whole pipeline. `build_preprocess_metrics` takes an
optional `analysis_dir` and the runner calls it a **second time** after Analysis — one
writer, two calls, rather than a second table that could drift. New columns:
`primer_trimmed_reads`, `filtered_reads`, `filter_discarded_reads`, `mapped_reads`,
`unmapped_reads`, `pct_filtered`, `pct_mapped`. `mapped_reads` is read from the otu_table
(the canonical basis) rather than recomputed. `failing_steps` now watches filtering — the
step that was eating the reads was the one nobody was watching.

**Deliberate deviation from the plan: no per-sample `dereplicated` / `non_chimeric`
columns.** The plan asks for the chain `... -> dereplicated -> non_chimeric ->
mapped_to_OTU`. Those are *pooled* operations, and `--minuniquesize 2` excludes reads
from clustering while `--usearch_global` counts them anyway. A per-sample "dereplicated"
column would therefore show a loss that does not exist — it would re-introduce the exact
two-accountings confusion the previous entry removed. That accounting is pooled and stays
in the vsearch pool log.

**Real dataset, every read accounted for:**

    input 191 410 -> trimmed 162 456 -> assembled 162 446 -> filtered 154 223 -> mapped 154 223 (+0 unmapped)
    per sample: filtered == mapped + unmapped   ✓ both

(`trimmed` drops further than the baseline's 188 355 because MINLEN=200 now applies to
reads that are ~20 bp shorter — the primer is gone. Legitimate, and the reason downstream
totals move.)

**Also deviating on `source_status`:** the plan wants BOLD's 0/7 called `failed`. It is
`no_hits`, and that is more honest — BOLD is COI-only and this is 18S data, so assigning
nothing is a true result. `verify.py` encodes the implemented rule (empty/absent raw
output ⇒ `failed`; real output ⇒ `no_hits`), not the plan's wording.

**Phase 2 closed without code changes**, which is the honest outcome: its criteria are
met on the regenerated real run — `otu_id_map.size` equals its otu_table row sum for
9/9 OTUs, and otu_table = otu_matrix = `chimera_stats.total_reads` = 154 223. The
`cluster_size` column stays: it is not the "second accounting" the plan wants deleted but
the diagnostic that makes the mapping/clustering gap visible, and the previous entry is
why. Nothing to fix, so nothing was touched.

**Frozen.** `scripts/golden.py freeze|check` — the contract files verbatim plus md5s for
the bulk FASTQ/FASTA, namespaced by dataset (fixture and real legitimately differ).
`preprocess` and `analysis` are closed for both datasets. Verified the check actually
fails on changed input rather than rubber-stamping it, which matters now: **Phase 3 must
not move a single number in either.**

Tests: **390 pass**. verify.py on the real run: (a) and (b) PASS at 154 223, (c)(d)(e)
SKIP (no Databases stage). **Phase 3 is next, and NCBI is the whole story.**

## 2026-07-16 — Singleton policy, decided and made visible (review #7, plan #5)

**The decision.**

> Singletons do not **found** OTUs, but they do **count** toward the abundance of OTUs
> founded by others.

`--minuniquesize 2` stays. This is not the contradiction it looked like. The review read
"derep has no size=1, so singletons were eliminated" and concluded the run had thrown
them away — but dereplication only decides what may *seed* a cluster. The mapping step
runs `--usearch_global` over the **full** pooled file, so those reads are still counted
against whichever OTU they match. On run 20260716T080902Z that is 10 527 reads: excluded
from OTU formation, present in `otu_table`.

**Why it serves the stated goal** (tell true absence from dropout): a taxon abundant in
one sample and seen once in another *is counted* in the second — 1, not 0. That is the
dropout case, and it works. What is deliberately given up is a taxon seen exactly once in
the entire run: it seeds no OTU and is lost. A globally-unique read is overwhelmingly
sequencing error, and letting it found an OTU is what produced the spurious singleton
OTUs this floor was added for.

**Coherence between the two halves is the thing to protect.** Raising `min_unique_size`
without knowing that the mapping still counts everything is precisely what let the
pipeline report 147 010 reads in some files and 157 527 in others. The policy is now an
output rather than folklore: `run_vsearch_pool_and_cluster` returns
`min_unique_size / pooled_reads / uniques_written / unique_seqs_discarded /
mapped_reads / unmapped_reads` and writes the policy into its log.

**Verified on the run — the accounting closes end to end:**

    pooled_reads           157 537
    unique_seqs_discarded   10 527   (kept out of clustering, still counted)
    mapped_reads           157 527   == otu_table total
    unmapped_reads              10   (matched no OTU at id=0.97)
    157 527 + 10 = 157 537 ✓

The 10 unmapped reads are the only ones that leave the pipeline uncounted, and they are
now named rather than missing. Tests: 390 pass.

**Note for the next run:** with primers removed (previous entry), the singleton picture
changes — part of the apparent uniqueness was the heterogeneous 5' spacer, not biology.
`unique_seqs_discarded` should fall.

## 2026-07-16 — Primers actually removed (review #3, #1)

**The diagnosis changed on inspection.** "cutadapt is outside the pipeline" is not what
was wrong. `run_cutadapt` *is* called (`callbacks_progress.py:221`), on the raw reads —
well before dereplication, so the ordering requirement was already met — and it uses
non-anchored `-g`/`-G`, which remove the primer **and everything 5' of it**, i.e. exactly
the heterogeneous spacer. The code was right.

**The actual root cause is one line of UI.** The preset dropdown shipped with
`value=""` — and `""` is the value of the option *"None — do not strip primers"*. So the
pipeline's default was *keep the primers*, `resolve_primers` returned `("", "")`,
`run_cutadapt` took its `_passthrough` branch, and the run recorded that as a success
with `primers_removed: 0.0`. An untouched control was indistinguishable from a deliberate
opt-out. This run: `primer_preset=None, primer_fwd=None, primer_rev=None`.

**Fix.** A new `"auto"` preset — now the dropdown's default — resolves the marker's
standard pair (`MARKER_DEFAULT_PRESET`, 18S → TAReuk). `""` stays a real opt-out and is
obeyed; an absent key (runs stored before "auto") is treated as auto. COI has no auto
default on purpose: Folmer and Leray are both standard and amplify different regions.
Guessing is safe *here* and nowhere else — cutadapt matches the primer as a sequence and
removes it only where it occurs, unlike the Analysis stage's blind length-strip.
`callbacks_setup` resolves "auto" the same way, so the preflight advises on the primers
the run will actually use.

**The prediction was falsifiable and it held.** Applying cutadapt to
`pooled_filtered.fasta` (the direct input to dereplication) and re-running
derep→cluster→chimera→map with the pipeline's own parameters:

    reads carrying the primer   157 537 / 157 537  (100%) — it was never removed
    OTU1 94 205 + OTU2 63 260 (split cod)  →  a single OTU with 157 439 reads
    run total                   157 527 → 157 527   (invariant (a) holds)

OTU1 and OTU2 were one *Micromesistius poutassou* split only by the 5' spacer
(GCATAGCA vs TCCTGAAC). They now collapse. The OTU *count* stays 7 because the other six
are the low-abundance contaminants, not because the merge failed.

**Not verified, and why:** `reads_with_primer`/`pct_primer` are filled from cutadapt's
`--json` report by `preprocess_metrics`, so they populate once cutadapt runs — but this
run's raw FASTQs are gone (`KEEP_INTERMEDIATES=0`; only the Trimmomatic-trimmed reads
remain), so preprocess cannot be re-run end-to-end here to show them filled. The
resolution logic is pinned by unit tests instead, including one that guards the actual
regression (the dropdown's default value). A fresh run is what will show those columns.

Tests: 390 pass.

## 2026-07-16 — Status = real result (review #2 rule 3, #5)

**Provenance.** Every source decided its own status from a *different* proxy, and none
of them was "did this source assign a taxon to anything" — the only question the column
claims to answer:

| source | old rule | proxy |
|---|---|---|
| BOLD | `"ok"` unconditionally | its parquet/xlsx **file existed** |
| NCBI | `ok if hits > 0` | BLAST's `hit_count` — rows, not usable assignments |
| custom BLAST | `ok if matched>0 else no_hits` | a match counter; 0-byte raw output still read as `no_hits` |
| SILVA/PR2 | `_classify_sintax_source` | counted real assignments — the only correct one |

That is how BOLD reported `ok, identificação BOLD concluída` on a run where all 7 of its
rows were `unassigned, identity 0.0`.

**Fix.** `records_by_asv` is the single source of truth — it is what
`source_assignments.csv` and the consensus are built from. New
`_source_assignment_counts` / `_reconcile_source_status` give it the last word: each
`source_status` entry is tagged with its record key and its raw output, and before the
CSV is written any source claiming `ok` with zero assignments is downgraded. Empty or
absent raw output ⇒ `failed` (a broken database, not an honest absence); real output ⇒
`no_hits`. `skipped` is left alone, so SILVA's out-of-memory message is not relabelled.

**Verified on run 20260716T080902Z** — BOLD went `ok` → **`no_hits`**, "correu mas não
atribuiu taxonomia a nenhuma das 7 features". That is correct rather than merely
different: BOLD is COI-only and this is 18S data. SILVA/PR2 now read `ok, 7/7 features
com taxonomia` and, thanks to the marker-filtered references, run locally (SILVA 788 MB
→ 25 MB).

**All five checks now hold at once on the regenerated run:**

- (a) otu_table = otu_matrix = chimera_stats = taxonomic_resolution = every taxa_table = **157 527**
- (b) every `otu_id_map.size` equals its otu_table row sum
- (c) `taxa_table_class` and `tax_table` agree
- (d) no invented middle ranks — Opisthokonta, Craniata, Amorphea, Obazoa all gone
- (e) `source_status` matches `source_assignments`: BOLD no_hits/0, SILVA ok/7, PR2 ok/7

Tests: 383 pass.

**Still open (untouched, later iterations):** cutadapt before dereplication (#3 — OTU1/
OTU2 are still one organism split by the 5' spacer), full read-tracking (#4), the
singleton policy (#5 — `--minuniquesize 2` still drops 10 527 reads from clustering
while the mapping counts them), and NCBI, which is the only Linnean source and is not
being exercised here, so phylum..family stay empty.

## 2026-07-16 — Harmonised taxonomic backbone (review #2 rule 2, #3, #4)

**Two bugs, one root: modules disagreeing about what a rank is.**

*(c) One rank, two spellings.* `taxa_tables_all_ranks` iterates
`database_metrics.TAXONOMY_RANKS`, which spells the rank `class_` (dodging the Python
keyword), and passes that string into `community_analysis._load_taxonomy`, whose
`_RANK_COLUMNS` is keyed `class`. A plain `dict.get` — so it never raised. It returned
`{}`, and `taxa_table_class.csv` reported 100% "Unclassified" for a run whose
`tax_table.tsv` said Craniata. Only `class` was affected: it is the one rank whose name
carries an underscore. Fixed with an explicit `_RANK_ALIASES`/`canonical_rank`, not by
duplicating the dict key, so `RANKS` stays the canonical seven.

*(d) Two non-Linnean backbones, both forced onto Linnean ranks.*

- PR2 v5 (`Domain;Supergroup;Division;Subdivision;Class;Order;Family;Genus;Species`) was
  mapped `("d", None, "p", None, "c", "o", "f", "g", "s")` — Division→phylum,
  PR2's Class→class. That is where Phylum=Opisthokonta and Class=Craniata came from.
- SILVA's `tax_silva` **declares no ranks at all**, and `silva_rank_labels` claimed
  `p, c, o, f` positionally plus `g` on the last-but-one.

Fixing PR2 alone just handed the middle ranks to SILVA: the run came back with
Phylum=Amorphea (a supergroup), Class=Obazoa (a clade), Genus=Teleostei (an infraclass).
Same fabrication, other source. Both are now cut back to what they actually declare:

    PR2   → d (Domain), g (Genus), s (Species);  everything between = NA
    SILVA → d (first field), s (organism name);  everything between = NA

Plus PR2's unresolved-lineage placeholders (`Craniata_X`, `*_XX`, `*_sp.`) are **blanked,
not dropped** — the nine levels are positional and removing a field would slide Genus
onto Family. `SINTAX_FORMAT_VERSION` → v4 to rebuild the caches, which still held v2's
`p:Opisthokonta`.

**Why SILVA's `g` looked right for so long:** for `…;Sphaeropleales;Monoraphidium;
Monoraphidium sp.` the level before the organism genuinely IS the genus. It is the genus
often enough to look correct and not often enough to be correct; SILVA declares no ranks,
so the position cannot tell that case from the cod's. The existing test asserted the
happy case and is now updated to pin the contract instead.

**Verified on run 20260716T080902Z** (re-ran clustering→mapping, taxonomy and both metric
builders):

- (c) `taxa_table_class` and `tax_table` now agree (both "no class"). Because the run
  legitimately has no class any more, that check is vacuous on this data — so the alias
  fix is pinned by a positive unit test (`Actinopteri,150`) rather than by the run.
- (d) Not just Opisthokonta/Craniata gone: **Amorphea, Obazoa and Holozoa too**. Zero
  invented middle ranks from either source.
- (a)/(b) still hold after the rebuild: everything 157 527, every `otu_id_map.size`
  equal to its `otu_table` row.

**The cost, stated plainly.** The consensus is now Kingdom + Species and little else,
because the only two sources that ran do not declare the middle ranks. That is honest
rather than good: the Linnean ranks must come from a Linnean source, and NCBI — which
has one — is contributing nothing because of review item #5 (`source_status` says `ok`
on 0 assignments). Restoring phylum/class/order/family properly means either fixing NCBI
(next) or giving PR2/SILVA their own rank columns in the consensus schema (Supergroup/
Division/Subdivision, and SILVA's rank file `tax_slv_*.txt`), which is a schema change
across taxonomy_runner/database_metrics/community_analysis/phyloseq. Tests: 376 pass.

## 2026-07-16 — Single source of abundance truth (review #2), on run 20260716T080902Z

**Provenance first.** Two accountings existed, and the reference run reconciles them to
the read:

    pooled_filtered.fasta                          157 537 reads
      --derep_fulllength --minuniquesize 2   →  "10 527 clusters discarded"
      derep/cluster/otus.fasta ;size= sum     →     147 010   ← CLUSTERING basis
      --usearch_global --otutabout            →     157 527 mapped (+10 no-match)
                                                             ← MAPPING basis (canonical)

    157 537 − 10 527 = 147 010 ✓        157 527 + 10 = 157 537 ✓

So the "~10.5k reads with no trace" were never lost: `--minuniquesize 2` drops 10 527
singleton *reads* before clustering, and `--usearch_global` then maps the full pooled
file — singletons included — back onto the OTUs. Review items #2 and #7 are one bug.

**Only two files were on the wrong basis.** `otu_matrix`, `alpha_diversity`,
`rank_abundance`, `taxonomic_resolution` and every `taxa_table` already derived from the
mapping table (157 527, verified). The offenders:

- `analysis/pooled/otu_id_map.csv` — `_write_otu_id_map` read `;size=` out of the
  `otus.fasta` header, i.e. the `--cluster_size --sizeout` value.
- `analysis/metrics/otu/chimera_stats.csv` — `chimera_stats` used
  `sum(cluster_read_counts(clusters.uc))`. Its own docstring claimed that sum was "the
  reads actually clustered (157k)"; it is 147 010, and that stale assumption is what let
  the bug survive an earlier fix.

**Fixes at the source.** `_write_otu_id_map(otus, otu_table, out)` now takes `size` from
the mapping table and is called *after* the mapping step (it used to run before that
table existed — which is exactly why it could not have used it). The clustering value is
kept as a new `cluster_size` column rather than dropped: the gap between the columns is
where read redistribution shows up, and it is now visible instead of contradictory.
`chimera_stats(..., matrix_path)` quotes the canonical total.

**One subtlety, handled rather than papered over:** chimeric variants are removed
*before* mapping, so their reads are absent from `otu_table` by construction — the
cluster map is the only place they are counted. The denominator therefore depends on the
basis: on `otu_table` it is `mapped + chimeric`; on the cluster fallback the sum already
contains the chimeras and adding them back double-counts. An existing test caught me
doing exactly that.

**Verified by re-running pool/cluster/map + both metric builders on the run:**

- (a) `otu_table` = `otu_matrix` = `chimera_stats.total_reads` (basis now `otu_table`) =
  `taxonomic_resolution` = all 7 `taxa_table_*` = **157 527**, identical.
- (b) every `otu_id_map.size` equals its `otu_table` row sum; total 157 527. The new
  column shows why they used to disagree: OTU1 clustered 132 828 → maps 94 205;
  OTU2 clustered 14 144 → maps 63 260.

**Still failing, by design — later iterations:** (c) `taxa_table_class` = "Unclassified"
vs `tax_table` Class = Craniata; (d) Phylum=Opisthokonta / Class=Craniata; (e)
`source_status` reports BOLD/NCBI/PR2 `ok` with 0 real assignments and custom BLAST
`no_hits` on a 0-byte raw file. Root cause of (c) already located: `taxa_tables_all_ranks`
iterates `database_metrics.TAXONOMY_RANKS`, which spells the rank `class_`, while
`community_analysis._RANK_COLUMNS` is keyed `class` — the lookup misses, returns `{}`,
and every read falls into "Unclassified". It hits `class` only, because it is the one
rank whose name carries the underscore. Tests: 368 pass.

## 2026-07-16 — Missing deliverables in Downloads (plan #5)

**What was actually wrong.** Mostly *exposure*, not production. `taxa_tables_all_ranks`
(7 ranks × absolute+relative), `write_biom` and `alpha_diversity`/`rarefaction` were all
already written to disk by `build_database_metrics` / the Analysis metrics — they simply
were not in `_EXPORTS`, the declarative list that drives the Downloads table in
`ui/callbacks_results_summary.py`. So they existed in the run directory and in the run
.zip, and were invisible in the UI.

The one thing genuinely absent was phyloseq. Note also that recent runs had **no**
`taxa_tables/` or `table.biom` at all — not a bug in those writers, but
`build_database_metrics` returning early because there was no `taxonomy_consensus.csv`:
every reference had been skipped for lack of RAM. Fixed upstream by plan #3, same day.

**New: `write_phyloseq_bundle`** (`databases/database_metrics.py`, next to `write_biom`).
Writes `databases/<set>/phyloseq/` with `otu_table.tsv`, `tax_table.tsv`,
`sample_data.tsv` and `load_phyloseq.R`. It is *not* redundant with BIOM: PARAFISH's BIOM
writes `columns: [{id, metadata: None}]`, so the sample groups and the control flags —
the two things every downstream comparison needs — do not survive the BIOM route. They
survive this one. Counts are exported raw: rarefying/normalising is the analyst's call
and phyloseq has `rarefy_even_depth`/`transform_sample_counts` for it. Unassigned ranks
are blank rather than "unclassified", which `tax_glom()` would otherwise treat as one
real taxon and merge unrelated features under.

**Verified in real R 4.5.0** (phyloseq itself is not installed here, so the script's
final `phyloseq()` call is unexercised): the script parses, and the three tables load
with the alignment phyloseq silently depends on — `rownames(otu) == rownames(tax)`,
`colnames(otu) == rownames(sam)`, blanks arriving as `NA`, `sam$reads == colSums(otu)`.
A mismatch there does not raise; it yields an object with fewer taxa than the run had.

**Downloads (`_EXPORTS`) gained six rows:** alpha diversity, rarefaction, relative
composition at genus and species, BIOM, phyloseq. Missing rows keep the existing
greyed-out-with-a-reason treatment; taxonomy-derived rows get a reason that says "no
taxonomy" rather than "Databases did not run", which would send the user to fix the
wrong thing. The phyloseq row links the script alone and says so — its three tables are
siblings on disk and travel in the run .zip (confirmed: all four land together in
`<run>/databases/metrics/<set>/`, which is what the script needs to run in place).

**Known gap, pre-existing:** `_EXPORTS` hard-codes the `otu` feature set, so a DADA2-only
run shows these rows as missing. It predates this change (the consensus/hits rows already
did it) and is untouched here.

Tests: `PhyloseqBundleTests` in `tests/test_database_metrics.py` (10); 364 pass.

## 2026-07-16 — Marker-filtered references: SILVA/PR2 run locally again (plan #3, option 1)

**Problem.** This box has 2.8 GB of RAM and ~0.7 GB free. VSEARCH `--sintax` loads the
reference plus a k-mer index (~3x the FASTA), so full SILVA asked for ~2.5 GB and PR2 for
~1.0 GB; the memory gate in `core/preflight.py` skipped both on every run. That left only
the remote sources — BOLD (COI-only, so no hits on 18S) and NCBI (~1 min/sequence, and it
returned a species with no lineage above it). The local, fast, full-lineage path was dead.

**Change.** New `databases/reference_filter.py` cuts a reference down to the region the
run actually amplified, before the memory gate ever sees it:

    SILVA 824 MB --(keep Eukaryota)--> 110 MB --(cut to the V4 amplicon)--> 27 MB   (29x)
    PR2   334 MB --(already euk-only)--------> --(cut to the V4 amplicon)--> 85 MB  (4x)

The amplicon is cut with the run's **own** primers (`PRIMER_PRESETS` / `primer_fwd`+`rev`),
so reference and query describe the same stretch of gene — which is also why this makes
SINTAX *more* accurate, not just smaller: a 380 bp query is scored against 380 bp
references instead of 1 800 bp whole-SSU sequences whose bulk the query never spanned.

Wired through `run_taxonomy_pipeline(marker=, primers=)` from both call sites
(`callbacks_progress`, `callbacks_databases`); `preflight_notes(marker_filter=)` now says
"will be reduced to your marker" instead of the (no longer true) "will be skipped".

**Verified on the real run** `runs/pr/20260709T083137Z` (12 OTUs), with 300 MB free:
SILVA and PR2 both `ok`, 12/12 classified each, full kingdom→species lineage,
`Reliability: high`, 7.8 s end-to-end, 258 MB peak RSS. Identified *Gadus morhua*
locally — no network. Build costs ~4 s and 29 MB RSS, cached next to the source and
reused thereafter (cache keyed by source mtime + primers + format version).

**Degrades, never fails.** Unknown marker / missing cutadapt / primers that match almost
nothing (< 20% yield ⇒ wrong marker for this database) each fall back one rung:
lineage+amplicon → lineage-only → the original file (gate skips it, as before). A
mixed-marker run gets no filter — there is no one amplicon to cut to.

**Bug found and fixed on the way.** `_parse_sintax_assignment` stripped whatever sat in
the last parentheses as a bootstrap. 7.7% of SILVA's eukaryote names carry a common name
there (`Gadus_morhua_(Atlantic_cod)`), and the cutoff-filtered column it reads by
preference has no bootstraps at all — so it amputated the species to `Gadus_morhua_` and
set the bootstrap to the string `Atlantic_cod`. Now only a numeric parenthetical is
treated as a bootstrap (`_split_taxon_confidence`). Latent until now precisely because
SILVA was always skipped.

**Notes.** SILVA is filtered to Eukaryota, so bacterial contamination in an 18S run will
no longer be called by SILVA — that is the intended trade for a reference that fits, and
NCBI still covers it. Tests: `tests/test_reference_filter.py` (16) plus
`SintaxParentheticalNameTests`; 354 pass.

## 2026-07-15 — Language uniformisation (EN) + shared bar theme (plan #4)

**Language.** Every user-facing string in `ui/pages/*.py` is now English; the pages had
PT/EN mixed on the same screen ("Parâmetros usados" next to "Read tracking"). Converted
titles, card headers, subtitles, help notes, placeholders, radio/checklist labels and
buttons across Results, Databases, Analysis, QC, Preprocess and Phylo. Verified zero
accented/PT strings remain in the page layer.

**Safe by construction.** Only display text changed. Dropdown/radio **values** were
already English internal keys (`Consensus_Kingdom`, `otu`/`asv`, `shared`/`unique`,
stage keys) and were left untouched, so no callback logic depends on the translated
labels. All six page layouts render; 333 tests pass.

**Shared bar theme.** `ui/plots.py::_theme` — the single styling entry point every figure
already goes through — gained `bargap=0.32` / `bargroupgap=0.12`, so bar charts read as
bars instead of one solid wall. Ignored by non-bar figures, so it is safe to apply to
every figure and needed no per-page changes.

**Header typography.** `.page-sub` dropped `font-family: var(--font-mono)` in
`assets/parafish_theme.css`, so page descriptions render as a normal sans subtitle
rather than monospace.

**Still open for this item.** Long multi-line help paragraphs in the *callback* layer
(empty states, log/warning text) remain Portuguese — deliberately deferred: they are
lower-visibility and riskier to bulk-translate. A central string constant/dictionary
(the plan's anti-drift measure) is not yet introduced.

## 2026-07-15 — Primer removal with cutadapt (plan #2)

**Problem.** The reproducibility block showed `primer_fwd`/`primer_rev` empty and primers
were only ever handled by a fixed-length `vsearch --fastq_stripleft/stripright` in the
Analysis stage — blind (strips N bases whether or not the primer is there), no degenerate
matching, and a no-op unless the user filled the fields.

**Change.** New `preprocess/cutadapt_runner.py` removes the forward primer from R1 and the
reverse from R2 on the *raw* reads, before Trimmomatic, using cutadapt's native IUPAC
wildcard matching. Wired into the Preprocess loop in `ui/callbacks_progress.py`: cutadapt
runs, then the primer-trimmed reads are fed to Trimmomatic via `dataclasses.replace` on the
sample's paths. Presets (`analysis.vsearch_runner.PRIMER_PRESETS`: 18S V4 TAReuk, COI
Folmer/Leray) and the manual fwd/rev fields already in Setup are reused. `CUTADAPT_PATH`
added to `core.config`.

**No double removal.** When cutadapt ran, the pipeline sets
`vsearch_params["primers_removed_upstream"]`, and `_primer_strip_lengths` returns `(0,0)` —
so the Analysis-stage length strip never truncates real sequence on top of cutadapt.

**Degradation.** No primers configured → reads pass through untouched (`primers_removed
== 0.0`), behaviour identical to before. cutadapt missing or failing → same passthrough
with a clear warning, and the old length strip still applies as a fallback, so primers are
not silently kept.

**Read tracking.** cutadapt writes a `--json` report per sample; `preprocess_metrics` adds
`reads_with_primer` + `pct_primer` (how many reads actually carried the primer).

**Verified.** 18S V4 forward with degenerate S/Y removed exactly from concrete-base reads;
PE removes both primers; passthrough and cutadapt-absent paths confirmed. `cutadapt>=4.0`
added to requirements (installed 5.2). Tests: `tests/test_cutadapt_runner.py` (8). 333 pass.

## 2026-07-15 — Active-project visibility on Samples/Setup (project-tab UX)

**Problem.** A user created a project "new", but the samples and the run were attributed
to a different, still-active project ("projeto_1"). Audit found no attribution bug — the
code correctly saves to the active project and there is no code path that reverts
`active_id`. The real gap was UX: the active project showed only in the corner badge, so
it was easy to create a fresh project, upload into whichever one was still active, and run
the wrong data without noticing.

**Change (additive, no logic redefined).** A "Projeto ativo" strip at the top of Samples
and Setup (`samples-active-project`, `setup-active-project`) naming the active project and
its selected-sample count, and a line next to "Run Pipeline" (`setup-run-target`) stating
exactly which project and how many samples the run will use — or an amber warning when no
project is active / no samples are selected. Helpers `_active_project_banner` /
`_run_target_note` in `ui/callbacks_project.py`, driven by `store-project` + `store-samples`.
Reuses existing badge/pill classes (no CSS changes). Run logic untouched. 325 tests pass.

## 2026-07-15 — Multi-rank taxonomy: resolve NCBI lineage from taxids (plan #1)

**Symptom.** On a run whose hits were all NCBI BLAST, the consensus table had
`Consensus_Kingdom..Consensus_Family` blank and only Genus/Species filled. That
emptied the Databases sunburst (all inner rings "Unassigned"), the per-rank
breakdown (kingdom..genus = 0, species = 100%), and the Results community-composition
plot (a single solid Phylum bar). The "Nível taxonómico" selector had nothing above
species to offer.

**Cause.** `blastn -outfmt 6 ... sscinames` reports only the organism binomial. The
code recovered Genus (first word) + Species from it but never the lineage above genus.
BOLD would carry a lineage but found nothing for these sequences, and SILVA/PR2 (which
do) were skipped for RAM.

**Fix.** New `databases/ncbi_lineage.py` resolves each hit's `staxids` into a ranked
lineage via `Bio.Entrez.efetch(db="taxonomy")`, batched over unique taxids and cached
on disk (`<DB_ROOT>/ncbi/lineage_cache.json`) so re-runs never re-fetch. Wired into the
NCBI branch of `run_taxonomy_pipeline`, filling only blank ranks (a name BLAST already
asserted is never overwritten). NCBI's `superkingdom` and `kingdom` both map to the
`kingdom` column, with `kingdom` (Metazoa/Fungi/...) winning over `superkingdom`
(Eukaryota) as the more informative top level.

**Config.** `core.config.get_entrez_config()` reads `ENTREZ_EMAIL` (required by NCBI for
automated access) and an optional `NCBI_API_KEY`/`ENTREZ_API_KEY` (raises the rate limit
3→10 req/s). Both from the environment/.env.

**Degradation.** Best-effort by design: no email, no Biopython, or no network → returns
the cache plus a plain-language warning appended to the run log, and the upper ranks
stay blank instead of failing the stage. Verified on the real run's `blast_result.tsv`:
taxids `81636/100272/310288/2060155` captured, and with lineage supplied OTU1 resolves
Metazoa→Chordata→Actinopteri→Gadiformes→Gadidae→Micromesistius→M. poutassou.

**Note for existing runs.** The fix populates *future* runs; a past run's consensus CSV
is not rewritten. Set `ENTREZ_EMAIL` in `.env`, then re-run the Databases stage to see
the ranks fill. Tests: `tests/test_ncbi_lineage.py` (7).

## 2026-07-14 — UI unification, Results rework, ordination (T0–T4)

### T3 — the selector bug: what was actually wrong

The spec's first hypothesis ("no callback populates `options`") was **wrong** — the
callbacks existed (`ui/callbacks_results.py`). The real causes were the other two,
compounding:

1. **Options were gated on `status == "success"`.** Any stage that failed, was skipped,
   or ran partially never appeared in the list. On the run that actually needed
   debugging — analysis and databases both failed — the dropdown was literally empty and
   read as a dead control rather than a failed run.

2. **The source of truth was UI state, not disk.** Options derived from
   `store-{qc,preprocess,analysis,databases,phylo}-outputs`, all `storage_type="session"`.
   Those stores are only ever written by the progress poller, which *disables itself* when
   the run finishes. So: app restart → empty; new tab → empty; navigating to Results
   without having watched the run go by → empty. Meanwhile `<run>/progress.json` on disk
   had everything, and was never consulted.

**Fix:** `core/run_registry.py` reads the run from disk and is now the single source for
every selector. All five stages are listed with their real status (`Analysis ✕ falhou`),
and stages with no per-sample output say so (`"Este stage não tem output por amostra"`)
instead of offering an enabled, empty dropdown. Survives F5, new tabs and a server
restart, because the facts live where the pipeline put them.

### T4 — zero replacement in the CLR: the decision, and its cost

**Chosen: a fixed pseudocount of 0.5 on the counts**, applied after the prevalence
filter. Rejected `zCompositions::cmultRepl` (Bayesian multiplicative replacement) because
it pulls in an R dependency for a second-order refinement.

The cost is real and is documented in the code, in the UI, and in a test
(`test_pseudocount_breaks_exact_scale_invariance`): **`clr(x)` is exactly scale-invariant,
but `clr(x + 0.5)` is not**, because 0.5 means something different at a depth of 100 than
at 5,000. Measured distortion is <1% on the coordinates for a 50× depth swing — orders of
magnitude below the biological signal, and far smaller than the depth artefact it
replaces (on raw counts, PC1 captures sequencing depth almost entirely). But it is
non-zero, and the test exists so nobody later "fixes" it by tightening a tolerance.

Other guards worth knowing:
- `n < 3` → **no plot**, ever. An explicit empty state instead: with two samples there is
  one axis and the separation is an artefact of having two points.
- `3 ≤ n < 5` → plots, with a visible low-confidence warning.
- Degenerate distance matrices are refused (Jaccard on a table where every feature is in
  every sample gives all-zero distances; skbio then returns NaN axes).
- PERMANOVA reports its **p-value floor**. With two groups of three the smallest
  attainable p is 1/10 = 0.1, so a "p = 0.12" from that design is the floor of the test,
  not weak evidence — it now says so.

### New dependencies

`scikit-bio` (PCoA, Bray-Curtis/Jaccard/UniFrac, PERMANOVA) — already present in
`requirements.txt` and installed (0.7.3); no new pins were needed. `numpy`/`scipy` cover
the CLR-PCA via SVD, so no `sklearn` dependency was added.

### Other changes

- **T0.** One `data_table()` factory (`ui/components/table.py`); 20 direct
  `dash_table.DataTable` instantiations removed. QC's "Run overview" and Preprocess's
  "Read tracking" had passed only `{"padding": "8px"}`, inheriting Dash's near-black
  default on a dark card — ~2:1 contrast, effectively invisible. Now 13:1, enforced by a
  test that computes the WCAG ratio and by one that greps for stray `DataTable(` calls.
- **T1.** Phylo and Results moved onto the shared cards/KPIs/section headers. Error toasts
  consolidated into one banner with a count (`Servidor não respondeu · ×9 · 09:09:13`) and
  a `<details>` for the occurrences; the Dash dev-tools overlay that stacked ten identical
  cards is now off. Pages stratified into Layer 1 (status + KPIs + one hero plot, always
  visible) and Layer 2/3 (`<details>`, zero callbacks). Raw Illumina headers demoted and
  the ids cleaned. Distribution plots switch to labelled bars at `n ≤ 4`.
- **T2.** Results rebuilt as a run summary: run header with an aggregate badge, an
  end-to-end **read funnel** (input → trimmed → merged → clustered → classified, with any
  single step losing >20% flagged red), five clickable per-stage KPI cards, community
  composition with a rank selector and a host-exclusion toggle, compact ordination, then
  tables/exports/reproducibility. Stages that did not run render an explicit badge, never
  a blank.
- **Reproducibility block** reads tool paths from `core.config`, **not `$PATH`** — on this
  machine those differ (PATH has the broken blastn 2.9.0; the pipeline uses 2.17.0), and
  reporting the wrong one would put a version in a paper that never touched the data.

313 tests pass.
