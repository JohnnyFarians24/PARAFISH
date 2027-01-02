# When something fails

## It does not start

| What you see | What to do |
|---|---|
| `docker: command not found` | Docker is not installed, or on Windows its integration with Ubuntu is off: [Windows, macOS and Linux](operating_systems.md) |
| `Cannot connect to the Docker daemon` | Open Docker Desktop, or on Linux `sudo systemctl start docker` |
| `permission denied` when running `docker` on Linux | `sudo usermod -aG docker $USER`, then log out and in again |
| `port is already allocated` | Another program uses the port 8050, perhaps another PARAFISH: `docker ps` shows it |
| The page does not open | `docker compose ps` should show two services running. If not, `docker compose logs parafish` says why. After a start, wait half a minute |
| The page opens on the server but not on other computers | It is meant to: [HTTPS and people](admin/https_and_backups.md) |
| `parafish check` says a folder cannot be written | Docker made it as root. The message has the command that corrects it |

`docker compose exec parafish parafish check` looks at the programs, the references, the disk and the memory. It ends with
**Ready** when all is well.

## A run failed

**Progress**, **Results** and the page of the stage say what happened, the probable cause and what to do. An amber entry is a
warning: part of the stage failed and the rest was kept.

If that does not solve it, press **Download support package** in Progress and send the ZIP to whoever maintains PARAFISH, or
[open an issue](https://github.com/JohnnyFarians24/PARAFISH/issues). It has no reads, sequences or passwords, but it does have the
names of samples and files: look at it before making it public.

## The messages of a run

This list is written from the code, and is what the pages show.

<!-- generated: errors -->

### BLAST cannot connect to NCBI

**Probable cause.** The installed blastn is an old package that cannot open a secure connection to NCBI.

**What to do.** Use the blastn of the PARAFISH environment or image, or install the current BLAST+ and set BLASTN_PATH to it.

### The remote server refused the search

**Probable cause.** NCBI limits how much each user may search. This is a refusal, not an absence of matches.

**What to do.** Try again later, keep megablast as the BLAST task, or use a local database (SILVA, PR2, BOLD or a reference package).

### Not enough disk space

**Probable cause.** The disk that holds the runs is full, or too small for this run.

**What to do.** Delete old runs, or choose "Delete intermediate files when the run succeeds" in Setup, and start again.

### Not enough memory

**Probable cause.** The step needed more memory (RAM) than was free, and the system stopped it or PARAFISH did not start it.

**What to do.** Close other programs or wait for other runs to end, then start again. If it repeats, run fewer samples at a time or give the machine more memory (on Windows, the memory= line of .wslconfig).

### No permission on a file or folder

**Probable cause.** PARAFISH may not write in the runs folder, or may not read one of the files.

**What to do.** Check who owns the folder named in the message. With Docker, the image must be built with your user number (PARAFISH_UID and PARAFISH_GID in .env).

### The primer preset does not exist

**Probable cause.** The run asks for a preset that this version of PARAFISH does not have.

**What to do.** Choose a preset from the list in Setup, or type the two primers.

### The primers were not removed

**Probable cause.** This marker has no single standard pair, and no primers were chosen.

**What to do.** Choose the preset of your assay in Setup, or type the two primers, and run again.

### The primers are not in the reads

**Probable cause.** The chosen primers are probably those of another assay, or the primers were already removed from the reads.

**What to do.** Confirm the primer preset in Setup. If the sequencing service already removed the primers, choose "None — do not strip primers".

### A reads file is damaged or incomplete

**Probable cause.** The file was probably cut short when it was copied or uploaded, or it is not a FASTQ.

**What to do.** Copy or upload that sample's files again, compare their size with the original, and start again.

### R1 and R2 do not match

**Probable cause.** One of the two files is missing, or the two do not hold the same reads in the same order.

**What to do.** In Samples, check that R1 and R2 belong to the same sample and come from the same delivery, and load them again.

### A reads file is not where it was

**Probable cause.** The file was moved or deleted after the sample was loaded, its folder is no longer available, or the step before did not write it.

**What to do.** If an earlier step of this sample failed, fix that one. Otherwise load the sample again in Samples.

### Quality trimming removed every read

**Probable cause.** The reads are shorter than the minimum length, or their quality is too low.

**What to do.** See the read lengths and quality in QC, then lower MINLEN in Setup.

### No reads reached this step

**Probable cause.** The steps before it removed every read.

**What to do.** Fix the failures above first. If there is none, see how many reads each step kept in Preprocess.

### The quality filter removed every read

**Probable cause.** The merged reads are shorter than the minimum length or have more expected errors than allowed.

**What to do.** See how many reads each step kept in Preprocess, then lower "Min length" or raise "Max expected errors" in Setup. If almost nothing was merged, check the marker and the primers first.

### No OTU or ASV was left

**Probable cause.** Too few reads reached this step, or all of them were taken for chimeras.

**What to do.** See how many reads each step kept in Preprocess and Analysis; very few reads usually means wrong primers or poor quality.

### Too few sequences for a tree

**Probable cause.** The analysis found fewer OTUs or ASVs than a tree needs. This says nothing against the other results.

**What to do.** Nothing to fix: use the taxonomy. Turn Phylo off in Setup for small runs.

### This stage had nothing to work on

**Probable cause.** The stage before it failed.

**What to do.** Fix the failure of the stage before; this one needs nothing else.

### A remote server did not answer

**Probable cause.** The NCBI or BOLD server is busy or down, or this machine has no internet access.

**What to do.** Check the internet connection and try again later. What was already answered is kept: repeat the run from Databases and only the rest is asked. A local reference (SILVA, PR2, a BOLD package or MIDORI2) does not depend on them.

### A program PARAFISH needs is not installed

**Probable cause.** The program is missing, or the setting with its path points to the wrong place.

**What to do.** The badge at the top of the page names the missing programs. Use the Docker image, or install the environment of environment.yml.

### The adapter file is missing

**Probable cause.** The setting with the path of Trimmomatic's adapters points to a file that is not there.

**What to do.** Set TRIMMOMATIC_ADAPTERS and TRIMMOMATIC_ADAPTERS_PE in .env, or use the Docker image, which has them.

### A reference database is missing or cannot be read

**Probable cause.** The source is selected in Setup, but its file is not at the configured place or is not valid.

**What to do.** Install it: parafish db fetch (with Docker: docker compose exec parafish parafish db fetch); the page References shows what is installed. If you set its DB_ path in .env, check that path. Or deselect this source in Setup.

### No source could classify the sequences

**Probable cause.** Every selected source failed, was skipped, or found nothing. Other entries of this stage say which, when it is known.

**What to do.** Fix the sources listed here, if any, or choose at least one that covers this marker (18S: SILVA or PR2; COI: BOLD).

### The primers were not removed: cutadapt failed

**Probable cause.** cutadapt failed on this sample, so its reads went on with the primers still in them. That can split one species into several OTUs.

**What to do.** Read the cutadapt log of the sample and run again; do not use these results as they are.

### The step failed

**Probable cause.** PARAFISH does not recognise this error, so the cause is not known.

**What to do.** Read the end of the log named here. If it does not help, download the support package and send it to whoever maintains PARAFISH.

<!-- /generated -->
