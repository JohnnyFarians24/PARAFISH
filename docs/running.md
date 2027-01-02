# Running an analysis

For the first time, do the [tutorial](tutorial.md).

1. **Project**: create or select a project.
2. **Samples**: put the FASTQ files (`.fastq`, `.fq`, gzipped or not) in a folder inside `data/reads` and open it in
   **From a folder on the server**, or upload them if they are few. The two files of a pair are found by their names:
   `X_R1` and `X_R2`, `X_1` and `X_2`, or those Illumina gives, `X_S1_L001_R1_001`. A sample sequenced in several lanes
   makes one sample for each lane. Assign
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
3. **Setup**: choose the primer preset (18S V4, four COI pairs, or one of 12S or 16S) or type the primers, the
   method (OTUs, ASVs or both), the reference sources and the tree mode (fast, robust or
   hybrid). [Settings of a run](parameters.md) explains each one. Read the **Machine resources** panel before starting.
4. **Progress**: press **Start Pipeline** and follow the log.
5. **Results**: read funnel, per-stage summary, composition, ordination and downloads.
   [Reading the results](results.md) says how far to trust a name.

![A folder with four files, which make two samples](assets/tutorial/samples_folder.png)

What you write in **Samples** is kept with the project, and **Start Pipeline** always makes a new run: an earlier one is never
written over.

Closing the browser does not lose a run: every page rebuilds its state from the run
directory on disk.

## Trying another reference or setting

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

## When a run fails

Progress, Results and the page of the stage show each failure with what happened, the probable
cause and what to do. [When something fails](troubleshooting.md) has them all. An error PARAFISH does not
recognise says so and names the log to read.

**Download support package** (Progress) gives a ZIP for whoever maintains PARAFISH: the failures,
the run's record and settings, the versions, the machine's memory and disk, and the tools' logs.
It has no reads, sequences, tables of results, sample metadata values or passwords. It does have
the names of samples, files and folders. Its `README.txt` says how to start the same run again.
