# PARAFISH

PARAFISH analyses DNA metabarcoding of fish and their parasites in the browser. It takes the reads of
the sequencer and gives the species found in each sample, with the evidence for each name, a tree,
diversity, and the text and citations for a paper.

It is free, open source (MIT) and runs on your own computer or on the laboratory's server. The reads
do not leave it, unless you choose a reference that is asked over the internet (GenBank or the online BOLD),
which receives the sequences of the OTUs or ASVs.

## Where to start

| You want to | Read |
|---|---|
| Install it | [Install](install.md), and [Windows, macOS and Linux](operating_systems.md) for your system |
| See it work, in about half an hour | [Tutorial](tutorial.md), with reads that come with PARAFISH |
| Analyse your samples | [Running an analysis](running.md) |
| Know how far to trust a name | [Reading the results](results.md) |
| Fix a run that failed | [When something fails](troubleshooting.md) |
| Put it on a server for a group | [Laboratory server](install_lab_server.md) and [HTTPS, people and backups](admin/https_and_backups.md) |
| Change the code | [Developer guide](developer.md) |

## What it does

```text
reads → quality control → primers, trimming, merging → OTUs or ASVs → names → tree → results
        FastQC            cutadapt, VSEARCH             VSEARCH, DADA2  SILVA, PR2, MIDORI2,
                                                                        BOLD, GenBank
```

- **Markers:** 18S, COI, and the 12S and 16S of fish.
- **Names with their evidence.** Several references are asked, and the name given is the deepest one they
  agree on and the identity supports. A name that is not certain stops at the genus, the family or higher.
- **The host is set apart.** Say which fish each sample is from and its reads do not hide the parasites.
- **Runs can be repeated.** Each one records its settings, versions and references.

## Citing it

Cite the dissertation and the software; the `references.bib` of each run has the programs and references it used.

> Faria, J. F. F. (2026). *Development of a Cross-Platform Graphical Interface for Bioinformatic Analysis of
> Metabarcoding Data*. MSc dissertation in Bioinformatics, University of Minho.

> Faria, J. F. F. (2026). *PARAFISH* [Software]. Zenodo. <https://doi.org/10.5281/zenodo.25124840>
