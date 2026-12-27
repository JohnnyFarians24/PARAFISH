# Reading the results

A table of species looks certain. This page says what each name rests on, and when to doubt it.

## The consensus

Each OTU or ASV (a *feature*) is compared with every reference chosen. Each reference that finds something gives
one vote, and the **consensus** is the deepest rank on which the votes agree.

1. **Every vote is translated to the NCBI Taxonomy**, so that the same organism has the same name in all.
2. **A vote counts only as deep as its identity allows:** 97% for a species, 95% for a genus, 90% for a family. A
   match of 96% to a species is a vote for its genus.
3. **The ranks are read from the top down**, and the consensus stops at the first where the votes disagree.

Three rules can be chosen in Setup. They differ in what is accepted at each rank:

| Rule | A rank is accepted when |
|---|---|
| **LCA** (the default) | Every reference that names it gives the same name. One reference is enough |
| **Strict** | Every reference names it, and gives the same name |
| **Majority** | More than half of the references give the same name |

## The columns to look at

In `databases/<set>/taxonomy_consensus.csv`, and in the table of the **Databases** page:

| Column | What it says |
|---|---|
| `Consensus_Support` | How many references support the name, of those that voted: `2/3` is two of three. `1/3` is a name only one gave |
| `Consensus_Sources` | Which references named something |
| `Best_Identity`, `Best_Coverage`, `Best_Source` | The best alignment behind the name. Empty when only SINTAX gave it (SILVA and PR2) |
| `SINTAX_bootstrap` | How stable the name is for SINTAX, from 0 to 1. **It is not an identity** |
| `Reliability` | `high`, `moderate` or `low`, by the table below |
| `Warnings` | A name from a single reference, or several species with the same sequence |

`taxonomy_hits.csv` has every match, and `conflict_report.csv` the features on which the references disagree.

## Reliability

It grades the evidence **at the rank of the consensus**.

| Evidence | high | moderate | low |
|---|---|---|---|
| An alignment (BOLD, GenBank, packages) | Identity at or above that of the rank, coverage of 80% or more | The same identity, less coverage | Identity below that of the rank |
| SINTAX alone (SILVA, PR2) | Bootstrap of 0.95 or more | 0.85 to 0.95 | Below 0.85 |

The identity asked for is 97% for a species, 95% for a genus, 90% for a family, 85% for an order, 80% for a class and
75% for a phylum.

**High does not mean deep.** In the [tutorial](tutorial.md), `OTU3` is *Eukaryota* with high reliability: it is
certain that it is a eukaryote, and nothing more is known. Read the rank and the grade together.

## Why a species name can be wrong

- **The species is not in the reference.** The name is then that of its closest relative there, if they are 97%
  identical. This is the most common error, and no program can see it. Check that the species lives where the
  sample was taken.
- **The marker cannot tell the species apart.** The V4 of 18S is almost the same in many related species, and often in a
  whole genus. When the reference has several species with the same sequence, the name moves up to what they
  share and `Warnings` names them; when it has only one of them, it looks like a certain species. COI separates
  species better.
- **The record in the reference has the wrong name.** Public databases have mistakes. Two references that agree are worth
  more than one, although they may share the same record.
- **The DNA was not of the sample.** Another sample, the laboratory or the reagents. That is what the blanks are for.

For a name that matters, take the sequence from `otus.fasta` or `asv_sequences.fasta`, search it by hand at NCBI or BOLD,
and look at the tree.

## The host

In tissue, almost all the DNA is the fish. Write its species in **Samples**, or bring it in the sample sheet.

- A feature is marked as host when its lineage is that of the declared fish, down to the class at least, or when it
  matches the host sequences given in Setup (97%). `host_features.csv` lists them.
- They are left out of the composition and the ordination, but stay in the abundance table.
- `host_check.csv` says whether the most abundant feature of each sample is of the family declared. If it is not, the
  Results page warns: samples may have been swapped, or the reference may not have that fish.

With 18S, the host is often given the name of another species of its family. It is the host all the same.

## What counts as a detection

`databases/<set>/metrics/detections.csv` has one row for each feature in each sample, with *yes* or *no* and the reason. By
default a detection needs 3 reads. The limits are in Setup, and never change the abundance table.

A few reads of a common species of another sample may have come from it, during sequencing. Repeat the PCR before
reporting a species from a handful of reads.

## Controls

Mark them in **Type**, in Samples.

- **Blanks** (field, extraction, PCR) should be almost empty. What is found more in them than in the samples is
  listed in `contaminants.csv` and is not a detection, by the prevalence method of decontam. It needs several blanks
  to work well: with one, look at its reads yourself.
- **A positive control** has known species. Check that they are all there, with the right names.

Controls are kept out of the diversity and the prevalence.

## Reads are not animals

The number of reads depends on how well the primers fit each species, on how many copies of the gene it has and on how much
tissue there was. Use reads to compare the same species between samples, with care, and not to say that one
species is more abundant than another.

The samples do not have the same number of reads, and more reads show more species. Diversity is therefore compared after
taking the same number from each sample. The exported counts are the original ones.

## Joined features

`JOTU` and `JASV` come from pairs whose two reads do not meet, because the fragment is longer than both. They are
kept with ten `N` between them. The middle was never read: their identity is that of the bases that were, and
they are not checked for chimeras. Digeneans and tapeworms often come this way in 18S.

## The tree

It is made from the features of the run, not from the reference. A number by a branch is its support, from 0 to 100: with 70 or
more, the group is well supported. The default is 10 bootstrap trees, enough to look; use 100 or more for a paper.
Features of fewer than 100 bases are left out.
