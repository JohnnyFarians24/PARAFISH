# Settings of a run

The defaults are right for most Illumina runs of 2 × 250 or 2 × 300 bases. What always has to be checked is the
**primer pair** and the **reference databases**.

This page is written from the code by `scripts/build_docs.py`, so it says what this version does.

## Primer pairs

*Auto* uses the standard pair of the marker, when there is one: `18S_V4_TAReuk` for 18S. COI, 12S and 16S have several, so
choose yours. *None* is for reads whose primers were already removed. Another pair can be typed in Setup.

<!-- generated: primers -->

| Preset | Marker | Forward | Reverse | Fragment, without primers |
|---|---|---|---|---|
| `18S_V4_TAReuk` | 18S | `CCAGCASCYGCGGTAATTCC` | `ACTTTCGTTCTTGATYRA` | kept from 200 to 500 |
| `COI_Folmer` | COI | `GGTCAACAAATCATAAAGATATTGG` | `TAAACTTCAGGGTGACCAAAAAATCA` | kept from 200 to 500 |
| `COI_Leray` | COI | `GGWACWGGWTGAACWGTWTAYCCYCC` | `TANACYTCNGGRTGNCCRAARAAYCA` | kept from 200 to 500 |
| `COI_Leray_LoboR1` | COI | `GGWACWGGWTGAACWGTWTAYCCYCC` | `TAAACYTCWGGRTGWCCRAARAAYCA` | kept from 200 to 500 |
| `COI_FishATL_Cocktail2` | COI | `GCCCCCGAYATRGCNTTYCC` | `TANACYTCNGGRTGNCCRAARAAYCA` | kept from 200 to 500 |
| `12S_MiFish_UE` | 12S | `GTYGGTAAAWCTCGTGCCAGC` | `CATAGTGGGGTATCTAATCCYAGTTTG` | about 170 bases, kept from 120 to 300 |
| `12S_Riaz_V5` | 12S | `ACTGGGATTAGATACCCC` | `TAGAACAGGCTCCTCTAG` | about 106 bases, kept from 60 to 200 |
| `16S_Berry_Fish` | 16S | `GACCCTATGGAGCTTTAGAC` | `CGCTGTTATCCCTADRGTAACT` | about 202 bases, kept from 100 to 350 |
| `16S_ArBr` | 16S | `CGCCTGTTTATCAAAAACAT` | `CCGGTCTGAACTCAGATCACGT` | about 575 bases, kept from 200 to 750 |

<!-- /generated -->

## 12S and 16S of fish

These are the **mitochondrial** genes. (The 16S of bacteria is another gene: PARAFISH has no reference
for it.) Choosing the primer pair sets the length limits, which would otherwise discard every read.

| Primer preset | Fragment | Reference |
|---|---|---|
| `12S_MiFish_UE`: MiFish-U and MiFish-E, mixed (Miya et al. 2015) | 170 bases, limits 120 to 300 | `MIDORI2-12S` |
| `12S_Riaz_V5` (Riaz et al. 2011) | 106 bases, limits 60 to 200 | `MIDORI2-12S` |
| `16S_Berry_Fish`: Fish16SF/D and 16s2R (Berry et al. 2017) | 200 bases, limits 100 to 350 | `MIDORI2-16S` |
| `16S_ArBr`: 16Sar and 16Sbr (Palumbi et al. 1991) | 575 bases, limits 200 to 750 | `MIDORI2-16S` |

- Reads longer than the fragment run into the other primer; they are cut there.
- The two reads of a pair do not meet over the 575 bases of `16S_ArBr`: load only the R1 files.
- These primers also amplify other organisms (crustaceans, algae, bacteria): in the Guadiana water samples
  fewer than half of the reads were given to a fish. Bacteria are not in MIDORI2 and stay without a name.
- A species that is missing from the reference is given the name of its closest relative there if the two
  are at least 97% identical. Check that unexpected species live where the sample was taken.
- Close species often have the same short fragment: *Anguilla anguilla* and *A. rostrata* are equal in the
  106 bases of `12S_Riaz_V5`. They are then named as the genus.

## Settings

The first column is the name in **Setup**, the third in the [run file](command_line.md), the same as in
`PROVENANCE.txt`.

<!-- generated: settings -->

| In Setup | Default | In the run file | What it is |
|---|---|---|---|
| Stages | Complete | `[run] stages` | Which stages run: all, a choice of them, or one. |
| LEADING | 3 | `[trimmomatic] leading` | Removes low-quality bases from the 5' end. Higher = more aggressive. |
| TRAILING | 3 | `[trimmomatic] trailing` | Removes low-quality bases from the 3' end. Higher = more aggressive. |
| SLIDINGWINDOW | 4:20 | `[trimmomatic] window_size`, `window_quality` | Window:quality — scans a window of N bases and cuts when average quality drops below threshold. |
| MINLEN | 50 | `[trimmomatic] minlen` | Minimum read length after trimming. Reads shorter than this are discarded. |
| Merger | VSEARCH | `[merging] merger` | VSEARCH (--fastq_mergepairs, open licence) by default. PEAR only if it is installed: its licence (CC BY-NC-SA) forbids commercial use, so the image does not include it. |
| Order | Merge, then filter by expected errors | `[merging] order` | Trim first: Trimmomatic cuts low-quality ends, then the pairs are merged (the thesis order). Merge first: the pairs are merged as they come out of primer removal and filtered afterwards by expected errors, which keeps the overlap of long amplicons. |
| Min overlap | 10 | `[merging] min_overlap` | Minimum overlap between forward and reverse reads for merging. |
| Min length | 200 | `[merging] min_length` | Minimum length of the merged read. |
| Max length | 500 | `[merging] max_length` | Maximum length of the merged read. Default: 500. A primer pair of 12S or 16S changes both limits to those of its fragment. |
| Max differences | 10 | `[merging] max_diffs` | (VSEARCH) Most mismatches allowed in the overlap. |
| P-value | 0.01 | `[merging] p_value` | (PEAR) Statistical threshold for assembly acceptance. Lower = stricter. |
| Method | Both | `[run] method` | OTUs (VSEARCH), ASVs (DADA2), or both side by side. |
| Identity threshold (--id) | 0.97 | `[vsearch] id` | (VSEARCH) Minimum sequence similarity to cluster reads into an OTU. 0.97 = species-level OTU. |
| Max expected errors | 1.0 | `[vsearch] fastq_maxee` | (VSEARCH) Maximum number of expected errors per read. Higher = more permissive. |
| Min length (bp) | 200 | `[vsearch] fastq_minlen` | (VSEARCH) Minimum amplicon length to retain after quality filtering. |
| Min unique size | 1 | `[vsearch] min_unique_size` | (VSEARCH) Drop unique sequences seen fewer than this many times before clustering. The default is 1 — singletons are KEPT. A rare parasite is present as few reads, and a floor of 2 deletes exactly that profile before clustering ever sees it; measured on this data it discarded a quarter of the library. Raise it only to buy back clustering time on a large host-dominated study, and read unmapped_reads to see what it cost. |
| PCR primers | Auto | `[vsearch] primer_preset` | Trimmomatic removes sequencing adapters, NOT the PCR primers. Left in place, the primer's degenerate positions are treated as biological signal and can split one organism across several OTUs. Pick the pair you amplified with, or enter the sequences. |
| Forward primer | none | `[vsearch] primer_fwd` | Used instead of the preset. It is found in the reads by its sequence, with degenerate bases (IUPAC), and removed. |
| Reverse primer | none | `[vsearch] primer_rev` | Used instead of the preset, written 5' to 3', as it was ordered. Found and removed in the same way. |
| Reads given to DADA2 | Primers removed only | `[dada2] input` | (DADA2) Its error model learns from the quality scores it receives, and filterAndTrim is its own quality filter. |
| Sample pooling | Independent | `[dada2] pool` | (DADA2) Independent: each sample denoised alone. Pseudo: a second pass uses the variants found in two or more samples as priors, so a rare variant shared by samples is kept. Takes about twice as long. |
| TruncLen Forward | 0 | `[dada2] truncLen_F` | (DADA2) Truncate forward reads to this length. 0 (both reads): chosen from the read qualities so that the pairs still overlap by 20 bases (quality_profile.csv, trunc_lengths.json), or so that 95% of the reads that can pass the filter still do when there is only one side. Disabled for ITS. |
| TruncLen Reverse | 0 | `[dada2] truncLen_R` | (DADA2) Truncate reverse reads to this length. 0 (both reads): chosen from the read qualities. |
| MaxEE Forward | 2 | `[dada2] maxEE_F` | (DADA2) Maximum expected errors in forward read. Reads above this are discarded. |
| MaxEE Reverse | 2 | `[dada2] maxEE_R` | (DADA2) Maximum expected errors in reverse read. |
| Reference databases | SILVA, PR2, BOLD | `[run] db_sources` | The references asked. One that cannot have the marker of the run is reported as not applicable. Installed packages appear here too, as `pkg:<name>` in the run file. |
| Your own database | none | `[vsearch] custom_db_path` | A FASTA of yours. A plain one is compared by BLAST, outside the consensus; one with `;tax=` headers is classified and enters it. |
| SINTAX confidence cutoff (SILVA/PR2) | 0.8 | `[vsearch] sintax_cutoff` | The bootstrap confidence SINTAX needs to give a name (SILVA, PR2). |
| NCBI e-value | 1e-10 | `[vsearch] ncbi_evalue` | Matches in GenBank with a larger e-value are not used. |
| NCBI max hits | 5 | `[vsearch] ncbi_maxhits` | How many matches GenBank returns for each sequence. |
| BOLD database number (1-8) | 1 | `[bold] db` | Which library of BOLD answers. |
| BOLD mode | 2 | `[bold] mode` | How thoroughly BOLD searches: faster or more exhaustive. |
| Consensus method | LCA | `[vsearch] db_consensus` | How the names given by several references become one. See [Reading the results](results.md#the-consensus). |
| Identity needed for a species name (%) | 97 | `[vsearch.identity_floor] species` | A SINTAX call is kept at a rank only if the feature aligns to reference sequences of that taxon with at least this identity; otherwise it moves up a rank. SINTAX confidence measures how stable the prediction is, not how close the match is. |
| Identity needed for a genus name (%) | 95 | `[vsearch.identity_floor] genus` | A SINTAX call is kept at a rank only if the feature aligns to reference sequences of that taxon with at least this identity; otherwise it moves up a rank. SINTAX confidence measures how stable the prediction is, not how close the match is. |
| Identity needed for a family name (%) | 90 | `[vsearch.identity_floor] family` | A SINTAX call is kept at a rank only if the feature aligns to reference sequences of that taxon with at least this identity; otherwise it moves up a rank. SINTAX confidence measures how stable the prediction is, not how close the match is. |
| Detection: minimum reads per sample | 3 | `[vsearch] detection_min_reads` | A feature counts as detected in a sample only with at least this many reads and this share of the sample's reads (detections.csv). The abundance table is not changed. |
| Detection: minimum % of the sample's reads | 0 | `[vsearch] detection_min_relative_abundance` | A feature counts as detected in a sample only with at least this many reads and this share of the sample's reads (detections.csv). The abundance table is not changed. |
| Contamination screen: decontam threshold | 0.1 | `[vsearch] contaminant_threshold` | Needs samples marked as blanks in the Samples table. A feature whose presence is skewed toward the blanks (decontam prevalence score under this value) is a contaminant: it is listed in contaminants.csv and is not a detection. Default 0.1; 0.5 flags any feature more frequent in the blanks than in the samples. |
| Ask NCBI and BOLD again | off | `[vsearch] remote_fresh` | Their answers are kept for 30 days (PARAFISH_REMOTE_CACHE_DAYS) and a new run asks only about sequences without one. The results say how many were kept and from when. Turn this on to get today's answer for all of them. |
| Delete intermediate files when the run succeeds | off | `[vsearch] delete_intermediates` | The reads after each step and the pooled sequences (most of a run's size: about 6 of a MiCOI run's 8.6 GB). Tables, OTU/ASV sequences, metrics and logs stay; re-running a stage then needs the stages before it again. |
| Host reference sequences (FASTA path in a data folder, optional) | none | `[vsearch] host_sequences` | Features that align to these sequences with at least 97% identity are marked as host, whatever their consensus says. The host species of each sample is declared in the Samples table. |
| Tree: mode | Hybrid | `[run] phylo_mode` | Choose the phylogenetic pipeline strategy: fast, robust, or hybrid. |
| RAxML Bootstraps | 10 | `[phylo] bs_trees` | Number of bootstrap replicates used to assess branch support. Higher values improve precision but increase runtime. Recommended: 10-50 for testing, 100-500 for final analyses. |
| FastTree above (features) | 1000 | `[phylo] fast_above` | Above this many OTUs/ASVs the tree is built with FastTree instead of RAxML-NG: the ML tree of 4,767 MiCOI OTUs took 7 h 20 min with RAxML-NG, minutes with FastTree. 0 = always as chosen above. |
| Threads | 8 | `[vsearch] threads` | Number of CPU threads to use per tool. Match to your machine's available cores. |
| Stages already made | Do not repeat what is the same as in an earlier run | the option `--reuse-from` | A stage is taken from an earlier run of this project only when the reads, the settings, the versions of the tools and PARAFISH itself are the same. The run's log says which stages were taken and from which run. Answers of NCBI and BOLD change with time, so they are asked again unless you choose to repeat from Phylo. |

### Only in the run file

| Setting | Default | What it is |
|---|---|---|
| `[merging] max_uncalled_base` | 0.0 | Largest share of `N` in a merged read. 0: none. |
| `[merging] threads` | 4 | Threads of the merger. |
| `[merging] test` | 1 | (PEAR) Which of its two statistical tests is used. |
| `[vsearch] identity_floor` | species 97, genus 95, family 90 | The three identities above, as a table. |
| `[vsearch] species_threshold` | 97 | The species identity as Setup shows it. The one that decides is `identity_floor`. |
| `[vsearch] workers` | 4 | Kept for old files; it changes nothing. |
| `[vsearch] custom_db_kind` | empty | What the FASTA of `custom_db_path` is: `sintax` or `blast` (a plain one). Empty: found from its headers. |
| `[vsearch] ncbi_task` | empty | The BLAST task used in GenBank. Empty: `megablast` over the internet, `blastn` in a local database. |
| `[vsearch] ncbi_word_size` | 0 | The BLAST word size used in GenBank. 0: that of the task. |
| `[vsearch] primer_check_min_pct` | 50.0 | A run does not start when fewer than this percentage of the first reads of a sample carry the primers. |
| `[vsearch] disk_check` | true | Whether a run that does not fit the disk is refused. |
| `[vsearch] primer_strip_left` | 0 | Bases cut from the start by length, for reads whose primers cannot be found by sequence. |
| `[vsearch] primer_strip_right` | 0 | The same, from the end. |
| `[vsearch] fastq_trunclen` | 0 | Single-end reads: the length all are cut to. 0: chosen from the qualities. |
| `[vsearch] fastq_trunc_auto` | true | Whether that length is chosen when it is 0. |
| `[dada2] truncQ` | 2 | A read is cut at the first base of this quality or lower. |
| `[dada2] ref_fasta` | none | Reference for DADA2's own classifier, which the consensus does not use. |
| `[dada2] multithread` | true | Whether DADA2 uses several threads. |
| `[dada2] trunc_auto` | true | Whether the truncation lengths are chosen when both are 0. |
| `[dada2] seed` | 42 | Seed of the error model. |
| `[dada2] err_nbases` | 0 | How many bases the error model learns from. 0: up to DADA2's own number, fewer when little memory is free. |
| `[dada2] join_unmerged` | true | Whether pairs that do not overlap are kept as joined features (`JASV`). |
| `[bold] thresholds` | 97, 95, 90, 85 | Identities BOLDigger3 asks for a species, genus, family and order. |
| `[mafft] mode` | auto | `auto`, or `accurate`: slower, for hard alignments. |
| `[mafft] adjust_direction` | true | Whether MAFFT turns round the sequences that are in the other direction. |
| `[mafft] threads` | 8 | Threads of MAFFT. |
| `[phylo] model` | GTR+G | Substitution model of RAxML-NG. |
| `[phylo] bs_metric` | fbp | Which bootstrap support is written: `fbp` (Felsenstein) or `tbe` (transfer). |
| `[phylo] threads` | 8 | Threads of the tree programs. |
| `[phylo] seed` | 42 | Seed of RAxML-NG. |
| `[phylo] fasttree_gamma` | true | FastTree with gamma-distributed rates. |
| `[phylo] fasttree_gtr` | true | FastTree with the GTR model. |

<!-- /generated -->
