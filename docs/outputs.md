# What a run writes

Everything goes to `RUNS_DIR/<project>/<run_id>/`, and **Download all** on the Results page
packages it as a ZIP with a plain-text `PROVENANCE.txt`, the methods text and its citations.

| Output | Path (`<set>` = `otu` or `asv`) |
|---|---|
| Provenance: sources, marker, primers, method, parameters, tool versions, reference checksums, code version | `PROVENANCE.txt` in the ZIP |
| Methods text for a paper, and its citations for Zotero, Mendeley or LaTeX | `methods.md`, `references.bib` in the ZIP, on the Results page, or `parafish methods <run folder>` |
| Abundance matrix | `analysis/otu_matrix.csv` |
| Representative sequences | `analysis/pooled/otus.fasta`, `analysis/dada2/asv_sequences.fasta` |
| Consensus taxonomy | `databases/<set>/taxonomy_consensus.csv` |
| Per-feature summary with the evidence of each source | `databases/<set>/taxonomy_summary.csv` |
| All hits, with identity, coverage and confidence | `databases/<set>/taxonomy_hits.csv` |
| Per-source assignments, conflicts, source status | `databases/<set>/source_assignments.csv`, `conflict_report.csv`, `source_status.csv` |
| For R, QIIME 2 and Python: BIOM with taxonomy and sample data, sequences, tree, tables, R script | `export/<set>/` |
| Taxa tables per rank | `databases/<set>/taxa_tables/` |
| Detections, host features, host check per sample | `databases/<set>/metrics/detections.csv`, `host_features.csv`, `host_check.csv` |
| Alignment and trees | `phylo/<set>/mafft/`, `phylo/<set>/fasttree/`, `phylo/<set>/raxml/` |
| Reads kept per sample and step | `preprocess/metrics/read_tracking.csv` |

Counts are exported raw; rarefying is left to the analyst.

**Going on in another program.** `export/otu/` and `export/asv/` have all of a run under the same names, and the
Results page downloads them with *For R, QIIME 2 and Python*.

| Program | How |
|---|---|
| R | In the folder, `source("load_phyloseq.R")` makes the phyloseq object `ps`, with taxonomy, sample data, sequences and tree |
| Python | `biom.load_table("table.biom")` |
| QIIME 2 | `qiime tools import --type 'FeatureTable[Frequency]' --input-format BIOMV100Format --input-path table.biom --output-path table.qza` |

The tree is left out of `ps`, with a message, when it does not have every feature (those under 100 bases are not
aligned): phyloseq would drop the others without saying so. `databases/<set>/table.biom` and `phyloseq/`, from earlier
versions, are still written for the scripts that use them.

**The methods text** is written from the record of the run, never from what Setup shows now: the programs
and references that took part, with their versions, settings and articles. What was skipped or failed is not in it.
Under *Check before publishing* it says what is missing or needs a look (a version that was not recorded, a
reference that failed, few bootstrap trees). It covers the analysis only; sampling, DNA extraction, PCR and
sequencing are yours to add.
