# Third-party licences

PARAFISH's own code is under the [MIT licence](LICENSE). This file lists what is not PARAFISH's: the
programs its Docker image contains, the code adapted from another project, and the reference data it
downloads or keeps in the repository. Each licence was read on 27 December 2026 at the source linked.

This is a record of what each licence says, not legal advice.

## Programs in the Docker image

PARAFISH runs these as separate programs and does not modify them.

| Program | Version | Licence | Where it is stated |
|---|---|---|---|
| FastQC | 0.13.0 | GPL-3.0-or-later | LICENSE in the [source](https://github.com/s-andrews/FastQC) and in the package |
| cutadapt | 5.2 | MIT | [LICENSE](https://github.com/marcelm/cutadapt/blob/main/LICENSE) |
| Trimmomatic | 0.39 | GPL-3.0 | [LICENSE](https://github.com/usadellab/Trimmomatic/blob/main/LICENSE) |
| VSEARCH | 2.32.0 | GPL-3.0-or-later or BSD-2-Clause | [LICENSE.txt](https://github.com/torognes/vsearch/blob/master/LICENSE.txt) |
| DADA2 | 1.38.0 | LGPL-2 | [DESCRIPTION](https://github.com/benjjneb/dada2/blob/master/DESCRIPTION) |
| R | 4.5.3 | GPL-2.0-or-later | COPYING in the package; [R licences](https://www.r-project.org/Licenses/) |
| BLAST+ | 2.17.0 | public domain (US Government work) | LICENSE in the package |
| BOLDigger3 | 3.0.3 | MIT | [LICENSE](https://github.com/DominikBuchner/BOLDigger3/blob/main/LICENSE) |
| MAFFT | 7.526 | BSD-3-Clause | licence file in the package, built without the extensions |
| FastTree | 2.2.0 | GPL-2.0-or-later | header of [FastTree.c](https://github.com/morgannprice/fasttree/blob/main/FastTree.c) |
| RAxML-NG | 2.0.3 | AGPL-3.0 | [LICENSE.txt](https://github.com/amkozlov/raxml-ng/blob/master/LICENSE.txt) |
| OpenJDK | 27.0.1.1 | GPL-2.0-or-later with the Classpath exception | LICENSE in the package |

**Everything else in the image.** [`docker/licences.tsv`](docker/licences.tsv) has the 337 Conda and Python packages,
these included, each with its version, licence and the address of its source code. It is made by
`scripts/licences.py` from what the packages say of themselves, corrected by hand where they say nothing or
are vague. None of them forbids commercial use or redistribution.

**The texts.** The image keeps the licence texts of the Conda packages in
`$MAMBA_ROOT_PREFIX/share/third-party-licences/`, the common ones (GPL, LGPL, AGPL, Artistic, BSD, MIT) in
`$MAMBA_ROOT_PREFIX/lib/R/share/licenses/`, those of the Python packages beside each package, and those of the Debian
packages in `/usr/share/doc/*/copyright`.

**Not in the image.** PEAR is not distributed: its licence (CC BY-NC-SA 3.0) forbids commercial use. Whoever wants it
installs it.

## Code adapted from another project

| Where | From | Licence |
|---|---|---|
| `decontam_prevalence` and the functions it uses, in `databases/database_metrics.py`; the scores in `tests/data/decontam_1.30.0_prevalence.csv.gz` | [decontam](https://github.com/benjjneb/decontam) 1.30.0 (Davis et al. 2018), translated from R to Python | [Artistic-2.0](https://github.com/benjjneb/decontam/blob/master/DESCRIPTION) |

## Reference data

`parafish db fetch` downloads SILVA, PR2, MIDORI2 and the NCBI files from their publishers; the image has none of them.
Setup shows these licences for the sources chosen, and the methods text of a run for the ones it used.

| Data | Licence | Where it is stated | What it asks |
|---|---|---|---|
| SILVA (138 and later) | CC BY 4.0 | [licence page](https://www.arb-silva.de/silva-license-information) | credit SILVA and link to the licence. Commercial users may also have duties under the Cali Fund |
| PR2 5.1.1 | MIT | [LICENSE.md](https://github.com/pr2database/pr2database/blob/master/LICENSE.md) | keep the copyright notice with copies |
| MIDORI2 GB273 | CC BY 4.0 | [Zenodo record](https://doi.org/10.5281/zenodo.22685701) (1) | credit MIDORI2 and link to the licence |
| BOLD public data | CC BY-SA 4.0 | [data packages page](https://bench.boldsystems.org/index.php/datapackages/Latest), package of 23 October 2026 (2) | credit BOLD Systems; share copies and adapted versions **under the same licence** |
| GenBank, NCBI Taxonomy, NCBI's BLAST databases | no restrictions from NCBI | [usage policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) | acknowledge NCBI; submitters may claim rights to their own sequences |

(1) Not opened from the machine this was written on: read in the licence that
[nf-core/ampliseq](https://github.com/nf-core/ampliseq/issues/1130) quotes from the record.
(2) Read in a search engine's copy of the page, which does not let programs open it.
The page is about the current package: look at the one of the release you use.

**BOLD packages.** `parafish db build bold` makes a package from BOLD's public data. It may be passed on, with credit to
BOLD and under CC BY-SA 4.0, not MIT. Its `manifest.json` says so.

## Data in the repository

| Files | From | Licence |
|---|---|---|
| `tests/data/public/references/silva_mini*`, `tax_slv_ssu_mini*` | SILVA 138.2, an excerpt | CC BY 4.0 |
| `tests/data/public/references/pr2_mini*` | PR2 5.1.1, an excerpt. Copyright 2012-2021 D. Vaulot, L. Guillou, J. del Campo, F. Mahé and others | MIT |
| `tests/data/public/references/taxdump_mini`, `ncbi_ssu_mini`, `mito_fish_mini` | NCBI Taxonomy, NCBI's SSU eukaryote set and RefSeq mitochondrial genomes, excerpts | no restrictions from NCBI |
| `tests/data/public/reads/SRR*` | BioProject [PRJNA1334324](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1334324), two samples | no restrictions, by the [INSDC policy](https://www.insdc.org/?p=13) |
| `tests/data/public/reads/SYN18S*` | reads simulated from sequences of SILVA 138.2, changed: cut, with errors added | CC BY 4.0 |

The results in `golden/public_*` are made from these files, and keep names and sequences of them.

There is no BOLD excerpt in the repository.

## When something is added

After a change to `conda-lock.yml` or `requirements.lock`, run `scripts/licences.py` again. `tests/test_licences.py` fails
while a package has no licence here, or has one that forbids commercial use.
