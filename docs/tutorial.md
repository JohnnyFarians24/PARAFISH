# Tutorial

From two small samples to a list of parasites, page by page. The reads come with PARAFISH. It takes about
half an hour, most of it the first download; the run itself takes one to a few minutes.

You need PARAFISH installed and open at <http://localhost:8050> ([Install](install.md)).

**The samples.** They are synthetic: 18S reads made from known sequences, so the right answer is known.

| Sample | What was put in it |
|---|---|
| `SYN18S_BLANK` | A cod (*Gadus morhua*) without parasites |
| `SYN18S_SPIKED` | The same cod, a nematode (*Hysterothylacium reliquens*), a digenean (*Derogenes varicus*), a tapeworm (*Bothriocephalus scorpii*), and a sequence changed on purpose in 5% of its bases, which is no known species |

## 1. Get the references

In the terminal, in the folder of PARAFISH:

```bash
docker compose exec parafish parafish db fetch pr2 taxdump
```

It downloads the PR2 reference and the NCBI taxonomy, once.

## 2. Load the example

In **Project**, press **Load example**. It makes a project with the two samples and opens **Samples**.

![The button, in the Project page](assets/tutorial/project.png)

![The two samples, with their host](assets/tutorial/samples_table.png)

Each sample has two files, `_R1` and `_R2`: the two reads of each pair. The marker, 18S, was found in their names.

- **Host** is the fish the sample was taken from. Its DNA is most of the reads, and is set apart from the parasites.
- **Type** stays *Sample*. Despite its name, `SYN18S_BLANK` is a fish without parasites, not a negative control. In
  your own data, mark the extraction and PCR blanks here: they are used to find contamination.

## 3. Setup

Open **Setup**. The settings are ready for most runs. Change one thing: in **4 · Identify species**, leave
only **PR2** ticked. (SILVA is good for 18S too, but it is a larger download, and BOLD has no 18S.)

![Only PR2 is ticked](assets/tutorial/setup_sources.png)

At the bottom, press **Run Pipeline**.

![The button that takes you to Progress](assets/tutorial/setup_run.png)

## 4. Progress

Press **Start Pipeline**. The log shows each step. You can close the browser: the run goes on.

![A finished run](assets/tutorial/progress.png)

When it says **Overall: success**, look at the pages of the stages, in the menu on the left.

## 5. What each page shows

**QC.** The quality of the reads. FastQC marks *Sequence Duplication* and *Overrepresented sequences* in red:
in metabarcoding this is expected, since every read is a copy of the same short piece of DNA.

![The QC page](assets/tutorial/qc.png)

**Preprocess.** How many reads each step kept. In `syn18s_spiked_02` only about 79% of the pairs could be
merged. The others are the digenean and the tapeworm: their fragment is longer than the two reads together, so
the reads do not meet. PARAFISH keeps them as *joined* sequences instead of losing them.

**Analysis.** The reads were grouped into 5 OTUs. The same reads also gave 5 ASVs, by the other method.

![The Analysis page](assets/tutorial/analysis.png)

**Databases.** The name of each OTU, its evidence, and what each reference said. The last page below reads
this table with you.

![The names of the five OTUs](assets/tutorial/consensus.png)

**Phylo.** The tree. `OTU3`, which has no name, is next to `OTU2`, a nematode: the tree says what it is close to
when the reference cannot say what it is.

![The Phylo page](assets/tutorial/phylo.png)

## 6. Results

**The read funnel** shows how many reads reached the end. Bars in red are steps that lost more than expected.

![The read funnel](assets/tutorial/funnel.png)

**Community composition** leaves the host out. The fish without parasites has nothing left, as it should, and
the other has roundworms (Nematoda) and flatworms (Platyhelminthes).

![Only the second sample has parasites](assets/tutorial/composition.png)

**The five OTUs**, compared with what was put in the samples:

| OTU | Reads: blank | Reads: spiked | Name given | What it was |
|---|---|---|---|---|
| OTU1 | 1848 | 1466 | *Gadus morhua* | The cod. Right, and marked as host |
| JOTU1 | 0 | 192 | *Derogenes varicus* | Right |
| JOTU2 | 0 | 194 | *Bothriocephalus scorpii* | Right |
| OTU2 | 0 | 187 | genus *Hysterothylacium* | *H. reliquens*: right, but only to the genus |
| OTU3 | 0 | 179 | Eukaryota | The changed sequence: no species, and PARAFISH does not invent one |

The names starting with J are the joined ones. The last two rows are the most useful of this tutorial. The
18S of *Hysterothylacium* species is almost the same, so the name stops at the genus. And a sequence that is
not close enough to any reference stays without a name, instead of getting that of its nearest relative.
[Reading the results](results.md) explains how that is decided.

If your numbers are these, your installation gives the results it should.

## 7. Take the results

At the bottom of **Results**:

- **Download all** is a ZIP with every table, the tree, and `PROVENANCE.txt`, which records how the run was made.
- **For R, QIIME 2 and Python** has the same data in the formats of those programs.
- **Methods text, citations and settings** is the paragraph for a paper, written from the record of this run.

## Next

- Run your own samples: [Running an analysis](running.md).
- With other sources or settings: **Repeat this run**, in Results, keeps the stages that would come out the same.
- Without the browser, for many runs: [Without the browser](command_line.md).
