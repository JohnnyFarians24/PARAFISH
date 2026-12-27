"""The works a run may have to cite (plan 5.4), and their two forms: a reference list and BibTeX.

Every article was checked, on 27 December 2026, against its PubMed record (title, authors,
journal, volume, pages and DOI); the four PubMed does not hold (cutadapt, SINTAX, BOLDigger,
MIDORI2) against the publisher's page or a library catalogue. Do not add one from memory.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Tuple


@dataclass(frozen=True)
class Work:
    key: str
    authors: Tuple[str, ...]  # "Surname AB"
    title: str
    year: str = ""  # "" for software cited by its version
    journal: str = ""
    volume: str = ""
    number: str = ""
    pages: str = ""
    doi: str = ""
    url: str = ""
    group: bool = False  # the author is an organisation
    kind: str = "article"

    @property
    def link(self) -> str:
        return f"https://doi.org/{self.doi}" if self.doi else self.url


def _people(text: str) -> Tuple[str, ...]:
    return tuple(name.strip() for name in text.split(","))


WORKS: Dict[str, Work] = {
    work.key: work
    for work in (
        # ── programs
        Work("andrews_fastqc", ("Andrews S",), "FastQC: a quality control tool for high throughput sequence data", "2010",
             url="https://www.bioinformatics.babraham.ac.uk/projects/fastqc/", kind="misc"),
        Work("martin2011", ("Martin M",), "Cutadapt removes adapter sequences from high-throughput sequencing reads", "2011",
             "EMBnet.journal", "17", "1", "10-12", "10.14806/ej.17.1.200"),
        Work("bolger2014", _people("Bolger AM, Lohse M, Usadel B"), "Trimmomatic: a flexible trimmer for Illumina sequence data", "2014",
             "Bioinformatics", "30", "15", "2114-2120", "10.1093/bioinformatics/btu170"),
        Work("rognes2016", _people("Rognes T, Flouri T, Nichols B, Quince C, Mahé F"), "VSEARCH: a versatile open source tool for metagenomics", "2016",
             "PeerJ", "4", "", "e2584", "10.7717/peerj.2584"),
        Work("zhang2014", _people("Zhang J, Kobert K, Flouri T, Stamatakis A"), "PEAR: a fast and accurate Illumina Paired-End reAd mergeR", "2014",
             "Bioinformatics", "30", "5", "614-620", "10.1093/bioinformatics/btt593"),
        Work("edgar2011", _people("Edgar RC, Haas BJ, Clemente JC, Quince C, Knight R"), "UCHIME improves sensitivity and speed of chimera detection", "2011",
             "Bioinformatics", "27", "16", "2194-2200", "10.1093/bioinformatics/btr381"),
        Work("callahan2016", _people("Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJ, Holmes SP"),
             "DADA2: High-resolution sample inference from Illumina amplicon data", "2016", "Nature Methods", "13", "7", "581-583", "10.1038/nmeth.3869"),
        Work("r_core", ("R Core Team",), "R: A Language and Environment for Statistical Computing", journal="",
             url="https://www.R-project.org/", group=True, kind="misc"),
        Work("edgar2016", ("Edgar RC",), "SINTAX: a simple non-Bayesian taxonomy classifier for 16S and ITS sequences", "2016",
             "bioRxiv", "", "", "074161", "10.1101/074161"),
        Work("camacho2009", _people("Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL"),
             "BLAST+: architecture and applications", "2009", "BMC Bioinformatics", "10", "", "421", "10.1186/1471-2105-10-421"),
        Work("buchner2020", _people("Buchner D, Leese F"),
             "BOLDigger – a Python package to identify and organise sequences with the Barcode of Life Data systems", "2020",
             "Metabarcoding and Metagenomics", "4", "", "e53535", "10.3897/mbmg.4.53535"),
        Work("davis2018", _people("Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ"),
             "Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data", "2018",
             "Microbiome", "6", "1", "226", "10.1186/s40168-018-0605-2"),
        Work("katoh2013", _people("Katoh K, Standley DM"),
             "MAFFT multiple sequence alignment software version 7: improvements in performance and usability", "2013",
             "Molecular Biology and Evolution", "30", "4", "772-780", "10.1093/molbev/mst010"),
        Work("price2010", _people("Price MN, Dehal PS, Arkin AP"), "FastTree 2 – approximately maximum-likelihood trees for large alignments", "2010",
             "PLoS ONE", "5", "3", "e9490", "10.1371/journal.pone.0009490"),
        Work("kozlov2019", _people("Kozlov AM, Darriba D, Flouri T, Morel B, Stamatakis A"),
             "RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference", "2019",
             "Bioinformatics", "35", "21", "4453-4455", "10.1093/bioinformatics/btz305"),
        Work("lemoine2018", _people("Lemoine F, Domelevo Entfellner JB, Wilkinson E, Correia D, Dávila Felipe M, De Oliveira T, Gascuel O"),
             "Renewing Felsenstein's phylogenetic bootstrap in the era of big data", "2018", "Nature", "556", "7702", "452-456", "10.1038/s41586-018-0043-0"),
        # ── references
        Work("quast2013", _people("Quast C, Pruesse E, Yilmaz P, Gerken J, Schweer T, Yarza P, Peplies J, Glöckner FO"),
             "The SILVA ribosomal RNA gene database project: improved data processing and web-based tools", "2013",
             "Nucleic Acids Research", "41", "D1", "D590-D596", "10.1093/nar/gks1219"),
        Work("guillou2013", _people(
            "Guillou L, Bachar D, Audic S, Bass D, Berney C, Bittner L, Boutte C, Burgaud G, de Vargas C, Decelle J, del Campo J, Dolan JR, "
            "Dunthorn M, Edvardsen B, Holzmann M, Kooistra WH, Lara E, Le Bescot N, Logares R, Mahé F, Massana R, Montresor M, Morard R, Not F, "
            "Pawlowski J, Probert I, Sauvadet AL, Siano R, Stoeck T, Vaulot D, Zimmermann P, Christen R"),
             "The Protist Ribosomal Reference database (PR2): a catalog of unicellular eukaryote small sub-unit rRNA sequences with curated taxonomy", "2013",
             "Nucleic Acids Research", "41", "D1", "D597-D604", "10.1093/nar/gks1160"),
        Work("leray2022", _people("Leray M, Knowlton N, Machida RJ"),
             "MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences",
             "2022", "Environmental DNA", "4", "4", "894-907", "10.1002/edn3.303"),
        Work("ratnasingham2007", _people("Ratnasingham S, Hebert PD"), "BOLD: The Barcode of Life Data System (http://www.barcodinglife.org)", "2007",
             "Molecular Ecology Notes", "7", "3", "355-364", "10.1111/j.1471-8286.2007.01678.x"),
        Work("sayers2022", _people("Sayers EW, Cavanaugh M, Clark K, Pruitt KD, Schoch CL, Sherry ST, Karsch-Mizrachi I"), "GenBank", "2022",
             "Nucleic Acids Research", "50", "D1", "D161-D164", "10.1093/nar/gkab1135"),
        Work("schoch2020", _people(
            "Schoch CL, Ciufo S, Domrachev M, Hotton CL, Kannan S, Khovanskaya R, Leipe D, Mcveigh R, O'Neill K, Robbertse B, Sharma S, Soussov V, "
            "Sullivan JP, Sun L, Turner S, Karsch-Mizrachi I"),
             "NCBI Taxonomy: a comprehensive update on curation, resources and tools", "2020", "Database", "2020", "", "baaa062", "10.1093/database/baaa062"),
        # ── primers
        Work("stoeck2010", _people("Stoeck T, Bass D, Nebel M, Christen R, Jones MD, Breiner HW, Richards TA"),
             "Multiple marker parallel tag environmental DNA sequencing reveals a highly complex eukaryotic community in marine anoxic water", "2010",
             "Molecular Ecology", "19", "Suppl 1", "21-31", "10.1111/j.1365-294X.2009.04480.x"),
        Work("leray2013", _people("Leray M, Yang JY, Meyer CP, Mills SC, Agudelo N, Ranwez V, Boehm JT, Machida RJ"),
             "A new versatile primer set targeting a short fragment of the mitochondrial COI region for metabarcoding metazoan diversity: "
             "application for characterizing coral reef fish gut contents", "2013", "Frontiers in Zoology", "10", "", "34", "10.1186/1742-9994-10-34"),
        Work("geller2013", _people("Geller J, Meyer C, Parker M, Hawk H"),
             "Redesign of PCR primers for mitochondrial cytochrome c oxidase subunit I for marine invertebrates and application in all-taxa biotic surveys", "2013",
             "Molecular Ecology Resources", "13", "5", "851-861", "10.1111/1755-0998.12138"),
        Work("miya2015", _people("Miya M, Sato Y, Fukunaga T, Sado T, Poulsen JY, Sato K, Minamoto T, Yamamoto S, Yamanaka H, Araki H, Kondoh M, Iwasaki W"),
             "MiFish, a set of universal PCR primers for metabarcoding environmental DNA from fishes: detection of more than 230 subtropical marine species", "2015",
             "Royal Society Open Science", "2", "7", "150088", "10.1098/rsos.150088"),
        Work("riaz2011", _people("Riaz T, Shehzad W, Viari A, Pompanon F, Taberlet P, Coissac E"),
             "ecoPrimers: inference of new DNA barcode markers from whole genome sequence analysis", "2011",
             "Nucleic Acids Research", "39", "21", "e145", "10.1093/nar/gkr732"),
        Work("berry2017", _people("Berry TE, Osterrieder SK, Murray DC, Coghlan ML, Richardson AJ, Grealy AK, Stat M, Bejder L, Bunce M"),
             "DNA metabarcoding for diet analysis and biodiversity: A case study using the endangered Australian sea lion (Neophoca cinerea)", "2017",
             "Ecology and Evolution", "7", "14", "5435-5453", "10.1002/ece3.3123"),
        # ── PARAFISH
        Work("faria2026", ("Faria JFF",), "PARAFISH", "2026", doi="10.5281/zenodo.25124840", kind="misc"),
    )
}

# The presets whose primers were published as they are; the others are named by their sequences.
PRESET_WORKS = {
    "18S_V4_TAReuk": ("stoeck2010",),
    "COI_Leray": ("leray2013", "geller2013"),
    "12S_MiFish_UE": ("miya2015",),
    "12S_Riaz_V5": ("riaz2011",),
    "16S_Berry_Fish": ("berry2017",),
}


def _surname(author: str, group: bool) -> str:
    return author if group else author.rsplit(" ", 1)[0]


def in_text(key: str) -> str:
    """"Rognes et al., 2016", to go between brackets."""
    work = WORKS[key]
    names = [_surname(author, work.group) for author in work.authors]
    who = names[0] if len(names) == 1 else " and ".join(names) if len(names) == 2 else f"{names[0]} et al."
    return f"{who}, {work.year}" if work.year else who


def reference(key: str, version: str = "") -> str:
    """One line of the reference list. Past eight authors, the first six and "et al.".

    ``version`` is shown for software cited as such; the version in an article's line would be read as the article's.
    """
    work = WORKS[key]
    authors = work.authors if len(work.authors) <= 8 else (*work.authors[:6], "et al.")
    line = ", ".join(authors) + (f" ({work.year})" if work.year else "") + f". {work.title}"
    line += f" (version {version})" if version and work.kind == "misc" else ""
    line += "" if line.endswith("?") else "."
    if work.journal:
        place = f" {work.volume}" if work.volume else ""
        place += f"({work.number})" if work.number else ""
        line += f" {work.journal}{place}" + (f"{':' if work.volume else ' '}{work.pages}" if work.pages else "") + "."
    return f"{line} {work.link}"


def _bib_author(author: str, group: bool) -> str:
    if group:
        return "{" + author + "}"
    surname, initials = author.rsplit(" ", 1)
    return f"{surname}, " + " ".join(f"{letter}." for letter in initials)


def bibtex(keys: Iterable[str], versions: Dict[str, str] | None = None) -> str:
    """The entries of ``keys``, once each and in order, ready for Zotero, Mendeley or LaTeX (UTF-8)."""
    versions = versions or {}
    entries: List[str] = []
    for key in dict.fromkeys(keys):
        work = WORKS[key]
        version = versions.get(key, "") if work.kind == "misc" else ""
        fields = [
            ("author", " and ".join(_bib_author(author, work.group) for author in work.authors)),
            ("title", "{" + work.title + "}"),
            ("year", work.year),
            ("journal", work.journal),
            ("volume", work.volume),
            ("number", work.number),
            ("pages", work.pages.replace("-", "--")),
            ("note", f"Version {version}" if version else ""),
            ("doi", work.doi),
            ("url", work.link),
        ]
        body = ",\n".join(f"  {name} = {{{value}}}" for name, value in fields if value)
        entries.append(f"@{work.kind}{{{key},\n{body}\n}}\n")
    return "\n".join(entries)
