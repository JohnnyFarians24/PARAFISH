#!/usr/bin/env python
"""Build the small public test set under tests/data/public (plan task 0.4).

Every input is public and every step is seeded, so anyone can rebuild the set from the
same sources and get the same bytes. Three subcommands:

``coi``
    Two MiCOI samples of the Guadiana dataset (BioProject PRJNA1334324, public in the
    SRA) reduced to N read pairs each. R1 and R2 keep the same reads, drawn uniformly
    across the file with a fixed seed (scripts/make_fixture.py does the sampling).

``synth18s``
    Synthetic 18S V4 read pairs, built with the method of the thesis positive control
    (section 5.4.3): each amplicon is cut from a public SILVA record between the binding
    sites of the TAReuk primers, the reads carry an 8 bp inline sample tag and the exact
    primer sequences at their 5' ends, quality strings are copied from real public reads
    and sequencing errors are drawn from them. The design reproduces the thesis test on public material only:

      SYN18S_SPIKED  host (fish) + Hysterothylacium reliquens + a 5%-divergent copy of it
                     + Derogenes varicus (digenean, 452 bp insert) + Bothriocephalus
                     scorpii (cestode, 520 bp insert)
      SYN18S_BLANK   host only

    With 2 x 256 bp reads, the two flatworm amplicons do not overlap enough to merge, so
    this set shows the Phase 2 loss today and will show its fix.

``refs``
    Minimal SILVA and PR2 references: the records of the synthetic taxa plus every record
    of the same genera and a seeded sample of their families, written in the formats the
    platform reads (SILVA FASTA with lineages, the SILVA rank file reduced to the lineages
    kept, PR2 mothur FASTA + taxonomy).

Every output is listed with its sha256 in tests/data/public/MANIFEST.json, together with
the source files, their licences and the seeds.

Usage:
    python scripts/build_test_data.py coi --pair SRR35620923 R1.fastq.gz R2.fastq.gz \\
        --pair SRR35620930 R1.fastq.gz R2.fastq.gz
    python scripts/build_test_data.py synth18s --silva SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz \\
        --quality-from SRR35620923_R1.fastq.gz SRR35620923_R2.fastq.gz
    python scripts/build_test_data.py refs --silva ... --silva-ranks tax_slv_ssu_138.2.txt.gz \\
        --pr2-fasta pr2_version_5.1.1_SSU_mothur.fasta.gz --pr2-tax pr2_version_5.1.1_SSU_mothur.tax.gz
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

OUT = ROOT / "tests" / "data" / "public"
READS = OUT / "reads"
REFS = OUT / "references"
MANIFEST = OUT / "MANIFEST.json"

TAREUK_FWD = "CCAGCASCYGCGGTAATTCC"
TAREUK_REV = "ACTTTCGTTCTTGATYRA"

# Synthetic design. Accessions are SILVA 138.2 NR99 records (the thesis used the same
# three parasites); the host is chosen by name, see HOST_SPECIES.
SPIKES = {
    "Hysterothylacium_reliquens": "U94376",
    "Derogenes_varicus": "AJ287511",
    "Bothriocephalus_scorpii": "AJ228776",
}
HOST_SPECIES = "Gadus morhua"
# SILVA records added to the minimal reference by accession, each for the behaviour it
# tests. FR874430 is the only teleost record in SILVA 138.2 NR99 named as an environmental
# sequence ("uncultured marine picoeukaryote", lineage down to Teleostei); in the thesis it
# is the record that kept the host OTU at the domain (section 5.4.4, plan task 1.4).
EXTRA_SILVA = {"FR874430": "environmental name on a teleost lineage (thesis 5.4.4, plan 1.4)"}
DIVERGENCE = 0.05
PAIRS = {
    "SYN18S_SPIKED": {"host": 1600, "Hysterothylacium_reliquens": 200, "H_reliquens_divergent": 200,
                      "Derogenes_varicus": 200, "Bothriocephalus_scorpii": 200},
    "SYN18S_BLANK": {"host": 2000},
}
READ_LENGTH = 256
SEED = 20261218

# The thesis reads carried an inline sample tag before each primer, and the tag is what
# kept the digenean amplicon from merging (thesis 5.4.3: "with the tags and primers, reads
# of 256 bp overlap by fewer than 10 bp on the digenean amplicon"). The public Guadiana
# reads have no tags, so each synthetic sample gets one fixed 8 bp tag per strand: the
# digenean fragment is then 8 + 20 + 452 + 18 + 8 = 506 bp, 6 bp of overlap with 2 x 256 bp
# reads, under the 10 bp PEAR needs; without the tags it is 490 bp and merges.
TAG_LENGTH = 8

# Read-through into the Illumina adapter when the fragment is shorter than the read.
ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _open(path: Path, mode: str = "rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def _gz_writer(path: Path):
    """gzip with mtime 0, so the same content always gives the same bytes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    return gzip.GzipFile(filename="", mode="wb", fileobj=path.open("wb"), mtime=0)


def read_fasta(path: Path):
    header, chunks = None, []
    with _open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            else:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def load_manifest() -> dict:
    if MANIFEST.exists():
        return json.loads(MANIFEST.read_text(encoding="utf-8"))
    return {"description": "Public test set of PARAFISH (plan task 0.4). Rebuild with scripts/build_test_data.py.", "parts": {}}


def save_manifest(manifest: dict) -> None:
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _outputs(paths) -> dict:
    return {str(p.relative_to(ROOT)): {"sha256": sha256(p), "bytes": p.stat().st_size} for p in paths}


# ── coi ─────────────────────────────────────────────────────────────────────


def cmd_coi(args) -> int:
    from make_fixture import subsample_pair

    written, summaries = [], []
    for accession, r1, r2 in args.pair:
        summary = subsample_pair(accession, Path(r1), Path(r2), READS, args.n, args.seed)
        summaries.append(summary)
        written += [READS / f"{accession}_R1.fastq.gz", READS / f"{accession}_R2.fastq.gz"]
    manifest = load_manifest()
    manifest["parts"]["coi"] = {
        "source": "Guadiana estuary ichthyoplankton, MiCOI assay (mlCOIintF / LoboR1), BioProject PRJNA1334324 (SRA, public)",
        "samples": summaries,
        "pairs_per_sample": args.n,
        "seed": args.seed,
        "outputs": _outputs(written),
    }
    save_manifest(manifest)
    for summary in summaries:
        print(f"{summary['sample']}: {summary['kept']} of {summary['source_reads']} pairs")
    return 0


# ── synth18s ────────────────────────────────────────────────────────────────


def _primer_hits(seq: str, primer: str, max_mismatches: int):
    """Positions where the IUPAC primer matches ``seq`` with at most ``max_mismatches``."""
    allowed = [IUPAC[base] for base in primer]
    n = len(primer)
    best = None
    for start in range(0, len(seq) - n + 1):
        mismatches = 0
        for offset, bases in enumerate(allowed):
            if seq[start + offset] not in bases:
                mismatches += 1
                if mismatches > max_mismatches:
                    break
        else:
            if best is None or mismatches < best[1]:
                best = (start, mismatches)
    return best


def cut_insert(seq: str, max_mismatches: int = 4) -> str:
    """The template between the forward primer and the reverse primer's binding site."""
    seq = seq.upper().replace("U", "T")
    fwd = _primer_hits(seq, TAREUK_FWD, max_mismatches)
    rev = _primer_hits(seq, revcomp(TAREUK_REV), max_mismatches)
    if not fwd or not rev or rev[0] <= fwd[0] + len(TAREUK_FWD):
        raise ValueError("primer binding sites not found")
    return seq[fwd[0] + len(TAREUK_FWD): rev[0]]


def _species_name(level: str) -> str:
    """SILVA appends common names: "Gadus morhua (Atlantic cod)" -> "Gadus morhua"."""
    return level.split(" (", 1)[0].strip()


def _is_host(header: str) -> bool:
    # SILVA also has bacterial records named after the fish they came from
    # ("Bacteria;...;Actinomyces;Gadus morhua (Atlantic cod)"); the host is the chordate.
    lineage = _silva_lineage(header)
    return bool(lineage) and "Chordata" in lineage and _species_name(lineage[-1]) == HOST_SPECIES


def _concrete(primer: str, rng: random.Random) -> str:
    """One concrete oligo of a degenerate primer, as a real primer pool would contain."""
    return "".join(rng.choice(IUPAC[base]) for base in primer)


def _diverge(seq: str, fraction: float, rng: random.Random) -> str:
    positions = rng.sample(range(len(seq)), round(len(seq) * fraction))
    out = list(seq)
    for position in positions:
        out[position] = rng.choice([b for b in "ACGT" if b != out[position]])
    return "".join(out)


def _quality_pool(r1: Path, r2: Path, length: int, limit: int = 5000):
    pool = []
    with _open(r1) as h1, _open(r2) as h2:
        while len(pool) < limit:
            block1 = [h1.readline() for _ in range(4)]
            block2 = [h2.readline() for _ in range(4)]
            if not block1[0] or not block2[0]:
                break
            q1, q2 = block1[3].strip(), block2[3].strip()
            if len(q1) >= length and len(q2) >= length:
                pool.append((q1[:length], q2[:length]))
    if not pool:
        raise SystemExit(f"no read pairs of at least {length} bp in {r1} / {r2}")
    return pool


def _with_errors(seq: str, quality: str, rng: random.Random) -> str:
    out = []
    for base, char in zip(seq, quality):
        error = 10 ** (-(ord(char) - 33) / 10)
        out.append(rng.choice([b for b in "ACGT" if b != base]) if rng.random() < error else base)
    return "".join(out)


def _read(fragment: str, adapter: str, length: int) -> str:
    read = fragment[:length]
    if len(read) < length:
        read = (read + adapter + "A" * length)[:length]
    return read


def cmd_synth18s(args) -> int:
    rng = random.Random(args.seed)
    wanted = set(SPIKES.values())
    records, host = {}, None
    for header, seq in read_fasta(Path(args.silva)):
        accession = header.split()[0].split(".")[0]
        if accession in wanted:
            records[accession] = (header, seq)
        elif host is None and _is_host(header):
            try:
                cut_insert(seq, max_mismatches=0)
                host = (header, seq)
            except ValueError:
                pass
        if len(records) == len(wanted) and host is not None:
            break
    missing = wanted - set(records)
    if missing or host is None:
        raise SystemExit(f"not found in {args.silva}: {sorted(missing)}{' and the host' if host is None else ''}")

    inserts = {"host": cut_insert(host[1])}
    sources = {"host": host[0]}
    for name, accession in SPIKES.items():
        inserts[name] = cut_insert(records[accession][1])
        sources[name] = records[accession][0]
    inserts["H_reliquens_divergent"] = _diverge(inserts["Hysterothylacium_reliquens"], DIVERGENCE, rng)
    sources["H_reliquens_divergent"] = f"{sources['Hysterothylacium_reliquens']} with {DIVERGENCE:.0%} random substitutions"

    pool = _quality_pool(Path(args.quality_from[0]), Path(args.quality_from[1]), args.read_length)
    written, truth, tags = [], {}, {}
    for sample, design in PAIRS.items():
        order = [name for name, count in design.items() for _ in range(count)]
        rng.shuffle(order)
        tag_f = "".join(rng.choice("ACGT") for _ in range(TAG_LENGTH))
        tag_r = "".join(rng.choice("ACGT") for _ in range(TAG_LENGTH))
        tags[sample] = {"forward": tag_f, "reverse": tag_r}
        r1_path, r2_path = READS / f"{sample}_R1.fastq.gz", READS / f"{sample}_R2.fastq.gz"
        with _gz_writer(r1_path) as out1, _gz_writer(r2_path) as out2:
            for index, name in enumerate(order, start=1):
                fragment = tag_f + _concrete(TAREUK_FWD, rng) + inserts[name] + revcomp(tag_r + _concrete(TAREUK_REV, rng))
                q1, q2 = rng.choice(pool)
                read1 = _with_errors(_read(fragment, ADAPTER_R1, args.read_length), q1, rng)
                read2 = _with_errors(_read(revcomp(fragment), ADAPTER_R2, args.read_length), q2, rng)
                out1.write(f"@{sample}:{index}:{name} 1:N:0:1\n{read1}\n+\n{q1}\n".encode())
                out2.write(f"@{sample}:{index}:{name} 2:N:0:1\n{read2}\n+\n{q2}\n".encode())
        written += [r1_path, r2_path]
        truth[sample] = design

    truth_path = READS / "SYN18S_truth.fasta"
    with truth_path.open("w", encoding="utf-8") as handle:
        for name, insert in inserts.items():
            handle.write(f">{name} insert_length={len(insert)}\n{insert}\n")
    written.append(truth_path)

    manifest = load_manifest()
    manifest["parts"]["synth18s"] = {
        "method": "thesis section 5.4.3, on public material: amplicons cut from SILVA between the TAReuk primers, "
                  "exact primer sequences at the read ends, qualities copied from real public reads, errors drawn from them",
        "primers": {"forward": TAREUK_FWD, "reverse": TAREUK_REV},
        "inline_tags": tags,
        "amplicon_sources": sources,
        "insert_lengths": {name: len(seq) for name, seq in inserts.items()},
        "pairs": truth,
        "read_length": args.read_length,
        "quality_source": [Path(p).name for p in args.quality_from],
        "seed": args.seed,
        "outputs": _outputs(written),
    }
    save_manifest(manifest)
    for name, seq in inserts.items():
        print(f"{name}: insert {len(seq)} bp")
    return 0


# ── refs ────────────────────────────────────────────────────────────────────


def _silva_lineage(header: str) -> list[str]:
    parts = header.split(" ", 1)
    return [level for level in (parts[1] if len(parts) > 1 else "").split(";") if level]


def cmd_refs(args) -> int:
    rng = random.Random(args.seed)
    targets = {name.replace("_", " ") for name in SPIKES} | {HOST_SPECIES}
    target_genera = {name.split()[0] for name in targets}

    # SILVA: every record of the target genera, plus a seeded sample of each of their
    # families, so a classifier has close relatives to choose between. Two passes, so the
    # full SILVA file (500,000 records) is never held in memory.
    # SILVA eukaryote lineages are not Linnaean (a fish goes straight from Teleostei to the
    # species), so "relatives" are the records that share the target's parent level.
    def genus_of(lineage):
        return _species_name(lineage[-1]).split()[0]

    def eligible(lineage):
        return len(lineage) >= 3 and lineage[0] == "Eukaryota"

    target_families = set()
    for header, _ in read_fasta(Path(args.silva)):
        lineage = _silva_lineage(header)
        if eligible(lineage) and genus_of(lineage) in target_genera:
            target_families.add(lineage[-2])
    kept, reservoirs, seen = [], {family: [] for family in target_families}, {family: 0 for family in target_families}
    for header, seq in read_fasta(Path(args.silva)):
        lineage = _silva_lineage(header)
        if not eligible(lineage):
            continue
        if genus_of(lineage) in target_genera or header.split(".")[0] in EXTRA_SILVA:
            kept.append((header, seq))
        elif lineage[-2] in target_families:
            family = lineage[-2]
            seen[family] += 1
            if len(reservoirs[family]) < args.per_family:
                reservoirs[family].append((header, seq))
            else:
                slot = rng.randrange(seen[family])
                if slot < args.per_family:
                    reservoirs[family][slot] = (header, seq)
    for family in sorted(reservoirs):
        kept += reservoirs[family]

    REFS.mkdir(parents=True, exist_ok=True)
    silva_out = REFS / "silva_mini.fasta.gz"
    with _gz_writer(silva_out) as out:
        for header, seq in sorted(kept):
            out.write(f">{header}\n{seq}\n".encode())
    written = [silva_out]

    if args.silva_ranks:
        paths = set()
        for header, _ in kept:
            lineage = _silva_lineage(header)[:-1]
            for depth in range(1, len(lineage) + 1):
                paths.add(";".join(lineage[:depth]) + ";")
        ranks_out = REFS / "tax_slv_ssu_mini.txt.gz"
        with _open(Path(args.silva_ranks)) as handle, _gz_writer(ranks_out) as out:
            for line in handle:
                if line.split("\t", 1)[0] in paths:
                    out.write(line.encode())
        written.append(ranks_out)

    if args.pr2_fasta and args.pr2_tax:
        taxonomy = {}
        with _open(Path(args.pr2_tax)) as handle:
            for line in handle:
                identifier, _, lineage = line.rstrip("\n").partition("\t")
                taxonomy[identifier] = lineage
        keep_ids = []
        for identifier, lineage in taxonomy.items():
            levels = [level for level in lineage.split(";") if level]
            if levels and any(level.split("_")[0] in target_genera for level in levels[-2:]):
                keep_ids.append(identifier)
        keep = set(keep_ids)
        fasta_out, tax_out = REFS / "pr2_mini_mothur.fasta.gz", REFS / "pr2_mini_mothur.tax.gz"
        with _gz_writer(fasta_out) as out:
            for header, seq in read_fasta(Path(args.pr2_fasta)):
                if header.split()[0] in keep:
                    out.write(f">{header}\n{seq}\n".encode())
        with _gz_writer(tax_out) as out:
            for identifier in sorted(keep):
                out.write(f"{identifier}\t{taxonomy[identifier]}\n".encode())
        written += [fasta_out, tax_out]

    manifest = load_manifest()
    manifest["parts"]["references"] = {
        "selection": f"eukaryote records of the genera {sorted(target_genera)}, and up to {args.per_family} records of each "
                     f"parent level of theirs in the SILVA lineage ({sorted(target_families)})",
        "sources": {
            "silva": {"file": Path(args.silva).name, "licence": "CC BY 4.0 (SILVA, release 138 onwards): https://www.arb-silva.de/silva-license-information"},
            **({"silva_ranks": {"file": Path(args.silva_ranks).name, "licence": "CC BY 4.0 (SILVA)"}} if args.silva_ranks else {}),
            **({"pr2": {"file": Path(args.pr2_fasta).name, "licence": "MIT (PR2 repository): https://github.com/pr2database/pr2database/blob/master/LICENSE.md"}} if args.pr2_fasta else {}),
        },
        "records": {"silva": len(kept)},
        "silva_added_by_accession": EXTRA_SILVA,
        "seed": args.seed,
        "outputs": _outputs(written),
    }
    save_manifest(manifest)
    print(f"SILVA: {len(kept)} records")
    return 0


# ── taxdump ─────────────────────────────────────────────────────────────────


# Taxa that only GenBank names in the thesis cases the consensus tests reproduce (plan 1.1,
# thesis 4.4.5): the blue whiting a BLAST hit gives for the cod host, and mammals.
TAXDUMP_EXTRA_NAMES = ("Micromesistius poutassou", "Sus scrofa", "Homo sapiens")


def cmd_taxdump(args) -> int:
    """A minimal NCBI taxdump for the names of the public references (plan 1.3).

    Every name of every lineage in the minimal SILVA and PR2 references is looked up in the
    full taxdump; every taxon carrying that name (so homonyms stay homonyms) and all their
    ancestors are kept, with all their name rows. The spine then resolves the public runs
    exactly as it would against the full dump.
    """
    import gzip as _gzip

    from core.utils import is_placeholder_name, is_pr2_placeholder, strip_common_name
    from databases.taxonomy_spine import Spine, spine_db_for

    names = set()
    for header, _ in read_fasta(REFS / "silva_mini.fasta.gz"):
        for level in _silva_lineage(header):
            names.add(strip_common_name(level))
    with _gzip.open(REFS / "pr2_mini_mothur.tax.gz", "rt", encoding="utf-8") as handle:
        for line in handle:
            for level in line.rstrip("\n").partition("\t")[2].split(";"):
                if level and not is_pr2_placeholder(level):
                    names.add(level.replace("_", " "))
    names = {name for name in names if name and not is_placeholder_name(name)}
    names.update(TAXDUMP_EXTRA_NAMES)

    source = Path(args.taxdump)
    spine = Spine(spine_db_for(source))
    keep = set()
    for name in sorted(names):
        for taxid, _ in spine.candidates(name):
            keep.update(node for node, _ in spine.full_path(taxid))
    # The minimal NCBI SSU package joins the spine by taxid (plan 1.5).
    ssu_taxonomy = REFS / "ncbi_ssu_mini" / "taxonomy.tsv.gz"
    if ssu_taxonomy.exists():
        with _gzip.open(ssu_taxonomy, "rt", encoding="utf-8") as handle:
            next(handle)
            for line in handle:
                taxid = line.rstrip("\n").split("\t")[-1]
                if taxid.isdigit():
                    keep.update(node for node, _ in spine.full_path(int(taxid)))
    spine.close()

    out = REFS / "taxdump_mini"
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for member in ("nodes.dmp", "names.dmp"):
        target = out / member
        with (source / member).open(encoding="utf-8", errors="replace") as src, target.open("w", encoding="utf-8") as dst:
            for line in src:
                if int(line.split("\t", 1)[0]) in keep:
                    dst.write(line)
        written.append(target)

    manifest = load_manifest()
    manifest["parts"]["taxdump"] = {
        "source": f"NCBI Taxonomy taxdump ({source.name}), downloaded from https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/",
        "licence": "Public domain (information created by or for the US government; NLM acknowledgment requested): https://www.ncbi.nlm.nih.gov/home/about/policies/",
        "selection": "every taxon named in a lineage of the minimal SILVA and PR2 references (homonyms included), plus " + ", ".join(TAXDUMP_EXTRA_NAMES) + " for the consensus tests, the taxa of the minimal NCBI SSU package, and all their ancestors",
        "names_looked_up": len(names),
        "taxa": len(keep),
        "outputs": _outputs(written),
    }
    save_manifest(manifest)
    print(f"taxdump: {len(keep)} taxa from {len(names)} names")
    return 0


# Families of the minimal NCBI SSU package (plan 1.5): the digenean and cestode families of
# the synthetic 18S set and their neighbours. No nematode or fish family: the full NCBI SSU
# database has neither Hysterothylacium nor Gadus, and the near miss to Anisakis would
# only make the public run test the absence of a genus.
PUBLIC_SSU_FAMILIES = ("Derogenidae", "Hemiuridae", "Azygiidae", "Lecithasteridae", "Bothriocephalidae", "Triaenophoridae")


def cmd_ssu(args) -> int:
    """A minimal reference package cut from an NCBI SSU package (scripts/build_reference_package.py)."""
    import csv as _csv
    import gzip as _gzip

    sys.path.insert(0, str(ROOT / "scripts"))
    from build_reference_package import Writer

    from databases.reference_package import load_package, write_manifest

    full = load_package(args.package)
    with _gzip.open(full.taxonomy, "rt", encoding="utf-8") as handle:
        rows = {row["id"]: row for row in _csv.DictReader(handle, delimiter="\t") if row["family"] in PUBLIC_SSU_FAMILIES}
    out = REFS / "ncbi_ssu_mini"
    writer = Writer(out)
    for header, sequence in read_fasta(full.sequences):
        row = rows.get(header.split()[0])
        if row:
            writer.add(row["id"], sequence, {rank: row[rank] for rank in ("kingdom", "phylum", "class", "order", "family", "genus", "species")}, row["taxid"])
    writer.close()
    write_manifest(
        out,
        name="NCBI-SSU-MINI",
        version=full.version,
        source=f"{writer.count} sequences of {', '.join(PUBLIC_SSU_FAMILIES)} from {full.source}",
        licence=full.licence,
        markers=full.markers,
        date=full.date,
    )
    manifest = load_manifest()
    manifest["parts"]["ncbi_ssu_mini"] = {
        "source": full.source,
        "licence": full.licence,
        "selection": "every sequence of the families " + ", ".join(PUBLIC_SSU_FAMILIES),
        "outputs": _outputs([out / "sequences.fasta.gz", out / "taxonomy.tsv.gz", out / "manifest.json"]),
    }
    save_manifest(manifest)
    print(f"OK  {writer.count} sequences -> {out}")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    coi = sub.add_parser("coi")
    coi.add_argument("--pair", nargs=3, action="append", metavar=("ACCESSION", "R1", "R2"), required=True)
    coi.add_argument("--n", type=int, default=2000)
    coi.add_argument("--seed", type=int, default=SEED)
    coi.set_defaults(func=cmd_coi)

    synth = sub.add_parser("synth18s")
    synth.add_argument("--silva", required=True)
    synth.add_argument("--quality-from", nargs=2, required=True, metavar=("R1", "R2"))
    synth.add_argument("--read-length", type=int, default=READ_LENGTH)
    synth.add_argument("--seed", type=int, default=SEED)
    synth.set_defaults(func=cmd_synth18s)

    refs = sub.add_parser("refs")
    refs.add_argument("--silva", required=True)
    refs.add_argument("--silva-ranks")
    refs.add_argument("--pr2-fasta")
    refs.add_argument("--pr2-tax")
    refs.add_argument("--per-family", type=int, default=40)
    refs.add_argument("--seed", type=int, default=SEED)
    refs.set_defaults(func=cmd_refs)

    ssu = sub.add_parser("ssu")
    ssu.add_argument("--package", required=True, help="a full NCBI SSU reference package")
    ssu.set_defaults(func=cmd_ssu)

    taxdump = sub.add_parser("taxdump")
    taxdump.add_argument("--taxdump", required=True, help="folder with the full names.dmp and nodes.dmp")
    taxdump.set_defaults(func=cmd_taxdump)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
