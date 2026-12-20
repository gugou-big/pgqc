#!/usr/bin/env python3
"""Build a small pgqc example dataset from a real reference region.

The dataset exists to show, with data small enough to read by eye, what each
pgqc command takes as input, which parameters it exposes and what it writes.
It is meant to be run **with the real tools and the real databases configured**
-- ``vg``, ``odgi``, ``sourmash``, ``sylph``, ``samtools``, ``kmc``, FCS-GX --
because a run in which everything is skipped teaches nothing about the steps.

What it is
----------
A slice of a real reference assembly (by default a 100 kb window of CHM13
chr1), turned into a small variation graph with two bubbles: one SNP and one
short insertion.  The reference path and three sample paths walk it.  Because
the sequence is genuinely human, QC1's containment against an external human
assembly behaves as it does on real data instead of collapsing to zero.

Two variants:

``clean``
    Every check that runs should pass, so a normal result can be recognised.

``defective``
    Eight defects, each planted in exactly one place so that a reported problem
    is attributable.  One per QC point, so a full run shows every module doing
    something:

    ============================  ==========================================
    planted                       check it is meant to trigger
    ============================  ==========================================
    a segment with no link, no    ``stats`` isolated nodes (FAIL)
    path
    a self-loop                   ``stats`` self-loop fraction (WARN)
    reference FASTA 10% shorter   ``validate`` reference length (WARN)
    one sample path of 150 bp     ``qc5`` short sequence (FAIL)
    a sample whose size is 150 bp ``qc4`` genome size (FAIL)
    ``HG1_h1.fa`` = both alleles  ``qc3`` length ratio (WARN)
    20 kb of *E. coli* in HG2#2   ``qc1`` containment (FAIL) + ``qc2`` (FAIL)
    ============================  ==========================================

    The foreign insert is drawn from a real *E. coli* region rather than
    synthesised, and the window is chosen for k-mer complexity: a tandem repeat
    or a low-complexity tract would be invisible to both containment and
    FCS-GX for reasons that have nothing to do with the QC being demonstrated.
    It is added to the graph as a new segment on HG2's second haplotype, so it
    is a real part of the submitted assembly rather than something bolted onto
    a FASTA afterwards.

    QC1 needs ``--foreign`` (a FASTA of the contaminant species) to plant it;
    without it the other six defects are still planted and ``PLANTED.tsv`` says
    that this one was not.

The GFA this writes is one ``vg`` and ``odgi`` both accept: segment ids are
integers (odgi parses them with ``stol``) and every walk step carries an
orientation (``vg`` requires the ``+``/``-`` terminator).  ``pgqc validate``
checks both rules, so a file that would break ``prepare`` is reported in
seconds rather than hours into a run.

Usage
-----
::

    python3 make_example.py --outdir /tmp/pgqc_example \\
        --reference /disk/gulin/guoxin/data/chm13_v2.0.fa \\
        --region chr1:1000000-1100000 --variant clean

    python3 make_example.py --outdir /tmp/pgqc_example \\
        --reference /disk/gulin/guoxin/data/chm13_v2.0.fa \\
        --foreign   /disk/gulin/guoxin/data/contam_multi_species_chroms.fa \\
        --region chr1:1000000-1100000 --variant defective

Then run pgqc against it -- see ``README.md`` next to this file for the
per-step walk-through, and ``docs/DEPLOY.md`` for the tool and database setup.

Only the Python standard library is used.  The output is deterministic for a
given reference, region and seed.
"""

from __future__ import annotations

import argparse
import gzip
import os
import sys

DEFAULT_LENGTH = 100_000     # bp of reference to slice
LINE = 60                    # FASTA line width

#: How the locus is cut into segments.  Positions are 0-based offsets into the
#: sliced region; ``bubble`` marks the two places where the graph branches.
SNP_AT = 0.45                # fraction of the locus
INS_AFTER = 0.75             # fraction of the locus
INS_LEN = 30                 # bp inserted on the alternate allele

#: Length of the foreign insert planted for QC1 and QC2 in the defective
#: variant.  Long enough for a 31-mer sketch to see it and for FCS-GX to align
#: it: at qc1.scaled=200 a 20 kb insert contributes ~100 hashes on its own,
#: while a few hundred bp would be invisible to both.
FOREIGN_LEN = 20_000

#: Minimum k-mer complexity for the planted foreign sequence, as the number of
#: DISTINCT 31-mers divided by the number of positions.  A sequence of real
#: genomic DNA sits well above 0.9; a tandem repeat or a low-complexity tract
#: falls far below, and both QC1 (containment) and QC2 (FCS-GX) would miss it
#: for reasons that have nothing to do with the QC being tested.  The generator
#: therefore rejects any candidate window under this bar.
MIN_KMER_COMPLEXITY = 0.85
KMER = 31

#: The real NCBI lineage of Homo sapiens (taxdump of 2026-12-02), root first:
#: ``(taxid, parent_taxid, rank, division_id)``.  A run resolves the declared
#: species through these nodes, so the subset has to be the true lineage.
NODES = [
    (1, 1, "no rank", 8),
    (131567, 1, "cellular root", 8),
    (2759, 131567, "domain", 1),
    (33154, 2759, "clade", 4),
    (33208, 33154, "kingdom", 1),
    (6072, 33208, "clade", 1),
    (33213, 6072, "clade", 1),
    (33511, 33213, "clade", 1),
    (7711, 33511, "phylum", 1),
    (89593, 7711, "subphylum", 10),
    (7742, 89593, "clade", 10),
    (7776, 7742, "clade", 10),
    (117570, 7776, "clade", 10),
    (117571, 117570, "clade", 10),
    (8287, 117571, "superclass", 10),
    (1338369, 8287, "clade", 10),
    (32523, 1338369, "clade", 10),
    (32524, 32523, "clade", 10),
    (40674, 32524, "class", 2),
    (32525, 40674, "clade", 2),
    (9347, 32525, "clade", 2),
    (1437010, 9347, "clade", 2),
    (314146, 1437010, "superorder", 2),
    (9443, 314146, "order", 5),
    (376913, 9443, "suborder", 5),
    (314293, 376913, "infraorder", 5),
    (9526, 314293, "parvorder", 5),
    (314295, 9526, "superfamily", 5),
    (9604, 314295, "family", 5),
    (207598, 9604, "subfamily", 5),
    (9605, 207598, "genus", 5),
    (9606, 9605, "species", 5),
]

NAMES = {
    1: "root", 131567: "cellular organisms", 2759: "Eukaryota",
    33154: "Opisthokonta", 33208: "Metazoa", 6072: "Eumetazoa",
    33213: "Bilateria", 33511: "Deuterostomia", 7711: "Chordata",
    89593: "Craniata", 7742: "Vertebrata", 7776: "Gnathostomata",
    117570: "Teleostomi", 117571: "Euteleostomi", 8287: "Sarcopterygii",
    1338369: "Dipnotetrapodomorpha", 32523: "Tetrapoda", 32524: "Amniota",
    40674: "Mammalia", 32525: "Theria", 9347: "Eutheria",
    1437010: "Boreoeutheria", 314146: "Euarchontoglires", 9443: "Primates",
    376913: "Haplorrhini", 314293: "Simiiformes", 9526: "Catarrhini",
    314295: "Hominoidea", 9604: "Hominidae", 207598: "Homininae",
    9605: "Homo", 9606: "Homo sapiens",
}

#: ``division.dmp`` rows, as in the real dump.
DIVISIONS = [
    (0, "BCT", "Bacteria"), (1, "INV", "Invertebrates"), (2, "MAM", "Mammals"),
    (3, "PHG", "Phages"), (4, "PLN", "Plants and Fungi"), (5, "PRI", "Primates"),
    (6, "ROD", "Rodents"), (7, "SYN", "Synthetic and Chimeric"),
    (8, "UNA", "Unassigned"), (9, "VRL", "Viruses"), (10, "VRT", "Vertebrates"),
    (11, "ENV", "Environmental samples"),
]


class Rng:
    """A 32-bit linear congruential generator.

    Spelled out rather than taken from ``random``, whose stream is not
    guaranteed stable across Python versions: the planted variants must be the
    same on every machine, or ``PLANTED.tsv`` stops describing the data.
    """

    def __init__(self, seed: int):
        self.state = seed & 0xFFFFFFFF

    def below(self, n: int) -> int:
        self.state = (1664525 * self.state + 1013904223) & 0xFFFFFFFF
        return self.state % n

    def base(self) -> str:
        return "ACGT"[self.below(4)]

    def seq(self, n: int) -> str:
        return "".join(self.base() for _ in range(n))

    def other_base(self, b: str) -> str:
        return "ACGT"[("ACGT".index(b) + 1 + self.below(3)) % 4]


# ── reading the reference ────────────────────────────────────────────────────

def parse_region(region: str) -> tuple[str, int, int]:
    """``chr1:1000000-1100000`` -> ``("chr1", 1000000, 1100000)``, end exclusive.

    1-based start, end exclusive, i.e. exactly what ``samtools faidx
    chr1:1000000-1100000`` returns, so a user who copies a region out of a
    ``.fai``-based command gets the same sequence this generator slices.
    """
    try:
        contig, span = region.split(":")
        start, end = span.replace(",", "").split("-")
        s, e = int(start), int(end)
    except ValueError:
        raise SystemExit(f"--region must look like chr1:1000000-1100000, got {region!r}")
    if s < 1 or e <= s:
        raise SystemExit(f"--region must be 1-based with end > start, got {region!r}")
    return contig, s, e


def read_region(path: str, contig: str, start: int, end: int) -> str:
    """Slice ``[start, end)`` out of a FASTA, plain or gzipped.

    Streams rather than loading the assembly: CHM13 is 3 Gb and only 100 kb is
    wanted.  ``N`` is rejected because a window full of gaps would make the
    containment and k-mer checks meaningless.
    """
    opener = gzip.open if path.endswith(".gz") else open
    want = end - start
    last = end - 1                          # 1-based inclusive position of the last wanted base
    seq_parts: list[str] = []
    seen = False
    pos = 0                                  # 1-based position within the contig
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                if seen:
                    break                     # the wanted contig is finished
                seen = (name == contig)
                continue
            if not seen:
                continue
            s = line.strip().upper()
            if not s:
                continue
            line_start = pos + 1
            line_end = pos + len(s)
            pos = line_end
            if line_end < start or line_start > last:
                continue
            # [start, end) in 1-based coordinates, matching samtools faidx.
            lo = max(start, line_start) - line_start
            hi = min(last, line_end) - line_start + 1
            seq_parts.append(s[lo:hi])

    if not seq_parts:
        raise SystemExit(
            f"contig {contig!r} not found in {path}, or the region is past its end")
    seq = "".join(seq_parts)
    if len(seq) != want:
        raise SystemExit(
            f"asked for {want} bp of {contig}:{start}-{end} but read {len(seq)} bp; "
            f"the contig may be shorter than {end}")
    n_frac = seq.count("N") / len(seq)
    if n_frac > 0.05:
        raise SystemExit(
            f"{n_frac:.1%} of {contig}:{start}-{end} is N; pick a window with real "
            f"sequence, otherwise containment and k-mer checks mean nothing")
    return seq


# ── reading the foreign insert ───────────────────────────────────────────────

def kmer_complexity(seq: str, k: int = KMER) -> float:
    """Distinct k-mers divided by k-mer positions, in ``[0, 1]``.

    Real genomic DNA scores above 0.9 for k=31; a tandem repeat, a homopolymer
    run or a low-complexity tract scores far below that.  Both QC1 (a 31-mer
    sketch) and QC2 (FCS-GX alignment) would miss such an insert for reasons
    that have nothing to do with the QC being demonstrated, so a window is
    rejected below :data:`MIN_KMER_COMPLEXITY`.
    """
    if len(seq) <= k:
        return 0.0
    kmers = {seq[i:i + k] for i in range(len(seq) - k + 1)}
    return len(kmers) / (len(seq) - k + 1)


def read_fasta(path: str):
    """Yield ``(name, sequence)`` from a FASTA, plain or gzipped."""
    opener = gzip.open if path.endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].strip().split()[0], []
                continue
            s = line.strip().upper()
            if s:
                parts.append(s)
    if name is not None:
        yield name, "".join(parts)


def pick_foreign(path: str, want: int, species: str = "Escherichia_coli"
                 ) -> tuple[str, str, float]:
    """A ``want``-bp window of real foreign sequence, with its complexity.

    The window is taken from a record whose name starts with ``species`` (the
    panel files are named ``Species_name|contig``), scanning several candidate
    offsets and keeping the one with the highest k-mer complexity.  Returning
    the complexity lets the caller record what was actually planted.

    Raises ``SystemExit`` when nothing in the file passes the complexity bar,
    rather than planting a sequence that would silently defeat both checks.
    """
    best = None
    for name, seq in read_fasta(path):
        if species and not name.startswith(species):
            continue
        if len(seq) < want:
            continue
        seq = seq.replace("N", "")
        if len(seq) < want:
            continue
        # Five evenly spaced candidate windows; the most complex one wins.
        step = max(1, (len(seq) - want) // 4)
        for off in range(0, len(seq) - want + 1, step):
            win = seq[off:off + want]
            c = kmer_complexity(win)
            if best is None or c > best[2]:
                best = (f"{name}:{off + 1}-{off + want}", win, c)
        if best and best[2] >= MIN_KMER_COMPLEXITY:
            break
    if best is None:
        raise SystemExit(
            f"no record starting with {species!r} and at least {want} bp was "
            f"found in {path}; pass a panel FASTA whose headers look like "
            f"'Escherichia_coli|contig'")
    if best[2] < MIN_KMER_COMPLEXITY:
        raise SystemExit(
            f"the most complex {want}-bp window of {species} in {path} scores "
            f"{best[2]:.3f} distinct {KMER}-mers per position, below the "
            f"{MIN_KMER_COMPLEXITY} bar; such a sequence would be invisible to "
            f"both containment and FCS-GX, so planting it would prove nothing")
    return best


# ── the graph ───────────────────────────────────────────────────────────────

def build_segments(ref: str, seed: int) -> tuple[dict[str, str], list[str]]:
    """Cut the locus into segments, with the two bubbles.

    Segment ids are integers: ``odgi`` parses a segment name with ``stol`` and
    exits on anything else.  The first element of the returned mapping is the
    order the segments are written in.
    """
    rng = Rng(seed)
    n = len(ref)
    snp_at = int(n * SNP_AT)
    ins_after = int(n * INS_AFTER)
    if snp_at < 100 or ins_after - snp_at < 100 or n - ins_after < 100:
        raise SystemExit(
            f"the region is too short ({n} bp) to hold two bubbles with "
            f"100 bp flanks; use --length 1000 or more")

    s1 = ref[: snp_at - 50]
    s2 = ref[snp_at - 50: snp_at + 50]                    # reference allele
    s3 = s2[:50] + rng.other_base(s2[50]) + s2[51:]        # alternate allele
    s4 = ref[snp_at + 50: ins_after]
    s5 = ref[ins_after: ins_after + 100]                   # reference allele
    s6 = s5 + rng.seq(INS_LEN)                             # insertion allele
    s7 = ref[ins_after + 100:]

    segs = {"1": s1, "2": s2, "3": s3, "4": s4, "5": s5, "6": s6, "7": s7}
    order = ["1", "2", "3", "4", "5", "6", "7"]
    return segs, order


def graph_text(segs: dict[str, str], order: list[str], variant: str, seed: int,
               foreign: str = "") -> tuple[str, dict]:
    """``(GFA text, facts)`` for one variant.

    ``foreign`` is the sequence planted on HG2's second haplotype in the
    defective variant, or ``""`` to skip that defect.  It becomes a segment of
    its own, linked in and walked by the path, so the contaminant is part of
    the submitted assembly rather than something appended to a FASTA.
    """
    links = [("1", "2"), ("1", "3"), ("2", "4"), ("3", "4"),
             ("4", "5"), ("4", "6"), ("5", "7"), ("6", "7")]
    paths = [
        ("CHM13#0#chr1", ["1", "2", "4", "5", "7"]),   # reference
        ("HG1#1#chr1", ["1", "3", "4", "6", "7"]),     # SNP alt + insertion
        ("HG1#2#chr1", ["1", "2", "4", "5", "7"]),
        ("HG2#1#chr1", ["1", "2", "4", "5", "7"]),
        ("HG2#2#chr1", ["1", "3", "4", "5", "7"]),
    ]
    extra: dict[str, str] = {}
    if variant == "defective":
        rng = Rng(seed + 1000)
        # 8: in no link and in no path -> an isolated node for stats
        extra["8"] = rng.seq(120)
        # 9: a short path of its own, for qc5 and qc4
        extra["9"] = rng.seq(150)
        paths.append(("HG3#1#chr1", ["9"]))
        links.append(("7", "7"))                        # self-loop
        if foreign:
            # 10: the foreign insert, spliced into HG2#2 between segments 4 and
            # 5.  QC1's containment should drop (HG2#2 no longer sits inside
            # the external human assembly) and QC2 should call the insert.
            extra["10"] = foreign
            links.append(("4", "10"))
            links.append(("10", "5"))
            paths[4] = ("HG2#2#chr1", ["1", "3", "4", "10", "5", "7"])

    lines = ["H\tVN:Z:1.0"]
    for name in order:
        lines.append(f"S\t{name}\t{segs[name]}")
    for name in sorted(extra):
        lines.append(f"S\t{name}\t{extra[name]}")
    for a, b in links:
        lines.append(f"L\t{a}\t+\t{b}\t+\t0M")
    for name, walk in paths:
        # Every step carries an orientation: vg's parser stops at a bare name
        # with "Expected terminator in +- while parsing name of visited node".
        lines.append(f"P\t{name}\t{','.join(s + '+' for s in walk)}\t*")

    def walk_seq(walk):
        return "".join(segs[s] if s in segs else extra[s] for s in walk)

    facts = {
        "reference_path": walk_seq(paths[0][1]),
        "paths": {name: walk_seq(walk) for name, walk in paths},
        "n_segments": len(order) + len(extra),
        "n_links": len(links),
        "n_paths": len(paths),
    }
    return "\n".join(lines) + "\n", facts


# ── writers ─────────────────────────────────────────────────────────────────

def write(path: str, text: str) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def write_fasta(path: str, name: str, seq: str) -> None:
    """A FASTA plus the ``.fai`` samtools would write for it.

    The index is computed here rather than copied, so it cannot disagree with
    the sequence; pgqc reads it to get lengths without needing samtools.
    """
    header = f">{name}\n"
    body = "\n".join(seq[i:i + LINE] for i in range(0, len(seq), LINE)) + "\n"
    write(path, header + body)
    offset = len(header.encode("ascii"))
    write(path + ".fai", f"{name}\t{len(seq)}\t{offset}\t{LINE}\t{LINE + 1}\n")


def write_taxdump(directory: str) -> None:
    """``nodes.dmp`` / ``names.dmp`` / ``division.dmp`` in the real layout.

    ``nodes.dmp`` carries the same 13 pipe-separated fields as the NCBI dump;
    pgqc reads the first three and the fifth (the division id).
    """
    nodes = []
    for taxid, parent, rank, division in NODES:
        fields = [str(taxid), str(parent), rank, "", str(division),
                  "1", "1", "1", "0", "0", "0", "0", "0"]
        nodes.append("\t|\t".join(fields) + "\t|\n")
    write(os.path.join(directory, "nodes.dmp"), "".join(nodes))
    names = [f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n"
             for taxid, name in sorted(NAMES.items())]
    write(os.path.join(directory, "names.dmp"), "".join(names))
    divisions = [f"{i}\t|\t{code}\t|\t{name}\t|\t \t|\n"
                 for i, code, name in DIVISIONS]
    write(os.path.join(directory, "division.dmp"), "".join(divisions))


def write_genome_size(path: str, haploid_bp: int) -> None:
    """A range sized for THIS example, not for a human genome.

    The real NCBI table puts Homo sapiens at 2.7-3.4 Gb, which a 100 kb example
    sample can never reach -- every sample would FAIL and the step would teach
    nothing.  Point ``databases.genome_size`` at the NCBI file to see that
    behaviour instead; it is the honest result for a slice.
    """
    lo = int(haploid_bp * 0.8)
    hi = int(haploid_bp * 1.2)
    write(path,
          "# Example-sized range, NOT the NCBI table (see make_example.py).\n"
          "#species_taxid\tmin_ungapped_length\tmax_ungapped_length\t"
          "expected_ungapped_length\tnumber_of_genomes\tmethod_determined\n"
          f"9606\t{lo}\t{hi}\t{haploid_bp}\t2\texample\n")


def write_metadata(path: str, variant: str, contig: str,
                   with_hg2_assembly: bool = False) -> None:
    """The metadata file.

    ``with_hg2_assembly`` declares HG2's second haplotype as an assembly.  That
    is only correct when the foreign insert was planted: the assembly file is
    written to match the graph path, and QC3 compares the two.  Without the
    insert the graph path and an assembly would be identical, so declaring it
    would exercise nothing.
    """
    samples = [
        "  - name: HG1",
        "    ploidy: 2",
        '    haplotypes: ["1", "2"]',
        "    assembly:",
        '      "1": HG1_h1.fa',
        '      "2": HG1_h2.fa',
        "  - name: HG2",
        "    ploidy: 2",
        '    haplotypes: ["1", "2"]',
    ]
    if with_hg2_assembly:
        samples += ["    assembly:", '      "2": HG2_h2.fa']
    if variant == "defective":
        samples += ["  - name: HG3", "    ploidy: 1", '    haplotypes: ["1"]']
    write(path, "\n".join([
        f"# pgqc example ({variant}) -- generated by make_example.py",
        "schema_version: 1",
        "",
        "species:",
        "  name: Homo sapiens",
        "  taxid: 9606",
        "",
        "graph:",
        "  file: graph.gfa",
        "  file_format: gfa",
        "  path_lines: P",
        "  build_method: pgqc-example",
        '  build_version: "1"',
        "  reference:",
        "    name: CHM13",
        "    fasta: reference.fa",
        "",
        "naming:",
        "  scheme: pansn            # SAMPLE#HAP#CONTIG; the reference is HAP 0",
        "",
        "samples:",
        *samples,
        "",
        "excluded:",
        "  organelle_contigs: []",
        "  sex_chromosomes: []",
        "  unplaced_prefixes: []",
        "",
    ]))


def write_config(path: str, data_dir: str, haploid_bp: int,
                 external_ref: str, code_dir: str = "",
                 gx_dist: str = "") -> None:
    """A config that points at the REAL databases, not at empty strings.

    Everything except the genome-size table is the production path, so the run
    exercises the same code a real submission would.  The two example-only
    values are marked: the genome-size range (sized for a 100 kb slice) and
    ``qc1.scaled`` (a 100 kb sample cannot yield 2,000 hashes at the default
    scaled=30,000, which is a 60 Mb sample).

    ``code_dir`` and ``gx_dist`` write a ``tools:`` block for ``vg`` and the
    FCS-GX binaries.  Without it those two are looked up on ``PATH`` only,
    which on the reference server finds neither: ``vg`` is a versioned binary
    under ``code/`` and ``gx``/``run_gx`` live in the FCS-GX ``dist``
    directory.  A run in which ``prepare`` skips GBZ, the VCF and the
    haplotypes teaches nothing about QC1-QC3.
    """
    d = data_dir.rstrip("/")
    # ~len/scaled hashes: keep the sketch above min_sketch_size for this slice
    scaled = max(100, int(haploid_bp / 500))
    lines = [
        "# pgqc example configuration.",
        "#",
        "# Relative paths resolve against the directory holding THIS file, so",
        "# the dataset can be moved or run from any working directory.",
        "#",
        "# The databases are the REAL ones, so every step runs for real.  Two",
        "# values are example-only and marked below.",
        "databases:",
        f"  taxdump: {d}/ncbi_taxonomy",
        f"  sylph_gtdb: {d}/gtdb-r232-c200-dbv2.syl2db",
        f"  sylph_euk: {d}/euk_db.syldb",
        "  sylph_viral: \"\"          # off by default (see docs/DEPLOY.md)",
        f"  fcs_gx: {d}/all.gxi",
        f"  univec: {d}/univec_db/UniVec.fa   # the FASTA, not the .npz",
        "  genome_size: genome_size.tsv      # EXAMPLE-ONLY range, see below",
        "",
    ]
    if code_dir or gx_dist:
        lines += [
            "# Tool paths.  vg ships as a versioned binary and gx / run_gx live",
            "# in the FCS-GX dist directory, so neither is on PATH by default;",
            "# without this block prepare skips GBZ, the VCF and the haplotypes.",
            "tools:",
        ]
        if code_dir:
            lines.append(f"  vg: {code_dir.rstrip('/')}/vg-1-78")
        if gx_dist:
            g = gx_dist.rstrip("/")
            lines += [f"  gx: {g}/gx", f"  run_gx: {g}/run_gx"]
        lines.append("")
    lines += [
        "qc1:",
        "  taxonomy_gtdb: %s/species_db/gtdb-taxonomy.tsv" % d,
        "  taxonomy_euk: %s/species_db/euk/taxonomy.tsv" % d,
        "  # An EXTERNAL assembly of the declared species.  Never the graph's own",
        "  # reference: containment of a sample in the pangenome that contains it",
        "  # is circular and always ~1.0.  The whole assembly is used, so the",
        "  # example graph is a slice of it rather than the reference itself.",
        f"  reference_fasta: {external_ref}",
        f"  # EXAMPLE-ONLY: scaled=30000 needs a 60 Mb sample for 2,000 hashes;",
        f"  # this slice is {haploid_bp} bp, so the scale is lowered to keep the",
        f"  # sketch meaningful.  A real run uses the default.",
        f"  scaled: {scaled}",
        "",
        "qc4:",
        "  genome_size_db:",
        "    backend: tsv",
        "    tsv: genome_size.tsv",
        "",
    ]
    write(path, "\n".join(lines))


def write_planted(path: str, variant: str, foreign: tuple = ()) -> None:
    """What was planted, and which check each defect is meant to exercise.

    This states what the generator did, not what pgqc will say about it: the
    second column is the step a user should look at.

    ``foreign`` is ``(source, length, complexity)`` when the foreign insert was
    planted, or an empty tuple when it was not -- in which case the file says
    so, rather than implying a defect that is not in the data.
    """
    rows = ["#variant\tplanted\twhere\tmeant_to_exercise"]
    if variant == "clean":
        rows.append("clean\tnone\t-\tno defect is planted")
    else:
        rows += [
            "defective\tsegment 8 in no link and no path\tgraph.gfa\t"
            "stats: isolated nodes",
            "defective\tself-loop on segment 7\tgraph.gfa\tstats: self-loop fraction",
            "defective\treference FASTA 10% shorter than the reference path\t"
            "reference.fa\tvalidate: reference length",
            "defective\tHG3#1#chr1 is 150 bp\tgraph.gfa\tqc5: short sequence",
            "defective\tHG3 haploid size is 150 bp\tmetadata.yaml\t"
            "qc4: genome size",
            "defective\tHG1_h1.fa holds both HG1 alleles (merged diploid)\t"
            "HG1_h1.fa\tqc3: length ratio",
        ]
        if foreign:
            source, length, complexity = foreign
            rows.append(
                f"defective\t{length} bp of {source} (k-mer complexity "
                f"{complexity:.3f}) as segment 10 on HG2#2\tgraph.gfa\t"
                f"qc1: containment; qc2: foreign sequence")
        else:
            rows.append(
                "defective\tNOT PLANTED: no --foreign FASTA was given\t-\t"
                "qc1 and qc2 have no defect to find in this dataset")
    write(path, "\n".join(rows) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", required=True,
                    help="directory to write the dataset into (created if absent)")
    ap.add_argument("--reference", required=True,
                    help="reference FASTA to slice (plain or .gz), "
                         "e.g. /disk/gulin/guoxin/data/chm13_v2.0.fa")
    ap.add_argument("--region", default=None,
                    help="chr1:1000000-1100000 (1-based, end exclusive); "
                         "default: the first --length bp of --contig")
    ap.add_argument("--contig", default="chr1",
                    help="contig to slice when --region is not given")
    ap.add_argument("--length", type=int, default=DEFAULT_LENGTH,
                    help=f"bp to slice when --region is not given (default {DEFAULT_LENGTH})")
    ap.add_argument("--data-dir", default="/disk/gulin/guoxin/data",
                    help="server data directory holding the databases; written "
                         "into config.yaml as absolute paths")
    ap.add_argument("--foreign", default="",
                    help="FASTA of the contaminant species, used to plant the "
                         "QC1/QC2 defect in the defective variant "
                         "(e.g. contam_multi_species_chroms.fa, whose headers "
                         "look like 'Escherichia_coli|contig').  Without it "
                         "those two modules have no defect to find and "
                         "PLANTED.tsv says so")
    ap.add_argument("--foreign-species", default="Escherichia_coli",
                    help="prefix of the record to draw the insert from "
                         "(default: %(default)s)")
    ap.add_argument("--foreign-length", type=int, default=FOREIGN_LEN,
                    help="bp of foreign sequence to plant (default: %(default)s)")
    ap.add_argument("--code-dir", default="",
                    help="directory holding the versioned vg binary, written "
                         "into config.yaml as tools.vg "
                         "(e.g. /disk/gulin/guoxin/code)")
    ap.add_argument("--gx-dist", default="",
                    help="FCS-GX dist directory holding gx and run_gx, written "
                         "into config.yaml as tools.gx / tools.run_gx "
                         "(e.g. /home1/gulin/code/fcs-gx/dist)")
    ap.add_argument("--variant", choices=("clean", "defective"), default="clean")
    ap.add_argument("--seed", type=int, default=20261218,
                    help="PRNG seed for the planted variants")
    args = ap.parse_args(argv)

    if args.region:
        contig, start, end = parse_region(args.region)
    else:
        contig, start, end = args.contig, 1, 1 + args.length

    out = os.path.abspath(args.outdir)
    ref = read_region(args.reference, contig, start, end)
    segs, order = build_segments(ref, args.seed)

    # The foreign insert: real sequence, chosen for k-mer complexity.  Only in
    # the defective variant, and only when a panel FASTA was given.
    foreign_seq, foreign_info = "", ()
    if args.variant == "defective" and args.foreign:
        source, foreign_seq, complexity = pick_foreign(
            args.foreign, args.foreign_length, args.foreign_species)
        foreign_info = (source, len(foreign_seq), complexity)

    gfa, facts = graph_text(segs, order, args.variant, args.seed, foreign_seq)

    write(os.path.join(out, "graph.gfa"), gfa)
    write_taxdump(os.path.join(out, "taxdump"))

    # The reference FASTA is the reference path itself, except in the defective
    # variant where it is 10% shorter: the mismatch validate is meant to report.
    ref_seq = facts["reference_path"]
    if args.variant == "defective":
        ref_seq = ref_seq[: int(len(ref_seq) * 0.9)]
    write_fasta(os.path.join(out, "reference.fa"), contig, ref_seq)

    # HG1#2 is always exactly its graph path.  HG1#1 is too, except in the
    # defective variant where it is both HG1 alleles concatenated: a merged
    # diploid, which the QC3 length gate is meant to catch.
    h1 = facts["paths"]["HG1#1#chr1"]
    h2 = facts["paths"]["HG1#2#chr1"]
    if args.variant == "defective":
        h1 = h1 + h2
    write_fasta(os.path.join(out, "HG1_h1.fa"), contig, h1)
    write_fasta(os.path.join(out, "HG1_h2.fa"), contig, h2)

    # HG2's second haplotype carries the foreign insert, so its assembly file
    # must contain it too: QC3 compares the graph path against this FASTA, and
    # an assembly that disagreed with the graph would be a second, unintended
    # defect.
    h2b = facts["paths"]["HG2#2#chr1"]
    write_fasta(os.path.join(out, "HG2_h2.fa"), contig, h2b)

    haploid = len(facts["paths"]["HG2#1#chr1"])
    write_genome_size(os.path.join(out, "genome_size.tsv"), haploid)
    write_metadata(os.path.join(out, "metadata.yaml"), args.variant, contig,
                   with_hg2_assembly=bool(foreign_seq))
    write_config(os.path.join(out, "config.yaml"), args.data_dir, haploid,
                 os.path.abspath(args.reference), args.code_dir, args.gx_dist)
    write_planted(os.path.join(out, "PLANTED.tsv"), args.variant, foreign_info)

    print(f"variant:   {args.variant}  seed: {args.seed}")
    print(f"outdir:    {out}")
    print(f"source:    {args.reference}  {contig}:{start}-{end}  ({len(ref):,} bp)")
    print(f"graph:     {facts['n_segments']} segments, {facts['n_links']} links, "
          f"{facts['n_paths']} paths")
    for name, seq in sorted(facts["paths"].items()):
        print(f"  path {name:<16} {len(seq):>7,} bp")
    print(f"  reference.fa       {len(ref_seq):>7,} bp")
    print(f"  HG1_h1.fa          {len(h1):>7,} bp")
    print(f"  HG1_h2.fa          {len(h2):>7,} bp")
    print(f"  HG2_h2.fa          {len(h2b):>7,} bp")
    if foreign_info:
        print(f"foreign:   {foreign_info[1]:,} bp of {foreign_info[0]} "
              f"(k-mer complexity {foreign_info[2]:.3f})")
    elif args.variant == "defective":
        print("foreign:   NOT planted (no --foreign); QC1 and QC2 have no "
              "defect to find")
    print("files:")
    for root, _dirs, files in os.walk(out):
        for f in sorted(files):
            p = os.path.join(root, f)
            print("  %-34s %9d bytes"
                  % (os.path.relpath(p, out).replace(os.sep, "/"),
                     os.path.getsize(p)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
