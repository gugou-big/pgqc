#!/usr/bin/env python3
"""Generate the pgqc example dataset.

A tiny synthetic pangenome, built so that every pgqc command has something to
read and a known defect (or known clean state) to report.  Nothing is
downloaded and nothing is derived from real sequence: the DNA is produced by a
small linear congruential generator defined in this file, and the taxonomy
subset is the real NCBI lineage of *Homo sapiens* cut down to the 32 nodes a
run touches.

Two variants:

``clean``
    Every check that can run without an external tool should pass.

``defective``
    Six defects, each planted in exactly one place so that a reported problem
    is attributable:

    ============================  ==========================================
    planted                       check it is meant to trigger
    ============================  ==========================================
    ``s9``: no link, no path      ``stats`` isolated nodes (FAIL)
    self-loop on ``s7``           ``stats`` self-loop fraction (WARN)
    reference FASTA 10% shorter   ``validate`` reference length (WARN)
    ``HG3#1#chr1`` = 150 bp       ``qc5`` short sequence (FAIL)
    HG3 haploid size 150 bp       ``qc4`` genome size (FAIL)
    ``HG1_h1.fa`` = both alleles  ``qc3`` length ratio (WARN, needs ``vg``)
    ============================  ==========================================

Usage::

    python3 make_example.py --outdir /tmp/pgqc_example --variant clean
    python3 make_example.py --outdir /tmp/pgqc_example --variant defective

Then, from anywhere::

    pgqc validate --metadata /tmp/pgqc_example/metadata.yaml \\
                  --config   /tmp/pgqc_example/config.yaml \\
                  --outdir   /tmp/pgqc_example/out --skip-resources

Relative paths in the generated ``config.yaml`` resolve against the directory
holding that file, so the dataset can be moved or run from any directory.

Only the Python standard library is used, and the generator is deterministic:
the same ``--seed`` produces byte-identical files on every platform and Python
version (the PRNG below is spelled out rather than taken from ``random``, whose
stream is not guaranteed across versions).
"""

from __future__ import annotations

import argparse
import os
import sys

LOCUS = 600                 # reference locus length, bp
SNP_AT = 250                # 0-based locus position of the SNP
INS_AFTER = 460             # insertion goes after this locus position
INS_LEN = 30
LINE = 60                   # FASTA line width

#: The real NCBI lineage of Homo sapiens (taxdump of 2026-12-02), root first:
#: ``(taxid, parent_taxid, rank, division_id)``.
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

    Spelled out so the sequences are identical on every Python version; the
    ``random`` module's stream is not guaranteed to be stable across releases,
    and this dataset's expected lengths are documented.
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


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# ── the graph ───────────────────────────────────────────────────────────────

def build_segments(seed: int) -> dict:
    """The locus split into segments, with the two bubbles.

    ``s1``/``s4``/``s7`` are shared, ``s2``/``s3`` are the SNP alleles and
    ``s5``/``s6`` the insertion alleles.  Every segment is at least 60 bp, so no
    path built from them is short unless one is deliberately made of a single
    short segment.
    """
    rng = Rng(seed)
    ref = rng.seq(LOCUS)

    s1 = ref[0:200]
    s2 = ref[200:260]
    s3 = s2[:SNP_AT - 200] + rng.other_base(s2[SNP_AT - 200]) + s2[SNP_AT - 199:]
    s4 = ref[260:400]
    s5 = ref[400:INS_AFTER]
    s6 = s5 + rng.seq(INS_LEN)
    s7 = ref[INS_AFTER:LOCUS]

    return {"ref": ref, "s1": s1, "s2": s2, "s3": s3, "s4": s4,
            "s5": s5, "s6": s6, "s7": s7}


def graph_text(seg: dict, variant: str, seed: int) -> tuple[str, dict]:
    """``(GFA text, facts)`` for one variant."""
    order = ["s1", "s2", "s3", "s4", "s5", "s6", "s7"]
    links = [("s1", "s2"), ("s1", "s3"), ("s2", "s4"), ("s3", "s4"),
             ("s4", "s5"), ("s4", "s6"), ("s5", "s7"), ("s6", "s7")]
    paths = [
        ("CHM13#0#chr1", ["s1", "s2", "s4", "s5", "s7"]),   # reference
        ("HG1#1#chr1", ["s1", "s3", "s4", "s6", "s7"]),     # SNP alt + insertion
        ("HG1#2#chr1", ["s1", "s2", "s4", "s5", "s7"]),
        ("HG2#1#chr1", ["s1", "s2", "s4", "s5", "s7"]),
        ("HG2#2#chr1", ["s1", "s3", "s4", "s5", "s7"]),
    ]
    extra_segments: dict[str, str] = {}
    if variant == "defective":
        rng = Rng(seed + 1000)
        # a segment that is in no link and in no path: an isolated node
        extra_segments["s9"] = rng.seq(120)
        # a short path of its own, for QC5 and QC4
        extra_segments["s8"] = rng.seq(150)
        paths.append(("HG3#1#chr1", ["s8"]))
        links.append(("s7", "s7"))                          # self-loop

    lines = ["H\tVN:Z:1.0"]
    for name in order:
        lines.append(f"S\t{name}\t{seg[name]}")
    for name in sorted(extra_segments):
        lines.append(f"S\t{name}\t{extra_segments[name]}")
    for a, b in links:
        lines.append(f"L\t{a}\t+\t{b}\t+\t0M")
    for name, walk in paths:
        lines.append(f"P\t{name}\t{','.join(walk)}\t*")

    def walk_seq(walk):
        return "".join(seg[s] if s in seg else extra_segments[s] for s in walk)

    facts = {
        "reference_path": walk_seq(paths[0][1]),
        "paths": {name: walk_seq(walk) for name, walk in paths},
        "n_segments": len(order) + len(extra_segments),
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
    """A FASTA and the ``.fai`` samtools would write for it.

    The index is written so that no samtools is needed to read the file's
    lengths; it is computed here rather than copied, so it cannot disagree with
    the sequence.
    """
    header = f">{name}\n"
    body = "\n".join(seq[i:i + LINE] for i in range(0, len(seq), LINE)) + "\n"
    write(path, header + body)
    offset = len(header.encode("ascii"))
    write(path + ".fai",
          f"{name}\t{len(seq)}\t{offset}\t{LINE}\t{LINE + 1}\n")


def write_taxdump(directory: str) -> None:
    """``nodes.dmp`` / ``names.dmp`` / ``division.dmp`` in the real layout.

    ``nodes.dmp`` carries the same 13 pipe-separated fields as the NCBI dump;
    pgqc reads the first three and the fifth (the division id), and the rest are
    written so the file is not misleadingly short.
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


def write_genome_size(path: str) -> None:
    """A fictional range sized for this graph, not a human genome.

    The clean variant's haploid sizes are 615 bp (HG1: 630 + 600 over two
    paths) and 600 bp (HG2), so 500-800 bp brackets both.  The defective
    variant adds HG3 at 150 bp, which is below the range on purpose.
    """
    write(path,
          "#taxid\tmin_ungapped_length\tmax_ungapped_length\t"
          "expected_ungapped_length\tnumber_of_genomes\tmethod_determined\n"
          "9606\t500\t800\t600\t2\treported\n")


def write_metadata(path: str, variant: str) -> None:
    samples = [
        "  - name: HG1",
        "    ploidy: 2",
        "    haplotypes: [\"1\", \"2\"]",
        "    assembly:",
        "      \"1\": HG1_h1.fa",
        "      \"2\": HG1_h2.fa",
        "  - name: HG2",
        "    ploidy: 2",
        "    haplotypes: [\"1\", \"2\"]",
    ]
    if variant == "defective":
        samples += ["  - name: HG3", "    ploidy: 1",
                    "    haplotypes: [\"1\"]"]
    write(path, "\n".join([
        "# pgqc example dataset (%s variant) -- generated by make_example.py" % variant,
        "schema_version: 1",
        "",
        "species:",
        "  name: Homo sapiens        # the real NCBI lineage is in taxdump/",
        "  taxid: 9606",
        "",
        "graph:",
        "  file: graph.gfa",
        "  file_format: gfa",
        "  path_lines: P",
        "  build_method: synthetic-example",
        '  build_version: "1"',
        "  reference:",
        "    name: CHM13",
        "    fasta: reference.fa",
        "",
        "naming:",
        "  scheme: pansn             # SAMPLE#HAP#CONTIG; the reference is HAP 0",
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


def write_config(path: str) -> None:
    write(path, "\n".join([
        "# pgqc example configuration.",
        "#",
        "# Relative paths are resolved against the directory holding THIS file,",
        "# so the dataset can be moved or run from any working directory.",
        "#",
        "# Only the two databases this example can ship are configured.  The",
        "# sylph, FCS-GX and UniVec databases are deliberately left empty:",
        "# 'pgqc validate' then reports E_DB_MISSING for each of them, which is",
        "# the expected outcome for a dataset that does not ship 464 GiB of",
        "# reference data -- not a defect of the example.",
        "databases:",
        "  taxdump: taxdump",
        "  genome_size: genome_size.tsv",
        "",
        "qc4:",
        "  genome_size_db:",
        "    backend: tsv",
        "    tsv: genome_size.tsv",
        "",
        "# Containment needs an EXTERNAL assembly of the declared species.  The",
        "# graph's own reference would make the check circular, so it is left",
        "# unset and QC1 reports NA rather than a meaningless pass.",
        "qc1:",
        '  reference_fasta: ""',
        "",
    ]))


def write_planted(path: str, variant: str, facts: dict) -> None:
    """What was planted, in a form a test can read.

    This states what the generator did, not what pgqc will say about it: the
    second column is the check each defect is *meant* to exercise.
    """
    rows = ["#variant\tplanted\twhere\tmeant_to_exercise"]
    if variant == "clean":
        rows.append("clean\tnone\t-\tno defect is planted")
    else:
        rows += [
            "defective\tisolated node s9 (no link, no path)\tgraph.gfa\t"
            "stats: isolated nodes",
            "defective\tself-loop on s7\tgraph.gfa\tstats: self-loop fraction",
            "defective\treference FASTA 10% shorter than the reference path\t"
            "reference.fa\tvalidate: reference length",
            "defective\tHG3#1#chr1 is 150 bp\tgraph.gfa\tqc5: short sequence",
            "defective\tHG3 haploid size is 150 bp\tmetadata.yaml\t"
            "qc4: genome size",
            "defective\tHG1_h1.fa holds both HG1 alleles (merged diploid)\t"
            "HG1_h1.fa\tqc3: length ratio (needs vg)",
        ]
    write(path, "\n".join(rows) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--outdir", required=True,
                    help="directory to write the dataset into (created if absent)")
    ap.add_argument("--variant", choices=("clean", "defective"), default="clean")
    ap.add_argument("--seed", type=int, default=20261217,
                    help="PRNG seed; the same seed gives byte-identical files")
    args = ap.parse_args(argv)

    out = os.path.abspath(args.outdir)
    seg = build_segments(args.seed)
    gfa, facts = graph_text(seg, args.variant, args.seed)

    write(os.path.join(out, "graph.gfa"), gfa)
    write_taxdump(os.path.join(out, "taxdump"))
    write_genome_size(os.path.join(out, "genome_size.tsv"))

    # The reference FASTA is the reference path itself, except in the defective
    # variant where it is 10% shorter (a different assembly release, or a build
    # that dropped sequence): the mismatch validate is meant to report.
    ref_seq = facts["reference_path"]
    if args.variant == "defective":
        ref_seq = ref_seq[: int(len(ref_seq) * 0.9)]
    write_fasta(os.path.join(out, "reference.fa"), "chr1", ref_seq)

    # HG1#2 is always exactly its graph path.  HG1#1 is too, except in the
    # defective variant where it is both HG1 alleles concatenated: a merged
    # diploid, which the QC3 length gate is meant to catch.
    h1 = facts["paths"]["HG1#1#chr1"]
    h2 = facts["paths"]["HG1#2#chr1"]
    if args.variant == "defective":
        h1 = h1 + h2
    write_fasta(os.path.join(out, "HG1_h1.fa"), "chr1", h1)
    write_fasta(os.path.join(out, "HG1_h2.fa"), "chr1", h2)

    write_metadata(os.path.join(out, "metadata.yaml"), args.variant)
    write_config(os.path.join(out, "config.yaml"))
    write_planted(os.path.join(out, "PLANTED.tsv"), args.variant, facts)

    print(f"variant: {args.variant}  seed: {args.seed}")
    print(f"outdir:  {out}")
    print(f"graph:   {facts['n_segments']} segments, {facts['n_links']} links, "
          f"{facts['n_paths']} paths")
    for name, seq in sorted(facts["paths"].items()):
        print(f"  path {name:<16} {len(seq):>5} bp")
    print(f"  reference.fa       {len(ref_seq):>5} bp")
    print(f"  HG1_h1.fa          {len(h1):>5} bp")
    print(f"  HG1_h2.fa          {len(h2):>5} bp")
    print("files:")
    for root, _dirs, files in os.walk(out):
        for f in sorted(files):
            p = os.path.join(root, f)
            print("  %-34s %7d bytes"
                  % (os.path.relpath(p, out).replace(os.sep, "/"),
                     os.path.getsize(p)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
