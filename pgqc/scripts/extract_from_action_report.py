#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
extract_from_action_report.py -- contamination intervals from an FCS-GX report.

Reads the ``fcs_gx_report.txt`` written by run_gx.py, keeps the rows whose
action is in ``--actions``, and writes them in chromosome coordinates as

    sample_id<TAB>contig<TAB>start<TAB>end

The ``_h1``/``_h2`` suffix of the seq_id is kept by default (it lines up with
the per-haplotype truth from lift_truth_to_consensus.py; a haplotype is its own
coordinate system and merging them would inflate recall).
"""
import argparse
import csv
import sys
from collections import defaultdict


def parse_seq_id(seq_id: str):
    """'SAMPLE_h1~~1000..6000' -> ('SAMPLE_h1', 1000, 6000)
    Also handles PanSN format: 'SAMPLE#HAP#CONTIG~~...' -> ('SAMPLE', ...)
    """
    seg_start = seg_end = None
    base = seq_id
    if "~~" in seq_id:
        base, rng = seq_id.rsplit("~~", 1)
        if ".." in rng:
            s, _, e = rng.partition("..")
            try:
                seg_start, seg_end = int(s), int(e)
            except ValueError:
                seg_start = seg_end = None
    base = base.split("|")[0].strip()
    # PanSN: SAMPLE#HAP#CONTIG  ->  keep only SAMPLE (first field)
    if "#" in base:
        base = base.split("#")[0]
    return base, seg_start, seg_end


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Extract contamination intervals from FCS-GX action report.")
    ap.add_argument("--report", required=True)
    ap.add_argument("--contig", default="chr10")
    ap.add_argument("--sequence-map", help="PGQC gx_sequences.tsv mapping GX IDs to haplotypes and contigs")
    ap.add_argument("--actions", default="EXCLUDE,TRIM,FIX",
                    help="Default keeps FIX (local contamination to be masked). "
                         "Do NOT narrow this to EXCLUDE,TRIM for mid-sequence insertions.")
    ap.add_argument("--collapse-haplotype", "--strip-haplotype",
                    dest="collapse_haplotype", action="store_true",
                    help="Strip '_hN' so both haplotypes merge into one sample id. "
                         "Off by default: per-haplotype ids keep coordinates consistent.")
    ap.add_argument("--coord-base", choices=["1", "0"], default="1",
                    help="Base of start/end in the report (default 1-based inclusive).")
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)
    lookup = {}
    if args.sequence_map:
        with open(args.sequence_map, encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                key = row["gx_id"]
                if not key or key in lookup:
                    raise ValueError("missing or duplicate GX identifier")
                lookup[key] = (row["sample_id"],row["contig"])
        if not lookup:
            raise ValueError("empty GX sequence map")

    actions = {a.strip().upper() for a in args.actions.split(",") if a.strip()}
    shift = 1 if args.coord_base == "0" else 0

    intervals = defaultdict(list)
    hist = defaultdict(int)
    n_parsed = n_kept = 0

    with open(args.report, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 5:
                if args.sequence_map and line.strip():
                    raise ValueError("incomplete GX action report row")
                continue
            try:
                seq_id = cols[0]
                start = int(cols[1])
                end = int(cols[2])
                action = cols[4].strip().upper()
            except (ValueError, IndexError):
                if args.sequence_map:
                    raise ValueError("invalid coordinates in GX action report")
                continue
            n_parsed += 1
            hist[action] += 1
            if action not in actions:
                continue

            base, seg_start, _ = parse_seq_id(seq_id)
            contig = args.contig
            if args.sequence_map:
                if base not in lookup:
                    raise ValueError(f"GX identifier missing from sequence map: {base}")
                base, contig = lookup[base]
            if args.collapse_haplotype:
                for suf in ("_h1", "_h2"):
                    if base.endswith(suf):
                        base = base[: -len(suf)]
                        break
            if seg_start is not None:
                start += seg_start - 1
                end += seg_start - 1
            start += shift
            end += shift
            if end < start:
                start, end = end, start

            intervals[(base,contig)].append((start, end))
            n_kept += 1

    n_out = 0
    with open(args.output, "w", encoding="utf-8") as o:
        o.write("sample_id\tcontig\tstart\tend\n")
        for sample,contig in sorted(intervals):
            segs = sorted(intervals[(sample,contig)])
            merged = [list(segs[0])]
            for s, e in segs[1:]:
                if s <= merged[-1][1] + 1:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            for s, e in merged:
                o.write(f"{sample}\t{contig}\t{s}\t{e}\n")
                n_out += 1

    print(f"[extract] parsed={n_parsed} kept={n_kept} -> {n_out} intervals", file=sys.stderr)
    print("           action histogram: " +
          ", ".join(f"{k}={v}" for k, v in sorted(hist.items())), file=sys.stderr)
    if hist.get("FIX", 0) and "FIX" not in actions:
        print("           [!] report has FIX calls but they were filtered out", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
