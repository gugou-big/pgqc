#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qc3_sourmash_score — turn a sourmash containment matrix into a QC3 score.

QC3 asks: how much of the ASSEMBLY is missing from the GRAPH haplotype?
With exact k-mer sets that is

    score      = shared / (shared + asm_only)
    unique_miss = asm_only / (shared + asm_only) = 1 - score

FracMinHash estimates the same quantity as the containment of the assembly
sketch in the graph sketch, C(graph, asm) = |asm ∩ graph| / |asm|.

This script reads the CSV written by

    sourmash compare --containment --csv cmp.csv graph.sig asm.sig

and reports the two directions explicitly.  Direction matters: containment
is asymmetric, and picking the wrong cell silently turns a 0.90 sample into
a 0.99 one.

sourmash documents the matrix as "row A, column B = containment of B in A",
i.e. C(A, B) = B.contained_by(A).  We locate rows/columns BY LABEL rather
than by position so that a different input order cannot rotate the result.

The sketch is a sample, so the value is an estimate; use it for the global
PASS/WARNING/FAIL decision, not for localizing mismatch regions (that still
needs exact k-mer sets, see qc3_locate_mismatch.py).
"""

import argparse
import csv
import sys


def read_matrix(path):
    """Return (labels, rows) from a sourmash compare CSV.

    Two layouts exist in the wild:
      sourmash <= 4.8 :  ",a,b"        / "a,1.0,0.5"   (row labels present)
      sourmash 4.9.x  :  "a,b"         / "1.0,0.5"     (row labels omitted,
                                                        rows follow labels)
    Both are accepted; row i always corresponds to labels[i].
    """
    with open(path, newline='', encoding='utf-8') as fh:
        reader = [row for row in csv.reader(fh) if row]
    if len(reader) < 2:
        raise ValueError('matrix has fewer than 2 rows: %s' % path)

    header = [c.strip() for c in reader[0]]
    has_row_labels = header[0] == ''
    labels = header[1:] if has_row_labels else header

    rows = {}
    body = reader[1:]
    for i, row in enumerate(body):
        if has_row_labels:
            name = row[0].strip()
            vals = [x for x in row[1:] if x.strip() != '']
        else:
            if i >= len(labels):
                break
            name = labels[i]
            vals = [x for x in row if x.strip() != '']
        rows[name] = [float(x) for x in vals]

    if not labels or not rows:
        raise ValueError('could not parse labels/rows from %s' % path)
    return labels, rows


def pick(labels, wanted):
    """Exact match first, then a unique substring match."""
    if wanted in labels:
        return wanted
    hits = [l for l in labels if wanted and wanted in l]
    if len(hits) == 1:
        return hits[0]
    raise ValueError(
        'cannot resolve label %r; candidates: %s' % (wanted, ', '.join(labels)))


def containment(labels, rows, row_label, col_label):
    """C(row, col) = fraction of col's hashes found in row."""
    if row_label not in rows:
        # sourmash may drop the trailing column cells; tolerate missing row
        raise ValueError('row %r missing from matrix' % row_label)
    col = labels.index(col_label)
    vals = rows[row_label]
    if col >= len(vals):
        raise ValueError('row %r has %d values, need column %d'
                         % (row_label, len(vals), col))
    return vals[col]


def self_test():
    import os
    import tempfile

    # layout A (sourmash <= 4.8): row labels present.
    # row = graph, col = asm  ->  C(graph, asm) = asm contained in graph
    cases = [
        (
            ',graph_linear.fa,HG01106.fa\n'
            'graph_linear.fa,1.0,0.9422\n'
            'HG01106.fa,0.9611,1.0\n',
            0.9422, 0.9611,
        ),
        # layout B (sourmash 4.9.x): header is just the labels, rows follow
        (
            'graph_linear,asm_sample\n'
            '1.0,0.040327440739252714\n'
            '0.03984123046390474,1.0\n',
            0.040327440739252714, 0.03984123046390474,
        ),
    ]
    for csv_text, expected, expected_rev in cases:
        fd, path = tempfile.mkstemp(suffix='.csv')
        os.close(fd)
        try:
            with open(path, 'w', encoding='utf-8', newline='') as fh:
                fh.write(csv_text)
            labels, rows = read_matrix(path)
            g = pick(labels, 'graph')
            a = [l for l in labels if l != g]
            assert len(a) == 1, labels
            a = a[0]
            asm_in_graph = containment(labels, rows, g, a)
            assert abs(asm_in_graph - expected) < 1e-9, (asm_in_graph, expected)
            # swapped row/col must give the other direction, not the same cell
            graph_in_asm = containment(labels, rows, a, g)
            assert abs(graph_in_asm - expected_rev) < 1e-9, graph_in_asm
        finally:
            os.unlink(path)
    print('SELF-TEST PASS')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--csv', help='sourmash compare --containment --csv output')
    ap.add_argument('--graph-label', default='graph_linear',
                    help='label of the graph haplotype sketch (default: graph_linear)')
    ap.add_argument('--asm-label', default='',
                    help='label of the assembly sketch (default: auto-detect the '
                         'non-graph label when exactly two sketches are present)')
    ap.add_argument('--pass-threshold', type=float, default=0.90,
                    help='score at or above this is PASS (default: 0.90)')
    ap.add_argument('--out', help='write the one-row TSV here instead of stdout')
    ap.add_argument('--self-test', action='store_true')
    args = ap.parse_args(argv)

    if args.self_test:
        self_test()
        return 0
    if not args.csv:
        ap.error('--csv is required (or use --self-test)')

    labels, rows = read_matrix(args.csv)
    gl = pick(labels, args.graph_label)
    if args.asm_label:
        al = pick(labels, args.asm_label)
    else:
        rest = [l for l in labels if l != gl]
        if len(rest) != 1:
            ap.error('cannot auto-detect the assembly label among %s; '
                     'pass --asm-label' % ', '.join(labels))
        al = rest[0]

    asm_in_graph = containment(labels, rows, gl, al)
    graph_in_asm = containment(labels, rows, al, gl)
    unique_miss = max(0.0, 1.0 - asm_in_graph)
    status = 'PASS' if asm_in_graph >= args.pass_threshold else 'CHECK'

    header = ['graph_label', 'asm_label', 'asm_in_graph', 'graph_in_asm',
              'unique_miss', 'status']
    value = [gl, al, '%.4f' % asm_in_graph, '%.4f' % graph_in_asm,
             '%.4f' % unique_miss, status]

    out = sys.stdout if not args.out else open(args.out, 'w',
                                               encoding='utf-8', newline='')
    try:
        w = csv.writer(out, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerow(value)
    finally:
        if args.out:
            out.close()
    return 0


if __name__ == '__main__':
    sys.exit(main())
