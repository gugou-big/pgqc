#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qc3_build_asm_subset.py — pair graph path segments with assembly sequence.

Minigraph-cactus does not store one path per chromosome: every sample contig is
cut into segments at SV breakpoints and the segment names carry their offset,
e.g.

    HG01106#2#JAHAMB010000008.1#3451780
    HG01106#2#JAHAMB010000023.1#0

The assembly may provide the same contigs under
  * plain names        -> JAHAMB010000008.1
  * path-style names   -> HG01106#2#JAHAMB010000008.1
  * a different naming system (e.g. h2tg000001l vs JAHAMB010000008.1)

The first two are handled automatically; the third needs --alias-map, and the
script says so instead of silently pairing 1 contig out of 292.

Output FASTA record names EQUAL the graph path names so downstream KMC and
mismatch localisation can pair them by name.
"""
import argparse
import os
import re
import subprocess
import sys
from collections import Counter

OFFSET_RE = re.compile(r'#(\d+)$')


def parse_path_name(name):
    """SAMPLE#HAP#CONTIG[#OFFSET] -> (contig, offset)."""
    parts = name.split('#')
    contig = parts[2] if len(parts) >= 3 else name
    offset = 0
    m = OFFSET_RE.search(name)
    if m:
        offset = int(m.group(1))
        contig = name[:m.start()].split('#')[-1]
    return contig, offset


def normalize(name):
    """Strip SAMPLE#HAP# prefix and any #OFFSET suffix."""
    m = OFFSET_RE.search(name)
    if m:
        name = name[:m.start()]
    parts = name.split('#')
    if len(parts) >= 3:
        return parts[2]
    return name


def read_fai(path):
    d, order = {}, []
    with open(path, encoding='utf-8') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 2:
                continue
            try:
                d[p[0]] = int(p[1])
            except ValueError:
                continue
            order.append(p[0])
    return d, order


def read_alias(path):
    """TSV: assembly_contig <TAB> graph_contig -> returns {graph_contig: assembly_contig}."""
    out = {}
    if not path:
        return out
    with open(path, encoding='utf-8') as f:
        for i, line in enumerate(f):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            p = line.split('\t')
            if len(p) < 2:
                continue
            if i == 0 and p[0].lower() in ('asm', 'assembly', 'asm_contig'):
                continue
            out[p[1]] = p[0]
    return out


def fetch(samtools, fasta, region):
    r = subprocess.run([samtools, 'faidx', fasta, region],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return None
    seq = ''.join(l.strip() for l in r.stdout.splitlines()
                  if not l.startswith('>'))
    return seq.upper() if seq else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--paths', required=True, help='TSV: path_name<TAB>length')
    ap.add_argument('--asm', required=True)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--hap', required=True)
    ap.add_argument('--samtools', default='samtools')
    ap.add_argument('--alias-map', default='',
                    help='TSV: assembly_contig<TAB>graph_contig, for assemblies '
                         'whose contig names differ from the graph (e.g. '
                         'h2tg000001l vs JAHAMB010000001.1)')
    ap.add_argument('--min-pair-frac', type=float, default=0.5,
                    help='abort when fewer than this fraction of graph paths '
                         'could be paired (default 0.5)')
    ap.add_argument('--match-by-length', dest='match_by_length',
                    action='store_true', default=True,
                    help='when contig names differ, pair a graph contig with the '
                         'unique assembly contig of the same total length '
                         '(re-released assemblies keep the sequence, rename the '
                         'accessions)')
    ap.add_argument('--no-match-by-length', dest='match_by_length',
                    action='store_false')
    ap.add_argument('--out-fa', required=True)
    ap.add_argument('--out-map', required=True)
    args = ap.parse_args()

    asm_len, asm_order = read_fai(args.asm + '.fai')
    alias = read_alias(args.alias_map)

    asm_norm = {}
    for rec in asm_order:
        asm_norm.setdefault(normalize(rec), []).append(rec)

    paths = []
    with open(args.paths, encoding='utf-8') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 2 or not p[0]:
                continue
            paths.append((p[0], int(p[1])))

    # ── naming diagnostics ──────────────────────────────────────────────
    haps = Counter()
    for rec in asm_order:
        p = rec.split('#')
        if len(p) >= 3:
            haps[p[1]] += 1
    style = ('SAMPLE#HAP#CONTIG' if haps else 'plain contig names')
    print(f'assembly header style: {style}'
          + (f' (hap counts: {dict(haps)})' if haps else ''), file=sys.stderr)
    if haps and args.hap not in haps:
        print(f'WARNING: graph hap={args.hap} but assembly headers only carry '
              f'hap {sorted(haps)}', file=sys.stderr)

    # ── contig mapping: by name, then (optionally) by total length ──────
    graph_len = {}
    for n, L in paths:
        c, _ = parse_path_name(n)
        graph_len[c] = graph_len.get(c, 0) + L

    asm_by_len = {}
    for rec, L in asm_len.items():
        if '#' in rec:          # path-style record: length is a segment, not a contig
            continue
        asm_by_len.setdefault(L, []).append(rec)

    contig_map = {}
    for c in graph_len:
        target = alias.get(c, c)
        if target in asm_len:
            contig_map[c] = target
            continue
        cands = asm_by_len.get(graph_len[c], [])
        if args.match_by_length and len(cands) == 1:
            contig_map[c] = cands[0]

    n_by_name = sum(1 for c, t in contig_map.items() if alias.get(c, c) == t)
    n_by_len = len(contig_map) - n_by_name
    path_contigs = set(contig_map.values())
    asm_contigs = set(asm_len) | set(asm_norm)
    overlap = path_contigs & asm_contigs
    print(f'graph contigs   (first 5): {sorted(graph_len)[:5]}', file=sys.stderr)
    print(f'assembly contigs(first 5): {sorted(asm_contigs)[:5]}', file=sys.stderr)
    print(f'contig mapping: {len(contig_map)} / {len(graph_len)} '
          f'(by name={n_by_name}, by length={n_by_len})', file=sys.stderr)
    print(f'name overlap: {len(overlap)} / {len(path_contigs)} graph contigs',
          file=sys.stderr)

    if not overlap:
        print('ERROR: the graph and the assembly use different contig names.\n'
              '  Same sample can be released under several naming systems\n'
              '  (e.g. year-1 h2tg000001l vs GenBank JAHAMB010000001.1).\n'
              '  Fix one of:\n'
              '    * point --asm at the assembly version the graph was built from\n'
              '    * provide --alias-map (assembly_contig<TAB>graph_contig)\n'
              '    * keep --match-by-length (default) when the two releases\n'
              '      kept identical sequences and only renamed the contigs\n',
              file=sys.stderr)
        sys.exit(2)

    def resolve(pname):
        contig, offset = parse_path_name(pname)
        contig = contig_map.get(contig, contig)
        if pname in asm_len:                    # assembly is path-style
            return pname, 0, 'exact'
        if contig in asm_len:                   # plain assembly contig
            return contig, offset, 'slice'
        for rec in asm_norm.get(contig, []):    # path-style, other hap tag
            if rec == pname:
                return rec, 0, 'exact'
        return None, 0, 'missing'

    n_exact = n_slice = n_missing = 0
    rows = []
    with open(args.out_fa, 'w', encoding='utf-8') as out:
        for name, length in paths:
            rec, start, mode = resolve(name)
            if rec is None:
                n_missing += 1
                rows.append((name, parse_path_name(name)[0], 0, 0, 'missing'))
                continue

            if mode == 'exact':
                region = rec
            else:
                region = f'{rec}:{start + 1}-{start + length}'
            seq = fetch(args.samtools, args.asm, region)
            if not seq:
                n_missing += 1
                rows.append((name, rec, start, 0, 'fetch_failed'))
                continue

            out.write(f'>{name}\n')
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + '\n')

            if mode == 'exact':
                n_exact += 1
            else:
                n_slice += 1
            rows.append((name, rec.split('#')[-1] if '#' in rec else rec,
                         start, len(seq), mode))

    with open(args.out_map, 'w', encoding='utf-8') as f:
        f.write('path_name\tcontig\toffset\tlength\tmode\n')
        for r in rows:
            f.write('\t'.join(str(x) for x in r) + '\n')

    paired = len(rows) - n_missing
    frac = paired / len(paths) if paths else 0.0
    total = sum(r[3] for r in rows)
    print(f'paired: {paired} / {len(paths)} '
          f'(exact={n_exact} sliced={n_slice} missing={n_missing})  '
          f'total bp={total:,}  frac={frac:.1%}', file=sys.stderr)
    if n_missing:
        print('  first missing:',
              [r[0] for r in rows if r[4] == 'missing'][:5], file=sys.stderr)

    if frac < args.min_pair_frac:
        print(f'ERROR: only {frac:.1%} of graph paths were paired '
              f'(< --min-pair-frac {args.min_pair_frac:.0%}).\n'
              '  The graph and the assembly almost certainly come from different '
              'releases. Refusing to run KMC on a meaningless comparison.',
              file=sys.stderr)
        sys.exit(3)
    if total == 0:
        sys.exit('ERROR: no assembly sequence could be paired')


if __name__ == '__main__':
    main()
