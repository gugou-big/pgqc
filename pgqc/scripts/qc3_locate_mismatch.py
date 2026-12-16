#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qc3_locate_mismatch.py — whole-genome mismatch localisation.

Compares the graph haplotype (all paths of one sample/haplotype, one FASTA
record per assembly contig) against the assembly (same contig names) using two
KMC difference sets:

  graph_only : k-mers present in the graph path, absent from the assembly
  asm_only   : k-mers present in the assembly, absent from the graph path

Both inputs are multi-FASTA, so the previous single-chromosome restriction is
gone. For every contig the graph path is first anchored inside the assembly
contig (the path is normally a subsequence of the contig, because the pangenome
trims contig ends), so all BED coordinates are reported in assembly
coordinates. Windows whose difference-k-mer count reaches --min-density are
merged into intervals.

Speed: k <= 32 uses vectorised 2-bit encoding (numpy), one pass per contig and
optional process-level parallelism, which is what makes a 3 Gb genome
tractable.
"""
import argparse
import os
import sys
from multiprocessing import Pool

try:
    import numpy as np
except ImportError:                                    # pragma: no cover
    sys.exit('ERROR: numpy is required (conda install numpy)')

_BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _b, _v in ((65, 0), (67, 1), (71, 2), (84, 3),
               (97, 0), (99, 1), (103, 2), (116, 3)):
    _BASE_LUT[_b] = _v


def read_fasta(path):
    """Yield (name, sequence_bytes_upper) for every record."""
    name, chunks = None, []
    with open(path, 'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if name is not None:
                    yield name, b''.join(chunks).upper()
                name = line[1:].split()[0].decode('utf-8', 'replace')
                chunks = []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        yield name, b''.join(chunks).upper()


def powers_for(k):
    return (4 ** np.arange(k - 1, -1, -1, dtype=np.uint64)).astype(np.uint64)


def load_codes(path, k, powers, limit=None):
    """Load a KMC dump (kmer<TAB>count) into a sorted uint64 canonical array.

    ``limit`` guards against a downstream OOM caused by an upstream pairing bug:
    a whole-chromosome comparison yields a few million difference k-mers, while
    a mismatched assembly yields billions (24 GB of uint64).
    """
    parts = []
    total = 0
    carry = b''
    with open(path, 'rb') as f:
        while True:
            buf = f.read(64 << 20)
            if not buf:
                break
            buf = carry + buf
            cut = buf.rfind(b'\n')
            if cut == -1:
                carry = buf
                continue
            carry = buf[cut + 1:]
            data = np.frombuffer(buf[:cut], dtype=np.uint8)
            nl = np.flatnonzero(data == 10)
            if nl.size == 0:
                continue
            starts = np.concatenate(([0], nl[:-1] + 1))
            starts = starts[starts + k <= data.size]
            if starts.size == 0:
                continue
            idx = starts[:, None] + np.arange(k, dtype=np.int64)
            km = _BASE_LUT[data[idx]]
            ok = km.max(axis=1) < 4
            if not ok.any():
                continue
            km = km[ok]
            fwd = km.dot(powers)
            rc = (3 - km[:, ::-1]).dot(powers)
            batch = np.minimum(fwd, rc)
            parts.append(batch)
            total += batch.size
            if limit is not None and total > limit:
                raise RuntimeError(
                    f'{path}: more than {limit:,} difference k-mers after '
                    f'{total:,}. This almost always means the graph and the '
                    f'assembly were not actually paired (check the '
                    f'qc3_build_asm_subset.py "paired: X / Y" line); refusing to '
                    f'load {total:,} k-mers (~{total * 8 / 1e9:.0f} GB). '
                    f'Raise --max-diff-kmers only if that is expected.')
    if carry.strip():
        km = carry.strip().split(b'\t')[0]
        if len(km) == k:
            v = _BASE_LUT[np.frombuffer(km, dtype=np.uint8)]
            if v.max() < 4:
                fwd = np.array([v.dot(powers)], dtype=np.uint64)
                rc = np.array([(3 - v[::-1]).dot(powers)], dtype=np.uint64)
                parts.append(np.minimum(fwd, rc))
    if not parts:
        return np.empty(0, dtype=np.uint64)
    return np.unique(np.concatenate(parts))


def codes_for(seq_u8, k, powers, chunk=2_000_000):
    """Yield canonical code arrays for a sequence, in chunks."""
    if isinstance(seq_u8, (bytes, bytearray)):
        seq_u8 = np.frombuffer(seq_u8, dtype=np.uint8)
    n = seq_u8.size
    if n < k:
        return
    step = max(k, chunk)
    for s in range(0, n - k + 1, step):
        e = min(s + step + k - 1, n)
        view = np.lib.stride_tricks.sliding_window_view(seq_u8[s:e], k)
        km = _BASE_LUT[view]
        ok = km.max(axis=1) < 4
        if not ok.any():
            continue
        idxs = np.flatnonzero(ok)
        sub = km[ok]
        fwd = sub.dot(powers)
        rc = (3 - sub[:, ::-1]).dot(powers)
        yield s + idxs, np.minimum(fwd, rc)


def hits_for(seq, only_codes, k, powers, block):
    """Per-block count of k-mers that belong to only_codes."""
    nblk = (len(seq) + block - 1) // block
    counts = np.zeros(nblk, dtype=np.int64)
    if only_codes.size == 0 or len(seq) < k:
        return counts
    for pos, codes in codes_for(seq, k, powers):
        j = np.searchsorted(only_codes, codes)
        j[j == only_codes.size] = 0
        hit = only_codes[j] == codes
        if not hit.any():
            continue
        counts += np.bincount(pos[hit] // block, minlength=nblk)[:nblk]
    return counts


def merge_blocks(name, counts, block, min_density, seq_len):
    rows, cur = [], None
    for bi, c in enumerate(counts):
        if c >= min_density:
            s, e = bi * block, min(bi * block + block, seq_len)
            if cur and s <= cur[1]:
                cur[1], cur[2] = e, cur[2] + int(c)
            else:
                if cur:
                    rows.append(cur)
                cur = [s, e, int(c)]
        elif cur:
            rows.append(cur)
            cur = None
    if cur:
        rows.append(cur)
    out = []
    for s, e, tot in rows:
        out.append((name, s, e, tot, tot / max(1, (e - s) // block + 1)))
    return out


_G = {}


def _init_worker(graph_only, asm_only, k, block, min_density, max_kmers=None):
    _G.update(k=k, powers=powers_for(k), block=block,
              min_density=min_density,
              gonly=load_codes(graph_only, k, powers_for(k), limit=max_kmers),
              aonly=load_codes(asm_only, k, powers_for(k), limit=max_kmers))


def _work(item):
    name, gseq, aseq = item
    k, powers = _G['k'], _G['powers']
    block, md = _G['block'], _G['min_density']

    # Anchor the graph path inside the assembly contig. The pangenome usually
    # trims contig ends, so the path is a subsequence starting at an offset.
    # The assembly is scanned in FULL (its coordinates are already absolute);
    # only graph coordinates get shifted by the offset.
    offset = 0
    if gseq and gseq[:k] in aseq:
        offset = aseq.find(gseq[:k])

    gcounts = hits_for(gseq, _G['gonly'], k, powers, block)
    acounts = hits_for(aseq, _G['aonly'], k, powers, block)
    grow = merge_blocks(name, gcounts, block, md, len(gseq))
    arow = merge_blocks(name, acounts, block, md, len(aseq))
    grow = [(c, s + offset, e + offset, t, d) for c, s, e, t, d in grow]

    return {
        'name': name, 'offset': offset,
        'graph_len': len(gseq), 'asm_len': len(aseq),
        'graph_only': int(gcounts.sum()), 'asm_only': int(acounts.sum()),
        'grow': grow, 'arow': arow,
    }


def _scan(item):
    """Name-agnostic mode: scan one sequence against its own side's difference set."""
    name, seq, side = item
    k, powers = _G['k'], _G['powers']
    block, md = _G['block'], _G['min_density']
    only = _G['gonly'] if side == 'graph' else _G['aonly']
    counts = hits_for(seq, only, k, powers, block)
    rows = merge_blocks(name, counts, block, md, len(seq))
    return {'name': name, 'side': side, 'len': len(seq),
            'hits': int(counts.sum()), 'rows': rows}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--graph-fa', required=True, help='multi-FASTA: graph paths')
    ap.add_argument('--asm-fa', required=True, help='multi-FASTA: assembly')
    ap.add_argument('--graph-only', required=True, help='KMC dump (graph minus asm)')
    ap.add_argument('--asm-only', required=True, help='KMC dump (asm minus graph)')
    ap.add_argument('--k', type=int, default=31)
    ap.add_argument('--window', type=int, default=1000,
                    help='density block size in bp')
    ap.add_argument('--min-density', type=int, default=5,
                    help='min difference-kmers in a block to call a mismatch')
    ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--max-diff-kmers', type=int, default=300_000_000,
                    help='abort if either difference set exceeds this many '
                         'k-mers (default 300M ~ 2.4 GB). A whole-chromosome '
                         'comparison is a few million; billions means the '
                         'assembly was not paired with the graph.')
    ap.add_argument('--name-map', default='',
                    help='TSV path_name<TAB>contig<TAB>offset<TAB>length<TAB>mode; '
                         'when given, BED coordinates are reported in assembly '
                         'contig coordinates (offset added)')
    ap.add_argument('--mode', choices=['paired', 'independent'], default='paired',
                    help='paired: match FASTA records by name and compare the same '
                         'stretch (needs a shared coordinate system); '
                         'independent: do not pair anything — scan the graph '
                         'sequences against graph_only and the assembly sequences '
                         'against asm_only. Works no matter how the two sides '
                         'name their contigs.')
    ap.add_argument('--shared-kmers', type=int, default=0,
                    help='optional: size of the intersection set, for reporting '
                         'the shared fraction in independent mode')
    ap.add_argument('--out-graph', required=True)
    ap.add_argument('--out-asm', required=True)
    ap.add_argument('--out-summary', required=True)
    ap.add_argument('--out-per-contig', default='')
    args = ap.parse_args()

    # ── name-agnostic mode ─────────────────────────────────────────────
    # Contig names are only needed to line two records up side by side. If all we
    # want is "which sequence is only in the graph / only in the assembly", the
    # k-mer sets carry that information on their own: scan the graph sequences
    # against graph_only and the assembly sequences against asm_only.
    if args.mode == 'independent':
        graph_recs = list(read_fasta(args.graph_fa))
        asm_recs = list(read_fasta(args.asm_fa))
        gbp = sum(len(s) for _, s in graph_recs)
        abp = sum(len(s) for _, s in asm_recs)
        print(f'independent mode: graph {len(graph_recs)} records '
              f'({gbp:,} bp), assembly {len(asm_recs)} records ({abp:,} bp)',
              file=sys.stderr)
        if args.name_map:
            print('[WARN] --name-map is ignored in independent mode',
                  file=sys.stderr)
        if args.k > 32:
            sys.exit('ERROR: --k > 32 is not supported by the 2-bit encoder')

        todo = ([(n, s, 'graph') for n, s in graph_recs]
                + [(n, s, 'asm') for n, s in asm_recs])
        _init_worker(args.graph_only, args.asm_only,
                     args.k, args.window, args.min_density, args.max_diff_kmers)
        if args.threads > 1:
            with Pool(args.threads, initializer=_init_worker,
                      initargs=(args.graph_only, args.asm_only, args.k,
                                args.window, args.min_density,
                                args.max_diff_kmers)) as pool:
                results = pool.map(_scan, todo)
        else:
            results = [_scan(x) for x in todo]

        gres = [r for r in results if r['side'] == 'graph']
        ares = [r for r in results if r['side'] == 'asm']

        with open(args.out_graph, 'w', encoding='utf-8') as fg, \
                open(args.out_asm, 'w', encoding='utf-8') as fa:
            fg.write('#chrom\tstart\tend\tn_only_kmers\tmean_density\tnote\n')
            fa.write('#chrom\tstart\tend\tn_only_kmers\tmean_density\tnote\n')
            for r in gres:
                for c, s, e, t, d in r['rows']:
                    fg.write(f'{c}\t{s}\t{e}\t{t}\t{d:.1f}\t'
                             f'present_in_graph_missing_in_asm\n')
            for r in ares:
                for c, s, e, t, d in r['rows']:
                    fa.write(f'{c}\t{s}\t{e}\t{t}\t{d:.1f}\t'
                             f'present_in_asm_missing_in_graph\n')

        if args.out_per_contig:
            with open(args.out_per_contig, 'w', encoding='utf-8') as f:
                f.write('side\tname\tlength\tonly_kmer_hits\tregions\tbp\n')
                for r in results:
                    f.write(f"{r['side']}\t{r['name']}\t{r['len']}\t"
                            f"{r['hits']}\t{len(r['rows'])}\t"
                            f"{sum(e - s for _, s, e, _, _ in r['rows'])}\n")

        g_bp = sum(e - s for r in gres for _, s, e, _, _ in r['rows'])
        a_bp = sum(e - s for r in ares for _, s, e, _, _ in r['rows'])
        g_set, a_set = int(_G['gonly'].size), int(_G['aonly'].size)
        sh = max(0, args.shared_kmers)

        with open(args.out_summary, 'w', encoding='utf-8') as f:
            f.write('metric\tvalue\n')
            f.write('mode\tindependent\n')
            f.write(f'graph_records\t{len(gres)}\n')
            f.write(f'asm_records\t{len(ares)}\n')
            f.write(f'graph_total_bp\t{gbp}\n')
            f.write(f'asm_total_bp\t{abp}\n')
            f.write(f'shared_kmers\t{sh}\n')
            f.write(f'graph_only_kmers\t{g_set}\n')
            f.write(f'asm_only_kmers\t{a_set}\n')
            if sh:
                f.write(f'graph_shared_frac\t{sh / (sh + g_set):.6f}\n')
                f.write(f'asm_shared_frac\t{sh / (sh + a_set):.6f}\n')
            f.write(f'graph_only_kmer_hits\t{sum(r["hits"] for r in gres)}\n')
            f.write(f'asm_only_kmer_hits\t{sum(r["hits"] for r in ares)}\n')
            f.write(f'graph_mismatch_regions\t{sum(len(r["rows"]) for r in gres)}\n')
            f.write(f'asm_mismatch_regions\t{sum(len(r["rows"]) for r in ares)}\n')
            f.write(f'graph_mismatch_bp\t{g_bp}\n')
            f.write(f'asm_mismatch_bp\t{a_bp}\n')

        if sh:
            print(f'shared {sh:,} k-mers -> graph {sh / (sh + g_set):.3%}, '
                  f'assembly {sh / (sh + a_set):.3%}', file=sys.stderr)
        print(f'graph_only {g_set:,} -> {sum(len(r["rows"]) for r in gres)} '
              f'regions, {g_bp:,} bp', file=sys.stderr)
        print(f'asm_only   {a_set:,} -> {sum(len(r["rows"]) for r in ares)} '
              f'regions, {a_bp:,} bp', file=sys.stderr)
        print(f'wrote {args.out_graph}, {args.out_asm}, {args.out_summary}',
              file=sys.stderr)
        return 0

    asm = dict(read_fasta(args.asm_fa))
    todo, missing = [], []
    for name, gseq in read_fasta(args.graph_fa):
        if name in asm:
            todo.append((name, gseq, asm[name]))
        else:
            missing.append(name)
    print(f'contigs: graph={len(todo) + len(missing)} asm={len(asm)} '
          f'paired={len(todo)} missing={len(missing)}', file=sys.stderr)
    if missing:
        print(f'  not in assembly (first 5): {missing[:5]}', file=sys.stderr)

    if args.k > 32:
        sys.exit('ERROR: --k > 32 is not supported by the 2-bit encoder')

    _init_worker(args.graph_only, args.asm_only,
                 args.k, args.window, args.min_density, args.max_diff_kmers)
    if args.threads > 1:
        with Pool(args.threads,
                  initializer=_init_worker,
                  initargs=(args.graph_only, args.asm_only,
                            args.k, args.window, args.min_density,
                            args.max_diff_kmers)) as pool:
            results = pool.map(_work, todo)
    else:
        results = [_work(x) for x in todo]

    n_gonly = int(_G['gonly'].size)
    n_aonly = int(_G['aonly'].size)

    # Optional map: path segment -> (assembly contig, offset). Without it the
    # BED chrom is the path name and coordinates are segment-local.
    name_map = {}
    if args.name_map:
        with open(args.name_map, encoding='utf-8') as f:
            f.readline()
            for line in f:
                p = line.rstrip('\n').split('\t')
                if len(p) >= 3:
                    name_map[p[0]] = (p[1], int(p[2]))

    def coords(name, s, e):
        if name in name_map:
            contig, off = name_map[name]
            return contig, s + off, e + off
        return name, s, e

    with open(args.out_graph, 'w', encoding='utf-8') as fg, \
            open(args.out_asm, 'w', encoding='utf-8') as fa:
        fg.write('#chrom\tstart\tend\tn_only_kmers\tmean_density\tnote\n')
        fa.write('#chrom\tstart\tend\tn_only_kmers\tmean_density\tnote\n')
        for r in results:
            for c, s, e, t, d in r['grow']:
                ch, s2, e2 = coords(c, s, e)
                fg.write(f'{ch}\t{s2}\t{e2}\t{t}\t{d:.1f}\t'
                         f'present_in_graph_missing_in_asm\n')
            for c, s, e, t, d in r['arow']:
                ch, s2, e2 = coords(c, s, e)
                fa.write(f'{ch}\t{s2}\t{e2}\t{t}\t{d:.1f}\t'
                         f'present_in_asm_missing_in_graph\n')

    if args.out_per_contig:
        with open(args.out_per_contig, 'w', encoding='utf-8') as f:
            f.write('contig\tgraph_len\tasm_len\tlen_delta\toffset\t'
                    'graph_only_kmers\tasm_only_kmers\t'
                    'graph_regions\tgraph_bp\tasm_regions\tasm_bp\n')
            for r in results:
                f.write(f"{r['name']}\t{r['graph_len']}\t{r['asm_len']}\t"
                        f"{r['graph_len'] - r['asm_len']}\t{r['offset']}\t"
                        f"{r['graph_only']}\t{r['asm_only']}\t"
                        f"{len(r['grow'])}\t"
                        f"{sum(e - s for _, s, e, _, _ in r['grow'])}\t"
                        f"{len(r['arow'])}\t"
                        f"{sum(e - s for _, s, e, _, _ in r['arow'])}\n")

    gbp = sum(e - s for r in results for _, s, e, _, _ in r['grow'])
    abp = sum(e - s for r in results for _, s, e, _, _ in r['arow'])
    with open(args.out_summary, 'w', encoding='utf-8') as f:
        f.write('metric\tvalue\n')
        f.write(f'contigs_paired\t{len(results)}\n')
        f.write(f'contigs_missing_in_asm\t{len(missing)}\n')
        f.write(f'graph_total_bp\t{sum(r["graph_len"] for r in results)}\n')
        f.write(f'asm_total_bp\t{sum(r["asm_len"] for r in results)}\n')
        f.write(f'graph_only_kmers\t{n_gonly}\n')
        f.write(f'asm_only_kmers\t{n_aonly}\n')
        f.write(f'graph_only_kmer_hits\t{sum(r["graph_only"] for r in results)}\n')
        f.write(f'asm_only_kmer_hits\t{sum(r["asm_only"] for r in results)}\n')
        f.write(f'graph_mismatch_regions\t'
                f'{sum(len(r["grow"]) for r in results)}\n')
        f.write(f'asm_mismatch_regions\t'
                f'{sum(len(r["arow"]) for r in results)}\n')
        f.write(f'graph_mismatch_bp\t{gbp}\n')
        f.write(f'asm_mismatch_bp\t{abp}\n')

    print(f'graph_only k-mers: {n_gonly:,}  hits: '
          f'{sum(r["graph_only"] for r in results):,}', file=sys.stderr)
    print(f'asm_only   k-mers: {n_aonly:,}  hits: '
          f'{sum(r["asm_only"] for r in results):,}', file=sys.stderr)
    print(f'mismatch regions: graph={sum(len(r["grow"]) for r in results)} '
          f'asm={sum(len(r["arow"]) for r in results)}', file=sys.stderr)
    print(f'wrote {args.out_graph}, {args.out_asm}, {args.out_summary}',
          file=sys.stderr)


if __name__ == '__main__':
    main()
