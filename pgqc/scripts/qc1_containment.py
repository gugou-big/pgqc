#!/usr/bin/env python3
"""QC1 v2 — genome-level containment against an external species reference.

The score is deliberately coarse: what fraction of this sample's k-mers exist
in an *external* reference set for the target species?

    C = |K_sample & K_ref| / |K_sample|
    foreign_fraction = 1 - C

Why not reuse the variant-anchored score from v1: that one weights sample-private
k-mers by sqrt(frequency), which suppresses exactly the signal we care about,
and its denominator is "variant k-mers" rather than the genome, so it cannot be
read as "fraction foreign".

Signatures are read straight from sourmash's JSON output, so scoring needs no
sourmash runtime; only sketching and `gather` (the optional step 4) do.

Usage:
    qc1_containment.py --sample-sig a.sig b.sig --ref-sig ref.sig \
        --out qc1_containment.tsv [--gather-dir gathers/ --out-species sp.tsv]
"""

import argparse
import csv
import glob
import json
import os
import sys

DEFAULT_K = 31


# ── signature parsing ────────────────────────────────────────────────────
def _iter_records(obj):
    """Yield every signature record, tolerating both sourmash JSON layouts."""
    if isinstance(obj, list):
        for item in obj:
            yield from _iter_records(item)
    elif isinstance(obj, dict):
        if 'signatures' in obj:
            for sub in obj['signatures']:
                yield from _iter_records(sub)
        elif 'signature' in obj:
            yield from _iter_records(obj['signature'])
        elif 'mins' in obj:
            yield obj
        else:
            # a bare dict wrapping a list under some other key
            for key in ('sigs', 'data'):
                if key in obj:
                    yield from _iter_records(obj[key])
                    return


def read_sig(path):
    """Return {ksize: [(max_hash, set(mins)), ...]} for one signature file."""
    with open(path, encoding='utf-8') as f:
        data = json.load(f)
    out = {}
    for rec in _iter_records(data):
        try:
            ks = int(rec.get('ksize'))
        except (TypeError, ValueError):
            continue
        mins = rec.get('mins') or []
        if not mins:
            continue
        max_hash = int(rec.get('max_hash') or 0)
        out.setdefault(ks, []).append((max_hash, set(int(x) for x in mins)))
    return out


def union_at_ksize(sig_maps, k):
    """Union of hashes over files, cut to the coarsest max_hash (largest scaled)."""
    parts = []
    for m in sig_maps:
        parts.extend(m.get(k, []))
    if not parts:
        return None, 0
    floors = [mh for mh, _ in parts if mh]
    limit = min(floors) if floors else None
    hashes = set()
    for _, s in parts:
        hashes |= {h for h in s if limit is None or h <= limit}
    return hashes, (limit or 0)


def sig_name(path):
    """Sample id = file stem, matching how the shell names gather outputs.

    The signature's internal ``name`` field holds the source FASTA filename,
    which would not line up with ``<sample>.gather.csv``; the stem does.
    """
    stem = os.path.basename(path)
    for ext in ('.sig.gz', '.sig', '.json'):
        if stem.endswith(ext):
            stem = stem[:-len(ext)]
            break
    for ext in ('.fasta.gz', '.fasta', '.fna.gz', '.fna', '.fa.gz', '.fa'):
        if stem.endswith(ext):
            stem = stem[:-len(ext)]
            break
    return stem


# ── step 4: sourmash gather output ───────────────────────────────────────
def _first(row, names):
    for n in names:
        v = row.get(n)
        if v not in (None, ''):
            return v
    return ''


def parse_gather(path):
    """Top hits from one `sourmash gather` CSV, highest-ranked first."""
    with open(path, newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return []
    def rank(row):
        try:
            return int(float(row.get('gather_result_rank') or 0))
        except ValueError:
            return 0
    rows.sort(key=rank)
    hits = []
    for row in rows:
        hits.append({
            'name': _first(row, ('name', 'match_name', 'species')),
            'frac': float(_first(row, ('f_unique_to_query', 'f_orig_query',
                                      'f_match')) or 0.0),
            'ani': float(_first(row, ('average_containment_ani',
                                      'max_containment_ani',
                                      'containment_ani')) or 0.0),
        })
    return hits


def load_taxonomy(path):
    """Map a signature name/accession to a species name.

    Accepts either a simple ``ident,species`` CSV or the GTDB lineages file
    (``ident,taxonomy`` where taxonomy is a d__;p__;...;s__ string).
    """
    mapping = {}
    if not path or not os.path.exists(path):
        return mapping

    def species_from_lineage(text):
        sp = ''
        for part in text.replace('|', ';').split(';'):
            part = part.strip()
            if part.startswith('s__'):
                name = part[3:].strip()
                if name:
                    sp = name.replace('_', ' ')
        return sp

    with open(path, newline='', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            key = (row.get('ident') or row.get('accession')
                   or row.get('name') or '').strip()
            if not key:
                continue
            if row.get('taxonomy'):
                sp = species_from_lineage(row['taxonomy']) or row['taxonomy']
            else:
                sp = (row.get('species') or row.get('name') or '').strip()
            mapping[key] = sp
    return mapping


# ── main ─────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(
        description='QC1 v2: containment of sample k-mers in an external '
                    'species reference set')
    ap.add_argument('--sample-sig', nargs='+', required=True,
                    help='sourmash signature(s) of the sample')
    ap.add_argument('--ref-sig', nargs='+', required=True,
                    help='sourmash signature(s) of the external reference '
                         'genome(s); all are merged into one reference set')
    ap.add_argument('--k', type=int, default=DEFAULT_K)
    ap.add_argument('--min-hashes', type=int, default=1000,
                    help='warn when a sample sketch is smaller than this')
    ap.add_argument('--pass-threshold', type=float, default=0.95)
    ap.add_argument('--warn-threshold', type=float, default=0.80)
    ap.add_argument('--gather-dir', default='',
                    help='directory holding <sample>.gather.csv (step 4)')
    ap.add_argument('--taxonomy', default='',
                    help='optional CSV mapping accession -> species')
    ap.add_argument('--out', required=True, help='containment TSV')
    ap.add_argument('--out-species', default='',
                    help='species-assignment TSV (needs --gather-dir)')
    args = ap.parse_args()

    ref_maps = [read_sig(p) for p in args.ref_sig]
    ref_set, ref_limit = union_at_ksize(ref_maps, args.k)
    if not ref_set:
        sys.exit(f'ERROR: no k={args.k} hashes found in --ref-sig')

    rows = []
    for path in args.sample_sig:
        smap = read_sig(path)
        s_set, s_limit = union_at_ksize([smap], args.k)
        if not s_set:
            print(f'WARN: no k={args.k} hashes in {path}, skipped',
                  file=sys.stderr)
            continue
        # compare on the coarser of the two sketches
        limit = min(x for x in (s_limit, ref_limit) if x) if (s_limit and ref_limit) else None
        if limit:
            s_eff = {h for h in s_set if h <= limit}
            r_eff = {h for h in ref_set if h <= limit}
        else:
            s_eff, r_eff = s_set, ref_set

        n_s = len(s_eff)
        n_shared = len(s_eff & r_eff)
        c = n_shared / n_s if n_s else 0.0
        f_foreign = 1.0 - c
        verdict = ('PASS' if c >= args.pass_threshold
                   else 'WARNING' if c >= args.warn_threshold else 'FAIL')
        if n_s < args.min_hashes:
            print(f'WARN: {path} has only {n_s} hashes (< {args.min_hashes}); '
                  f'containment is noisy', file=sys.stderr)
        rows.append({
            'sample': sig_name(path),
            'containment': c,
            'foreign_fraction': f_foreign,
            'verdict': verdict,
            'n_sample_hashes': n_s,
            'n_shared': n_shared,
            'n_ref_hashes': len(r_eff),
            'ksize': args.k,
        })

    with open(args.out, 'w', newline='', encoding='utf-8') as f:
        cols = ['sample', 'containment', 'foreign_fraction', 'verdict',
                'n_sample_hashes', 'n_shared', 'n_ref_hashes', 'ksize']
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t')
        w.writeheader()
        for r in rows:
            w.writerow({**r,
                        'containment': f"{r['containment']:.6f}",
                        'foreign_fraction': f"{r['foreign_fraction']:.6f}"})

    n_pass = sum(1 for r in rows if r['verdict'] == 'PASS')
    n_warn = sum(1 for r in rows if r['verdict'] == 'WARNING')
    n_fail = sum(1 for r in rows if r['verdict'] == 'FAIL')
    print(f'samples={len(rows)}  PASS={n_pass}  WARNING={n_warn}  FAIL={n_fail}')
    for r in rows:
        print(f"  {r['sample']:<24} C={r['containment']:.4f} "
              f"foreign={r['foreign_fraction']:.2%}  {r['verdict']}")

    # ── step 4: species assignment for flagged samples ──────────────────
    if args.gather_dir and args.out_species:
        tax = load_taxonomy(args.taxonomy)
        flagged = {r['sample'] for r in rows if r['verdict'] != 'PASS'}
        by_sample = {r['sample']: r for r in rows}
        out_rows = []
        for path in sorted(glob.glob(os.path.join(args.gather_dir,
                                                  '*.gather.csv'))):
            name = os.path.basename(path)[:-len('.gather.csv')]
            if name not in flagged:
                continue
            hits = parse_gather(path)
            if not hits:
                continue
            def label(h):
                return tax.get(h['name'], h['name'])
            top1 = hits[0]
            top2 = hits[1] if len(hits) > 1 else {'name': '', 'frac': 0.0,
                                                  'ani': 0.0}
            out_rows.append({
                'sample': name,
                'verdict': by_sample[name]['verdict'],
                'containment': f"{by_sample[name]['containment']:.4f}",
                'top1_species': label(top1),
                'top1_ani': f"{top1['ani']:.4f}",
                'top1_frac': f"{top1['frac']:.4f}",
                'top2_species': label(top2) if top2['name'] else '',
                'top2_frac': f"{top2['frac']:.4f}",
                'margin': f"{top1['frac'] - top2['frac']:.4f}",
                'explained_frac': f"{sum(h['frac'] for h in hits):.4f}",
            })
        with open(args.out_species, 'w', newline='', encoding='utf-8') as f:
            cols = ['sample', 'verdict', 'containment', 'top1_species',
                    'top1_ani', 'top1_frac', 'top2_species', 'top2_frac',
                    'margin', 'explained_frac']
            w = csv.DictWriter(f, fieldnames=cols, delimiter='\t')
            w.writeheader()
            for r in out_rows:
                w.writerow(r)
        print(f'species assignments: {len(out_rows)} (of {len(flagged)} flagged)')


if __name__ == '__main__':
    main()
