#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""vector_scan — fast exact k-mer scan of a pangenome graph for vector/adapter
sequences (NCBI UniVec, UniVec_Core, custom adapters).

Why this exists
    FCS-GX answers "which taxon does this sequence belong to". Adapters,
    cloning vectors and spike-ins are not taxa: they are synthetic constructs
    that UniVec covers and a taxonomic database does not. This tool answers the
    narrower question "does the graph carry vector/adapter sequence, where, and
    from which construct" with an exact k-mer match — no alignment, no
    database download at scan time.

Method
    Build once (k-mers of every reference sequence, 2-bit packed into uint64,
    sorted, source id kept):
        vector_scan.py build --ref univec.fa --out univec_k25.npz -k 25
    Scan any number of graphs / FASTAs against it:
        vector_scan.py scan --db univec_k25.npz --gfa graph.gfa --out hits.tsv

    k-mers are extracted with five doubling passes (2/4/8/16/32 bases) instead
    of k shift passes, so the cost is ~5 passes over the sequence regardless of
    k. Windows containing N are dropped. Lookup is searchsorted on a sorted
    uint64 array: O(log N) per k-mer, fully vectorised.

Output (TSV)
    seq          node id (GFA) or record name (FASTA)
    start,end    coordinates of the hit run on that sequence (0-based, half-open)
    run_len      end - start
    kmer_hits    matching k-mers inside the run
    kmer_total   k-mers evaluated on the whole sequence
    hit_frac     kmer_hits / kmer_total
    sources      comma-separated reference names contributing to the run
    seq_len      sequence length

    One row per contiguous run of matching k-mers, so a 300 bp vector insert
    is one row, not 300.

Exit status
    0  scan finished (hits are reported, not an error)
    2  bad input
"""

from __future__ import annotations

import argparse
import gzip
import os
import sys
from array import array
from typing import Dict, Iterable, Iterator, List, Tuple

import numpy as np

# 2-bit encoding: A=0 C=1 G=2 T=3, everything else invalid (0 + flag)
_LOOKUP = np.full(256, 255, dtype=np.uint8)
for _b, _v in ((65, 0), (67, 1), (71, 2), (84, 3),
               (97, 0), (99, 1), (103, 2), (116, 3)):
    _LOOKUP[_b] = _v

CHUNK = 8_000_000          # bases per vectorised block
MAX_K = 32                 # five doubling passes: 2,4,8,16,32


# ─────────────────────────────────────────────────────────────────────────────
# sequence I/O
# ─────────────────────────────────────────────────────────────────────────────
def open_maybe_gzip(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def iter_fasta(path: str) -> Iterator[Tuple[str, str]]:
    name, buf = None, []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name = line[1:].strip().split()[0]
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def iter_gfa_sequences(path: str) -> Iterator[Tuple[str, str]]:
    """Yield (node_id, sequence) for S lines that carry a sequence."""
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.startswith("S\t"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            node, seq = fields[1], fields[2]
            if seq == "*":
                continue
            yield node, seq


# ─────────────────────────────────────────────────────────────────────────────
# k-mer extraction
# ─────────────────────────────────────────────────────────────────────────────
def encode(seq: str) -> Tuple[np.ndarray, np.ndarray]:
    """Return (2-bit codes, invalid mask) as uint8 arrays."""
    raw = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    code = _LOOKUP[raw]
    invalid = (code == 255).astype(np.uint8)
    code = np.where(invalid, 0, code).astype(np.uint8)
    return code, invalid


def _kmers_at_most_32(code: np.ndarray, k: int) -> np.ndarray:
    """All k-mers of one block, packed into uint64 (position i starts at i)."""
    n = code.size
    if n < 32:
        return np.empty(0, dtype=np.uint64)
    e = code.astype(np.uint64)
    # doubling: 2, 4, 8, 16, 32
    a = (e[:-1] << 2) | e[1:]
    b = (a[:-2] << 4) | a[2:]
    c = (b[:-4] << 8) | b[4:]
    d = (c[:-8] << 16) | c[8:]
    f = (d[:-16] << 32) | d[16:]          # 32-mers, f[i] covers [i, i+32)
    shift = 2 * (32 - k)
    return f >> np.uint64(shift)          # k-mers at the same start positions


def kmers_of(seq: str, k: int) -> Tuple[np.ndarray, np.ndarray]:
    """Return (kmers, valid) for a whole sequence, chunked to bound memory.

    The extractor always builds 32-mers, so the tail is padded with (32 - k)
    N bases: that yields exactly len(seq) - k + 1 k-mers instead of
    len(seq) - 31, which matters for short adapter sequences.
    """
    n = len(seq)
    total = n - k + 1
    if total <= 0:
        return np.empty(0, dtype=np.uint64), np.zeros(0, dtype=bool)

    pad = "N" * (32 - k)
    out_k = np.empty(total, dtype=np.uint64)
    out_v = np.empty(total, dtype=bool)
    filled = 0
    for start in range(0, n, CHUNK):
        end = min(n, start + CHUNK)          # sequence owned by this chunk
        piece = seq[start:min(n, end + 31)]  # 31 bp halo for the 32-mer pass
        if end >= n:
            piece += pad
        code, invalid = encode(piece)
        km = _kmers_at_most_32(code, k)
        if km.size == 0:
            continue
        # window validity: no invalid base in [i, i + k)
        cs = np.concatenate(([0], np.cumsum(invalid, dtype=np.int64)))
        idx = np.arange(km.size, dtype=np.int64)
        bad = (cs[idx + k] - cs[idx]) != 0
        own = end - start                    # k-mers starting inside this chunk
        take = min(own, km.size, total - filled)
        out_k[filled:filled + take] = km[:take]
        out_v[filled:filled + take] = ~bad[:take]
        filled += take
        if filled >= total:
            break
    return out_k[:filled], out_v[:filled]


# ─────────────────────────────────────────────────────────────────────────────
# build
# ─────────────────────────────────────────────────────────────────────────────
def revcomp_packed(x: np.ndarray, k: int) -> np.ndarray:
    """Reverse-complement packed 2-bit k-mers (A<->T, C<->G, order reversed)."""
    mask = np.uint64((1 << (2 * k)) - 1)
    y = np.bitwise_xor(x, mask)
    out = np.zeros_like(y)
    for i in range(k):
        low = np.bitwise_and(y >> np.uint64(2 * i), np.uint64(3))
        out = np.bitwise_or(out << np.uint64(2), low)
    return out


def cmd_build(args) -> int:
    names: List[str] = []
    chunks: List[np.ndarray] = []
    src_chunks: List[np.ndarray] = []

    for path in args.ref:
        if not os.path.exists(path):
            sys.exit(f"[ERROR] reference not found: {path}")
        for name, seq in iter_fasta(path):
            seq = seq.upper()
            km, valid = kmers_of(seq, args.k)
            if km.size == 0:
                continue
            km = km[valid]
            if km.size == 0:
                continue
            if args.rc:
                km = np.concatenate((km, revcomp_packed(km, args.k)))
            chunks.append(km)
            src_chunks.append(np.full(km.size, len(names), dtype=np.int32))
            names.append(name)
            print(f"  {name}: {km.size:,} k-mers", file=sys.stderr)

    if not chunks:
        sys.exit("[ERROR] no usable reference sequence")

    all_k = np.concatenate(chunks)
    all_s = np.concatenate(src_chunks)
    order = np.argsort(all_k, kind="stable")
    all_k, all_s = all_k[order], all_s[order]
    # keep the first source for each distinct k-mer
    first = np.ones(all_k.size, dtype=bool)
    first[1:] = all_k[1:] != all_k[:-1]
    all_k, all_s = all_k[first], all_s[first]

    np.savez_compressed(args.out,
                        kmers=all_k,
                        src=all_s,
                        names=np.array(names, dtype=object),
                        k=np.array([args.k]))
    print(f"[OK] {all_k.size:,} distinct {args.k}-mers from {len(names)} "
          f"sequences -> {args.out}", file=sys.stderr)
    return 0


# ─────────────────────────────────────────────────────────────────────────────
# scan
# ─────────────────────────────────────────────────────────────────────────────
def load_db(path: str):
    d = np.load(path, allow_pickle=True)
    return d["kmers"], d["src"], d["names"], int(d["k"][0])


_PRE_BITS = 26                                    # 2^26 flags = 64 MB as bool; built once per process
_PRE = {}


def _mix(x: np.ndarray) -> np.ndarray:
    """Multiplicative hash of packed k-mers into _PRE_BITS bits (identical for build and probe)."""
    return ((x * np.uint64(0x9E3779B97F4A7C15)) >> np.uint64(64 - _PRE_BITS)).astype(np.int64)


def _prefilter(db_k: np.ndarray) -> np.ndarray:
    """Direct-address table: a k-mer that is NOT flagged cannot be in the database.  Built lazily, once per
    database array (identity), so the serial run and every worker pay for it a single time."""
    key = (db_k.ctypes.data, db_k.size)
    if _PRE.get("key") != key:
        tbl = np.zeros(1 << _PRE_BITS, dtype=bool)
        tbl[_mix(db_k)] = True
        _PRE["key"], _PRE["tbl"] = key, tbl
    return _PRE["tbl"]


def lookup(km: np.ndarray, db_k: np.ndarray, db_s: np.ndarray):
    """Boolean hit mask and matching source id per k-mer.

    Two stages: the hash table throws away the ~98% of k-mers that are certainly absent (one random read each, in
    a table that stays in cache); only the survivors are binary-searched in the sorted database.  The result is
    identical to searching every k-mer (checked in the tests): a false positive of the table is removed by the exact
    comparison, and the table has no false negatives."""
    cand = np.flatnonzero(_prefilter(db_k)[_mix(km)])
    hit = np.zeros(km.size, dtype=bool)
    src = np.full(km.size, -1, dtype=db_s.dtype)
    if cand.size:
        ck = km[cand]
        pos = np.clip(np.searchsorted(db_k, ck), 0, db_k.size - 1)
        ok = db_k[pos] == ck
        hit[cand] = ok
        src[cand[ok]] = db_s[pos[ok]]
    return hit, src


def runs(mask: np.ndarray) -> Iterator[Tuple[int, int]]:
    """Yield (start, end) half-open ranges of consecutive True values."""
    if mask.size == 0:
        return
    padded = np.concatenate(([False], mask, [False]))
    diff = np.diff(padded.astype(np.int8))
    starts = np.flatnonzero(diff == 1)
    ends = np.flatnonzero(diff == -1)
    for s, e in zip(starts, ends):
        yield int(s), int(e)


def is_low_complexity(s: str, homopolymer: int = 15, tandem_frac: float = 0.8, max_unit: int = 6) -> bool:
    """True when a stretch is a homopolymer or a short tandem repeat (poly-A, CA-repeat, TA-repeat ...).

    UniVec contains primers with a 25-30 nt poly-T tail and vectors with CA/TA repeats; every such run
    matches thousands of unrelated human loci, so a hit made of nothing but this is not evidence of an
    adapter.  Rule (applied to the probe's own bases under the hit):
      * a homopolymer of >= `homopolymer` bases, or
      * a unit of 1..`max_unit` bases repeated so that the repeat covers >= `tandem_frac` of the stretch.
    """
    n = len(s)
    if n == 0:
        return True
    i = 0
    while i < n:                                    # longest homopolymer
        j = i
        while j < n and s[j] == s[i]:
            j += 1
        if j - i >= homopolymer:
            return True
        i = j
    for u in range(1, max_unit + 1):                # tandem repeat of unit length u
        cov, i = 0, 0
        while i + u < n:
            j = i
            while j + u < n and s[j] == s[j + u]:
                j += 1
            if j - i >= 2 * u:
                cov += (j - i + u)
                i = j + u
            else:
                i += 1
        if cov / n >= tandem_frac:
            return True
    return False


def scan_one(seq: str, db_k, db_s, k: int, names,
             min_hits: int, min_run: int, low_complexity: bool = True):
    km, valid = kmers_of(seq, k)
    if km.size == 0:
        return [], 0
    hit, src = lookup(km, db_k, db_s)
    hit &= valid
    out = []
    total = int(hit.sum())
    if total == 0:
        return [], int(valid.sum())
    for s, e in runs(hit):
        if (e - s) < min_hits or (e - s + k - 1) < min_run:
            continue
        if low_complexity:
            # judge every k-mer of the run on its own, not the run as a whole: a poly-T primer
            # (unique 5' part + 25-30 T) is a real adapter, only its homopolymer k-mers are noise.
            # The run is trimmed to its first/last informative k-mer and must still hold min_hits of them.
            good = [i for i in range(s, e) if not is_low_complexity(seq[i:i + k])]
            if len(good) < min_hits:
                continue
            s, e = good[0], good[-1] + 1
            if (e - s) < min_hits or (e - s + k - 1) < min_run:
                continue
        vals = src[s:e]
        vals = vals[vals >= 0]
        if vals.size:
            uniq, counts = np.unique(vals, return_counts=True)
            order = np.argsort(-counts)
            ids = [int(uniq[i]) for i in order]
        else:
            ids = []
        label = ",".join(names[i] for i in ids[:3])
        if len(ids) > 3:
            label += f",+{len(ids) - 3}"
        out.append((s, e + k - 1, e - s, label))
    return out, int(valid.sum())


def _make_tier(cfg):
    """TieredScanner for --match-mode tiered (None for the default exact mode)."""
    if not cfg:
        return None
    # Imported through the package, not as a sibling module: this runs inside
    # multiprocessing workers, whose sys.path[0] is the main script's directory
    # and does not contain pgqc/scripts.
    from pgqc.scripts.vector_tiered import TieredScanner
    return TieredScanner(cfg["fastas"], iter_fasta, is_low_complexity, seed_k=cfg["seed_k"], tiers=cfg["tiers"],
                         min_seeds=cfg["min_seeds"], min_len=cfg["min_len"], max_occ=cfg["max_occ"])


_W = {}


def _worker_init(db_path, min_hits, min_run, low_complexity=True, tiered=None):
    """Each worker loads the (small, read-only) database once."""
    db_k, db_s, names, k = load_db(db_path)
    _W["tier"] = _make_tier(tiered)
    _W.update(db_k=db_k, db_s=db_s, names=names, k=k, min_hits=min_hits, min_run=min_run,
               low_complexity=low_complexity)


def _scan_batch(batch):
    """batch: [(name, seq)] -> [(name, seq_len, n_valid, rows)] in the same order."""
    out = []
    for name, seq in batch:
        seq = seq.upper()
        if _W.get("tier") is not None:
            rows, n_valid = _W["tier"].scan(seq, _W["low_complexity"])
            out.append((name, len(seq), n_valid, rows))
            continue
        rows, n_valid = scan_one(seq, _W["db_k"], _W["db_s"], _W["k"], _W["names"], _W["min_hits"], _W["min_run"],
                                  _W["low_complexity"])
        out.append((name, len(seq), n_valid, rows))
    return out


def _batches(it, max_bp, max_n):
    """Group sequences into batches of ~max_bp bases (and <= max_n records) so that a worker gets real work."""
    batch, bp = [], 0
    for name, seq in it:
        batch.append((name, seq)); bp += len(seq)
        if bp >= max_bp or len(batch) >= max_n:
            yield batch
            batch, bp = [], 0
    if batch:
        yield batch


def cmd_scan(args) -> int:
    db_k, db_s, names, k = load_db(args.db)
    tiered = None
    if getattr(args, "match_mode", "exact") == "tiered":
        if not args.vector_fasta:
            sys.exit("[ERROR] --match-mode tiered needs --vector-fasta (the UniVec FASTA file(s))")
        tiered = dict(fastas=list(args.vector_fasta), seed_k=args.seed_k, tiers=args.tiers,
                      min_seeds=args.min_seeds, min_len=args.tier_min_len, max_occ=args.max_occ)
    tier = _make_tier(tiered)
    print(f"[INFO] match mode: {'tiered, tiers ' + args.tiers if tier else 'exact'}", file=sys.stderr)
    print(f"[INFO] database: {db_k.size:,} distinct {k}-mers, "
          f"{len(names)} sequences", file=sys.stderr)

    if not (args.gfa or args.fasta):
        sys.exit("[ERROR] give --gfa or --fasta")
    sources = []
    if args.gfa:
        sources.append(("gfa", args.gfa))
    for f in (args.fasta or []):
        sources.append(("fasta", f))

    out = sys.stdout if not args.out else open(args.out, "w", encoding="utf-8", newline="\n")
    out.write("seq\tstart\tend\trun_len\tkmer_hits\tkmer_total\thit_frac\t"
              "sources\tseq_len" + ("\tidentity" if tier is not None else "") + "\n")

    n_seq = n_hit_seq = 0
    hit_bp = 0
    per_source: Dict[str, int] = {}

    threads = max(1, int(getattr(args, "threads", 1) or 1))

    def records():
        for kind, path in sources:
            yield from (iter_gfa_sequences(path) if kind == "gfa" else iter_fasta(path))

    def serial_results():
        for name, seq in records():
            seq = seq.upper()
            if tier is not None:
                rows, n_valid = tier.scan(seq, not args.keep_low_complexity)
            else:
                rows, n_valid = scan_one(seq, db_k, db_s, k, names, args.min_hits, args.min_run,
                                         not args.keep_low_complexity)
            yield name, len(seq), n_valid, rows

    def results():
        """Return every input record once, in order."""
        if threads == 1:
            yield from serial_results()
            return
        import multiprocessing as mp
        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else mp.get_context("spawn")
        try:
            pool = ctx.Pool(threads, initializer=_worker_init,
                            initargs=(args.db, args.min_hits, args.min_run,
                                      not args.keep_low_complexity, tiered))
        except PermissionError as exc:
            # Some restricted clusters disallow process-shared semaphores.
            # Only retry pool creation failures, before consuming any record.
            print(f"[WARN] Cannot start scan workers ({exc}). Scanning serially.", file=sys.stderr)
            yield from serial_results()
            return
        with pool:
            # imap (not imap_unordered) keeps the output order identical to the serial run
            for res in pool.imap(_scan_batch, _batches(records(), args.batch_bp, 256), chunksize=1):
                yield from res

    for name, seq_len, n_valid, rows in results():
        n_seq += 1
        if rows:
            n_hit_seq += 1
            total = n_valid or 1
            for row in rows:
                s, e, nh, label = row[:4]
                extra = f"\t{row[4]:.4f}" if len(row) > 4 else ""
                out.write(f"{name}\t{s}\t{e}\t{e - s}\t{nh}\t{total}\t"
                          f"{nh / total:.6f}\t{label}\t{seq_len}{extra}\n")
                hit_bp += e - s
                for src in label.split(","):
                    if not src.startswith("+"):
                        per_source[src] = per_source.get(src, 0) + 1
        if args.progress and n_seq % 10000 == 0:
            print(f"  scanned {n_seq:,} sequences, {n_hit_seq:,} hit", file=sys.stderr)

    if out is not sys.stdout:
        out.close()

    if getattr(args, "junction_out", None):
        from pgqc.scripts.vector_junction import scan_junctions
        if not args.gfa or tier is None or not tier.review:
            sys.exit("[ERROR] --junction-out requires GFA and an exact short tier followed by a 50 bp tier")
        count, missing = scan_junctions(args.gfa, args.junction_out, tier, not args.keep_low_complexity)
        print(f"[INFO] {count} short junction candidates, {missing} links with missing sequence", file=sys.stderr)

    print(f"\n[SUMMARY] sequences scanned : {n_seq:,}", file=sys.stderr)
    print(f"[SUMMARY] sequences hit     : {n_hit_seq:,}", file=sys.stderr)
    print(f"[SUMMARY] hit bp            : {hit_bp:,}", file=sys.stderr)
    if per_source:
        top = sorted(per_source.items(), key=lambda x: -x[1])[:10]
        print("[SUMMARY] top sources      :", file=sys.stderr)
        for name, n in top:
            print(f"            {n:6d}  {name}", file=sys.stderr)

    if args.report:
        with open(args.report, "w", encoding="utf-8") as fh:
            fh.write("metric\tvalue\n")
            fh.write(f"sequences_scanned\t{n_seq}\n")
            fh.write(f"sequences_hit\t{n_hit_seq}\n")
            fh.write(f"hit_bp\t{hit_bp}\n")
            fh.write(f"k\t{k}\n")
            top = sorted(per_source.items(), key=lambda x: -x[1])[:10]
            for i, (name, n) in enumerate(top, 1):
                fh.write(f"top{i}_source\t{name}\n")
                fh.write(f"top{i}_runs\t{n}\n")
        print(f"[OK] report -> {args.report}", file=sys.stderr)

    if args.fail_on_hit and n_hit_seq:
        return 3
    return 0


# ─────────────────────────────────────────────────────────────────────────────
def main() -> int:
    ap = argparse.ArgumentParser(
        description="Fast exact k-mer scan for vector/adapter (UniVec) sequence")
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="build a k-mer database from reference FASTA")
    b.add_argument("--ref", nargs="+", required=True,
                   help="UniVec / UniVec_Core / adapter FASTA (plain or .gz)")
    b.add_argument("-k", type=int, default=25, choices=range(15, 33),
                   metavar="15-32")
    b.add_argument("-o", "--out", required=True, help="output .npz")
    b.add_argument("--no-rc", dest="rc", action="store_false",
                   help="index one strand only (default indexes both)")
    b.set_defaults(func=cmd_build)

    s = sub.add_parser("scan", help="scan a GFA or FASTA against the database")
    s.add_argument("--db", required=True, help=".npz built by 'build'")
    s.add_argument("--gfa", default=None, help="GFA with S-line sequences")
    s.add_argument("--junction-out", help="separate TSV for short exact matches across 0M links")
    s.add_argument("--fasta", nargs="*", default=None, help="FASTA file(s)")
    s.add_argument("--out", default=None, help="TSV output (default stdout)")
    s.add_argument("--min-hits", type=int, default=5,
                   help="minimum matching k-mers per reported run (default 5)")
    s.add_argument("--min-run", type=int, default=0,
                   help="minimum run length in bp (default 0 = no extra filter)")
    s.add_argument("--keep-low-complexity", action="store_true",
                   help="also report hits that are a homopolymer (>=15 bp) or a short tandem repeat "
                        "(unit 1-6 bp covering >=80%%): poly-T primer tails, CA/TA repeats.  Off by default "
                        "because on real human DNA they are >95%% of all UniVec hits.")
    s.add_argument("--progress", action="store_true")
    s.add_argument("-t", "--threads", type=int, default=1,
                   help="worker processes (default 1 = serial).  Sequences are independent, so the scan scales "
                        "with the number of workers; the output is identical to the serial run, in the same order.")
    s.add_argument("--batch-bp", type=int, default=2_000_000,
                   help="bases handed to a worker at a time (default 2 Mb)")
    s.add_argument("--match-mode", choices=("exact", "tiered"), default="exact",
                   help="exact: runs of consecutive exact k-mer hits (default, unchanged).  tiered: seed + ungapped "
                        "extension with a length-dependent identity threshold (needs --vector-fasta)")
    s.add_argument("--vector-fasta", nargs="*", default=None,
                   help="[tiered] vector/adapter FASTA file(s), e.g. UniVec_Core.fa (sequences are not stored in the .npz)")
    s.add_argument("--tiers", default="50:0.98,100:0.94,200:0.90",
                   help="[tiered] 'min_length:min_identity,...'; default 50-99 bp 98%%, 100-199 bp 94%%, >=200 bp 90%%")
    s.add_argument("--seed-k", type=int, default=15, help="[tiered] exact seed length")
    s.add_argument("--min-seeds", type=int, default=3, help="[tiered] seeds needed on one diagonal")
    s.add_argument("--tier-min-len", type=int, default=0, help="[tiered] shortest hit reported (0: first tier length)")
    s.add_argument("--max-occ", type=int, default=20, help="[tiered] ignore seeds occurring more often in the vectors")
    s.add_argument("--report", default=None,
                   help="optional key/value TSV summary (for pipeline gating)")
    s.add_argument("--fail-on-hit", action="store_true",
                   help="exit 3 when any sequence hits (CI / gate mode)")
    s.set_defaults(func=cmd_scan)

    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
