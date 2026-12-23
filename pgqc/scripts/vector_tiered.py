"""vector_tiered -- identity-tiered vector/adapter matching used by vector_scan.py (--match-mode tiered).

The default 'exact' mode of vector_scan.py reports runs of consecutive exact 25-mer hits.  This module adds an
alternative that tolerates substitutions, with an identity threshold that depends on the length of the hit:

    length  50-99 bp  -> identity >= 0.98
    length 100-199 bp -> identity >= 0.94
    length >= 200 bp  -> identity >= 0.90
    length < 50 bp    -> outside the standard report

The optional review tier retains exact matches below 50 bp (by default
28-49 bp, configurable down to 20 bp) separately. Each
candidate is verified against one contiguous reference on one strand.

(thresholds can be changed with --tiers "50:0.98,100:0.94,200:0.90").

Method: short exact seeds (default 15-mers) from the vector FASTA are looked up in the query; seeds that lie on
the same diagonal (query position - vector position) of the same vector/strand are grouped; a group with at
least `min_seeds` seeds is extended in both directions without gaps (X-drop style, +1 match / -3 mismatch) and the
identity of the resulting local alignment is compared with the tier threshold of its length.  Ungapped by design:
adapters carry substitutions much more often than indels, and gapped extension would be much slower.
"""
from typing import Callable, Iterable, List, Tuple

import numpy as np

_ENC = np.full(256, 255, dtype=np.uint8)          # A,C,G,T -> 0..3 ; everything else (N, IUPAC) -> 255
for _i, _b in enumerate(b"ACGT"):
    _ENC[_b] = _i
    _ENC[_b + 32] = _i
_COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")

DEFAULT_TIERS = "50:0.98,100:0.94,200:0.90"


def parse_tiers(text: str) -> List[Tuple[int, float]]:
    """'50:0.98,100:0.94,200:0.90' -> [(50, 0.98), (100, 0.94), (200, 0.90)] sorted by length."""
    if not isinstance(text, str):
        raise ValueError("adapter tiers must be a comma-separated length:identity string")
    out = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        ln, ident = part.split(":")
        ident = float(ident)
        if ident > 1.0:                           # allow percentages: 98 -> 0.98
            ident /= 100.0
        length = int(ln)
        if length <= 0 or not 0 < ident <= 1 or any(n == length for n, _ in out):
            raise ValueError("adapter tiers need unique positive lengths and valid identities")
        out.append((length, ident))
    if not out:
        raise ValueError("empty --tiers")
    return sorted(out)


def threshold_for(length: int, tiers: List[Tuple[int, float]]):
    """Identity threshold of the tier a hit of this length falls in (None: shorter than the first tier)."""
    thr = None
    for min_len, ident in tiers:
        if length >= min_len:
            thr = ident
    return thr


def _codes(seq: str) -> np.ndarray:
    return _ENC[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def _pack(code: np.ndarray, k: int):
    """All k-mers of a code array packed into uint64 (k <= 32) plus a validity mask (no N inside)."""
    n = code.size - k + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64), np.zeros(0, dtype=bool)
    bad = code == 255
    c = np.where(bad, 0, code).astype(np.uint64)
    km = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        km = (km << np.uint64(2)) | c[j:j + n]
    cs = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
    valid = (cs[k:k + n] - cs[:n]) == 0
    return km, valid


def _extend(qs: np.ndarray, ts: np.ndarray) -> int:
    """Number of bases to extend: best prefix of the (+1 match / -3 mismatch) running score; 0 if none helps."""
    if qs.size == 0:
        return 0
    m = (qs == ts) & (qs != 255)
    sc = np.cumsum(np.where(m, 1, -3))
    j = int(sc.argmax())
    return j + 1 if sc[j] > 0 else 0


class TieredScanner:
    CHUNK = 4_000_000                             # query is scanned in windows of this size ...
    OVERLAP = 5_000                               # ... overlapping by this much (hits are merged afterwards)

    def __init__(self, vector_fastas: Iterable[str], iter_fasta: Callable, is_low: Callable,
                 seed_k: int = 15, tiers: str = DEFAULT_TIERS, min_seeds: int = 3,
                 min_len: int = 0, max_occ: int = 20):
        self.k = int(seed_k)
        self.tiers = parse_tiers(tiers) if isinstance(tiers, str) else list(tiers)
        self.min_seeds = int(min_seeds)
        self.min_len = int(min_len) or self.tiers[0][0]
        self.max_occ = int(max_occ)
        if not 1 <= self.k <= 32 or min(self.min_seeds, self.max_occ, self.min_len) <= 0:
            raise ValueError("invalid seed size (1-32), seed count, occurrence limit or length")
        self.review = (20 <= self.min_len < 50 and len(self.tiers) >= 2
                       and self.tiers[0] == (self.min_len, 1.0) and self.tiers[1][0] == 50)
        if self.review and self.k > self.min_len:
            raise ValueError("review seed length must not exceed the shortest candidate")
        # A short review tier cannot change eligibility for formal matches.
        # Custom identity tables retain the usual local-alignment semantics.
        formal = self.tiers[1:] if self.review else self.tiers
        self.boundaries = []
        if list(formal) == parse_tiers(DEFAULT_TIERS):
            self.boundaries = [(n, round(n * identity)) for n, identity in formal
                               if n >= self.min_len]
        self.boundary_floor = min((n - 4 * (n - m) for n, m in self.boundaries),
                                  default=self.CHUNK + 1)
        self.is_low = is_low
        self.codes: List[np.ndarray] = []
        self.names: List[str] = []
        keys, tids, tpos = [], [], []
        for path in vector_fastas:
            for name, seq in iter_fasta(path):
                seq = seq.upper()
                for s in (seq, seq.translate(_COMP)[::-1]):       # forward and reverse complement
                    code = _codes(s)
                    tid = len(self.codes)
                    self.codes.append(code)
                    self.names.append(name)
                    km, valid = _pack(code, self.k)
                    pos = np.flatnonzero(valid)
                    keys.append(km[pos])
                    tids.append(np.full(pos.size, tid, dtype=np.int32))
                    tpos.append(pos.astype(np.int32))
        if not keys or not any(z.size for z in keys):
            raise ValueError("no vector sequences loaded for tiered matching")
        k_all = np.concatenate(keys)
        order = np.argsort(k_all, kind="stable")
        self.keys = k_all[order]
        self.tid = np.concatenate(tids)[order]
        self.tpos = np.concatenate(tpos)[order]
        # The bitmap only rules out absent seeds. Verify every survivor with
        # the sorted index, including in the presence of hash collisions.
        self.shift = np.uint64(64 - min(24, max(12, (8 * int(self.keys.size)).bit_length())))
        self.present = np.zeros(1 << (64 - int(self.shift)), dtype=bool)
        self.present[self._bucket(self.keys)] = True

    def _bucket(self, words):
        return (words * np.uint64(0x9E3779B97F4A7C15)) >> self.shift

    def _exact_review(self, qc, start, pos, lo, hi):
        """Verify short exact runs even if all their seeds are frequent.

        Requiring a run of adjacent indexed words is just a prefilter. Test
        the actual bases on one reference, never merge adjacent words from
        different vectors. Local alignment can lose a perfect core when
        extension into a flank introduces a mismatch. Keep that core for
        review only. Do not trim a longer exact match to create a short one.
        """
        floor = self.min_len
        seed_count = floor + 1 - self.k
        valid = np.flatnonzero(hi > lo)
        if valid.size < seed_count:
            return []
        starts = pos[valid]
        cut = np.flatnonzero(np.diff(starts) != 1) + 1
        edges = np.concatenate(([0], cut, [starts.size]))
        out = []
        for g in np.flatnonzero(np.diff(edges) >= seed_count):
            a, stop = int(edges[g]), int(edges[g+1])
            limit = int(starts[stop-1]) + self.k
            while a < stop and int(starts[a]) + floor <= limit:
                i = int(valid[a])
                q0 = int(pos[i])
                best, name = 0, ""
                for j in range(int(lo[i]), int(hi[i])):
                    t, p = int(self.tid[j]), int(self.tpos[j])
                    source = self.codes[t]
                    n = min(limit - q0, source.size - p)
                    if n < floor or n <= best:
                        continue
                    if not np.array_equal(qc[q0 + self.k:q0 + floor], source[p + self.k:p + floor]):
                        continue
                    size = floor
                    while size < n and qc[q0 + size] == source[p + size]:
                        size += 1
                    if size > best:
                        best, name = size, self.names[t]
                    if best == limit - q0:
                        break
                if floor <= best < 50:
                    out.append((start+q0, start+q0+best, best, name, 1.0))
                a += max(1, best - floor + 1)
        return out

    # ------------------------------------------------------------------
    def _tier_boundary(self, query, target, diagonal, left, right):
        """Check a clipped ungapped match at the next formal tier.

        With +1/-3 scoring, clipping at most four bases per substitution
        can beat or tie a longer alignment. Require a full qualifying window
        containing the entire local match on the same reference and strand.
        Both ends must match and the window cannot contain ambiguous bases.
        """
        span = right - left
        for size, min_matches in self.boundaries:
            if not size - 4 * (size - min_matches) <= span < size:
                continue
            lo = max(0, diagonal, right - size)
            hi = min(query.size - size, target.size + diagonal - size, left)
            if lo > hi:
                continue
            q = query[lo:hi + size]
            t = target[lo - diagonal:hi + size - diagonal]
            valid = (q != 255) & (t != 255)
            matched = valid & (q == t)
            ends = matched[:hi - lo + 1] & matched[size - 1:]
            if not ends.any():
                continue
            total = np.concatenate(([0], np.cumsum(matched)))
            counts = total[size:] - total[:-size]
            ok = ends & (counts >= min_matches)
            if not valid.all():
                ambiguous = np.concatenate(([0], np.cumsum(~valid)))
                ok &= ambiguous[size:] == ambiguous[:-size]
            if ok.any():
                best = int(np.argmax(np.where(ok, counts, -1)))
                start = lo + best
                return start, start + size, int(counts[best])
        return None

    def _scan_chunk(self, q: np.ndarray, start: int, end: int):
        qc = q[start:end]
        km, valid = _pack(qc, self.k)
        pos = np.flatnonzero(valid & self.present[self._bucket(km)])
        if pos.size == 0:
            return []
        qk = km[pos]
        lo = np.searchsorted(self.keys, qk, "left")
        hi = np.searchsorted(self.keys, qk, "right")
        exact = self._exact_review(qc, start, pos, lo, hi) if self.review else []
        cnt = hi - lo
        m = (cnt > 0) & (cnt <= self.max_occ)
        if not m.any():
            return exact
        pos, lo, cnt = pos[m], lo[m], cnt[m]
        tot = int(cnt.sum())
        qpos = np.repeat(pos, cnt).astype(np.int64)
        within = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        di = np.repeat(lo, cnt) + within
        tid = self.tid[di].astype(np.int64)
        diag = qpos - self.tpos[di].astype(np.int64)
        key = tid * (1 << 33) + (diag + (1 << 32))
        order = np.argsort(key, kind="stable")
        key, qp = key[order], qpos[order]
        brk = np.flatnonzero(np.diff(key)) + 1
        gs = np.concatenate(([0], brk))
        ge = np.concatenate((brk, [key.size]))
        out = exact
        for gi in np.flatnonzero((ge - gs) >= self.min_seeds):
            a, b = int(gs[gi]), int(ge[gi])
            k0 = int(key[a])
            t = k0 >> 33
            d = (k0 & ((1 << 33) - 1)) - (1 << 32)
            tcode = self.codes[t]
            tl = tcode.size
            qa = int(qp[a:b].min())
            qb = int(qp[a:b].max()) + self.k
            # extend to the right, then to the left (ungapped)
            lr = min(qc.size - qb, tl - (qb - d))
            if lr > 0:
                qb += _extend(qc[qb:qb + lr], tcode[qb - d:qb - d + lr])
            ll = min(qa, qa - d)
            if ll > 0:
                qa -= _extend(qc[qa - ll:qa][::-1], tcode[qa - d - ll:qa - d][::-1])
            length = qb - qa
            if length < min(self.min_len, self.boundary_floor):
                continue
            seg = qc[qa:qb]
            nmatch = int(((seg == tcode[qa - d:qb - d]) & (seg != 255)).sum())
            ident = nmatch / length
            thr = threshold_for(length, self.tiers)
            accepted = length >= self.min_len and thr is not None and ident + 1e-12 >= thr
            if accepted:
                out.append((start + qa, start + qb, nmatch, self.names[t], ident))
            if self.boundary_floor <= length < 200 and (not accepted or length < 50):
                hit = self._tier_boundary(qc, tcode, d, qa, qb)
                if hit is not None:
                    left, right, matches = hit
                    out.append((start + left, start + right, matches, self.names[t], matches / (right - left)))
        return out

    @staticmethod
    def _dedupe(hits):
        """Keep the best-scoring hit among overlapping ones (overlap > half of the shorter one)."""
        # A short review candidate must never displace a qualifying longer
        # hit with the same number of matching bases.
        hits = sorted(hits, key=lambda h: (-h[2], -(h[1] - h[0]), h[0]))
        kept = []
        for h in hits:
            ok = True
            for g in kept:
                ov = min(h[1], g[1]) - max(h[0], g[0])
                if ov > 0.5 * min(h[1] - h[0], g[1] - g[0]):
                    ok = False
                    break
            if ok:
                kept.append(h)
        return sorted(kept)

    def scan(self, seq: str, low_complexity: bool = True):
        """-> (rows, n_valid); rows = [(start, end, matched_bases, vector_name, identity)] (0-based, half-open)."""
        seq = seq.upper()
        q = _codes(seq)
        n_valid = int((q != 255).sum())
        hits, start = [], 0
        while start < q.size:
            end = min(q.size, start + self.CHUNK)
            hits += self._scan_chunk(q, start, end)
            if end >= q.size:
                break
            start = end - self.OVERLAP
        if low_complexity:
            hits = [h for h in hits if not self.is_low(seq[h[0]:h[1]])]
        if self.review:
            # A custom 50 bp tier can have fewer matching bases than a
            # 49 bp exact candidate. Never let a candidate mask a report.
            primary = self._dedupe([h for h in hits if h[1] - h[0] >= 50])
            review = [h for h in hits if h[1] - h[0] < 50 and not any(
                min(h[1], g[1]) - max(h[0], g[0]) > 0.5 * (h[1] - h[0])
                for g in primary)]
            return sorted(primary + self._dedupe(review)), n_valid
        return self._dedupe(hits), n_valid
