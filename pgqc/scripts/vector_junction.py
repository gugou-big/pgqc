"""Advisory short exact UniVec matches that span an explicit 0M graph link.

Only one edge at a time. Both segment strings must exist and the link must
specify zero overlap. This is graph evidence, not a path or a carrier call.
The temporary SQLite index keeps memory use independent of graph size.
"""
from __future__ import annotations

from contextlib import closing
import csv
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from .vector_scan import iter_gfa_sequences, open_maybe_gzip
from .vector_tiered import _COMP

FIELDS = ("left", "left_strand", "left_start", "left_end", "right", "right_strand",
          "right_start", "right_end", "run_len", "identity", "sources")
WINDOW = 49


def _part(db, name, strand, left):
    row = db.execute("SELECT n,head,tail FROM ends WHERE name=?", (name,)).fetchone()
    if row is None:
        return None
    n, head, tail = row
    if strand == "+":
        return n, tail if left else head
    seq = head if left else tail
    return n, seq.translate(_COMP)[::-1]


def _interval(n, strand, left, matched):
    # Coordinates always refer to the original plus-strand segment.
    return (n - matched, n) if left == (strand == "+") else (0, matched)


def _links(path):
    with open_maybe_gzip(path) as f:
        for line in f:
            if not line.startswith("L\t"):
                continue
            fields = line.rstrip("\r\n").split("\t", 6)
            if len(fields) < 6 or fields[5] != "0M":
                continue
            _, a, sa, b, sb = fields[:5]
            if sa in ("+", "-") and sb in ("+", "-"):
                yield a, sa, b, sb


def _canonical(a, sa, b, sb):
    flip = {"+": "-", "-": "+"}
    return min((a, sa, b, sb), (b, flip[sb], a, flip[sa]))


def scan_junctions(path, dest, tier, low_complexity=True):
    if tier is None or not tier.review:
        raise ValueError("junction review requires a short exact review tier")
    dest = Path(dest)
    count = unscored = 0
    with TemporaryDirectory(dir=dest.parent, prefix=".edges-") as tmp, \
            closing(sqlite3.connect(str(Path(tmp)/"ends.sqlite"))) as db, \
            dest.open("w", encoding="utf-8", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(FIELDS)
        db.execute("PRAGMA journal_mode=OFF")
        db.execute("PRAGMA synchronous=OFF")
        db.execute("CREATE TABLE ends(name TEXT PRIMARY KEY,n INTEGER,head TEXT,tail TEXT) WITHOUT ROWID")
        db.executemany("INSERT INTO ends VALUES(?,?,?,?)",
                       ((name, len(s), s[:WINDOW], s[-WINDOW:]) for name, s in iter_gfa_sequences(path)))
        db.execute("CREATE TABLE matched(a TEXT,sa TEXT,b TEXT,sb TEXT,PRIMARY KEY(a,sa,b,sb)) WITHOUT ROWID")
        for a, sa, b, sb in _links(path):
            left = _part(db, a, sa, True)
            right = _part(db, b, sb, False)
            if not left or not right:
                unscored += 1
                continue
            nl, prefix = left
            nr, suffix = right
            cut = len(prefix)
            if cut + len(suffix) < tier.min_len:
                continue
            rows, _ = tier.scan(prefix + suffix, low_complexity)
            hits = [r for r in rows if r[0] < cut < r[1] and tier.min_len <= r[1]-r[0] < 50 and r[4] == 1]
            if not hits:
                continue
            if not db.execute("INSERT OR IGNORE INTO matched VALUES(?,?,?,?)",
                              _canonical(a, sa, b, sb)).rowcount:
                continue
            for start, end, _, source, _ in hits:
                w.writerow([a, sa, *_interval(nl, sa, True, cut-start),
                            b, sb, *_interval(nr, sb, False, end-cut), end-start, "1.0000", source])
                count += 1
    return count, unscored
