"""Path enumeration from a graph file.

``pgqc validate`` has to compare three things that are declared in three
different places: the path names inside the graph, the sample list in the
metadata, and the assembly file names.  This module produces the first of those
from whatever graph format the user supplied.

Only formats that can be read without a heavy conversion are handled here:

* GFA 1.0 / 1.1 / rGFA — read directly (P and W lines)
* GBZ — ``vg paths -L``
* ODGI — not read directly; ``validate`` asks for a GFA instead

W lines carry their fields explicitly (``W sample hap seqid start end walk``),
so they are *not* run through the naming scheme; P lines are, because a P-line
name is the only thing that says which sample a path belongs to.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple

from .graphfmt import GBZ, GFA10, GFA11, ODGI, RGFA, open_text
from .naming import PathScheme
from .runner import ToolError, run


@dataclass
class PathRecord:
    """One path of the graph, with the naming fields resolved."""

    name: str
    sample: str
    hap: str
    contig: str
    kind: str                     # "P" | "W"
    walk_length: int = 0          # number of steps, when known

    def to_dict(self) -> Dict:
        return {
            "name": self.name, "sample": self.sample, "hap": self.hap,
            "contig": self.contig, "kind": self.kind,
            "walk_length": self.walk_length,
        }


@dataclass
class PathIndex:
    """Everything ``validate`` needs to know about the graph's paths."""

    paths: List[PathRecord] = field(default_factory=list)
    source: str = ""              # how the list was obtained
    error: str = ""

    @property
    def n_paths(self) -> int:
        return len(self.paths)

    @property
    def samples(self) -> List[str]:
        return sorted({p.sample for p in self.paths if p.sample})

    def haplotypes(self, sample: str) -> List[str]:
        return sorted({p.hap for p in self.paths
                       if p.sample == sample and p.hap})

    def contigs(self, sample: str, hap: Optional[str] = None) -> List[str]:
        return sorted({p.contig for p in self.paths
                       if p.sample == sample and (hap is None or p.hap == hap)
                       and p.contig})

    def unparsed(self) -> List[str]:
        """Paths whose name the naming scheme could not attribute to a sample."""
        return sorted({p.name for p in self.paths if not p.sample})

    def to_dict(self) -> Dict:
        return {
            "n_paths": self.n_paths,
            "source": self.source,
            "samples": self.samples,
            "unparsed": self.unparsed()[:20],
            "n_unparsed": len(self.unparsed()),
            "error": self.error,
        }


def _walk_steps(walk: str) -> int:
    """Number of steps in a W-line walk string (``>s1>s2<s3`` -> 3)."""
    return sum(1 for c in walk if c in "><")


def iter_gfa_paths(path: str, scheme: PathScheme) -> Iterator[PathRecord]:
    """Yield a :class:`PathRecord` per P / W line of a GFA."""
    with open_text(path) as fh:
        for line in fh:
            if not line:
                continue
            rec = line[0]
            if rec == "P":
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                name = f[1]
                sample, hap, contig = scheme.split(name)
                yield PathRecord(name=name, sample=sample, hap=hap,
                                 contig=contig, kind="P",
                                 walk_length=f[2].count(",") + 1 if f[2] else 0)
            elif rec == "W":
                f = line.rstrip("\n").split("\t")
                if len(f) < 7:
                    continue
                # W <sample> <hap> <seqid> <start> <end> <walk>
                sample, hap, contig = f[1], f[2], f[3]
                name = f"{sample}#{hap}#{contig}"
                yield PathRecord(name=name, sample=sample, hap=hap,
                                 contig=contig, kind="W",
                                 walk_length=_walk_steps(f[6]))


def gbz_paths(path: str, scheme: PathScheme, vg: str = "vg",
              logdir: Optional[str] = None) -> PathIndex:
    """List the paths of a GBZ with ``vg paths -L``."""
    idx = PathIndex(source=f"{vg} paths -L")
    try:
        res = run([vg, "paths", "-x", path, "-L"], logdir=logdir, label="vg_paths_list")
    except ToolError as exc:
        idx.error = str(exc)
        return idx
    for name in res.stdout.splitlines():
        name = name.strip()
        if not name:
            continue
        sample, hap, contig = scheme.split(name)
        idx.paths.append(PathRecord(name=name, sample=sample, hap=hap,
                                    contig=contig, kind="L"))
    return idx


def enumerate_paths(graph_file: str, fmt: str, scheme: PathScheme,
                    vg: str = "vg", logdir: Optional[str] = None) -> PathIndex:
    """List the paths of ``graph_file`` according to its detected format."""
    if fmt in (GFA10, GFA11, RGFA):
        idx = PathIndex(source="GFA text (P/W lines)")
        try:
            idx.paths = list(iter_gfa_paths(graph_file, scheme))
        except (OSError, UnicodeDecodeError) as exc:
            idx.error = str(exc)
        return idx
    if fmt == GBZ:
        return gbz_paths(graph_file, scheme, vg=vg, logdir=logdir)
    if fmt == ODGI:
        return PathIndex(
            source="none",
            error="ODGI graphs are not read directly; convert to GFA first "
                  "(odgi view -g) so the path names can be inspected")
    return PathIndex(source="none",
                     error=f"format {fmt!r} carries no readable path list")


def reference_candidates(idx: PathIndex) -> List[Tuple[str, str]]:
    """``(sample, hap)`` pairs that could be the reference path.

    PanSN marks a reference path with ``HAP == '0'``; a graph without PanSN
    names has no such marker, so every sample is a candidate and the user has to
    say which one it is.
    """
    zero = sorted({(p.sample, p.hap) for p in idx.paths
                   if p.sample and p.hap == "0"})
    if zero:
        return zero
    return sorted({(p.sample, p.hap) for p in idx.paths if p.sample})


# ── path lengths in bp ──────────────────────────────────────────────────────

def _iter_segments(path: str) -> Iterator[Tuple[str, int]]:
    """Yield ``(segment_name, length)`` from the S lines of a GFA.

    The sequence is not stored: only its length is kept, taken from the ``LN``
    tag when the sequence column is ``*`` (which is what GBZ-derived and
    sequence-less GFAs use).
    """
    with open_text(path) as fh:
        for line in fh:
            if not line or line[0] != "S":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            name, seq = f[1], f[2]
            if seq != "*":
                yield name, len(seq)
                continue
            length = 0
            for tag in f[3:]:
                if tag.startswith("LN:i:"):
                    try:
                        length = int(tag[5:])
                    except ValueError:
                        length = 0
                    break
            yield name, length


def _iter_walks(path: str, wanted: Set[str]) -> Iterator[Tuple[str, List[str]]]:
    """Yield ``(path_name, [segment, ...])`` for P / W lines whose name is wanted."""
    with open_text(path) as fh:
        for line in fh:
            rec = line[0] if line else ""
            if rec not in ("P", "W"):
                continue
            f = line.rstrip("\n").split("\t")
            if rec == "P":
                if len(f) < 3 or f[1] not in wanted:
                    continue
                steps = [s for s in f[2].split(",") if s]
                yield f[1], [s.rstrip("+-") for s in steps]
            else:
                if len(f) < 7:
                    continue
                name = f"{f[1]}#{f[2]}#{f[3]}"
                if name not in wanted:
                    continue
                walk = f[6]
                steps, cur = [], ""
                for ch in walk:
                    if ch in "><":
                        if cur:
                            steps.append(cur)
                        cur = ""
                    else:
                        cur += ch
                if cur:
                    steps.append(cur)
                yield name, steps


def path_lengths(graph_file: str, path_names: Iterable[str]
                 ) -> Tuple[Dict[str, int], str]:
    """``({path_name: bp}, how)`` for the named paths of a GFA text file.

    Two streaming passes: the first collects the segment names each wanted path
    visits, the second sums only those segments' lengths.  A whole-graph
    ``{segment: length}`` map is never built — for a human graph that would be
    millions of entries, and ``validate`` only needs one path.

    ``how`` is ``"gfa"``, ``"missing"`` (file unreadable) or ``"unsupported"``.
    A path that visits an unknown segment gets length ``-1`` rather than a
    silently short total, so an inconsistent GFA cannot pass as a short path.
    """
    wanted = {p for p in path_names}
    if not wanted:
        return {}, "gfa"
    if not os.path.exists(graph_file):
        return {}, "missing"

    steps: Dict[str, List[str]] = {}
    try:
        for name, segs in _iter_walks(graph_file, wanted):
            steps[name] = segs
    except (OSError, UnicodeDecodeError, EOFError):
        return {}, "missing"
    if not steps:
        return {p: 0 for p in wanted}, "gfa"

    needed: Set[str] = {s for segs in steps.values() for s in segs}
    lengths: Dict[str, int] = {}
    try:
        for name, length in _iter_segments(graph_file):
            if name in needed:
                lengths[name] = length
    except (OSError, UnicodeDecodeError, EOFError):
        return {}, "missing"

    out: Dict[str, int] = {}
    for name, segs in steps.items():
        total = 0
        broken = False
        for s in segs:
            if s not in lengths:
                broken = True
                break
            total += lengths[s]
        out[name] = -1 if broken else total
    for p in wanted - set(out):
        out[p] = 0
    return out, "gfa"
