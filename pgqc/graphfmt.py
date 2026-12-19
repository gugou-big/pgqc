"""Graph format detection and rGFA reference-path reconstruction.

Detection reads the file itself rather than trusting the extension, because
``.gfa`` covers three incompatible shapes (P-line GFA 1.0, W-line GFA 1.1 and
rGFA) and a wrong guess silently disables whole modules.

rGFA reconstruction (decision D3 = B)
------------------------------------
An rGFA has no path lines; each segment carries ``SN`` (stable sequence name),
``SO`` (offset on it) and ``SR`` (rank; ``0`` = on the linear reference).
The rank-0 segments grouped by ``SN`` and ordered by ``SO`` give the reference
backbone — but an ``SO`` sort alone does not prove the segments form a real
walk, so :func:`reconstruct_backbone` also requires that consecutive offsets are
contiguous *and* that a link connects them.  A broken backbone is reported, not
repaired.
"""

from __future__ import annotations

import gzip
import io
import os
from dataclasses import dataclass, field, replace
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple

GFA10 = "gfa1.0"
GFA11 = "gfa1.1"
RGFA = "rgfa"
GBZ = "gbz"
ODGI = "odgi"
UNKNOWN = "unknown"

#: Extensions that decide the format without reading the file.
_BINARY = {".gbz": GBZ, ".og": ODGI}
_TEXT = {".gfa", ".rgfa"}

_RGFA_TAGS = ("SN", "SO", "SR")

#: ``detect`` results, keyed by ``(abspath, size, mtime_ns, max_lines)``.  A
#: full scan of a multi-gigabyte GFA is not free and ``prepare`` alone calls
#: ``detect`` four times on the same file; the key includes size and mtime so a
#: rewritten file is never served stale.
_DETECT_CACHE: Dict[Tuple, "FormatInfo"] = {}
_DETECT_CACHE_MAX = 32


def open_text(path: str) -> io.TextIOBase:
    """Open plain or gzipped text with LF/CRLF tolerance."""
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", newline="")
    return open(path, "r", encoding="utf-8", newline="")


def _ext_of(path: str) -> str:
    name = path
    if name.lower().endswith(".gz"):
        name = name[: -len(".gz")]
    return os.path.splitext(name)[1].lower()


@dataclass
class FormatInfo:
    """What :func:`detect` learned about a graph file."""

    path: str
    format: str = UNKNOWN
    size_bytes: int = 0
    s_lines: int = 0
    l_lines: int = 0
    p_lines: int = 0
    w_lines: int = 0
    rgfa_tags: Dict[str, bool] = field(default_factory=dict)
    header_version: Optional[str] = None
    error: str = ""

    @property
    def has_paths(self) -> bool:
        return self.p_lines > 0 or self.w_lines > 0

    def to_dict(self) -> Dict:
        return {
            "path": self.path,
            "format": self.format,
            "size_bytes": self.size_bytes,
            "s_lines": self.s_lines,
            "l_lines": self.l_lines,
            "p_lines": self.p_lines,
            "w_lines": self.w_lines,
            "has_paths": self.has_paths,
            "rgfa_tags": self.rgfa_tags,
            "header_version": self.header_version,
            "error": self.error,
        }


def _tags_of(fields: List[str]) -> Dict[str, str]:
    """Parse the optional tag fields of a GFA record into ``{tag: value}``."""
    out: Dict[str, str] = {}
    for f in fields:
        if len(f) > 4 and f[2] == ":" and f[4] == ":":
            out[f[:2]] = f[5:]
    return out


def detect(path: str, max_lines: Optional[int] = None) -> FormatInfo:
    """Identify the graph format by inspecting the file.

    The whole file is read by default.  An earlier version stopped after
    ``max_lines=200_000``, which silently misclassified every larger graph: a
    minigraph-cactus GFA writes its S and L lines first and its P/W lines last,
    so a file with more than 200,000 lines had its path lines past the bound and
    came back ``unknown`` with "S/L lines without P or W lines".  HPRC chr10 is
    far larger than that, so the bound would have failed exactly the graphs pgqc
    exists for -- and only those, since small test graphs never reach it.

    ``max_lines`` is kept as an explicit escape hatch for a caller that truly
    wants a bounded look; ``None`` (the default) reads to the end.

    Results are cached per ``(path, size, mtime)`` because ``prepare`` alone
    calls this four times on the same file, and each call is a full scan.
    """
    key = None
    try:
        st = os.stat(path)
        key = (os.path.abspath(path), st.st_size, st.st_mtime_ns, max_lines)
    except OSError:
        pass
    if key is not None:
        cached = _DETECT_CACHE.get(key)
        if cached is not None:
            # A copy, so a caller mutating the result cannot poison the cache.
            return replace(cached)

    info = FormatInfo(path=path)
    try:
        info.size_bytes = os.path.getsize(path)
    except OSError as exc:
        info.error = str(exc)
        return info

    ext = _ext_of(path)
    if ext in _BINARY:
        info.format = _BINARY[ext]
        return info
    if ext not in _TEXT and ext != "":
        info.format = UNKNOWN
        info.error = f"unrecognised extension {ext!r}"
        return info

    try:
        with open_text(path) as fh:
            for i, line in enumerate(fh):
                if max_lines is not None and i >= max_lines:
                    break
                if not line:
                    continue
                rec = line[0]
                if rec == "S":
                    info.s_lines += 1
                    if not info.rgfa_tags:
                        tags = _tags_of(line.rstrip("\n").split("\t")[3:])
                        if tags:
                            info.rgfa_tags = {t: (t in tags) for t in _RGFA_TAGS}
                elif rec == "L":
                    info.l_lines += 1
                elif rec == "P":
                    info.p_lines += 1
                elif rec == "W":
                    info.w_lines += 1
                elif rec == "H" and info.header_version is None:
                    for f in line.rstrip("\n").split("\t")[1:]:
                        if f.startswith("VN:Z:"):
                            info.header_version = f[5:]
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        info.error = str(exc)
        return info

    if info.s_lines == 0 and info.l_lines == 0:
        info.format = UNKNOWN
        info.error = "no S or L lines found"
    elif info.p_lines or info.w_lines:
        info.format = GFA11 if info.w_lines else GFA10
    elif all(info.rgfa_tags.get(t) for t in _RGFA_TAGS):
        info.format = RGFA
    else:
        info.format = UNKNOWN
        info.error = ("S/L lines without P or W lines, and not rGFA "
                      f"(missing tags: {[t for t in _RGFA_TAGS if not info.rgfa_tags.get(t)]})")
    if key is not None:
        if len(_DETECT_CACHE) >= _DETECT_CACHE_MAX:
            _DETECT_CACHE.clear()
        _DETECT_CACHE[key] = replace(info)
    return info


# ── rGFA backbone ───────────────────────────────────────────────────────────

@dataclass
class BackboneSegment:
    """One rank-0 segment of the reference backbone."""

    name: str
    seq_len: int
    sn: str
    so: int
    sr: int


@dataclass
class Backbone:
    """Result of reconstructing the reference path from rGFA tags."""

    ok: bool
    paths: Dict[str, List[str]] = field(default_factory=dict)
    lengths: Dict[str, int] = field(default_factory=dict)
    n_segments: int = 0
    breaks: List[Dict] = field(default_factory=list)
    reason: str = ""

    def to_dict(self) -> Dict:
        return {
            "ok": self.ok,
            "reason": self.reason,
            "stable_sequences": len(self.paths),
            "n_segments": self.n_segments,
            "lengths": self.lengths,
            "breaks": self.breaks[:50],
            "n_breaks": len(self.breaks),
        }


def _iter_rank0(path: str) -> Iterator[Tuple[BackboneSegment, Optional[Tuple[str, str, str, str]]]]:
    """Yield rank-0 segments and links from an rGFA.

    Links are yielded as ``(from, from_orient, to, to_orient)`` with ``None``
    as the segment when the record is a segment line.

    Only segments are filtered by rank unconditionally.  The rGFA spec puts
    ``SN``/``SO``/``SR`` on *segments* ("requires three additional tags on each
    segment", gfatools doc/rGFA.md), and minigraph writes plain
    ``L <a> + <b> + 0M`` lines with no tags at all.  Requiring an ``SR`` tag on
    links therefore drops every link in a real rGFA and makes the backbone
    unreconstructable.

    So a link is kept when it carries no ``SR`` tag, and filtered to rank 0 when
    it does: a file that tags its links keeps the stricter behaviour, and a file
    that does not is no longer silently broken.  Either way
    :func:`reconstruct_backbone` only looks up a link between two segments it has
    already accepted as rank 0, so a link to a non-reference segment is never
    consulted.
    """
    with open_text(path) as fh:
        for line in fh:
            if not line or line[0] not in "SL":
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "L":
                if len(f) < 6:
                    continue
                tags = _tags_of(f[5:])
                if "SR" in tags:
                    try:
                        if int(tags["SR"]) != 0:
                            continue
                    except ValueError:
                        continue
                yield None, (f[1], f[2], f[3], f[4])
                continue
            if len(f) < 3:
                continue
            tags = _tags_of(f[3:])
            try:
                sr = int(tags.get("SR", "-1"))
            except ValueError:
                sr = -1
            if sr != 0:
                continue
            seq = f[2]
            try:
                so = int(tags.get("SO", "-1"))
            except ValueError:
                so = -1
            yield BackboneSegment(f[1], len(seq), tags.get("SN", ""), so, sr), None


def reconstruct_backbone(path: str, require_links: bool = True) -> Backbone:
    """Rebuild reference paths from the rank-0 segments of an rGFA.

    Consecutive segments of one stable sequence are accepted only when

    * ``SO[i+1] == SO[i] + len(seg[i])``  (no gap, no overlap), and
    * a link exists between them, in the forward orientation
      (unless ``require_links=False``).

    Any violation is collected in ``breaks`` and makes ``ok`` False: a partially
    reconstructable backbone is not a backbone, so no paths are produced.
    """
    segs: List[BackboneSegment] = []
    links: Set[Tuple[str, str]] = set()
    for seg, link in _iter_rank0(path):
        if seg is not None:
            segs.append(seg)
        elif link is not None:
            a, a_or, b, b_or = link
            links.add((a, b))
            if a_or == "-" and b_or == "-":          # reverse-complement edge
                links.add((b, a))

    bb = Backbone(ok=False, n_segments=len(segs))
    if not segs:
        bb.reason = "no rank-0 segments found (is this an rGFA with SR:i:0 tags?)"
        return bb

    by_sn: Dict[str, List[BackboneSegment]] = {}
    for s in segs:
        if not s.sn or s.so < 0:
            bb.breaks.append({"segment": s.name, "problem": "missing SN or SO tag"})
            continue
        by_sn.setdefault(s.sn, []).append(s)

    if not by_sn:
        bb.reason = "rank-0 segments carry no SN/SO tags"
        return bb

    for sn, group in sorted(by_sn.items()):
        group.sort(key=lambda s: s.so)
        names: List[str] = []
        for i, s in enumerate(group):
            names.append(s.name)
            if i + 1 >= len(group):
                break
            nxt = group[i + 1]
            if nxt.so != s.so + s.seq_len:
                bb.breaks.append({
                    "stable_sequence": sn, "between": [s.name, nxt.name],
                    "so": [s.so, nxt.so], "len": s.seq_len,
                    "problem": "offset not contiguous",
                })
            elif require_links and (s.name, nxt.name) not in links:
                bb.breaks.append({
                    "stable_sequence": sn, "between": [s.name, nxt.name],
                    "problem": "no link between consecutive segments",
                })
        bb.paths[sn] = names
        bb.lengths[sn] = sum(s.seq_len for s in group)

    bb.ok = not bb.breaks
    if not bb.ok:
        bb.reason = f"{len(bb.breaks)} break(s) in the rank-0 backbone"
        bb.paths = {}
        bb.lengths = {}
    return bb


def write_p_lines(out: io.TextIOBase, backbone: Backbone) -> int:
    """Write the reconstructed backbone as P lines.  Returns the line count."""
    n = 0
    for sn, segs in backbone.paths.items():
        steps = ",".join(f"{s}+" for s in segs)
        out.write(f"P\t{sn}\t{steps}\t*\n")
        n += 1
    return n


# ── tool-level GFA conformance ──────────────────────────────────────────────

@dataclass
class GfaConformance:
    """Whether the tools pgqc drives can actually read this GFA.

    pgqc's own parsers are deliberately lenient: they need a path's *name* and
    its segment list, not a byte-exact GFA.  ``vg`` and ``odgi`` are strict, and
    a file they reject takes ``prepare`` down hours into a run -- the example
    dataset shipped with pgqc 0.1.0 did exactly that (``s1`` segment names and
    ``s1,s2`` walks), which is what this check exists to catch at ``validate``
    time instead.

    Two rules, both observed from the tools rather than from the spec:

    * **Walk steps carry an orientation.**  GFA 1.0 defines a P-line walk as
      ``seg+`` / ``seg-`` steps; ``vg``'s parser stops at the missing terminator
      ("Expected terminator in +- while parsing name of visited node").
    * **Segment names are numeric.**  The GFA spec does not require this, but
      ``odgi`` parses a segment name with ``std::stol`` and exits on anything
      else ("Error parsing segment 's1': stol").  Minigraph-cactus output uses
      numeric ids, so real graphs are unaffected.

    ``W`` lines (GFA 1.1) are not checked: their walk syntax is ``>seg<`` and
    pgqc hands W-line graphs to ``vg convert -W`` rather than reading the walk.
    """

    checked: bool = False
    n_paths: int = 0
    n_walk_problems: int = 0
    walk_problems: List[Dict[str, str]] = field(default_factory=list)
    n_segments: int = 0
    n_non_numeric_segments: int = 0
    non_numeric_segments: List[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return self.n_walk_problems == 0 and self.n_non_numeric_segments == 0

    def to_dict(self) -> Dict[str, object]:
        return {
            "checked": self.checked,
            "ok": self.ok,
            "n_paths": self.n_paths,
            "n_walk_problems": self.n_walk_problems,
            "walk_problems": self.walk_problems[:20],
            "n_segments": self.n_segments,
            "n_non_numeric_segments": self.n_non_numeric_segments,
            "non_numeric_segments": self.non_numeric_segments[:20],
        }


def check_conformance(path: str, max_examples: int = 20) -> GfaConformance:
    """Inspect a text GFA for the two things vg/odgi reject.

    Cheap by design: one streaming pass, no sequence stored.  Only GFA 1.0 P
    lines and S-line names are examined, because those are what ``vg convert
    -g`` and ``odgi build`` parse on the way to ``prepare``'s products.

    The totals are always counted; only the *examples* are capped, so a graph
    with a million bad segments still reports a million.
    """
    res = GfaConformance()
    try:
        with open_text(path) as fh:
            for lineno, line in enumerate(fh, 1):
                if not line:
                    continue
                rec = line[0]
                if rec == "S":
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 2:
                        continue
                    res.n_segments += 1
                    name = f[1]
                    if not name.isdigit():
                        res.n_non_numeric_segments += 1
                        if len(res.non_numeric_segments) < max_examples:
                            res.non_numeric_segments.append(name)
                elif rec == "P":
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 3:
                        continue
                    res.n_paths += 1
                    bad = [s for s in f[2].split(",")
                           if s and s[-1] not in "+-"]
                    if bad:
                        res.n_walk_problems += 1
                        if len(res.walk_problems) < max_examples:
                            res.walk_problems.append({
                                "line": str(lineno),
                                "path": f[1],
                                "step": bad[0],
                                "problem": "walk step has no +/- orientation",
                            })
    except (OSError, EOFError, UnicodeDecodeError) as exc:
        res.checked = False
        res.n_walk_problems += 1
        res.walk_problems.append({"line": "0", "path": "", "step": "",
                                  "problem": f"could not read the file: {exc}"})
        return res

    res.checked = True
    return res


def convert_rgfa_to_gfa10(in_path: str, out_path: str) -> Backbone:
    """Copy an rGFA, appending the reconstructed reference paths as P lines.

    Segment and link records pass through unchanged and the header is kept
    (an rGFA is already ``VN:Z:1.0``); only the P lines are new, so the result
    is a GFA 1.0 that vg/odgi can index.
    """
    bb = reconstruct_backbone(in_path)
    if not bb.ok:
        return bb
    with open_text(in_path) as fin, open(out_path, "w", encoding="utf-8", newline="\n") as fout:
        for line in fin:
            if line and line[0] in "HSL":
                fout.write(line if line.endswith("\n") else line + "\n")
        write_p_lines(fout, bb)
    return bb
