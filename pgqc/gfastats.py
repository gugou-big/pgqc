"""Graph statistics over a GFA text file, in one streaming pass.

Only GFA text is read here.  A GBZ or ODGI graph must be converted first
(``vg convert -g`` / ``odgi view -g``); a binary format cannot be scanned line by
line, and pretending otherwise would mean reporting numbers for a file this code
never saw.

Memory: node names and lengths are held, not sequences.  For a human graph that
is a few million short strings -- acceptable, and unavoidable for a degree
computation.  The sequence column is used only for its length, and a ``*`` column
falls back to the ``LN:i:`` tag.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

from .graphfmt import open_text

#: Cap on the per-issue examples kept for the report.  A malformed graph can have
#: millions of bad lines; the report needs the first few and the count.
MAX_EXAMPLES = 20


@dataclass
class Issue:
    """One structural problem, with where it was seen."""

    kind: str                       # stable identifier, e.g. "L_unknown_segment"
    line_no: int
    record: str                     # "S" | "L" | "P" | "W"
    detail: str = ""
    text: str = ""                  # the offending line, truncated

    def to_dict(self) -> Dict:
        return {"kind": self.kind, "line_no": self.line_no, "record": self.record,
                "detail": self.detail, "line": self.text[:200]}


@dataclass
class GraphStats:
    """What one pass over a GFA learned."""

    # ── record counts ────────────────────────────────────────────────────
    h_lines: int = 0
    s_lines: int = 0
    l_lines: int = 0
    p_lines: int = 0
    w_lines: int = 0
    comment_lines: int = 0

    # ── structural problems ──────────────────────────────────────────────
    issues: List[Issue] = field(default_factory=list)
    issue_counts: Dict[str, int] = field(default_factory=dict)

    # ── nodes ────────────────────────────────────────────────────────────
    #: node name -> length in bp (``-1`` when the length is unknown, i.e. ``*``
    #: with no ``LN:i:`` tag)
    node_len: Dict[str, int] = field(default_factory=dict)
    n_star_sequence: int = 0
    n_unknown_length: int = 0
    n_duplicate_segments: int = 0
    total_bp: int = 0

    # ── links ────────────────────────────────────────────────────────────
    n_links: int = 0
    n_self_loops: int = 0           # an edge from a node to itself
    n_parallel_edges: int = 0       # a repeated (from, to, from_orient, to_orient)
    n_links_unknown_segment: int = 0
    n_invalid_orientation: int = 0
    n_malformed_links: int = 0
    out_degree: Dict[str, int] = field(default_factory=dict)
    in_degree: Dict[str, int] = field(default_factory=dict)
    undirected_degree: Dict[str, int] = field(default_factory=dict)

    # ── paths ────────────────────────────────────────────────────────────
    #: path name -> number of steps
    path_steps: Dict[str, int] = field(default_factory=dict)
    path_kind: Dict[str, str] = field(default_factory=dict)
    n_malformed_paths: int = 0
    #: paths whose name was already seen.  A name is a key in ``path_steps``, so
    #: a repeat would otherwise be overwritten silently and the path count would
    #: come out lower than the line count -- which is exactly what the coverage
    #: matrix has to be able to see.
    n_duplicate_paths: int = 0
    #: segments visited by at least one path
    segments_in_paths: Set[str] = field(default_factory=set)

    # ── derived ──────────────────────────────────────────────────────────
    error: str = ""

    # ── helpers ──────────────────────────────────────────────────────────
    def add_issue(self, kind: str, line_no: int, record: str, detail: str = "",
                  text: str = "") -> None:
        self.issue_counts[kind] = self.issue_counts.get(kind, 0) + 1
        if len(self.issues) < MAX_EXAMPLES:
            self.issues.append(Issue(kind, line_no, record, detail, text))

    @property
    def n_nodes(self) -> int:
        return len(self.node_len)

    @property
    def n_paths(self) -> int:
        """Number of *distinct* path names.

        A name repeated on several lines counts once here; ``n_duplicate_paths``
        carries the difference, and ``p_lines + w_lines`` the total.
        """
        return len(self.path_steps)

    def add_path(self, name: str, kind: str, n_steps: int) -> None:
        """Record one P or W line.

        A repeated name is counted rather than overwritten: it means two lines
        claim the same sample/hap/contig, which the coverage matrix has to be
        able to report.
        """
        if name in self.path_steps:
            self.n_duplicate_paths += 1
            return
        self.path_steps[name] = n_steps
        self.path_kind[name] = kind

    @property
    def has_paths(self) -> bool:
        return self.p_lines > 0 or self.w_lines > 0

    @property
    def mixed_p_and_w(self) -> bool:
        return self.p_lines > 0 and self.w_lines > 0

    def isolated_nodes(self) -> List[str]:
        """Nodes with no link AND no path coverage.

        Both conditions matter: a node on no link but walked by a path is part of
        a linear contig, not an orphan.  A real orphan is in neither, and a
        builder that emits them usually dropped a link.
        """
        return sorted(n for n in self.node_len
                      if self.undirected_degree.get(n, 0) == 0
                      and n not in self.segments_in_paths)

    def loop_fraction(self) -> float:
        """Self-loop edges as a fraction of all edges.

        Counted over edges rather than nodes: "share of nodes lying on a loop" is
        ambiguous for a self-loop, which touches one node by definition.
        """
        if not self.n_links:
            return 0.0
        return self.n_self_loops / self.n_links

    def max_degree(self) -> Tuple[int, Optional[str]]:
        """``(degree, node)`` of the most connected node, by undirected degree."""
        if not self.undirected_degree:
            return 0, None
        node = max(self.undirected_degree, key=lambda n: (self.undirected_degree[n], n))
        return self.undirected_degree[node], node

    def nodes_above_degree(self, limit: int) -> List[Tuple[str, int]]:
        return sorted(((n, d) for n, d in self.undirected_degree.items() if d > limit),
                      key=lambda x: (-x[1], x[0]))

    def node_n50(self) -> int:
        """N50 of node lengths, in bp (0 when unknown)."""
        lengths = sorted((v for v in self.node_len.values() if v > 0), reverse=True)
        if not lengths:
            return 0
        half = sum(lengths) / 2.0
        acc = 0
        for v in lengths:
            acc += v
            if acc >= half:
                return v
        return lengths[-1]

    def to_dict(self) -> Dict:
        degree, hub = self.max_degree()
        return {
            "records": {"H": self.h_lines, "S": self.s_lines, "L": self.l_lines,
                        "P": self.p_lines, "W": self.w_lines,
                        "comment": self.comment_lines},
            "nodes": {"n": self.n_nodes, "total_bp": self.total_bp,
                      "n_star_sequence": self.n_star_sequence,
                      "n_unknown_length": self.n_unknown_length,
                      "n_duplicate_segments": self.n_duplicate_segments,
                      "n50": self.node_n50()},
            "links": {"n": self.n_links, "n_self_loops": self.n_self_loops,
                      "n_parallel_edges": self.n_parallel_edges,
                      "n_unknown_segment": self.n_links_unknown_segment,
                      "n_invalid_orientation": self.n_invalid_orientation,
                      "n_malformed": self.n_malformed_links},
            "degree": {"max_undirected": degree, "max_node": hub,
                       "mean_undirected": (sum(self.undirected_degree.values())
                                           / self.n_nodes) if self.n_nodes else 0.0},
            "paths": {"n": self.n_paths, "n_malformed": self.n_malformed_paths,
                      "n_duplicate": self.n_duplicate_paths,
                      "n_lines": self.p_lines + self.w_lines,
                      "has_paths": self.has_paths,
                      "mixed_p_and_w": self.mixed_p_and_w},
            "topology": {"n_isolated_nodes": len(self.isolated_nodes()),
                         "isolated_examples": self.isolated_nodes()[:MAX_EXAMPLES],
                         "loop_fraction": round(self.loop_fraction(), 6),
                         "n_self_loops": self.n_self_loops},
            "issue_counts": dict(sorted(self.issue_counts.items())),
            "issue_examples": [i.to_dict() for i in self.issues],
            "error": self.error,
        }


def _orient_ok(v: str) -> bool:
    return v in ("+", "-")


def _segment_length(fields: List[str]) -> int:
    """Length of an S line: the sequence column, or ``LN:i:`` when it is ``*``.

    ``-1`` means "unknown" -- a ``*`` sequence with no ``LN:i:`` tag.  Returning 0
    there would silently add a node of length zero to the N50 and the total.
    """
    seq = fields[2]
    if seq != "*":
        return len(seq)
    for tag in fields[3:]:
        if tag.startswith("LN:i:"):
            try:
                return int(tag[5:])
            except ValueError:
                return -1
    return -1


def _walk_segments(walk: str) -> List[str]:
    """Segments of a W-line walk string (``>s1>s2<s3`` -> ``[s1, s2, s3]``)."""
    out, cur = [], ""
    for ch in walk:
        if ch in "><":
            if cur:
                out.append(cur)
            cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def scan_gfa(path: str) -> GraphStats:
    """One streaming pass over a GFA text file.

    Structural problems are recorded, not raised: a graph with a few bad lines is
    still worth reporting on, and the module turns the counts into statuses.
    """
    st = GraphStats()
    seen_edges: Set[Tuple[str, str, str, str]] = set()
    # links are validated after the pass, because a link may precede the segment
    # it refers to
    links: List[Tuple[int, str, str, str, str, str]] = []

    try:
        with open_text(path) as fh:
            for line_no, line in enumerate(fh, 1):
                if not line.strip():
                    continue
                if line[0] == "#":
                    st.comment_lines += 1
                    continue
                f = line.rstrip("\n").rstrip("\r").split("\t")
                rec = f[0]

                if rec == "H":
                    st.h_lines += 1
                elif rec == "S":
                    st.s_lines += 1
                    if len(f) < 3 or not f[1] or not f[2]:
                        st.add_issue("S_malformed", line_no, "S",
                                     "fewer than 3 fields or an empty name/sequence",
                                     line)
                        continue
                    name = f[1]
                    if name in st.node_len:
                        st.n_duplicate_segments += 1
                        st.add_issue("S_duplicate_segment", line_no, "S",
                                     f"segment {name} already defined", line)
                        continue
                    length = _segment_length(f)
                    if f[2] == "*":
                        st.n_star_sequence += 1
                    if length < 0:
                        st.n_unknown_length += 1
                    else:
                        st.total_bp += length
                    st.node_len[name] = length
                    st.out_degree.setdefault(name, 0)
                    st.in_degree.setdefault(name, 0)
                    st.undirected_degree.setdefault(name, 0)

                elif rec == "L":
                    st.l_lines += 1
                    if len(f) < 6 or not all(f[1:6]):
                        st.n_malformed_links += 1
                        st.add_issue("L_malformed", line_no, "L",
                                     "fewer than 6 fields or an empty field", line)
                        continue
                    a, a_or, b, b_or = f[1], f[2], f[3], f[4]
                    bad = []
                    if not _orient_ok(a_or):
                        bad.append("from")
                    if not _orient_ok(b_or):
                        bad.append("to")
                    if bad:
                        st.n_invalid_orientation += 1
                        st.add_issue("L_invalid_orientation", line_no, "L",
                                     "orientation not + or -: " + ",".join(bad), line)
                        continue
                    links.append((line_no, a, a_or, b, b_or, line))

                elif rec == "P":
                    st.p_lines += 1
                    if len(f) < 3 or not f[1] or not f[2]:
                        st.n_malformed_paths += 1
                        st.add_issue("P_malformed", line_no, "P",
                                     "fewer than 3 fields or an empty name/steps", line)
                        continue
                    steps = [s.rstrip("+-") for s in f[2].split(",") if s]
                    st.add_path(f[1], "P", len(steps))
                    st.segments_in_paths.update(steps)

                elif rec == "W":
                    st.w_lines += 1
                    # W <sample> <hap> <seqid> <start> <end> <walk>
                    if len(f) < 7 or not all(f[1:7]):
                        st.n_malformed_paths += 1
                        st.add_issue("W_malformed", line_no, "W",
                                     "fewer than 7 fields or an empty field", line)
                        continue
                    name = f"{f[1]}#{f[2]}#{f[3]}"
                    steps = _walk_segments(f[6])
                    st.add_path(name, "W", len(steps))
                    st.segments_in_paths.update(steps)
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        st.error = str(exc)
        return st

    # links, now that every segment is known
    for line_no, a, a_or, b, b_or, text in links:
        missing = [n for n in (a, b) if n not in st.node_len]
        if missing:
            st.n_links_unknown_segment += 1
            st.add_issue("L_unknown_segment", line_no, "L",
                         "segment(s) not defined: " + ",".join(missing), text)
            continue
        st.n_links += 1
        if a == b:
            st.n_self_loops += 1
        key = (a, a_or, b, b_or)
        if key in seen_edges:
            st.n_parallel_edges += 1
            st.add_issue("L_parallel_edge", line_no, "L",
                         f"edge {a}{a_or} -> {b}{b_or} already present", text)
        else:
            seen_edges.add(key)
        st.out_degree[a] = st.out_degree.get(a, 0) + 1
        st.in_degree[b] = st.in_degree.get(b, 0) + 1
        st.undirected_degree[a] = st.undirected_degree.get(a, 0) + 1
        st.undirected_degree[b] = st.undirected_degree.get(b, 0) + 1

    return st
