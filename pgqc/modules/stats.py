"""``pgqc stats``: structural integrity plus the topological hard checks.

Two questions, in this order:

1. *Is the file a well-formed graph?*  A missing sequence, a link to a segment
   that does not exist, an illegal orientation -- these make every later number
   suspect, so they are FAIL.
2. *Does the topology look like a pangenome?*  Isolated nodes, an abnormal hub,
   a high share of self-loops.  The thresholds have no empirical basis yet
   (decision D4 = A), so they are configuration, the report always shows the
   measured value next to the threshold, and the defaults are deliberately
   conservative.

Only GFA text is scanned.  A GBZ or ODGI graph is reported as NA with the
conversion command rather than silently skipped: "no statistics" must not read
like "nothing wrong".
"""

from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Tuple

from .. import gfastats
from ..graphfmt import GBZ, ODGI, UNKNOWN, detect
from ..i18n import render
from ..metadata import Metadata
from ..naming import PathScheme
from ..status import Finding, ModuleResult, Status


def _f(check_id: str, status: Status, code: str, lang: str = "en",
       **fields: Any) -> Finding:
    text = render(code, lang, **fields) if code else {}
    return Finding(
        check_id=check_id, status=status, reason_code=code,
        message=text.get("detail", ""), action=text.get("action", ""),
        observed=fields.get("observed"), threshold=fields.get("threshold"),
        scope={k: v for k, v in fields.items()
               if k in ("sample", "hap", "contig")},
    )


def _plain(check_id: str, status: Status, message: str, observed: Any = None,
           threshold: Any = None, action: str = "") -> Finding:
    return Finding(check_id=check_id, status=status, reason_code="",
                   message=message, observed=observed, threshold=threshold,
                   action=action)


#: How a binary graph becomes scannable text.  Stated per format so the NA
#: finding tells the user what to run rather than just refusing.
_CONVERT_HINT = {
    GBZ: "vg convert -g <graph.gbz> -f > graph.gfa   (or: vg convert -g <graph.gbz> | "
         "vg view - > graph.gfa)",
    ODGI: "odgi view -i <graph.og> -g > graph.gfa",
}


def _resolve_graph(md: Metadata, cfg: Dict[str, Any], outdir: str
                   ) -> tuple[Optional[str], Any, List[Finding]]:
    """Which file to scan: the input, or one converted from a binary format."""
    out: List[Finding] = []
    path = md.resolve(md.graph_file)
    if not path or not os.path.exists(path):
        out.append(_f("STATS.GRAPH.FILE", Status.FAIL, "E_GRAPH_MISSING", "en",
                      observed=path or md.graph_file))
        return None, None, out

    info = detect(path)
    if info.format == UNKNOWN:
        if info.s_lines or info.l_lines:
            # The file does contain graph records, it just could not be classified
            # (typically: S/L lines with no P/W lines and no rGFA tags).  Scanning
            # it is exactly what diagnoses a malformed graph, so refusing here
            # would replace "line 7 has no sequence column" with the far less
            # actionable "format unknown".
            out.append(_plain(
                "STATS.GRAPH.SOURCE", Status.WARN,
                f"format could not be classified ({info.error}); scanning the file "
                f"as GFA text to report its structural problems",
                observed=path))
            return path, info, out
        out.append(_f("STATS.GRAPH.FORMAT", Status.FAIL, "E_FORMAT_UNKNOWN", "en",
                      observed=info.format, detail=info.error))
        return None, info, out

    if info.format in (GBZ, ODGI):
        # A converted copy may already exist from an earlier prepare step.
        for cand in ("graph.p.gfa", "graph.gfa"):
            p = os.path.join(outdir, "prepare", cand)
            if os.path.exists(p) and os.path.getsize(p) > 0:
                out.append(_plain(
                    "STATS.GRAPH.SOURCE", Status.PASS,
                    f"scanning the converted graph {p} (input format {info.format})",
                    observed=p))
                return p, info, out
        out.append(Finding(
            check_id="STATS.GRAPH.FORMAT", status=Status.NA,
            reason_code="NA_BINARY_GRAPH_NOT_CONVERTED",
            observed=info.format,
            message=f"{info.format} graphs are not scanned directly; convert to GFA "
                    f"text first",
            action=_CONVERT_HINT.get(info.format, "convert the graph to GFA text")))
        return None, info, out

    out.append(_plain("STATS.GRAPH.SOURCE", Status.PASS,
                      f"scanning {os.path.basename(path)} ({info.format})",
                      observed=path))
    return path, info, out


# ── structural checks ───────────────────────────────────────────────────────

def check_structure(st: gfastats.GraphStats, lang: str) -> List[Finding]:
    out: List[Finding] = []
    counts = st.issue_counts

    def n(kind: str) -> int:
        return counts.get(kind, 0)

    if n("S_malformed"):
        out.append(_f("STATS.S.MALFORMED", Status.FAIL, "E_GFA_MALFORMED", lang,
                      observed=n("S_malformed"),
                      detail=f"{n('S_malformed')} S line(s) lack a name or a "
                             f"sequence column"))
    if st.n_duplicate_segments:
        out.append(_f("STATS.S.DUPLICATE", Status.FAIL, "E_GFA_DUPLICATE_SEGMENT",
                      lang, observed=st.n_duplicate_segments,
                      detail=f"{st.n_duplicate_segments} segment id(s) are defined "
                             f"more than once"))
    if st.n_star_sequence:
        # A '*' sequence is legal GFA as long as LN:i: gives the length; without
        # it the node's size is unknown and length-based numbers are wrong.
        out.append(_f("STATS.S.STAR", Status.WARN, "W_GFA_SEQUENCE_STAR", lang,
                      observed=st.n_star_sequence,
                      detail=f"{st.n_star_sequence} S line(s) have '*' as the "
                             f"sequence"))
    if st.n_unknown_length:
        out.append(_f("STATS.S.UNKNOWN_LENGTH", Status.WARN,
                      "W_GFA_UNKNOWN_LENGTH", lang, observed=st.n_unknown_length,
                      detail=f"{st.n_unknown_length} segment(s) have '*' and no "
                             f"LN:i: tag, so their length is unknown and they are "
                             f"excluded from the total and the N50"))

    if st.n_malformed_links:
        out.append(_f("STATS.L.MALFORMED", Status.FAIL, "E_GFA_MALFORMED", lang,
                      observed=st.n_malformed_links,
                      detail=f"{st.n_malformed_links} L line(s) have fewer than 6 "
                             f"fields or an empty field"))
    if st.n_invalid_orientation:
        out.append(_f("STATS.L.ORIENTATION", Status.FAIL, "E_GFA_BAD_ORIENTATION",
                      lang, observed=st.n_invalid_orientation,
                      detail=f"{st.n_invalid_orientation} L line(s) carry an "
                             f"orientation other than + or -"))
    if st.n_links_unknown_segment:
        out.append(_f("STATS.L.UNKNOWN_SEGMENT", Status.FAIL, "E_GFA_UNKNOWN_SEGMENT",
                      lang, observed=st.n_links_unknown_segment,
                      detail=f"{st.n_links_unknown_segment} L line(s) reference a "
                             f"segment that is not defined in the graph"))
    if st.n_parallel_edges:
        # Legal in GFA, but rGFA forbids it and it usually means a duplicated
        # record rather than a real second edge.
        out.append(_f("STATS.L.PARALLEL", Status.WARN, "W_GFA_PARALLEL_EDGE", lang,
                      observed=st.n_parallel_edges,
                      detail=f"{st.n_parallel_edges} edge(s) repeat an existing "
                             f"(from, orientation, to, orientation) tuple"))

    if st.n_malformed_paths:
        out.append(_f("STATS.P.MALFORMED", Status.FAIL, "E_GFA_MALFORMED", lang,
                      observed=st.n_malformed_paths,
                      detail=f"{st.n_malformed_paths} P/W line(s) lack a required "
                             f"field"))
    if not st.has_paths:
        out.append(_f("STATS.P.NONE", Status.WARN, "W_NO_PATHS_RGFA", lang,
                      detail="the graph has neither P nor W lines, so every "
                             "path-based module will report NA"))
    elif st.mixed_p_and_w:
        out.append(_f("STATS.P.MIXED", Status.WARN, "W_GFA_MIXED_P_AND_W", lang,
                      observed=st.p_lines, threshold=st.w_lines,
                      detail=f"{st.p_lines} P line(s) and {st.w_lines} W line(s) in "
                             f"one file"))

    if not out:
        out.append(_plain("STATS.STRUCTURE", Status.PASS,
                          f"well-formed: {st.s_lines:,} S, {st.l_lines:,} L, "
                          f"{st.p_lines:,} P, {st.w_lines:,} W lines",
                          observed=st.n_nodes))
    return out


# ── topological hard checks (decision D4 = A) ───────────────────────────────

def _topology_level(spec: Dict[str, Any], default: str) -> Status:
    """Configured level, validated against the closed status set."""
    raw = str(spec.get("level", default)).upper()
    try:
        return Status(raw)
    except ValueError:
        return Status(default)


def check_topology(st: gfastats.GraphStats, cfg: Dict[str, Any], lang: str
                   ) -> List[Finding]:
    out: List[Finding] = []
    topo = cfg.get("stats", {}).get("topology", {})
    report_observed = bool(topo.get("report_observed", True))

    # ── isolated nodes ───────────────────────────────────────────────────
    iso_spec = topo.get("isolated_nodes", {})
    iso_level = _topology_level(iso_spec, "FAIL")
    iso_min = int(iso_spec.get("min_count", 1))
    isolated = st.isolated_nodes()
    n_iso = len(isolated)
    if n_iso >= max(1, iso_min):
        out.append(_f("STATS.TOPO.ISOLATED", iso_level, "ISOLATED_NODES", lang,
                      observed=n_iso, threshold=iso_min,
                      detail=f"{n_iso} node(s) have no link and are not covered by "
                             f"any path, e.g. {isolated[:5]}"))
    elif report_observed:
        out.append(_plain("STATS.TOPO.ISOLATED", Status.PASS,
                          f"no isolated nodes (threshold: at least {iso_min} to "
                          f"report)", observed=n_iso, threshold=iso_min))

    # ── self-loop fraction ───────────────────────────────────────────────
    loop_spec = topo.get("loop_fraction", {})
    loop_level = _topology_level(loop_spec, "WARN")
    loop_max = float(loop_spec.get("max_fraction", 0.05))
    frac = st.loop_fraction()
    if frac > loop_max:
        out.append(_f("STATS.TOPO.LOOP", loop_level, "LOOP_FRACTION", lang,
                      observed=round(frac, 6), threshold=loop_max,
                      detail=f"{st.n_self_loops} of {st.n_links} edges are "
                             f"self-loops ({frac:.2%}), the threshold is "
                             f"{loop_max:.2%}"))
    elif report_observed:
        out.append(_plain("STATS.TOPO.LOOP", Status.PASS,
                          f"self-loop fraction {frac:.2%} of {st.n_links} edges "
                          f"(threshold {loop_max:.2%})",
                          observed=round(frac, 6), threshold=loop_max))

    # ── hub degree ───────────────────────────────────────────────────────
    hub_spec = topo.get("hub_degree", {})
    hub_level = _topology_level(hub_spec, "WARN")
    hub_max = int(hub_spec.get("max_degree", 32))
    degree, node = st.max_degree()
    if degree > hub_max:
        over = st.nodes_above_degree(hub_max)
        out.append(_f("STATS.TOPO.HUB", hub_level, "HUB_DEGREE", lang,
                      observed=degree, threshold=hub_max,
                      detail=f"node {node} has degree {degree}; "
                             f"{len(over)} node(s) exceed the threshold "
                             f"{hub_max}, e.g. {over[:5]}"))
    elif report_observed:
        out.append(_plain("STATS.TOPO.HUB", Status.PASS,
                          f"max degree {degree} (threshold {hub_max})",
                          observed=degree, threshold=hub_max))

    # ── a graph with no variation at all ─────────────────────────────────
    # Not a hard failure: a single-sample graph legitimately has one path.  It is
    # worth saying because a "pangenome" whose node count equals its path count
    # has no bubbles, which is usually a wrong input.
    if st.n_paths and st.n_nodes == st.n_paths:
        out.append(_f("STATS.TOPO.NO_VARIATION", Status.WARN, "W_NO_VARIATION", lang,
                      observed=st.n_nodes, threshold=st.n_paths,
                      detail=f"{st.n_nodes} node(s) and {st.n_paths} path(s): the "
                             f"graph has no variation"))
    return out


def check_path_lengths(st: gfastats.GraphStats, graph_file: str, lang: str
                       ) -> List[Finding]:
    """Every path's length must equal the sum of the segments it walks.

    This is the check that catches an inconsistent GFA: a path whose segments do
    not add up to what the path claims means the file was edited or truncated,
    and every coordinate-based step downstream would be silently wrong.
    """
    from ..paths import path_lengths

    out: List[Finding] = []
    if not st.path_steps:
        return out
    names = sorted(st.path_steps)
    lengths, how = path_lengths(graph_file, names)
    if how != "gfa":
        out.append(Finding(
            check_id="STATS.PATH.LENGTH", status=Status.NA,
            reason_code="NA_PATH_LENGTH_UNAVAILABLE", observed=how,
            message=f"path lengths could not be computed ({how})",
            action="Check that the graph file is readable GFA text"))
        return out

    broken = sorted(n for n, v in lengths.items() if v < 0)
    if broken:
        out.append(_f("STATS.PATH.LENGTH", Status.FAIL, "E_PATH_LENGTH_MISMATCH", lang,
                      observed=len(broken),
                      detail=f"{len(broken)} path(s) visit a segment that is not "
                             f"defined in the graph, e.g. {broken[:3]}"))
        return out

    empty = sorted(n for n, v in lengths.items() if v == 0)
    if empty:
        out.append(_f("STATS.PATH.LENGTH", Status.FAIL, "E_PATH_LENGTH_MISMATCH", lang,
                      observed=len(empty),
                      detail=f"{len(empty)} path(s) have length 0, e.g. {empty[:3]}"))
        return out

    out.append(_plain("STATS.PATH.LENGTH", Status.PASS,
                      f"{len(lengths):,} path length(s) computed from segment lengths",
                      observed=len(lengths)))
    return out


def check_path_matrix(st: gfastats.GraphStats, scheme: PathScheme, lang: str
                      ) -> List[Finding]:
    """Is every ``sample x hap x contig`` combination present exactly once?

    A complete matrix is what makes per-sample comparisons meaningful: a missing
    combination means one haplotype has no path on one contig, and a duplicated
    one means two paths claim the same slot.  Both are warnings -- the graph is
    still usable -- but they have to be visible, because a QC3 score for a
    combination that is not there is meaningless.

    Paths the naming scheme cannot attribute to a sample are counted separately
    rather than folded into the matrix: they are a naming problem (already
    reported by ``validate`` as ``W_NAMING_PARTIAL``), not a coverage gap.
    """
    out: List[Finding] = []
    if not st.path_steps:
        return out

    cells: Dict[Tuple[str, str, str], List[str]] = {}
    unattributed: List[str] = []
    for name in sorted(st.path_steps):
        if st.path_kind.get(name) == "W":
            # A W line states its own fields (sample hap seqid), so the naming
            # scheme is not applied to it -- same rule as paths.iter_gfa_paths.
            f = name.split("#", 2)
            sample, hap, contig = (f + ["", "", ""])[:3] if len(f) < 3 else f
        else:
            sample, hap, contig = scheme.split(name)
        if not sample:
            unattributed.append(name)
            continue
        cells.setdefault((sample, hap, contig), []).append(name)

    if not cells:
        # Every path failed to parse: this is the naming problem, not a matrix
        # problem, and validate reports it as E_NAMING_NO_MATCH.
        out.append(_plain(
            "STATS.PATH.MATRIX", Status.NA,
            f"none of the {st.n_paths} path name(s) could be attributed to a "
            f"sample under the naming scheme, so coverage cannot be assessed",
            observed=st.n_paths,
            action="Check naming.scheme / naming.regex against the path names"))
        return out

    haps = {(s, h) for s, h, _ in cells}
    contigs = {c for _, _, c in cells}
    expected = len(haps) * len(contigs)

    # A name repeated on several lines collapses into one cell here, so the
    # duplicate has to come from the scanner's own count.
    n_dup = st.n_duplicate_paths
    if n_dup:
        shown = ["%s#%s#%s" % k for k in sorted(cells)[:3]]
        out.append(_f("STATS.PATH.MATRIX", Status.WARN,
                      "W_PATH_MATRIX_DUPLICATE", lang,
                      observed=n_dup, threshold=1,
                      detail=f"{n_dup} path line(s) repeat a name that is already "
                             f"defined, so two lines claim one "
                             f"sample/hap/contig (e.g. {shown})"))
    if len(cells) != expected:
        missing = sorted(
            f"{s}#{h}#{c}"
            for (s, h) in sorted(haps) for c in sorted(contigs)
            if (s, h, c) not in cells)
        out.append(_f("STATS.PATH.MATRIX", Status.WARN,
                      "W_PATH_MATRIX_INCOMPLETE", lang,
                      observed=len(cells), threshold=expected,
                      detail=f"{len(cells)} of {expected} sample/hap/contig "
                             f"combination(s) are present "
                             f"({len(haps)} haplotype(s) x {len(contigs)} "
                             f"contig(s)); missing e.g. {missing[:5]}"))
    if not n_dup and len(cells) == expected:
        out.append(_plain(
            "STATS.PATH.MATRIX", Status.PASS,
            f"path coverage is complete: {len(haps)} haplotype(s) x "
            f"{len(contigs)} contig(s) = {expected} path(s)"
            + (f"; {len(unattributed)} path(s) could not be attributed to a "
               f"sample" if unattributed else ""),
            observed=len(cells), threshold=expected))
    elif unattributed:
        out.append(_plain(
            "STATS.PATH.MATRIX", Status.WARN,
            f"{len(unattributed)} path(s) could not be attributed to a sample "
            f"and are excluded from the coverage matrix, e.g. "
            f"{unattributed[:5]}", observed=len(unattributed)))
    return out


# ── entry point ─────────────────────────────────────────────────────────────

def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc stats``."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="stats")
    md = load_metadata(args.metadata)
    res.params = {"stats": True}

    graph_file, info, src_findings = _resolve_graph(md, cfg, args.outdir)
    res.findings.extend(src_findings)
    if graph_file is None:
        res.metrics["graph"] = info.to_dict() if info is not None else None
        res.metrics["scanned"] = False
        return res

    st = gfastats.scan_gfa(graph_file)
    if st.error:
        res.findings.append(_f("STATS.GRAPH.READ", Status.FAIL, "E_GRAPH_MISSING",
                               lang, observed=graph_file, detail=st.error))
        res.metrics["scanned"] = False
        return res

    res.findings.extend(check_structure(st, lang))
    res.findings.extend(check_topology(st, cfg, lang))
    res.findings.extend(check_path_lengths(st, graph_file, lang))
    res.findings.extend(check_path_matrix(st, md.scheme(), lang))

    res.metrics["scanned"] = True
    res.metrics["scanned_file"] = graph_file
    res.metrics["graph"] = info.to_dict() if info is not None else None
    res.metrics["gfa"] = st.to_dict()
    res.metrics["thresholds"] = cfg.get("stats", {}).get("topology", {})
    return res
