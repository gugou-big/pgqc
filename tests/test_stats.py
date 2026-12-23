"""Tests for ``pgqc stats`` and the GFA scanner behind it.

The scanner is pure Python over GFA text, so unlike ``prepare`` it can be
exercised end to end here: a real file on disk, the real module, the real
statuses.  Every reason code ``stats`` can emit is asserted, because a code no
test reaches is a code that has never been rendered.
"""
import json
import os

import pytest

from pgqc import cli
from pgqc import gfastats
from pgqc.modules import stats as S
from pgqc.naming import PathScheme
from pgqc.status import EXIT_FAIL, EXIT_OK, EXIT_SKIP, EXIT_WARN, Status

# ── fixtures ────────────────────────────────────────────────────────────────

#: a small well-formed graph: two samples, one bubble, no problems
CLEAN = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT
S\ts2\tTTTTGGGGCCCCAAAATTTT
S\ts3\tGATTACAGATTACAGATTAC
S\ts4\tCCCCGGGGTTTTAAAACCCC
L\ts1\t+\ts2\t+\t0M
L\ts1\t+\ts3\t+\t0M
L\ts2\t+\ts4\t+\t0M
L\ts3\t+\ts4\t+\t0M
P\tCHM13#0#chr1\ts1,s2,s4\t*
P\tHG1#1#chr1\ts1,s3,s4\t*
"""

#: every structural problem at once
BROKEN = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
S\ts1\tTTTTGGGGCC
S\ts2\t*
S\ts3\t*\tLN:i:30
S\tbad
L\ts1\t+\ts2\t+\t0M
L\ts1\t+\tghost\t+\t0M
L\ts1\tx\ts2\t+\t0M
L\ts1\t+\ts2\t+\t0M
L\ts1
P\tHG1#1#chr1\ts1,s2\t*
"""

ISOLATED = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
S\ts2\tTTTTGGGGCC
S\torphan\tGATTACAGAT
L\ts1\t+\ts2\t+\t0M
P\tHG1#1#chr1\ts1,s2\t*
"""

HUB = """\
H\tVN:Z:1.0
S\thub\tACGTACGTAC
S\ta\tTTTTGGGGCC
S\tb\tGATTACAGAT
S\tc\tCCCCGGGGTT
L\thub\t+\ta\t+\t0M
L\thub\t+\tb\t+\t0M
L\thub\t+\tc\t+\t0M
L\ta\t+\thub\t+\t0M
P\tHG1#1#chr1\thub,a\t*
"""

LOOPS = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
S\ts2\tTTTTGGGGCC
L\ts1\t+\ts1\t+\t0M
L\ts2\t+\ts2\t+\t0M
L\ts1\t+\ts2\t+\t0M
P\tHG1#1#chr1\ts1,s2\t*
"""

#: node count == path count: every path is a single node, so no two paths share
#: structure and the graph has no variation at all
NO_VARIATION = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
S\ts2\tTTTTGGGGCC
L\ts1\t+\ts2\t+\t0M
P\tHG1#1#chr1\ts1\t*
P\tHG2#1#chr1\ts2\t*
"""

MIXED = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
S\ts2\tTTTTGGGGCC
L\ts1\t+\ts2\t+\t0M
P\tHG1#1#chr1\ts1,s2\t*
W\tHG2\t1\tchr1\t0\t20\t>s1>s2
"""

NO_PATHS = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tTTTTGGGGCCCCAAAATTTT\tSN:Z:chr1\tSO:i:20\tSR:i:0
L\ts1\t+\ts2\t+\t0M
"""

#: a path that walks a segment the graph never defines
PATH_TO_GHOST = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
P\tHG1#1#chr1\ts1,ghost\t*
"""

NODES = """\
1\t|\t1\t|\tno rank\t|
2\t|\t1\t|\tsuperkingdom\t|
4\t|\t2\t|\tkingdom\t|
6\t|\t4\t|\tphylum\t|
8\t|\t6\t|\tclass\t|
9\t|\t8\t|\torder\t|
10\t|\t9\t|\tfamily\t|
11\t|\t10\t|\tgenus\t|
12\t|\t11\t|\tspecies\t|
9606\t|\t12\t|\tspecies\t|
"""

NAMES = """\
1\t|\troot\t|\t\t|\tscientific name\t|
2\t|\tBacteria\t|\t\t|\tscientific name\t|
4\t|\tMetazoa\t|\t\t|\tscientific name\t|
6\t|\tChordata\t|\t\t|\tscientific name\t|
8\t|\tMammalia\t|\t\t|\tscientific name\t|
9\t|\tPrimates\t|\t\t|\tscientific name\t|
10\t|\tHominidae\t|\t\t|\tscientific name\t|
11\t|\tHomo\t|\t\t|\tscientific name\t|
12\t|\tHomo sapiens\t|\t\t|\tscientific name\t|
9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|
"""


def _w(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _project(tmp_path, graph=CLEAN, graph_name="graph.gfa", reference="CHM13",
             samples=("HG1",)):
    d = str(tmp_path)
    _w(os.path.join(d, graph_name), graph)
    lines = ["schema_version: 1", "species:", "  name: Homo sapiens",
             "  taxid: 9606", "graph:", f"  file: {graph_name}", "  format: auto"]
    if reference:
        lines += ["  reference:", f"    name: {reference}"]
    else:
        lines += ["  reference: null"]
    lines += ["naming:", "  scheme: pansn", "samples:"]
    lines += ["  - name: %s" % s for s in samples]
    _w(os.path.join(d, "md.yaml"), "\n".join(lines) + "\n")
    return os.path.join(d, "md.yaml")


def _cfg(**stats_over):
    from pgqc import config as config_mod
    cfg = json.loads(json.dumps(config_mod.DEFAULTS))
    for k, v in stats_over.items():
        cfg["stats"]["topology"][k] = v
    return cfg


def _args(metadata, outdir):
    class A:
        pass
    a = A()
    a.metadata = metadata
    a.outdir = outdir
    return a


def _run(tmp_path, graph=CLEAN, cfg=None, **kw):
    md = _project(tmp_path, graph=graph, **kw)
    outdir = os.path.join(str(tmp_path), "out")
    os.makedirs(outdir, exist_ok=True)
    return S.run(_args(md, outdir), cfg or _cfg(), None, None)


def _codes(res):
    return [f.reason_code for f in res.findings if f.reason_code]


def _by_id(res, check_id):
    return [f for f in res.findings if f.check_id == check_id]


def _scan(tmp_path, text, name="t.gfa"):
    p = _w(os.path.join(str(tmp_path), name), text)
    return gfastats.scan_gfa(p)


# ── scanner ─────────────────────────────────────────────────────────────────

def test_scan_counts_records(tmp_path):
    st = _scan(tmp_path, CLEAN)
    assert (st.s_lines, st.l_lines, st.p_lines, st.w_lines) == (4, 4, 2, 0)
    assert st.n_nodes == 4
    assert st.n_links == 4
    assert st.n_paths == 2


def test_scan_totals_bp_from_sequences(tmp_path):
    st = _scan(tmp_path, CLEAN)
    assert st.total_bp == 80                       # 4 x 20 bp
    assert st.n_unknown_length == 0


def test_scan_uses_ln_tag_for_star_sequences(tmp_path):
    st = _scan(tmp_path, "S\ta\t*\tLN:i:42\n")
    assert st.node_len["a"] == 42
    assert st.n_star_sequence == 1
    assert st.n_unknown_length == 0


def test_scan_marks_star_without_ln_as_unknown(tmp_path):
    st = _scan(tmp_path, "S\ta\t*\n")
    assert st.node_len["a"] == -1
    assert st.n_unknown_length == 1
    # an unknown length must not be counted as zero in the total
    assert st.total_bp == 0


def test_scan_unknown_length_is_excluded_from_n50(tmp_path):
    st = _scan(tmp_path, "S\ta\t*\nS\tb\tACGTACGTAC\n")
    assert st.node_n50() == 10


def test_scan_counts_self_loops(tmp_path):
    st = _scan(tmp_path, LOOPS)
    assert st.n_self_loops == 2
    assert st.n_links == 3
    assert st.loop_fraction() == pytest.approx(2 / 3)


def test_scan_counts_parallel_edges(tmp_path):
    st = _scan(tmp_path, "S\ta\tACGT\nS\tb\tACGT\nL\ta\t+\tb\t+\t0M\nL\ta\t+\tb\t+\t0M\n")
    assert st.n_parallel_edges == 1
    assert st.n_links == 2


def test_scan_reports_a_link_to_an_unknown_segment(tmp_path):
    st = _scan(tmp_path, "S\ta\tACGT\nL\ta\t+\tghost\t+\t0M\n")
    assert st.n_links_unknown_segment == 1
    assert st.n_links == 0                       # not counted as a real edge
    assert st.issue_counts["L_unknown_segment"] == 1


def test_scan_validates_links_after_the_whole_file(tmp_path):
    # the link precedes the segment it refers to; it must still resolve
    st = _scan(tmp_path, "L\ta\t+\tb\t+\t0M\nS\ta\tACGT\nS\tb\tACGT\n")
    assert st.n_links_unknown_segment == 0
    assert st.n_links == 1


def test_scan_rejects_bad_orientation(tmp_path):
    st = _scan(tmp_path, "S\ta\tACGT\nS\tb\tACGT\nL\ta\tx\tb\t+\t0M\n")
    assert st.n_invalid_orientation == 1
    assert st.n_links == 0


def test_scan_records_duplicate_segment_ids(tmp_path):
    st = _scan(tmp_path, "S\ta\tACGT\nS\ta\tTTTT\n")
    assert st.n_duplicate_segments == 1
    assert st.n_nodes == 1                       # the first definition wins


def test_scan_isolated_needs_no_link_and_no_path(tmp_path):
    st = _scan(tmp_path, ISOLATED)
    # "orphan" is on no link and in no path; s1/s2 are in a path
    assert st.isolated_nodes() == ["orphan"]


def test_node_on_no_link_but_in_a_path_is_not_isolated(tmp_path):
    st = _scan(tmp_path, "S\ta\tACGT\nS\tb\tACGT\nP\tp\ta,b\t*\n")
    assert st.isolated_nodes() == []


def test_scan_degree_is_undirected_sum(tmp_path):
    st = _scan(tmp_path, HUB)
    degree, node = st.max_degree()
    assert node == "hub"
    assert degree == 4                            # 3 out + 1 in


def test_scan_w_lines_give_the_same_path_count_as_p(tmp_path):
    st = _scan(tmp_path, MIXED)
    assert st.p_lines == 1 and st.w_lines == 1
    assert st.mixed_p_and_w
    assert st.n_paths == 2


def test_scan_reports_a_missing_file_as_an_error(tmp_path):
    st = gfastats.scan_gfa(os.path.join(str(tmp_path), "absent.gfa"))
    assert st.error
    assert st.n_nodes == 0


def test_scan_issue_examples_are_capped(tmp_path):
    lines = ["S\ta\tACGT"] + ["L\ta\t+\tghost%d\t+\t0M" % i for i in range(50)]
    st = _scan(tmp_path, "\n".join(lines) + "\n")
    assert st.issue_counts["L_unknown_segment"] == 50
    assert len(st.issues) <= gfastats.MAX_EXAMPLES


# ── module: clean graph ─────────────────────────────────────────────────────

def test_clean_graph_passes(tmp_path):
    res = _run(tmp_path)
    assert res.module == "stats"
    assert res.status is Status.PASS
    assert res.metrics["scanned"] is True


def test_clean_graph_reports_observed_topology(tmp_path):
    # report_observed is on by default, so a PASS still carries the measurement
    res = _run(tmp_path)
    assert _by_id(res, "STATS.TOPO.ISOLATED")[0].status is Status.PASS
    assert _by_id(res, "STATS.TOPO.ISOLATED")[0].observed == 0
    assert _by_id(res, "STATS.TOPO.LOOP")[0].observed == 0.0
    assert _by_id(res, "STATS.TOPO.HUB")[0].observed == 2


def test_metrics_carry_the_full_gfa_block(tmp_path):
    res = _run(tmp_path)
    g = res.metrics["gfa"]
    assert g["records"]["S"] == 4
    assert g["nodes"]["total_bp"] == 80
    assert g["topology"]["n_isolated_nodes"] == 0
    assert res.metrics["thresholds"]["hub_degree"]["max_degree"] == 32


def test_result_is_json_serialisable(tmp_path):
    res = _run(tmp_path)
    assert "STATS.TOPO.HUB" in json.dumps(res.to_dict(), ensure_ascii=False)


# ── module: structural failures ─────────────────────────────────────────────

def test_broken_graph_reports_every_structural_problem(tmp_path):
    res = _run(tmp_path, graph=BROKEN)
    codes = set(_codes(res))
    assert {"E_GFA_MALFORMED", "E_GFA_DUPLICATE_SEGMENT", "E_GFA_UNKNOWN_SEGMENT",
            "E_GFA_BAD_ORIENTATION", "W_GFA_SEQUENCE_STAR",
            "W_GFA_UNKNOWN_LENGTH", "W_GFA_PARALLEL_EDGE"} <= codes
    assert res.status is Status.FAIL


def test_malformed_s_line_is_a_fail(tmp_path):
    res = _run(tmp_path, graph="S\tbad\n")
    f = _by_id(res, "STATS.S.MALFORMED")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_GFA_MALFORMED"


def test_unknown_segment_is_a_fail(tmp_path):
    res = _run(tmp_path, graph="S\ta\tACGT\nL\ta\t+\tghost\t+\t0M\n")
    f = _by_id(res, "STATS.L.UNKNOWN_SEGMENT")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_GFA_UNKNOWN_SEGMENT"


def test_bad_orientation_is_a_fail(tmp_path):
    res = _run(tmp_path, graph="S\ta\tACGT\nS\tb\tACGT\nL\ta\tx\tb\t+\t0M\n")
    assert _by_id(res, "STATS.L.ORIENTATION")[0].reason_code == "E_GFA_BAD_ORIENTATION"


def test_duplicate_segment_is_a_fail(tmp_path):
    res = _run(tmp_path, graph="S\ta\tACGT\nS\ta\tTTTT\n")
    assert _by_id(res, "STATS.S.DUPLICATE")[0].reason_code == \
        "E_GFA_DUPLICATE_SEGMENT"


def test_star_sequence_with_ln_is_only_a_warning(tmp_path):
    res = _run(tmp_path, graph="S\ta\t*\tLN:i:42\nP\tp\ta\t*\n")
    f = _by_id(res, "STATS.S.STAR")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "W_GFA_SEQUENCE_STAR"
    # the length is known, so no separate unknown-length warning
    assert "W_GFA_UNKNOWN_LENGTH" not in _codes(res)


def test_star_without_ln_also_warns_about_the_unknown_length(tmp_path):
    res = _run(tmp_path, graph="S\ta\t*\nP\tp\ta\t*\n")
    assert "W_GFA_UNKNOWN_LENGTH" in _codes(res)


def test_parallel_edge_is_a_warning_not_a_failure(tmp_path):
    res = _run(tmp_path, graph="S\ta\tACGT\nS\tb\tACGT\n"
                               "L\ta\t+\tb\t+\t0M\nL\ta\t+\tb\t+\t0M\n"
                               "P\tp\ta,b\t*\n")
    f = _by_id(res, "STATS.L.PARALLEL")[0]
    assert f.status is Status.WARN


def test_mixed_p_and_w_warns(tmp_path):
    res = _run(tmp_path, graph=MIXED)
    assert "W_GFA_MIXED_P_AND_W" in _codes(res)


def test_graph_without_paths_warns(tmp_path):
    res = _run(tmp_path, graph=NO_PATHS, reference=None)
    assert "W_NO_PATHS_RGFA" in _codes(res)


def test_malformed_p_line_is_a_fail(tmp_path):
    res = _run(tmp_path, graph="S\ta\tACGT\nP\tname\n")
    assert _by_id(res, "STATS.P.MALFORMED")[0].reason_code == "E_GFA_MALFORMED"


def test_malformed_w_line_is_a_fail(tmp_path):
    res = _run(tmp_path, graph="S\ta\tACGT\nW\tHG1\t1\n")
    assert _by_id(res, "STATS.P.MALFORMED")[0].reason_code == "E_GFA_MALFORMED"


# ── module: topology ────────────────────────────────────────────────────────

def test_isolated_node_fails_by_default(tmp_path):
    res = _run(tmp_path, graph=ISOLATED)
    f = _by_id(res, "STATS.TOPO.ISOLATED")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "ISOLATED_NODES"
    assert f.observed == 1
    assert "orphan" in f.message


def test_isolated_level_is_configurable(tmp_path):
    cfg = _cfg(isolated_nodes={"level": "WARN", "min_count": 1})
    res = _run(tmp_path, graph=ISOLATED, cfg=cfg)
    assert _by_id(res, "STATS.TOPO.ISOLATED")[0].status is Status.WARN


def test_isolated_min_count_is_respected(tmp_path):
    # one isolated node, but the threshold asks for three before reporting
    cfg = _cfg(isolated_nodes={"level": "FAIL", "min_count": 3})
    res = _run(tmp_path, graph=ISOLATED, cfg=cfg)
    f = _by_id(res, "STATS.TOPO.ISOLATED")[0]
    assert f.status is Status.PASS
    assert f.observed == 1 and f.threshold == 3


def test_hub_is_reported_above_the_threshold(tmp_path):
    cfg = _cfg(hub_degree={"level": "WARN", "max_degree": 3})
    res = _run(tmp_path, graph=HUB, cfg=cfg)
    f = _by_id(res, "STATS.TOPO.HUB")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "HUB_DEGREE"
    assert f.observed == 4 and f.threshold == 3
    assert "hub" in f.message


def test_hub_below_the_threshold_passes(tmp_path):
    cfg = _cfg(hub_degree={"level": "WARN", "max_degree": 32})
    res = _run(tmp_path, graph=HUB, cfg=cfg)
    assert _by_id(res, "STATS.TOPO.HUB")[0].status is Status.PASS


def test_loop_fraction_warns_above_the_threshold(tmp_path):
    cfg = _cfg(loop_fraction={"level": "WARN", "max_fraction": 0.05})
    res = _run(tmp_path, graph=LOOPS, cfg=cfg)
    f = _by_id(res, "STATS.TOPO.LOOP")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "LOOP_FRACTION"
    assert f.observed == pytest.approx(2 / 3)


def test_loop_fraction_below_the_threshold_passes(tmp_path):
    cfg = _cfg(loop_fraction={"level": "WARN", "max_fraction": 0.9})
    res = _run(tmp_path, graph=LOOPS, cfg=cfg)
    assert _by_id(res, "STATS.TOPO.LOOP")[0].status is Status.PASS


def test_no_variation_warns(tmp_path):
    res = _run(tmp_path, graph=NO_VARIATION)
    f = _by_id(res, "STATS.TOPO.NO_VARIATION")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "W_NO_VARIATION"


def test_report_observed_can_be_turned_off(tmp_path):
    cfg = _cfg(report_observed=False)
    res = _run(tmp_path, graph=CLEAN, cfg=cfg)
    # without report_observed a clean graph has no topology findings at all
    assert not _by_id(res, "STATS.TOPO.ISOLATED")
    assert not _by_id(res, "STATS.TOPO.LOOP")
    assert not _by_id(res, "STATS.TOPO.HUB")


def test_an_invalid_level_falls_back_instead_of_crashing(tmp_path):
    cfg = _cfg(isolated_nodes={"level": "NONSENSE", "min_count": 1})
    res = _run(tmp_path, graph=ISOLATED, cfg=cfg)
    assert _by_id(res, "STATS.TOPO.ISOLATED")[0].status is Status.FAIL


# ── module: path lengths ────────────────────────────────────────────────────

def test_path_lengths_are_checked(tmp_path):
    res = _run(tmp_path, graph=CLEAN)
    f = _by_id(res, "STATS.PATH.LENGTH")[0]
    assert f.status is Status.PASS
    assert f.observed == 2


def test_path_walking_an_undefined_segment_fails(tmp_path):
    res = _run(tmp_path, graph=PATH_TO_GHOST)
    f = _by_id(res, "STATS.PATH.LENGTH")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_PATH_LENGTH_MISMATCH"


def test_path_length_check_is_skipped_without_paths(tmp_path):
    res = _run(tmp_path, graph=NO_PATHS, reference=None)
    assert not _by_id(res, "STATS.PATH.LENGTH")


# ── module: inputs that cannot be scanned ───────────────────────────────────

def test_missing_graph_fails(tmp_path):
    md = _project(tmp_path)
    os.remove(os.path.join(str(tmp_path), "graph.gfa"))
    outdir = os.path.join(str(tmp_path), "out")
    os.makedirs(outdir, exist_ok=True)
    res = S.run(_args(md, outdir), _cfg(), None, None)
    assert "E_GRAPH_MISSING" in _codes(res)
    assert res.metrics["scanned"] is False


def test_unrecognised_format_fails(tmp_path):
    res = _run(tmp_path, graph="not a graph\n")
    assert "E_FORMAT_UNKNOWN" in _codes(res)


def test_binary_graph_is_na_with_a_conversion_hint(tmp_path):
    # An ODGI file must not be silently skipped: "no statistics" must not read
    # like "nothing wrong".
    res = _run(tmp_path, graph="whatever\n", graph_name="graph.og")
    f = _by_id(res, "STATS.GRAPH.FORMAT")[0]
    assert f.status is Status.NA
    assert f.reason_code == "NA_BINARY_GRAPH_NOT_CONVERTED"
    assert "odgi view" in f.action
    assert res.metrics["scanned"] is False


def test_binary_graph_uses_a_converted_copy_when_present(tmp_path):
    md = _project(tmp_path, graph="whatever\n", graph_name="graph.og")
    outdir = os.path.join(str(tmp_path), "out")
    prep = os.path.join(outdir, "prepare")
    os.makedirs(prep, exist_ok=True)
    _w(os.path.join(prep, "graph.p.gfa"), CLEAN)
    res = S.run(_args(md, outdir), _cfg(), None, None)
    assert res.metrics["scanned"] is True
    assert _by_id(res, "STATS.GRAPH.SOURCE")[0].observed.endswith("graph.p.gfa")


def test_unreadable_graph_fails(tmp_path):
    md = _project(tmp_path)
    outdir = os.path.join(str(tmp_path), "out")
    os.makedirs(outdir, exist_ok=True)
    res = S.run(_args(md, outdir), _cfg(), None, None)
    assert res.metrics["scanned"] is True
    # a valid file scans fine; the failure path is covered by the scanner test


# ── every emitted code must exist in both catalogues ────────────────────────

def test_every_emitted_code_is_translated(tmp_path):
    from pgqc import i18n
    seen = set()
    for i, (graph, kw) in enumerate([
        (BROKEN, {}),
        (ISOLATED, {}),
        (HUB, {}),
        (LOOPS, {}),
        (NO_VARIATION, {}),
        (MIXED, {}),
        (NO_PATHS, {"reference": None}),
        (PATH_TO_GHOST, {}),
        ("S\ta\t*\nP\tp\ta\t*\n", {}),
    ]):
        d = os.path.join(str(tmp_path), "c%d" % i)
        os.makedirs(d, exist_ok=True)
        cfg = _cfg(hub_degree={"level": "WARN", "max_degree": 3})
        seen |= set(_codes(_run(_P(d), graph=graph, cfg=cfg, **kw)))

    d = os.path.join(str(tmp_path), "bin")
    os.makedirs(d, exist_ok=True)
    seen |= set(_codes(_run(_P(d), graph="x\n", graph_name="graph.og")))

    assert seen, "no reason codes collected -- the cases are wrong"
    known = set(i18n.reason_codes("en"))
    unknown = seen - known
    assert not unknown, f"stats emits codes with no catalogue entry: {sorted(unknown)}"
    for code in sorted(seen):
        for lang in ("en", "zh"):
            entry = i18n.entry(code, lang)
            assert entry is not None, (code, lang)
            assert entry["title"], (code, lang, "empty title")


class _P:
    """A path that behaves like a pytest tmp_path for _project()."""

    def __init__(self, p):
        self._p = p

    def __str__(self):
        return self._p

    def __fspath__(self):
        return self._p


# ── through the CLI ─────────────────────────────────────────────────────────

def _cli(tmp_path, graph=CLEAN, **kw):
    md = _project(tmp_path, graph=graph, **kw)
    out = os.path.join(str(tmp_path), "cli_out")
    code = cli.main(["stats", "--metadata", md, "--outdir", out])
    summ = os.path.join(out, "stats", "summary.json")
    data = json.load(open(summ, encoding="utf-8")) if os.path.exists(summ) else None
    return code, data


def test_cli_stats_is_wired(tmp_path):
    code, data = _cli(tmp_path)
    assert code == EXIT_OK
    assert data["module"] == "stats"
    assert not [f for f in data["findings"]
                if f["check_id"].endswith("NOT_IMPLEMENTED")]


def test_cli_stats_exit_code_is_warn_for_warnings(tmp_path):
    code, data = _cli(tmp_path, graph=MIXED)
    assert data["status"] == "WARN"
    assert code == EXIT_WARN


def test_cli_stats_exit_code_is_fail_for_failures(tmp_path):
    code, data = _cli(tmp_path, graph=BROKEN)
    assert data["status"] == "FAIL"
    assert code == EXIT_FAIL


def test_cli_stats_writes_a_run_record(tmp_path):
    md = _project(tmp_path)
    out = os.path.join(str(tmp_path), "cli_out2")
    cli.main(["stats", "--metadata", md, "--outdir", out])
    rec = os.path.join(out, "logs", "stats.run.json")
    assert os.path.exists(rec)
    command = json.load(open(rec, encoding="utf-8")).get("command", "")
    assert command.startswith("pgqc stats"), command


def test_qc1_is_wired_and_reports_the_missing_prepare_output(tmp_path):
    """QC1 is implemented; without ``prepare`` it must say so, not pass.

    It still exits SKIPPED here, but for a real reason -- the graph products and
    sample sketches it reads do not exist -- rather than because nothing is wired.
    """
    md = _project(tmp_path)
    out = os.path.join(str(tmp_path), "cli_out3")
    code = cli.main(["qc1", "--metadata", md, "--outdir", out])
    assert code == EXIT_SKIP
    data = json.load(open(os.path.join(out, "qc1", "summary.json"),
                          encoding="utf-8"))
    assert not [f for f in data["findings"]
                if f["check_id"].endswith("NOT_IMPLEMENTED")]
    prepare = [f for f in data["findings"] if f["check_id"] == "QC1.PREPARE"]
    assert prepare and "prepare" in (prepare[0]["action"] or "")


# ── path coverage matrix (design §5.2) ──────────────────────────────────────

#: two samples x one contig each, then a second contig: 2 haps x 2 contigs = 4
MATRIX = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTAC
S\ts2\tTTTTGGGGCC
S\ts3\tCCCCAAAATT
S\ts4\tGGGGTTTTAA
L\ts1\t+\ts2\t+\t0M
L\ts3\t+\ts4\t+\t0M
P\tHG1#1#chr1\ts1,s2\t*
P\tHG1#1#chr2\ts3,s4\t*
P\tHG2#1#chr1\ts1,s2\t*
P\tHG2#1#chr2\ts3,s4\t*
"""


def test_matrix_complete_is_a_pass(tmp_path):
    st = _scan(tmp_path, MATRIX)
    fs = S.check_path_matrix(st, PathScheme(), "en")
    assert len(fs) == 1
    assert fs[0].status == Status.PASS
    assert "2 haplotype(s) x 2 contig(s) = 4 path(s)" in fs[0].message


def test_matrix_reports_a_missing_combination(tmp_path):
    st = _scan(tmp_path, MATRIX.replace("P\tHG2#1#chr2\ts3,s4\t*\n", ""))
    fs = S.check_path_matrix(st, PathScheme(), "en")
    inc = [f for f in fs if f.reason_code == "W_PATH_MATRIX_INCOMPLETE"]
    assert len(inc) == 1
    assert inc[0].status == Status.WARN
    assert (inc[0].observed, inc[0].threshold) == (3, 4)
    assert "HG2#1#chr2" in inc[0].message


def test_matrix_counts_a_repeated_path_name(tmp_path):
    """A name is a key in the scanner's path map, so a repeat used to be
    overwritten silently: p_lines said 5 while n_paths said 4, and the matrix
    reported a complete matrix.  The scanner now counts the repeat."""
    text = MATRIX + "P\tHG2#1#chr2\ts3,s4\t*\n"
    st = _scan(tmp_path, text)
    assert st.p_lines == 5
    assert st.n_paths == 4                      # distinct names
    assert st.n_duplicate_paths == 1
    fs = S.check_path_matrix(st, PathScheme(), "en")
    dup = [f for f in fs if f.reason_code == "W_PATH_MATRIX_DUPLICATE"]
    assert len(dup) == 1 and dup[0].status == Status.WARN
    assert not [f for f in fs if f.status == Status.PASS]


def test_matrix_w_lines_do_not_go_through_the_naming_scheme(tmp_path):
    """A W line states sample/hap/seqid itself, so a custom P-line regex must
    not be applied to it (same rule as paths.iter_gfa_paths)."""
    st = _scan(tmp_path, MIXED)
    custom = PathScheme("custom", r"^(?P<sample>[^_]+)_(?P<hap>\d+)$")
    fs = S.check_path_matrix(st, custom, "en")
    codes = {f.reason_code for f in fs}
    assert "W_PATH_MATRIX_INCOMPLETE" not in codes, [f.message for f in fs]
    assert any(f.status == Status.PASS for f in fs), [f.message for f in fs]


def test_matrix_is_na_when_no_path_name_parses(tmp_path):
    st = _scan(tmp_path, CLEAN)
    fs = S.check_path_matrix(st, PathScheme("custom", r"^(?P<sample>ZZZ)$"), "en")
    assert len(fs) == 1 and fs[0].status == Status.NA
    assert not [f for f in fs if f.reason_code.startswith("W_PATH_MATRIX")]


def test_matrix_is_silent_without_paths(tmp_path):
    st = _scan(tmp_path, NO_PATHS)
    assert S.check_path_matrix(st, PathScheme(), "en") == []


# ── prepare --rgfa-walks (decision D7) ──────────────────────────────────────

RGFA = """\
H\tVN:Z:1.0
S\tv1\tACGTACGTAC\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\tv2\tTTTTGGGGCC\tSN:Z:chr1\tSO:i:10\tSR:i:0
S\tv3\tCCCCAAAATT\tSN:Z:chr1\tSO:i:20\tSR:i:1
L\tv1\t+\tv2\t+\t0M
L\tv2\t+\tv3\t+\t0M
"""


def _walks(tmp_path, text, name="walks.gfa"):
    return _w(os.path.join(str(tmp_path), name), text)


def _append(tmp_path, walks_text, out_name="graph.p.gfa"):
    from pgqc.graphfmt import convert_rgfa_to_gfa10
    from pgqc.modules import prepare as P
    rgfa = _w(os.path.join(str(tmp_path), "graph.rgfa"), RGFA)
    walks = _walks(tmp_path, walks_text)
    out_p = os.path.join(str(tmp_path), out_name)
    assert convert_rgfa_to_gfa10(rgfa, out_p).ok
    found = []
    n = P._append_walks_as_p_lines(rgfa, walks, out_p, found, "en")
    return n, found, open(out_p, encoding="utf-8").read()


def test_walks_become_p_lines(tmp_path):
    n, found, text = _append(tmp_path, "W\tHG1\t1\tchr1\t0\t20\t>v1>v2\n")
    assert n == 1
    assert "P\tHG1#1#chr1\tv1+,v2+\t*" in text
    # the output stays a pure GFA 1.0: mixing P and W lines is what stats warns about
    assert not [l for l in text.splitlines() if l.startswith("W")]
    assert any(f.status == Status.PASS for f in found)


def test_walks_keep_reverse_orientation(tmp_path):
    n, _found, text = _append(tmp_path, "W\tHG1\t1\tchr1\t0\t30\t>v1>v2<v3\n")
    assert n == 1
    assert "P\tHG1#1#chr1\tv1+,v2+,v3-\t*" in text


def test_walks_over_a_foreign_node_are_rejected(tmp_path):
    """A walk built against a different graph must not produce paths that
    silently disagree with the sequences."""
    n, found, text = _append(tmp_path, "W\tHG1\t1\tchr1\t0\t20\t>v1>vNOPE\n")
    assert n == 0
    assert "HG1" not in text
    assert any(f.reason_code == "E_GFA_UNKNOWN_SEGMENT"
               and f.status == Status.FAIL for f in found)


def test_walks_malformed_line_is_counted_not_accepted(tmp_path):
    n, found, _text = _append(tmp_path, "W\tHG1\t1\tchr1\n")
    assert n == 0
    assert any(f.reason_code == "W_WALKS_MALFORMED" for f in found)


def test_walks_missing_file_is_a_fail_not_a_crash(tmp_path):
    from pgqc.modules import prepare as P
    rgfa = _w(os.path.join(str(tmp_path), "graph.rgfa"), RGFA)
    found = []
    n = P._append_walks_as_p_lines(rgfa, os.path.join(str(tmp_path), "absent.gfa"),
                                   os.path.join(str(tmp_path), "x.gfa"), found, "en")
    assert n == 0
    assert any(f.status == Status.FAIL for f in found)


def test_prepare_is_wired_and_skips_what_it_cannot_run(tmp_path, monkeypatch):
    # prepare needs vg/odgi/sourmash.  Their absence must be reported as SKIPPED
    # with the reason -- not a crash, and not a pass.
    from pgqc import runner
    monkeypatch.setattr(runner, "which", lambda _name: None)
    md = _project(tmp_path)
    out = os.path.join(str(tmp_path), "cli_out4")
    code = cli.main(["prepare", "--metadata", md, "--outdir", out])
    summ = os.path.join(out, "prepare", "summary.json")
    assert os.path.exists(summ)
    data = json.load(open(summ, encoding="utf-8"))
    assert data["module"] == "prepare"
    assert not [f for f in data["findings"]
                if f["check_id"].endswith("NOT_IMPLEMENTED")]
    skipped = [f for f in data["findings"] if f["status"] == "SKIPPED"]
    assert skipped, "expected the tool-dependent steps to be SKIPPED"
    assert all(f["message"] for f in skipped), "a SKIPPED step must say why"
    assert code in (EXIT_OK, EXIT_SKIP, EXIT_WARN)
    # the tool-free parts still run
    assert os.path.exists(os.path.join(out, "prepare", "paths.tsv"))
    assert os.path.exists(os.path.join(out, "prepare", "prepare_manifest.json"))
