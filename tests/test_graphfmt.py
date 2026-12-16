"""Tests for graph format detection and rGFA backbone reconstruction.

The rGFA tests use the worked example from the gfatools rGFA specification and
the minigraph paper, so the tag semantics are checked against the published
definition rather than against this implementation's assumptions.
"""

import gzip

import pytest

from pgqc.graphfmt import (GFA10, GFA11, RGFA, UNKNOWN, convert_rgfa_to_gfa10,
                           detect, reconstruct_backbone, write_p_lines)

# The example rGFA from gfatools doc/rGFA.md / minigraph Fig. 1a.
# Reference backbone: v1 -> v2 -> v3 -> v4 (chr1, rank 0, contiguous offsets).
# Non-reference: v5, v6 (foo, rank 1), v7 (bar, rank 2).
EXAMPLE_RGFA = """\
H\tVN:Z:1.0
S\tv1\tCTGAA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\tv2\tACG\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\tv3\tTGGC\tSN:Z:chr1\tSO:i:8\tSR:i:0
S\tv4\tTGTGA\tSN:Z:chr1\tSO:i:12\tSR:i:0
S\tv5\tTTTC\tSN:Z:foo\tSO:i:8\tSR:i:1
S\tv6\tCTGA\tSN:Z:foo\tSO:i:12\tSR:i:1
S\tv7\tGTTAC\tSN:Z:bar\tSO:i:5\tSR:i:2
L\tv1\t+\tv2\t+\t0M\tSR:i:0
L\tv2\t+\tv3\t+\t0M\tSR:i:0
L\tv3\t+\tv4\t+\t0M\tSR:i:0
L\tv2\t+\tv5\t+\t0M\tSR:i:1
L\tv5\t+\tv6\t+\t0M\tSR:i:1
L\tv6\t+\tv4\t+\t0M\tSR:i:1
L\tv1\t+\tv7\t-\t0M\tSR:i:2
L\tv7\t-\tv6\t+\t0M\tSR:i:2
"""


@pytest.fixture
def rgfa(tmp_path):
    p = tmp_path / "example.rgfa"
    p.write_text(EXAMPLE_RGFA, encoding="utf-8")
    return str(p)


# ── detection ───────────────────────────────────────────────────────────────

def test_detects_w_line_gfa(tmp_path):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.1\nS\ts1\tACGT\nW\tsample\t1\tchr1\t0\t4\t>s1\n",
                 encoding="utf-8")
    info = detect(str(p))
    assert info.format == GFA11
    assert info.w_lines == 1
    assert info.has_paths


def test_detects_p_line_gfa(tmp_path):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\nL\ts1\t+\ts1\t+\t0M\n"
                 "P\tp1\ts1+\t*\n", encoding="utf-8")
    info = detect(str(p))
    assert info.format == GFA10
    assert info.p_lines == 1


def test_detects_rgfa_by_tags_not_by_extension(tmp_path, rgfa):
    info = detect(rgfa)
    assert info.format == RGFA
    assert not info.has_paths
    assert info.rgfa_tags == {"SN": True, "SO": True, "SR": True}


def test_sl_only_without_rgfa_tags_is_unknown(tmp_path):
    p = tmp_path / "g.gfa"
    p.write_text("S\ts1\tACGT\nL\ts1\t+\ts1\t+\t0M\n", encoding="utf-8")
    info = detect(str(p))
    assert info.format == UNKNOWN
    assert "not rGFA" in info.error


def test_binary_formats_decide_on_extension(tmp_path):
    p = tmp_path / "graph.gbz"
    p.write_bytes(b"\x00\x01\x02")
    assert detect(str(p)).format == "gbz"
    p2 = tmp_path / "graph.og"
    p2.write_bytes(b"\x00\x01\x02")
    assert detect(str(p2)).format == "odgi"


def test_detects_gzipped_gfa(tmp_path):
    p = tmp_path / "g.gfa.gz"
    with gzip.open(p, "wt", encoding="utf-8") as fh:
        fh.write("H\tVN:Z:1.1\nS\ts1\tACGT\nW\ts\t1\tchr1\t0\t4\t>s1\n")
    assert detect(str(p)).format == GFA11


def test_missing_file_reports_an_error(tmp_path):
    info = detect(str(tmp_path / "absent.gfa"))
    assert info.format == UNKNOWN
    assert info.error


def test_empty_file_is_unknown(tmp_path):
    p = tmp_path / "empty.gfa"
    p.write_text("", encoding="utf-8")
    info = detect(str(p))
    assert info.format == UNKNOWN
    assert "no S or L lines" in info.error


def test_unexpected_extension_is_unknown(tmp_path):
    p = tmp_path / "graph.txt"
    p.write_text("S\ts1\tACGT\n", encoding="utf-8")
    assert detect(str(p)).format == UNKNOWN


# ── rGFA backbone ───────────────────────────────────────────────────────────

def test_reconstructs_rank0_backbone(rgfa):
    bb = reconstruct_backbone(rgfa)
    assert bb.ok
    assert bb.paths == {"chr1": ["v1", "v2", "v3", "v4"]}
    assert bb.lengths == {"chr1": 5 + 3 + 4 + 5}
    assert bb.n_segments == 4                      # rank 0 only
    assert bb.breaks == []


def test_rank_gt0_segments_are_not_in_the_backbone(rgfa):
    bb = reconstruct_backbone(rgfa)
    flat = [s for segs in bb.paths.values() for s in segs]
    assert "v5" not in flat and "v6" not in flat and "v7" not in flat


def test_offset_gap_is_a_break(tmp_path):
    # v2 ends at 5+3=8 but v3 starts at 9: one base missing.
    text = EXAMPLE_RGFA.replace("S\tv3\tTGGC\tSN:Z:chr1\tSO:i:8",
                                "S\tv3\tTGGC\tSN:Z:chr1\tSO:i:9")
    p = tmp_path / "gap.rgfa"
    p.write_text(text, encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert not bb.ok
    assert bb.paths == {}                            # no partial backbone
    assert any(b["problem"] == "offset not contiguous" for b in bb.breaks)


def test_missing_link_is_a_break(tmp_path):
    lines = [l for l in EXAMPLE_RGFA.splitlines()
             if not l.startswith("L\tv2\t+\tv3")]
    p = tmp_path / "nolink.rgfa"
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert not bb.ok
    assert any(b["problem"] == "no link between consecutive segments"
               for b in bb.breaks)


def test_link_check_can_be_disabled(tmp_path):
    lines = [l for l in EXAMPLE_RGFA.splitlines()
             if not l.startswith("L\tv2\t+\tv3")]
    p = tmp_path / "nolink.rgfa"
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert reconstruct_backbone(str(p), require_links=False).ok


#: What minigraph actually writes: the three tags are on SEGMENTS only, so the
#: L lines carry no SR tag.  gfatools doc/rGFA.md: "rGFA ... requires three
#: additional tags on each segment".
MINIGRAPH_STYLE = """\
H\tVN:Z:1.0
S\tv1\tCTGAA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\tv2\tACG\tSN:Z:chr1\tSO:i:5\tSR:i:0
S\tv3\tTGGC\tSN:Z:chr1\tSO:i:8\tSR:i:0
S\tv5\tTTTC\tSN:Z:foo\tSO:i:8\tSR:i:1
L\tv1\t+\tv2\t+\t0M
L\tv2\t+\tv3\t+\t0M
L\tv2\t+\tv5\t+\t0M
"""


def test_untagged_links_are_used(tmp_path):
    """Regression: filtering links by an SR tag they do not carry dropped every
    link, so no real minigraph rGFA could ever reconstruct its backbone."""
    p = tmp_path / "minigraph.rgfa"
    p.write_text(MINIGRAPH_STYLE, encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert bb.ok, bb.breaks
    assert bb.paths == {"chr1": ["v1", "v2", "v3"]}
    assert bb.lengths == {"chr1": 5 + 3 + 4}
    assert bb.breaks == []


def test_untagged_links_still_detect_a_real_gap(tmp_path):
    """Keeping untagged links must not weaken the link check itself."""
    text = MINIGRAPH_STYLE.replace("L\tv2\t+\tv3\t+\t0M\n", "")
    p = tmp_path / "gap.rgfa"
    p.write_text(text, encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert not bb.ok
    assert any(b["problem"] == "no link between consecutive segments"
               for b in bb.breaks)


def test_untagged_link_to_a_non_reference_segment_is_ignored(tmp_path):
    """v2->v5 joins a rank-1 segment; it must not become a backbone break."""
    p = tmp_path / "side.rgfa"
    p.write_text(MINIGRAPH_STYLE, encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert bb.ok, bb.breaks
    assert "v5" not in [s for segs in bb.paths.values() for s in segs]


def test_tagged_links_keep_the_stricter_rank_filter(tmp_path):
    """A file that does tag its links keeps rank filtering on them."""
    text = MINIGRAPH_STYLE.replace("L\tv2\t+\tv3\t+\t0M",
                                   "L\tv2\t+\tv3\t+\t0M\tSR:i:1")
    p = tmp_path / "tagged.rgfa"
    p.write_text(text, encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert not bb.ok
    assert any(b["problem"] == "no link between consecutive segments"
               for b in bb.breaks)


def test_reverse_complement_link_counts(tmp_path):
    # A backbone written on the reverse strand: "- -" edges, still a walk.
    text = """\
S\tv1\tCTGAA\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\tv2\tACG\tSN:Z:chr1\tSO:i:5\tSR:i:0
L\tv2\t-\tv1\t-\t0M\tSR:i:0
"""
    p = tmp_path / "rev.rgfa"
    p.write_text(text, encoding="utf-8")
    assert reconstruct_backbone(str(p)).ok


def test_no_rank0_segments_is_reported(rgfa):
    text = "\n".join(l for l in EXAMPLE_RGFA.splitlines()
                     if not l.startswith(("S", "L")) or "SR:i:0" not in l)
    import tempfile, os
    with tempfile.NamedTemporaryFile("w", suffix=".rgfa", delete=False,
                                     encoding="utf-8") as fh:
        fh.write(text + "\n")
        name = fh.name
    try:
        bb = reconstruct_backbone(name)
        assert not bb.ok
        assert "no rank-0 segments" in bb.reason
    finally:
        os.unlink(name)


def test_rank0_without_sn_tags_is_reported(tmp_path):
    p = tmp_path / "nosn.rgfa"
    p.write_text("S\tv1\tACGT\tSO:i:0\tSR:i:0\n", encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert not bb.ok
    assert bb.breaks


def test_two_stable_sequences_reconstruct_separately(tmp_path):
    text = EXAMPLE_RGFA + (
        "S\tw1\tAAAA\tSN:Z:chr2\tSO:i:0\tSR:i:0\n"
        "S\tw2\tCC\tSN:Z:chr2\tSO:i:4\tSR:i:0\n"
        "L\tw1\t+\tw2\t+\t0M\tSR:i:0\n"
    )
    p = tmp_path / "two.rgfa"
    p.write_text(text, encoding="utf-8")
    bb = reconstruct_backbone(str(p))
    assert bb.ok
    assert set(bb.paths) == {"chr1", "chr2"}
    assert bb.lengths["chr2"] == 6


def test_backbone_json_is_serialisable(rgfa):
    import json
    d = reconstruct_backbone(rgfa).to_dict()
    assert json.loads(json.dumps(d))["ok"] is True


# ── rGFA -> GFA 1.0 ─────────────────────────────────────────────────────────

def test_write_p_lines(rgfa, tmp_path):
    bb = reconstruct_backbone(rgfa)
    out = tmp_path / "p.gfa"
    with open(out, "w", encoding="utf-8") as fh:
        n = write_p_lines(fh, bb)
    assert n == 1
    assert out.read_text(encoding="utf-8").strip() == "P\tchr1\tv1+,v2+,v3+,v4+\t*"


def test_convert_appends_paths_and_keeps_records(rgfa, tmp_path):
    out = tmp_path / "converted.gfa"
    bb = convert_rgfa_to_gfa10(rgfa, str(out))
    assert bb.ok
    lines = out.read_text(encoding="utf-8").splitlines()
    assert sum(1 for l in lines if l.startswith("S\t")) == 7    # all segments kept
    assert sum(1 for l in lines if l.startswith("L\t")) == 8    # all links kept
    assert sum(1 for l in lines if l.startswith("H\t")) == 1    # header kept
    assert "P\tchr1\tv1+,v2+,v3+,v4+\t*" in lines
    # The result must now be detectable as a path-bearing GFA.
    assert detect(str(out)).format == GFA10


def test_convert_refuses_a_broken_backbone(tmp_path):
    text = EXAMPLE_RGFA.replace("SO:i:8", "SO:i:9")
    src = tmp_path / "broken.rgfa"
    src.write_text(text, encoding="utf-8")
    out = tmp_path / "out.gfa"
    bb = convert_rgfa_to_gfa10(str(src), str(out))
    assert not bb.ok
    assert not out.exists()                           # nothing half-written
