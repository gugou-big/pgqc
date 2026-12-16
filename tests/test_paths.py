"""Tests for path enumeration from GFA / GBZ."""

import pytest

from pgqc.naming import PathScheme
from pgqc.paths import (PathIndex, PathRecord, enumerate_paths,
                        iter_gfa_paths, reference_candidates)

GFA_P = """\
H\tVN:Z:1.0
S\ts1\tACGT
S\ts2\tTTGG
S\ts3\tCCAA
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts3\t+\t0M
P\tCHM13#0#chr10\ts1+,s2+,s3+\t*
P\tHG01106#1#chr10\ts1+,s2+\t*
P\tHG01106#2#chr10\ts1+,s3+\t*
P\tHG01106#1#chr11\ts1+,s2+,s3+\t*
"""

GFA_W = """\
H\tVN:Z:1.1
S\ts1\tACGT
S\ts2\tTTGG
W\tCHM13\t0\tchr10\t0\t8\t>s1>s2
W\tHG01106\t1\tchr10\t0\t8\t>s1>s2
W\tHG01106\t2\tchr10\t0\t8\t<s2<s1
"""


@pytest.fixture
def scheme():
    return PathScheme("pansn")


def test_p_lines_are_split_by_the_scheme(tmp_path, scheme):
    p = tmp_path / "g.gfa"
    p.write_text(GFA_P, encoding="utf-8")
    recs = list(iter_gfa_paths(str(p), scheme))
    assert len(recs) == 4
    assert recs[0].name == "CHM13#0#chr10"
    assert (recs[0].sample, recs[0].hap, recs[0].contig) == ("CHM13", "0", "chr10")
    assert recs[0].kind == "P"
    assert recs[0].walk_length == 3


def test_w_lines_take_their_fields_verbatim(tmp_path, scheme):
    """A W line states sample/hap/seqid explicitly; the name is not parsed.

    Running it through the naming scheme would let a PanSN regex misread a
    plain contig name as a haplotype.
    """
    p = tmp_path / "g.gfa"
    p.write_text(GFA_W, encoding="utf-8")
    recs = list(iter_gfa_paths(str(p), scheme))
    assert len(recs) == 3
    assert (recs[0].sample, recs[0].hap, recs[0].contig) == ("CHM13", "0", "chr10")
    assert recs[0].name == "CHM13#0#chr10"
    assert recs[0].walk_length == 2
    # A reverse walk still counts its steps.
    assert recs[2].walk_length == 2


def test_malformed_lines_are_skipped(tmp_path, scheme):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\nP\tonly-two-fields\nW\ts\t1\tchr\n",
                 encoding="utf-8")
    assert list(iter_gfa_paths(str(p), scheme)) == []


def test_index_queries(tmp_path, scheme):
    p = tmp_path / "g.gfa"
    p.write_text(GFA_P, encoding="utf-8")
    idx = enumerate_paths(str(p), "gfa1.0", scheme)
    assert idx.n_paths == 4
    assert idx.samples == ["CHM13", "HG01106"]
    assert idx.haplotypes("HG01106") == ["1", "2"]
    assert idx.haplotypes("CHM13") == ["0"]
    assert idx.contigs("HG01106", "1") == ["chr10", "chr11"]
    assert idx.contigs("HG01106") == ["chr10", "chr11"]
    assert idx.unparsed() == []
    assert idx.error == ""


def test_unparseable_names_are_collected(tmp_path):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\nP\tplainname\ts1+\t*\n",
                 encoding="utf-8")
    idx = enumerate_paths(str(p), "gfa1.0", PathScheme("pansn"))
    assert idx.unparsed() == ["plainname"]
    assert idx.to_dict()["n_unparsed"] == 1


def test_custom_scheme_is_applied_to_p_lines(tmp_path):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\nP\tHG01106_2_chr10\ts1+\t*\n",
                 encoding="utf-8")
    s = PathScheme("custom", r"^(?P<sample>[^_]+)_(?P<hap>\d+)_(?P<contig>.+)$")
    idx = enumerate_paths(str(p), "gfa1.0", s)
    assert idx.samples == ["HG01106"]
    assert idx.haplotypes("HG01106") == ["2"]


def test_reference_candidates_prefers_hap_zero(tmp_path, scheme):
    p = tmp_path / "g.gfa"
    p.write_text(GFA_P, encoding="utf-8")
    idx = enumerate_paths(str(p), "gfa1.0", scheme)
    assert reference_candidates(idx) == [("CHM13", "0")]


def test_reference_candidates_falls_back_to_every_sample(tmp_path, scheme):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\n"
                 "P\tHG01106#1#chr10\ts1+\t*\nP\tHG01071#1#chr10\ts1+\t*\n",
                 encoding="utf-8")
    idx = enumerate_paths(str(p), "gfa1.0", scheme)
    assert reference_candidates(idx) == [("HG01071", "1"), ("HG01106", "1")]


def test_rgfa_has_no_paths(tmp_path, scheme):
    p = tmp_path / "g.rgfa"
    p.write_text("H\tVN:Z:1.0\nS\tv1\tACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0\n",
                 encoding="utf-8")
    idx = enumerate_paths(str(p), "rgfa", scheme)
    assert idx.n_paths == 0
    assert idx.samples == []
    assert idx.error == ""


def test_odgi_is_refused_with_a_reason(scheme):
    idx = enumerate_paths("graph.og", "odgi", scheme)
    assert idx.n_paths == 0
    assert "ODGI" in idx.error
    assert "odgi view -g" in idx.error


def test_unknown_format_is_refused(scheme):
    idx = enumerate_paths("graph.x", "unknown", scheme)
    assert "no readable path list" in idx.error


def test_missing_file_reports_an_error(tmp_path, scheme):
    idx = enumerate_paths(str(tmp_path / "absent.gfa"), "gfa1.0", scheme)
    assert idx.error
    assert idx.n_paths == 0


def test_gbz_without_vg_reports_the_tool_error(tmp_path, scheme):
    idx = enumerate_paths(str(tmp_path / "graph.gbz"), "gbz", scheme,
                          vg="definitely-not-vg")
    assert idx.error
    assert "command not found" in idx.error or "not found" in idx.error


def test_index_is_serialisable(tmp_path, scheme):
    import json
    p = tmp_path / "g.gfa"
    p.write_text(GFA_P, encoding="utf-8")
    d = enumerate_paths(str(p), "gfa1.0", scheme).to_dict()
    assert json.loads(json.dumps(d))["n_paths"] == 4


def test_empty_index_queries():
    idx = PathIndex()
    assert idx.n_paths == 0
    assert idx.samples == []
    assert idx.haplotypes("X") == []
    assert idx.contigs("X") == []
    assert idx.unparsed() == []


def test_path_record_serialisation():
    r = PathRecord(name="S#1#c", sample="S", hap="1", contig="c", kind="P",
                   walk_length=2)
    assert r.to_dict()["walk_length"] == 2
