"""Exact short matches, strand coordinates, graph boundaries and controls."""
import csv
import random

import pytest

from pgqc import cli
from pgqc.modules import qc2
from pgqc.scripts.vector_scan import iter_fasta, is_low_complexity
from pgqc.scripts.vector_tiered import DEFAULT_TIERS, TieredScanner
from pgqc.scripts.vector_junction import scan_junctions
from pgqc.status import Status, verdict


def sequence(n):
    return "".join(random.Random(3497).choices("ACGT", k=n))


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def scanner(path):
    return TieredScanner([str(path)], iter_fasta, is_low_complexity, tiers="28:1,"+DEFAULT_TIERS)


def test_review_keeps_repeated_vector_and_contiguous_core(tmp_path):
    ref = tmp_path / "uni.fa"
    v = sequence(135)
    ref.write_text("".join(f">v{i}\n{v}\n" for i in range(23)))
    s = scanner(ref)
    # The adapter's seeds all exceed the standard occurrence cap.
    assert s.scan(v[:28])[0][0][:3] == (0, 28, 28)
    assert s.scan(v[:27])[0] == []
    assert s.scan(rc(v[10:52]))[0][0][:3] == (0, 42, 42)
    assert s.scan(v[:24]+"N"+v[25:45])[0] == []
    assert s.scan(v[:51])[0] == []
    ref.write_text(">x\n"+v[:25]+"\n>y\n"+v[10:35]+"\n")
    # All words in this 35 bp query occur in the reference, but they belong
    # to different records. A single vector must verify the entire match.
    assert scanner(ref).scan(v[:35])[0] == []
    ref.write_text(">v\n"+v+"\n")
    q = v[:31]+("A" if v[31]!="A" else "T")+v[32:42]
    assert scanner(ref).scan(q)[0][0][:3] == (0, 31, 31)


@pytest.mark.parametrize("a,b", [("+","+"), ("+","-"), ("-","+"), ("-","-")])
def test_link_coordinates_and_reverse_deduplication(tmp_path, a, b):
    ref, gfa, dest = (tmp_path / x for x in ("uni.fa","tiny.gfa","table.tsv"))
    v = sequence(35)
    ref.write_text(">v\n"+v+"\n")
    left, right = "NNNN" + v[:17], v[17:]+"NNNNN"
    flip = {"+":"-", "-":"+"}
    gfa.write_text(
        f"L\ta\t{a}\tb\t{b}\t0M\n"
        f"L\tb\t{flip[b]}\ta\t{flip[a]}\t0M\n"
        f"S\ta\t{left if a == '+' else rc(left)}\n"
        f"S\tb\t{right if b == '+' else rc(right)}\n"
        f"S\tc\t{right}\nS\td\t*\n"
        f"L\ta\t{a}\tc\t+\t1M\nL\ta\t{a}\tc\t+\t*\nL\ta\t{a}\td\t+\t0M\n")
    assert scan_junctions(str(gfa), dest, scanner(ref)) == (1, 1)
    with dest.open() as f:
        hit, = csv.DictReader(f, delimiter="\t")
    assert hit["left"] == "a" and hit["right"] == "b" and hit["run_len"] == "35"
    assert (int(hit["left_start"]), int(hit["left_end"])) == ((4,21) if a=="+" else (0,17))
    assert (int(hit["right_start"]), int(hit["right_end"])) == ((0,18) if b=="+" else (5,23))
    assert not list(tmp_path.glob(".edges-*"))


def test_junction_option_and_verdict(tmp_path, monkeypatch):
    p = cli.build_parser()
    with pytest.raises(ValueError, match="junction"):
        cli._resolve_config(p.parse_args(["qc2","--adapter-junction-review","--no-adapter-short-review"]))
    cfg = cli._resolve_config(p.parse_args(["run","--adapter-junction-review"]))
    ref, graph = tmp_path/"uni.fa", tmp_path/"graph.gfa"
    v = sequence(37)
    ref.write_text(">v\n"+v+"\n")
    graph.write_text(f"S\ta\t{v[:18]}\nS\tb\t{v[18:]}\nL\ta\t+\tb\t+\t0M\n")
    cfg["databases"]["univec"] = str(ref)
    monkeypatch.setattr(qc2.S, "product_path", lambda *args: str(graph))
    for enabled in (True, False):
        cfg["qc2"]["adapter_junction_review"] = enabled
        findings, metrics = [], {}
        qc2._run_adapter(None, cfg, str(tmp_path), str(tmp_path), str(tmp_path),
                         findings, "zh", 1, metrics)
        assert verdict(f.status for f in findings) == Status.PASS
        assert metrics["adapter_short_count"] == 0
        assert (tmp_path/"adapter_junction_candidates.tsv").exists() == enabled
        if enabled:
            assert metrics["adapter_junction_count"] == 1
            assert any(f.reason_code == "NA_VECTOR_JUNCTION_REVIEW" for f in findings)


@pytest.mark.parametrize("floor", [20, 22, 25, 28, 35, 49])
def test_adjustable_review_boundaries_and_primary_parity(tmp_path, floor):
    ref = tmp_path / "uni.fa"
    v = sequence(125)
    ref.write_text(">vec\n"+v+"\n")
    tier = TieredScanner([str(ref)], iter_fasta, is_low_complexity, tiers=f"{floor}:1,"+DEFAULT_TIERS)
    regular = TieredScanner([str(ref)], iter_fasta, is_low_complexity)
    assert tier.review and tier.min_len == floor
    assert tier.scan(v[:floor-1])[0] == []
    assert tier.scan(rc(v[:floor]))[0][0][:3] == (0, floor, floor)
    assert tier.scan(v[:floor//2]+"N"+v[floor//2+1:floor])[0] == []
    seq = v[:floor]+"NNNNN"+v[10:113]
    assert [h for h in tier.scan(seq)[0] if h[1]-h[0] >= 50] == regular.scan(seq)[0]
    assert tier.scan(seq)[0][0][:3] == (0, floor, floor)


def test_20_bp_only_reference_is_supported_in_graph_and_junction_review(tmp_path, monkeypatch):
    cli_args = cli.build_parser().parse_args(["qc2", "--adapter-short-min", "20", "--adapter-junction-review"])
    cfg = cli._resolve_config(cli_args)
    ref, graph = tmp_path/"short.fa", tmp_path/"graph.gfa"
    v = sequence(20)
    ref.write_text(">v\n"+v+"\n")
    graph.write_text(f"S\ta\t{v[:9]}\nS\tb\t{v[9:]}\nS\tc\t{v}\nL\ta\t+\tb\t+\t0M\n")
    cfg["databases"]["univec"] = str(ref)
    monkeypatch.setattr(qc2.S, "product_path", lambda *args: str(graph))
    findings, metrics = [], {}
    qc2._run_adapter(None, cfg, str(tmp_path), str(tmp_path), str(tmp_path),
                     findings, "zh", 1, metrics)
    assert verdict(f.status for f in findings) == Status.PASS
    assert metrics["adapter_short_min"] == 20
    assert metrics["adapter_short_count"] == metrics["adapter_junction_count"] == 1
    assert len((tmp_path/"adapter_hits.tsv").read_text().splitlines()) == 1
    for code in ("NA_SHORT_VECTOR_REVIEW", "NA_VECTOR_JUNCTION_REVIEW"):
        item, = (f for f in findings if f.reason_code == code)
        assert item.threshold == 20 and "20" in item.message
    assert "20" in (tmp_path/"adapter_junction_candidates.tsv").read_text().splitlines()[1]


@pytest.mark.parametrize("extra", [["--adapter-short-min", "19"], ["--adapter-short-min", "50"],
                                    ["--adapter-short-min", "25", "--no-adapter-short-review"]])
def test_invalid_short_review_settings(extra):
    with pytest.raises(ValueError, match="short"):
        cli._resolve_config(cli.build_parser().parse_args(["run", *extra]))
