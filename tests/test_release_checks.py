"""Regression checks for the packaged report, example and GX handoff."""
import gzip
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import json
import os
import random
import sys

import pytest
import yaml

from pgqc import cli, config
from pgqc.modules import qc1, qc2
from pgqc.report import html
from pgqc.scripts import qc2_pan_fcs_report as gx
from pgqc.status import Status

COPY = [sys.executable, "-c", "import sys,shutil;shutil.copyfileobj(sys.stdin.buffer,sys.stdout.buffer)"]


def test_gx_build_from_real_help_banner(monkeypatch):
    from pgqc import logging as logs
    out="GX aligner and taxonomy classifier tool.\n\nbuild:Dec 2; git:v0.5.5-1-g07ffe78+branch--release; sqlite:3.46.1"
    monkeypatch.setattr(logs.shutil,"which",lambda path:path)
    monkeypatch.setattr(logs.subprocess,"run",lambda *a,**k:SimpleNamespace(stdout=out,stderr=""))
    assert logs.tool_version(["gx","--help"])=="v0.5.5-1-g07ffe78+branch--release"


@pytest.mark.parametrize("contents",[
    {"module":"qc2"},{"module":"qc2","findings":[]},
    {"module":"qc2","findings":[{"status":"PASS"}]},
    {"module":"qc2","findings":[{"check_id":"X","status":"PASS"}],"databases":["x"]}])
def test_empty_or_damaged_summary_cannot_be_reused_as_a_pass(tmp_path,contents):
    from pgqc.report import summary
    (tmp_path/"qc2").mkdir()
    (tmp_path/"qc2/summary.json").write_text(json.dumps(contents))
    assert cli._cached_exit(str(tmp_path),"qc2") is None
    entries,_=summary.collect(str(tmp_path),modules=["qc2"],optional=[])
    assert entries[0]["status"]=="FAIL"


@pytest.mark.parametrize("mode", ["exact", "tiered"])
def test_adapter_denied_pool_creation_runs_once_in_serial(tmp_path, monkeypatch, capsys, mode):
    import multiprocessing
    from pgqc.scripts import vector_scan
    rng = random.Random(804)
    vector = "".join(rng.choices("ACGT", k=180))
    ref = tmp_path / "control.fa"
    graph = tmp_path / "input.gfa"
    db = str(tmp_path / "mini.npz")
    ref.write_text(">CTRL1\n" + vector + "\n")
    graph.write_text("S\t1\t" + vector + "\nS\t2\t" + "T"*70 + "\n")
    monkeypatch.setattr(sys, "argv", ["vector_scan", "build", "--ref", str(ref), "-o", db])
    assert vector_scan.main() == 0
    class Denied:
        def Pool(self, *args, **kwargs):
            raise PermissionError("restricted semaphore")
    monkeypatch.setattr(multiprocessing, "get_context", lambda *args: Denied())
    def execute(n):
        target = tmp_path / f"hits{n}.tsv"
        monkeypatch.setattr(sys, "argv", [
            "vector_scan", "scan", "--db", db, "--gfa", str(graph), "--out", str(target),
            "--threads", str(n), "--match-mode", mode, "--vector-fasta", str(ref)])
        assert vector_scan.main() == 0
        return target.read_text()
    assert execute(4) == execute(1)
    assert "\n1\t" in (tmp_path/"hits4.tsv").read_text()
    assert "Scanning serially" in capsys.readouterr().err


def test_adapter_report_reads_the_real_tsv_columns(tmp_path, monkeypatch):
    ref = tmp_path / "control.fa"
    ref.touch()
    cfg = {"databases": {"univec": str(ref)}, "qc2": {"adapter_match_mode": "tiered"}}
    monkeypatch.setattr(qc2.S, "product_path", lambda *args: str(tmp_path/"graph.gfa"))
    def write_hit(name, args, log, label, **kwargs):
        if label == "vector_scan":
            Path(kwargs["outputs"][0]).write_text(
                "seq\tstart\tend\trun_len\tsources\n"
                "node3\t0\t127\t127\tControl\n")
        return SimpleNamespace(returncode=0, stdout="", stderr="")
    monkeypatch.setattr(qc2.S, "run_script", write_hit)
    items = []
    qc2._run_adapter(None, cfg, str(tmp_path), str(tmp_path), str(tmp_path), items, "en", 4)
    assert len(items)==1 and items[0].status is Status.WARN
    assert "node3: 127 bp match to Control" in items[0].message


@pytest.fixture
def example():
    path = Path(__file__).resolve().parents[1] / "data/example/make_example.py"
    if not path.exists():
        from pgqc_examples import make_example
        return make_example
    spec = importlib.util.spec_from_file_location("make_example", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


@pytest.mark.parametrize("compressed", [True, False])
def test_gx_receives_decoded_fasta_with_thread_budget(tmp_path, compressed):
    seq = b">a\n" + b"ACGT" * 400_000 + b"\n"
    src = tmp_path / ("p.fa.gz" if compressed else "p.fa")
    src.write_bytes(gzip.compress(seq) if compressed else seq)
    dst = tmp_path / "hits"
    old = os.getenv("GX_NUM_CORES")
    align = [sys.executable,"-c","import os,sys; assert os.environ['GX_NUM_CORES']=='3'; "
             "sys.stdout.buffer.write(sys.stdin.buffer.read())"]
    code, _ = qc2._run_gx_pipeline(COPY,align,str(src),str(dst),str(tmp_path),"gx",3)
    assert code == 0 and dst.read_bytes() == seq
    assert os.getenv("GX_NUM_CORES") == old


@pytest.mark.parametrize("where", ["split", "align", "gzip", "missing"])
def test_gx_never_accepts_broken_input_or_subprocess(tmp_path, where):
    p = tmp_path / "in.gz"
    p.write_bytes(b"bad" if where=="gzip" else gzip.compress(b">s\nACGT\n"))
    bad = [sys.executable,"-c","import sys; sys.exit(7)"]
    one = bad if where=="split" else COPY
    two = bad if where=="align" else COPY
    if where=="missing":
        two = [str(tmp_path/"absent.gx")]
    code, log = qc2._run_gx_pipeline(one,two,str(p),str(tmp_path/"out"),str(tmp_path),"test")
    assert code != 0
    assert Path(log).is_file()


def test_long_variants_do_not_inflate_measured_flanks(tmp_path):
    p=tmp_path/"probes.tsv"
    p.write_text("probe_id\tsequence_length\tvariant_region_start\tvariant_region_end\n"
                 "A\t40101\t2500\t37601\nB\t40300\t2500\t37800\n")
    assert qc2._median_probe_length(str(p),flanks_only=True)==5000
    assert qc2._median_probe_length(str(p))>40000


def test_probe_internal_boundaries_and_lift(tmp_path):
    meta=tmp_path/"meta.tsv"
    meta.write_text("probe_id\tprobe_type\tchrom\tprobe_start\tprobe_end\tvariant_start\tvariant_end\t"
                    "sample\thaplotype\tvariant_count\tvariant_list\tsequence_length\t"
                    "variant_region_start\tvariant_region_end\n"
                    "P\talt_allele\tchr1\t101\t5101\t2601\t2601\tA\t1\t1\t.\t6001\t2500\t3501\n")
    m=gx.load_metadata(str(meta))["P"]
    assert (m.variant_region_start,m.variant_region_end)==(2501,3501)
    def overlap(a,b):
        return gx.SupportSegment("P",562,a,b,gx.TaxonomicRank.CROSS_DOMAIN,"report").overlap_with(m)
    assert overlap(1,2500)==0 and overlap(3502,6001)==0
    assert overlap(2501,3500)==1000 and overlap(2501,3501)==1001
    assert gx.lift_to_genome_span(m,2501,3501)==(2601,3601)
    assert gx.parse_gx_seq_id("P~~4..9")[:3]==("P",4,9)


def test_threshold_file_partial_override_and_atomic_failure(tmp_path,monkeypatch):
    monkeypatch.setattr(gx,"THRESHOLDS",gx.THRESHOLDS.copy())
    path=tmp_path/"r.tsv"
    fields="rank\tmin_length\tmin_coverage\tmin_score\tmin_variant_overlap_bp\n"
    path.write_text(fields+"cross_phylum\t350\t0.25\t25\t750\n")
    unlisted=gx.THRESHOLDS[gx.TaxonomicRank.CROSS_DOMAIN]
    gx.load_thresholds(str(path))
    changed=gx.THRESHOLDS[gx.TaxonomicRank.CROSS_PHYLUM]
    assert (changed.min_length,changed.min_score,changed.min_variant_overlap_bp)==(350,25,750)
    assert changed.report_coverage==changed.min_coverage==0.25
    assert gx.THRESHOLDS[gx.TaxonomicRank.CROSS_DOMAIN] is unlisted
    before=gx.THRESHOLDS.copy()
    path.write_text(fields+"cross_domain\t300\t0.3\t0\t10\nwithin_order\t400\t1.3\t0\t500\n")
    with pytest.raises(ValueError):
        gx.load_thresholds(str(path))
    assert gx.THRESHOLDS==before


def test_independent_hit_and_report_coverage_gate(tmp_path,monkeypatch):
    monkeypatch.setattr(gx,"THRESHOLDS",gx.THRESHOLDS.copy())
    rank=gx.TaxonomicRank.CROSS_PHYLUM
    tax=SimpleNamespace(is_known=lambda x:True,calculate_distance=lambda a,b:rank)
    hit=gx.Hit("Q",1,7227,"r",1,1000,0,query_length=6001,fcs_score=100)
    path=tmp_path/"threshold.tsv"
    old=gx.THRESHOLDS[rank]
    path.write_text("rank\tmin_length\tmin_coverage\tmin_hit_coverage\ncross_phylum\t200\t0.5\t0.02\n")
    gates=gx.read_thresholds(str(path))
    assert gx.THRESHOLDS[rank] is old
    assert gates[rank].min_coverage==0.02 and gates[rank].report_coverage==0.5
    assert gx.filter_hits_by_rank([hit],9606,tax,gates,gx.FilterStats(),2,{})[rank]
    path.write_text("rank\tmin_length\tmin_coverage\ncross_phylum\t200\t0.5\n")
    gates=gx.read_thresholds(str(path))
    assert not gx.filter_hits_by_rank([hit],9606,tax,gates,gx.FilterStats(),2,{})


@pytest.mark.parametrize("value",["nan","inf","-0.03","1.2","bad"])
def test_thresholds_fail_before_gx(tmp_path,capsys,value):
    path=tmp_path/"threshold.tsv"
    path.write_text("rank\tmin_length\tmin_coverage\tmin_hit_coverage\ncross_phylum\t200\t0.5\t"+value+"\n")
    out=tmp_path/"out"
    assert cli.main(["qc2","--thresholds",str(path),"--outdir",str(out)])==3
    assert "configuration error" in capsys.readouterr().err
    assert not out.exists()


@pytest.mark.parametrize("hdr,row",[
    ("rank\tmin_length\tmin_coverage\tmin_coverage","cross_phylum\t200\t0.1\t0.5"),
    ("rank\tmin_length\tmin_coverage\tmin_hit_coverage","cross_phylum\t200\t0.5"),
    ("rank\tmin_length\tmin_coverage","cross_phylum\t200\t0.5\t0.1")])
def test_malformed_table_fails(tmp_path,hdr,row):
    path=tmp_path/"threshold.tsv"
    path.write_text(hdr+"\n"+row+"\n")
    with pytest.raises(ValueError):
        gx.read_thresholds(str(path))


@pytest.mark.parametrize("rank",["domain","superkingdom"])
def test_ncbi_rank_alias_and_read_only_taxdump(tmp_path,rank):
    (tmp_path/"nodes.dmp").write_text("1|1|no rank||1|\n"+f"2|1|{rank}||0|\n2759|1|{rank}||1|\n"
        "9606|2759|species||1|\n562|2|species||0|\n")
    (tmp_path/"names.dmp").write_text("9606|Homo sapiens||scientific name|\n")
    tax=gx.NCBITaxonomy(str(tmp_path))
    assert tax.calculate_distance(9606,562)==gx.TaxonomicRank.CROSS_DOMAIN
    assert not (tmp_path/"taxonomy.cache.pkl").exists()


def test_score_gate_also_applies_to_raw_hits():
    from dataclasses import replace
    rank=gx.TaxonomicRank.CROSS_PHYLUM
    gates={rank:replace(gx.THRESHOLDS[rank], min_score=100)}
    tax=SimpleNamespace(is_known=lambda x: True,calculate_distance=lambda a,b:rank)
    hit=gx.Hit("P",1,7227,"s",1,2000,0,query_length=5000,fcs_score=99)
    st=gx.FilterStats()
    assert not gx.filter_hits_by_rank([hit],9606,tax,gates,st,2,{})
    assert st.filtered_low_score[rank]==1
    assert gx.filter_hits_by_rank([replace(hit,fcs_score=100)],9606,tax,gates,st,2,{})[rank]


def test_qc2_cli_and_cache_refresh(tmp_path):
    cfg=tmp_path/"qc.yaml"
    cfg.write_text("qc1:\n  reference_fasta: ['small region.fa', 'second.fa']\n")
    opts=cli.build_parser().parse_args(["qc2","--config",str(cfg),"--min-variant-overlap-bp",
        "750","--report-min-coverage","0.75","--thresholds","cutoffs.tsv"])
    c=cli._resolve_config(opts)
    assert (c["qc2"]["min_variant_overlap_bp"],c["qc2"]["report_min_coverage"])==(750,.75)
    assert c["qc2"]["thresholds"]=="cutoffs.tsv"
    ref=tmp_path/"small region.fa"
    assert c["qc1"]["reference_fasta"][0]==str(ref)
    ref.write_text(">q\nAGCT\n")
    c["qc1"]["reference_fasta"]=str(ref)
    assert qc1._external_reference(c,None)==[str(ref)]
    sig=tmp_path/"qc1_ref.sig"
    stamp=qc1._reference_stamp([str(ref)],25)
    assert qc1._reference_cache_state(str(sig),stamp)=="missing"
    sig.write_text("[]")
    assert qc1._reference_cache_state(str(sig),stamp)=="unverified"
    (tmp_path/"qc1_ref.sig.inputs.json").write_text(json.dumps(stamp))
    assert qc1._reference_cache_state(str(sig),stamp)=="current"
    assert qc1._reference_cache_state(str(sig),qc1._reference_stamp([str(ref)],35))=="stale"
    ref.write_text(">q\nACGTACGT\n")
    assert qc1._reference_cache_state(str(sig),qc1._reference_stamp([str(ref)],25))=="stale"


@pytest.mark.parametrize(("status","code"),[("FAIL",2),("WARN",1),("NA",4),("PASS",0)])
def test_resume_preserves_exit(tmp_path,status,code):
    (tmp_path/"qc2").mkdir()
    p=tmp_path/"qc2/summary.json"
    p.write_text(json.dumps(dict(module="qc2",findings=[dict(check_id="QC2.CONTAM",status=status)])))
    assert cli._cached_exit(str(tmp_path),"qc2")==code
    p.write_text("{")
    assert cli._cached_exit(str(tmp_path),"qc2") is None


def test_reference_driven_defects_and_clean_control(tmp_path,example):
    rng=random.Random(119)
    ref=tmp_path/"ref.fa"
    ref.write_text(">scaffold1\n"+"".join(rng.choices("ACGT",k=100_000))+"\n")
    donor=tmp_path/"donor.fa"
    donor.write_text(">mock|contig\n"+"".join(rng.choices("ACGT",k=40_000))+"\n")
    for flag in ("defective","clean"):
        out=tmp_path/flag
        assert example.main(["--reference",str(ref),"--contig","scaffold1",
            "--outdir",str(out),"--variant",flag,"--foreign",str(donor),"--foreign-species","mock"])==0
        c=yaml.safe_load((out/"config.yaml").read_text())
        assert c["prepare"]["sketch_scaled"]==c["qc1"]["scaled"]==25
        assert c["qc1"]["reference_fasta"]=="external.fa"
        assert "pass_threshold" not in c["qc1"] and "warn_threshold" not in c["qc1"]
        assert "qc2" not in c
        seq=dict(example.read_fasta(str(out/"external.fa")))["scaffold1"]
        assert len(seq)==100000
        graph=(out/"graph.gfa").read_text()
        assert ("S\t11\t" + example.VECTOR_MARKER + "\n" in graph) == (flag=="defective")
        assert ("10+,11+,5+" in graph) == (flag=="defective")
        assert ("NGB00072.2" in (out/"PLANTED.tsv").read_text()) == (flag=="defective")
        assert "L\t7\t+\t7\t+" not in graph
        assert "CHM13#0#scaffold1" in graph
        assert ("L\t9\t+\t9\t+" in graph)==(flag=="defective")
        assert ("P\tHG3#1#short" in graph)==(flag=="defective")
        assert len(next(example.read_fasta(str(out/"HG2_h2.fa")))[1])==(135058 if flag=="defective" else 100000)
        assert len(next(example.read_fasta(str(out/"reference.fa")))[1])==(90000 if flag=="defective" else 100000)


def test_issue_cards_localise_scopes_and_preserve_full_numeric_values():
    cards=html._issue_cards([dict(check_id="QC2.CONTAM",status="FAIL",scope={"sample":"A&B","hap":"2"},
                                   observed="35318",threshold="cross_phylum"),
                              dict(check_id="QC1.VCF.SCORE",status="WARN",observed=0.3888888889)],
                             lang="zh")
    assert "样本 A&amp;B · 单倍型 2" in cards
    assert "Sample A&amp;B · Haplotype 2" in cards
    assert "35,318 bp" in cards and "cross_phylum bp" not in cards
    assert 'title="0.3888888889"' in cards and "≈ 0.388889" in cards


def test_offline_report_has_plain_text_brand_and_no_external_assets():
    entry=dict(module="qc2",ran=True,status="PASS",counts={"PASS":1},findings=[],metrics={})
    body=html.render_index({"counts":{"PASS":1}},[entry],[],lang="zh")
    assert '<h1 class="brand-title">PGQC</h1>' in body
    assert "PANGENOME QUALITY CONTROL" in body
    assert '<script src=' not in body and '<link rel="stylesheet"' not in body
    assert 'data-panel-target="panel-qc2">QC2' in body
    assert 'class="brand-mark"' not in body
    assert "data-lang-btn" in body and "data-print" in body


def test_allele_check_requires_the_actual_probe_and_sample():
    path = Path(__file__).resolve().parents[1] / "data/example/check_example.py"
    if path.is_file():
        spec = importlib.util.spec_from_file_location("check_example", path)
        checker = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(checker)
    else:
        from pgqc_examples import check_example as checker
    p = dict(probe_id="P3",sample="HG2",sequence_length="6000",
             variant_region_start="2000",variant_region_end="4000")
    c = dict(probe_id="P3",sample="HG2",s_name="control",
             cluster_start_in_probe="2001",cluster_end_in_probe="3600")
    assert checker.insert_support([p], [c])[0]["sufficient"]
    assert checker.insert_support([p], [dict(c,probe_id="P2")]) == []
    assert checker.insert_support([p], [dict(c,sample="HG1")]) == []
    assert not checker.insert_support([p], [dict(c,cluster_end_in_probe=3599)])[0]["sufficient"]
    with pytest.raises(ValueError):
        checker.insert_support([p], [dict(c,cluster_end_in_probe=6500)])


@pytest.mark.parametrize("payload", ["", "wrong\theader\n", "sample\tchrom\tstart\tend\tspan_length\ts_taxid\ts_name\nHG2\tchr1\t1\n"])
def test_incomplete_result_never_becomes_a_clean_screen(tmp_path, payload):
    p = tmp_path / "samples.tsv"
    p.write_text(payload)
    items = []
    qc2._collect_intervals(str(p), "cross_phylum", items, "en")
    assert [i.reason_code for i in items] == ["E_TOOL_FAILED"]
    assert items[0].status is Status.FAIL


def test_qc2_displays_length_once_and_identifies_custom_rank(tmp_path):
    from pgqc.report.html import _finding_text
    p = tmp_path / "samples.tsv"
    p.write_text("sample\tchrom\tstart\tend\tspan_length\ts_taxid\ts_name\n"
                 "HG2\tchr1\t301\t1534\t1234\t17\tControl\n")
    items = []
    qc2._collect_intervals(str(p), "cross_order", items, "zh")
    v = items[0]
    assert v.reason_code == "CONTAM_BY_RANK"
    for lang in ("en", "zh"):
        msg, action = _finding_text(v.to_dict(), lang)
        assert msg.count("1234") == 1
        assert "Control" in msg and "chr1:301-1534" in msg
        assert "cross_order" in msg and action


def test_whole_haplotype_actions_keep_distinct_coordinates(tmp_path, monkeypatch):
    from pgqc.scripts import extract_from_action_report
    one,two = tmp_path/"one.fa", tmp_path/"two.fa.gz"
    one.write_bytes(b">chr1\nACGT\n>chr2 description\nACGT")
    two.write_bytes(gzip.compress(b">chr1\nAAAA\n"))
    from pgqc.modules import _linear
    parts = [("S_h1", tmp_path / "h1.fa"), ("S_h2", tmp_path / "h2.fa")]
    mapping = tmp_path / "gx_sequences.tsv"
    coords = []
    for i, ((stem, fasta), src) in enumerate(zip(parts, (one, two)), 1):
        by_id, lengths, _ = _linear.prepare(src, stem, i, fasta)
        coords.extend((key, *val) for key, val in by_id.items())
    _linear.write_table(mapping, _linear.MAP, coords)
    assert [Path(fa).read_text().splitlines()[1::2] for _,fa in parts] == [
        ["ACGT","ACGT"],["AAAA"]]
    ids=[]
    for _,fa in parts:
        ids.extend(s[1:] for s in Path(fa).read_text().splitlines()[::2])
    assert len(set(ids))==3
    actions=tmp_path/"actions.txt"
    actions.write_text("##metadata\n"+"".join(f"{k}\t2\t3\t4\tFIX\n" for k in ids))
    intervals=tmp_path/"intervals.tsv"
    args=["--sequence-map",str(mapping),"--report",str(actions),
          "--output",str(intervals)]
    assert extract_from_action_report.main(args)==0
    assert intervals.read_text().splitlines()[1:]==[
        "S_h1\tchr1\t2\t3","S_h1\tchr2\t2\t3","S_h2\tchr1\t2\t3"]
    actions.write_text("alien\t1\t2\t3\tTRIM\n")
    with pytest.raises(ValueError):
        extract_from_action_report.main(args)


def test_example_finds_panel_in_data_dir_and_allows_explicit_partial(tmp_path,example):
    rng=random.Random(258)
    ref=tmp_path/"ref.fa"
    ref.write_text(">chr1\n"+"".join(rng.choices("ACGT",k=100_000))+"\n")
    donor=tmp_path/"contam_multi_species_chroms.fa"
    donor.write_text(">mock|contig\n"+"".join(rng.choices("ACGT",k=40_000))+"\n")
    for option in ([],["--no-foreign"]):
        out=tmp_path/("partial" if option else "full")
        assert example.main(["--reference",str(ref),"--data-dir",str(tmp_path),
            "--outdir",str(out),"--variant","defective","--foreign-species","mock",*option])==0
        planted=(out/"PLANTED.tsv").read_text(encoding="utf8")
        assert ("NOT PLANTED" in planted)==bool(option)
        assert ("35000 bp of mock" in planted)==(not option)


@pytest.mark.parametrize("variant", ["clean", "defective"])
def test_bundled_examples_are_portable(tmp_path, example, variant):
    import hashlib
    out = tmp_path / variant
    db = tmp_path / "database #1"
    assert example.main(["--bundled", "--data-dir", str(db), "--code-dir", str(db),
                         "--outdir", str(out), "--variant", variant]) == 0
    cfg = yaml.safe_load((out / "config.yaml").read_text(encoding="utf-8"))
    assert Path(cfg["databases"]["fcs_gx"]) == db / "all.gxi"
    assert Path(cfg["tools"]["vg"]) == db / "vg-1-78"
    locus = dict(example.read_fasta(str(out / "external.fa")))["chr1"]
    assert hashlib.sha256(locus.encode()).hexdigest() == (
        "3c686c26deaca792bb4c987c6d0ec25477b33efed9f708066ec50ec8250ce0ef")
    graph = (out / "graph.gfa").read_text()
    if variant == "defective":
        insert = next(r.split("\t")[2] for r in graph.splitlines() if r.startswith("S\t10\t"))
        assert hashlib.sha256(insert.encode()).hexdigest() == (
            "c9f61db2eeee048f3413bba75729b538318c5051aa643b1f6197b77b2efd8983")
        assert "35000 bp" in (out / "PLANTED.tsv").read_text()
    else:
        assert "S\t10\t" not in graph
    with pytest.raises(SystemExit):
        example.main(["--bundled", "--region", "chr2:1-500", "--outdir", str(out)])

def test_probe_review_is_separate():
    for command in ("run", "qc2"):
        opts = cli.build_parser().parse_args([command, "--probe-review"])
        assert cli._resolve_config(opts)["qc2"]["probe_review"]
    rank = gx.TaxonomicRank.CROSS_PHYLUM
    before = gx.THRESHOLDS.copy()
    taxonomy = SimpleNamespace(is_known=lambda x: True, calculate_distance=lambda a,b: rank)
    args = SimpleNamespace(target_taxid=9606, max_repeat_taxa=10, min_rank="cross_phylum", method="both")
    hit = gx.Hit("P", 2501, 7227, "r", 1, 1000, 0, query_length=6001)
    meta = {"P": gx.ProbeMetadata("P", "alt_allele", "chr1", 1, 5001, 2501, 2501, "A", "1",
                                  1, ".", 6001, 2501, 3500)}
    data = {"P": [hit]}
    assert not gx.segments_from_hits(data, meta, taxonomy, args, gx.FilterStats(), 2)
    rows = gx.single_support_review([], data, meta, taxonomy, args)
    assert len(rows) == 1 and rows[0]["evidence"] == "LOW"
    assert rows[0]["s_taxid"] == 7227 and rows[0]["support"] == 1
    assert not gx.single_support_review([{"probe_id":"P"}], data, meta, taxonomy, args)
    assert gx.THRESHOLDS == before
