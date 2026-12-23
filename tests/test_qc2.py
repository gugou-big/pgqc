"""Tests for ``pgqc qc2`` (foreign contamination, FCS-GX).

FCS-GX, pysam and the taxdump are not available on a dev box, so these tests
cover what decides the outcome without them: the mode gate, the skip/NA reasons,
and the mapping of the report tables to findings.  The report table mapping is
worth testing on its own -- it is the part that turns a calibrated hit into a
PASS/FAIL, and a claim of "no contamination" is exactly the kind of thing that
must not be produced by a bug.
"""

import gzip
import json
import os
from types import SimpleNamespace

import pytest

from pgqc import config as config_mod
from pgqc.modules import qc2 as Q2
from pgqc.status import Status

# ── fixture ─────────────────────────────────────────────────────────────────

META = """\
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: g.gfa
  build_method: minigraph-cactus
naming:
  scheme: pansn
samples:
  - name: HG1
    ploidy: 2
    haplotypes: ["1", "2"]
"""

META_NO_REF = META.replace("  build_method: minigraph-cactus\n", "")


def _project(tmp_path, meta=META, ref_fasta="ref.fa", vcf=False, products=None):
    d = str(tmp_path)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "g.gfa"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("H\tVN:Z:1.0\nS\ts1\t" + "A" * 200 + "\nP\tHG1#1#chr1\ts1\t*\n")
    if ref_fasta:
        with open(os.path.join(d, ref_fasta), "w", encoding="utf-8",
                  newline="\n") as fh:
            fh.write(">chr1\n" + "A" * 200 + "\n")
    text = meta
    if ref_fasta:
        text = text.replace("  build_method: minigraph-cactus\n",
                            "  build_method: minigraph-cactus\n"
                            "  reference:\n"
                            "    name: CHM13\n"
                            f"    fasta: {ref_fasta}\n")
    md = os.path.join(d, "meta.yaml")
    with open(md, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    out = os.path.join(d, "out")
    os.makedirs(os.path.join(out, "prepare"), exist_ok=True)
    prods = {"graph.p.gfa": {"path": os.path.join(d, "g.gfa")}}
    if vcf:
        v = os.path.join(d, "deconstruct.vcf.gz")
        with gzip.open(v, "wt", encoding="utf-8", newline="\n") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        prods["graph.deconstruct.vcf.gz"] = {"path": v}
    prods.update(products or {})
    with open(os.path.join(out, "prepare", "prepare_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"products": prods}, fh)
    return md, out


def _cfg(**qc2):
    import copy
    cfg = copy.deepcopy(config_mod.DEFAULTS)
    cfg["report"]["lang"] = "en"
    cfg["tools"] = {"gx": "definitely-not-gx-xyz", "run_gx": "definitely-not-rungx-xyz",
                    "samtools": "definitely-not-samtools-xyz", "vg": "vg"}
    cfg["qc2"].update(qc2)
    return cfg


def _args(md, out):
    return SimpleNamespace(metadata=md, outdir=out, thresholds=None)


def _codes(res):
    return {f.reason_code for f in res.findings}


# ── mode gate (design D6) ───────────────────────────────────────────────────

def test_explicit_linear_with_reference_keeps_the_same_metadata(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    res = Q2.run(_args(md, out), _cfg(mode="linear"), None, None)
    assert res.metrics["mode"] == "linear"
    assert any(f.check_id == "QC2.LINEAR" for f in res.findings)
    assert not any(f.check_id == "QC2.PROBES" for f in res.findings)


def test_no_reference_path_falls_back_to_linear_with_a_warning(tmp_path):
    md, out = _project(tmp_path, meta=META_NO_REF, ref_fasta=None)
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert "W_LOW_SENSITIVITY_MODE" in _codes(res)
    assert res.metrics["mode"] == "linear"
    # linear cannot pass
    assert res.status != Status.PASS


def test_merge_is_a_deprecated_linear_alias(tmp_path):
    md, out = _project(tmp_path, meta=META_NO_REF, ref_fasta=None)
    findings = []
    mode = Q2._decide_mode(
        __import__("pgqc.metadata", fromlist=["load"]).load(md),
        {"mode": "merge"}, findings, "en")
    assert mode == "linear"
    assert findings[0].status == Status.WARN
    assert "deprecated" in findings[0].message


def test_probe_mode_is_the_default_with_a_reference(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert res.metrics["mode"] == "probe"
    assert "W_LOW_SENSITIVITY_MODE" not in _codes(res)


# ── probe mode skip / fail reasons ──────────────────────────────────────────

def test_missing_reference_fasta_fails(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    os.remove(os.path.join(str(tmp_path), "ref.fa"))
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert "E_REFERENCE_FASTA_MISSING" in _codes(res)


def test_missing_deconstruct_vcf_skips_probe_extraction(tmp_path):
    md, out = _project(tmp_path, vcf=False)
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert any(f.status == Status.SKIPPED and f.check_id == "QC2.PROBES"
               for f in res.findings)


def test_no_gx_on_path_skips_the_align_step(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    res = Q2.run(_args(md, out), _cfg(), None, None)
    # pysam is missing here, so probes are skipped before gx is reached
    assert any(f.status == Status.SKIPPED for f in res.findings)
    assert res.status != Status.PASS


def test_gx_division_unset_makes_the_step_skip(tmp_path, monkeypatch):
    md, out = _project(tmp_path, vcf=True)
    from pgqc.metadata import load as load_metadata
    monkeypatch.setattr(Q2, "_missing", lambda tools, *roles: [])
    probes = os.path.join(str(tmp_path), "probes.fa.gz")
    with open(probes, "wb") as fh:
        fh.write(b"")
    findings = []
    got = Q2._step_gx(load_metadata(md), _cfg(gx_division=""), probes,
                      os.path.join(str(tmp_path), "qc2"), str(tmp_path),
                      {"gx": "gx"}, findings, "en")
    assert got is None
    assert any(f.check_id == "QC2.GX" and f.status == Status.SKIPPED
               for f in findings)


def test_fcs_db_unconfigured_skips_the_gx_step(tmp_path, monkeypatch):
    md, out = _project(tmp_path, vcf=True)
    from pgqc.metadata import load as load_metadata
    monkeypatch.setattr(Q2, "_missing", lambda tools, *roles: [])
    probes = os.path.join(str(tmp_path), "probes.fa.gz")
    with open(probes, "wb") as fh:
        fh.write(b"")
    cfg = _cfg(gx_division="anml:primates")
    cfg["databases"]["fcs_gx"] = ""
    findings = []
    Q2._step_gx(load_metadata(md), cfg, probes, os.path.join(str(tmp_path), "qc2"),
                str(tmp_path), {"gx": "gx"}, findings, "en")
    gx = [f for f in findings if f.check_id == "QC2.GX"]
    assert gx and gx[0].reason_code == "E_DB_MISSING"


def test_missing_taxdump_skips_the_report_step(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    cfg = _cfg(gx_division="anml:primates")
    cfg["databases"]["taxdump"] = ""
    res = Q2.run(_args(md, out), cfg, None, None)
    # without pysam probes never get built, so the report step is not reached
    assert any(f.status == Status.SKIPPED for f in res.findings)


# ── no prepare output ───────────────────────────────────────────────────────

def test_without_prepare_the_module_skips(tmp_path):
    md, out = _project(tmp_path)
    import shutil
    shutil.rmtree(os.path.join(out, "prepare"))
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert any(f.check_id == "QC2.PREPARE" and f.status == Status.SKIPPED
               for f in res.findings)


# ── report table -> findings ────────────────────────────────────────────────

SAMPLES_HEADER = ("sample\tchrom\tstart\tend\tspan_length\ts_taxid\ts_name\t"
                  "supporting_intervals\n")


def _samples_tsv(tmp_path, rows):
    p = os.path.join(str(tmp_path), "samples.tsv")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(SAMPLES_HEADER)
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return p


def test_empty_table_is_a_pass_at_a_calibrated_rank(tmp_path):
    p = _samples_tsv(tmp_path, [])
    findings = []
    n = Q2._collect_intervals(p, "cross_phylum", findings, "en")
    assert n == 0
    assert findings[0].status == Status.PASS


def test_empty_table_at_an_uncalibrated_rank_is_na(tmp_path):
    p = _samples_tsv(tmp_path, [])
    findings = []
    Q2._collect_intervals(p, "cross_order", findings, "en")
    assert findings[0].reason_code == "NA_RANK_NOT_CALIBRATED"
    assert findings[0].status == Status.NA


def test_a_hit_becomes_a_fail_with_the_interval_detail(tmp_path):
    p = _samples_tsv(tmp_path, [
        ("HG1", "chr10", "100", "200", "100", "10090", "Mus musculus", "3"),
    ])
    findings = []
    n = Q2._collect_intervals(p, "cross_phylum", findings, "en")
    assert n == 1
    f = findings[0]
    assert f.status == Status.FAIL
    assert f.reason_code == "CONTAM_CROSS_PHYLUM"
    assert "Mus musculus" in (f.message or "")


def test_linear_mode_hits_are_capped_at_warn(tmp_path):
    p = _samples_tsv(tmp_path, [
        ("HG1", "chr10", "100", "200", "100", "10090", "Mus musculus", "3"),
    ])
    findings = []
    Q2._collect_intervals(p, "cross_phylum", findings, "en", linear_mode=True)
    assert findings[0].status == Status.WARN
    assert findings[0].reason_code == "W_LINEAR_INTERVAL"


# ── helpers ─────────────────────────────────────────────────────────────────

def test_flank_is_half_the_requested_probe_length():
    assert Q2._flank_for(5000) == 2500
    assert Q2._flank_for(4000) == 2000
    assert Q2._flank_for(1) == 1


def test_median_probe_length(tmp_path):
    p = os.path.join(str(tmp_path), "meta.tsv.gz")
    with gzip.open(p, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("probe_id\tsequence_length\n")
        for n in (10, 20, 30, 40, 50):
            fh.write(f"P{n}\t{n}\n")
    assert Q2._median_probe_length(p) == 30


def test_median_probe_length_without_the_column_is_none(tmp_path):
    p = os.path.join(str(tmp_path), "meta.tsv")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("probe_id\tchrom\nP1\tchr1\n")
    assert Q2._median_probe_length(p) is None


# ── adapter screening ───────────────────────────────────────────────────────

def test_adapter_screen_without_univec_is_na(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert any(f.check_id == "QC2.ADAPTER" and f.status == Status.NA
               for f in res.findings)


def test_adapter_screen_with_missing_univec_file_fails(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    cfg = _cfg()
    cfg["databases"]["univec"] = os.path.join(str(tmp_path), "nope.fa")
    res = Q2.run(_args(md, out), cfg, None, None)
    assert any(f.check_id == "QC2.ADAPTER" and f.reason_code == "E_DB_MISSING"
               for f in res.findings)


def test_adapter_screen_without_prepare_gfa_skips(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    cfg = _cfg()
    uni = os.path.join(str(tmp_path), "univec.fa")
    with open(uni, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(">v1\nACGT\n")
    cfg["databases"]["univec"] = uni
    with open(os.path.join(out, "prepare", "prepare_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"products": {}}, fh)
    res = Q2.run(_args(md, out), cfg, None, None)
    assert any(f.check_id == "QC2.ADAPTER" and f.status == Status.SKIPPED
               for f in res.findings)


# ── linear mode without any sequence ─────────────────────────────────────────

def test_linear_mode_without_haplotype_sequence_skips(tmp_path):
    md, out = _project(tmp_path, meta=META_NO_REF, ref_fasta=None)
    res = Q2.run(_args(md, out), _cfg(), None, None)
    assert any(f.check_id == "QC2.LINEAR" and f.status == Status.SKIPPED
               for f in res.findings)


ACTION_HEADER = ('##[["FCS genome report", 2, 1], {}]\n'
                 '#seq_id\tstart_pos\tend_pos\tseq_len\taction\tdiv\tagg_cont_cov\ttop_tax_name\trules\n')


def _linear_fixture(tmp_path):
    md_path, out = _project(tmp_path, meta=META_NO_REF, ref_fasta=None)
    hap_dir = tmp_path / "haplotypes"
    hap_dir.mkdir()
    products = {"graph.p.gfa": {"path": os.path.join(str(tmp_path), "g.gfa")}}
    for hap, contig in (("1", "ctg_one"), ("2", "ctg_two")):
        stem = f"HG1_h{hap}"
        fa = hap_dir / f"{stem}.fa"
        fa.write_text(f">{contig}\nACGTACGTACGT\n", encoding="utf-8")
        products[f"haplotypes/{stem}.fa"] = {"path": str(fa)}
    with open(os.path.join(out, "prepare", "prepare_manifest.json"),
              "w", encoding="utf-8") as fh:
        json.dump({"products": products}, fh)
    db = tmp_path / "fcs.gxi"
    db.write_bytes(b"gx-db-placeholder")
    cfg = _cfg(gx_division="anml:primates")
    cfg["databases"]["fcs_gx"] = str(db)
    return md_path, out, cfg


def test_linear_runs_each_haplotype_separately_and_maps_coordinates(tmp_path, monkeypatch):
    md_path, out, cfg = _linear_fixture(tmp_path)
    monkeypatch.setattr(Q2, "_missing", lambda tools, *roles: [])
    calls = []
    real_run = Q2.runner.run

    def fake_run(cmd, **kwargs):
        if cmd[0] != cfg["tools"]["run_gx"]:
            return real_run(cmd, **kwargs)
        calls.append(list(cmd))
        fasta = cmd[cmd.index("--fasta") + 1]
        with open(fasta, encoding="ascii") as fh:
            gx_id = fh.readline().strip()[1:]
        out_dir = cmd[cmd.index("--out-dir") + 1]
        report = os.path.join(out_dir, "all.fcs_gx_report.txt")
        with open(report, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(ACTION_HEADER + f"{gx_id}\t3\t7\t12\tFIX\n")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(Q2.runner, "run", fake_run)
    from pgqc.metadata import load as load_metadata
    findings = []
    stats = Q2._run_linear(
        load_metadata(md_path), cfg, out, os.path.join(out, "qc2"),
        os.path.join(out, "logs"), Q2._tools(cfg), findings, "en")

    assert len(calls) == 2
    assert [os.path.basename(c[c.index("--fasta") + 1]) for c in calls] == [
        "HG1_h1.fa", "HG1_h2.fa"]
    assert stats == {"haplotypes": 2, "completed": 2, "failed": 0, "intervals": 2, "reused": 0}
    table = os.path.join(out, "qc2", "linear_intervals.tsv")
    header, rows = Q2.S.read_tsv(table)
    assert header == ["sample_id", "contig", "start", "end"]
    assert {(r["sample_id"], r["contig"], r["start"], r["end"]) for r in rows} == {
        ("HG1_h1", "ctg_one", "3", "7"),
        ("HG1_h2", "ctg_two", "3", "7"),
    }
    assert all(f.reason_code == "W_LINEAR_INTERVAL" for f in findings)

    def again(resume=True):
        return Q2._run_linear(load_metadata(md_path), cfg, out, os.path.join(out, "qc2"),
                              os.path.join(out, "logs"), Q2._tools(cfg), [], "en",
                              resume=resume)

    assert again()["reused"] == 2
    assert len(calls) == 2
    (tmp_path / "haplotypes" / "HG1_h1.fa").write_text(">ctg_one\nTCGTACGTACGT\n")
    assert again()["reused"] == 1
    assert len(calls) == 3
    assert "HG1_h1.fa" in calls[-1][calls[-1].index("--fasta") + 1]
    damaged = os.path.join(out, "qc2", "gx_linear", "HG1_h2", "all.fcs_gx_report.txt")
    with open(damaged, "w") as handle:
        handle.write(ACTION_HEADER)
    assert again()["reused"] == 1
    assert "HG1_h2.fa" in calls[-1][calls[-1].index("--fasta") + 1]
    assert again(resume=False)["reused"] == 0
    assert len(calls) == 6


def test_linear_publication_with_restricted_renames(tmp_path, monkeypatch):
    import errno
    from pathlib import Path
    from pgqc.modules import _linear

    work = tmp_path / "work"
    work.mkdir()
    src = work / "result.tsv"
    dst = tmp_path / src.name
    src.write_text("complete")
    dst.write_text("old")
    original_replace = Path.replace

    def local_only(path, target):
        if path.parent != target.parent:
            raise OSError(errno.EXDEV, "cross-directory rename denied")
        return original_replace(path, target)

    monkeypatch.setattr(Path, "replace", local_only)
    _linear._publish(src, dst)
    assert dst.read_text() == "complete"

    def interrupted(source, target):
        target.write_text("partial")
        raise OSError(errno.ENOSPC, "disk full")

    monkeypatch.setattr(_linear.shutil, "copyfile", interrupted)
    with pytest.raises(OSError, match="disk full"):
        _linear._publish(src, dst)
    assert dst.read_text() == "complete"
    assert not list(tmp_path.glob(".pending-*"))


def test_linear_partial_failure_does_not_claim_a_negative_result(tmp_path, monkeypatch):
    md_path, out, cfg = _linear_fixture(tmp_path)
    monkeypatch.setattr(Q2, "_missing", lambda tools, *roles: [])
    calls = 0
    real_run = Q2.runner.run

    def fake_run(cmd, **kwargs):
        nonlocal calls
        if cmd[0] != cfg["tools"]["run_gx"]:
            return real_run(cmd, **kwargs)
        calls += 1
        if calls == 2:
            raise Q2.runner.ToolError("second haplotype failed")
        fasta = cmd[cmd.index("--fasta") + 1]
        with open(fasta, encoding="ascii") as fh:
            gx_id = fh.readline().strip()[1:]
        out_dir = cmd[cmd.index("--out-dir") + 1]
        with open(os.path.join(out_dir, "all.fcs_gx_report.txt"), "w",
                  encoding="utf-8") as fh:
            fh.write(ACTION_HEADER + f"{gx_id}\t1\t2\t12\tINFO\n")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(Q2.runner, "run", fake_run)
    from pgqc.metadata import load as load_metadata
    findings = []
    stats = Q2._run_linear(
        load_metadata(md_path), cfg, out, os.path.join(out, "qc2"),
        os.path.join(out, "logs"), Q2._tools(cfg), findings, "en")
    assert stats == {"haplotypes": 2, "completed": 1, "failed": 1, "intervals": 0, "reused": 0}
    assert any("incomplete" in (f.message or "") for f in findings)
    assert not any(f.reason_code == "W_LOW_SENSITIVITY_MODE" for f in findings)


# ── registration ────────────────────────────────────────────────────────────

def test_qc2_is_registered():
    from pgqc.modules import registry
    assert "qc2" in registry


def test_legacy_merge_with_a_reference_runs_linear(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    res = Q2.run(_args(md, out), _cfg(mode="merge"), None, None)
    assert res.metrics["mode"] == "linear"
    assert any("deprecated" in (f.message or "") for f in res.findings)


# ── gx_division derived from the species ────────────────────────────────────

TAXDUMP_NODES = (
    "1\t|\t1\t|\tno rank\t|\t\t|\t8\t|\t0\t|\t0\t|\t0\t|\t0\t|\t0\t|\t\t|\t\t|\t\t|\t\t|\n"
    "9606\t|\t9605\t|\tspecies\t|\t\t|\t5\t|\t0\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\t\t|\t\t|\t\t|\n"
    "10090\t|\t10088\t|\tspecies\t|\t\t|\t6\t|\t0\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\t\t|\t\t|\t\t|\n"
)
TAXDUMP_DIV = (
    "5\t|\tPRI\t|\tPrimates\t|\t \t|\n"
    "6\t|\tROD\t|\tRodents\t|\t \t|\n"
    "4\t|\tPLN\t|\tPlants and Fungi\t|\t \t|\n"
)


def _taxdump(d):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "nodes.dmp"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(TAXDUMP_NODES)
    with open(os.path.join(d, "names.dmp"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|\n")
    with open(os.path.join(d, "division.dmp"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(TAXDUMP_DIV)
    return d


def test_division_is_read_from_the_taxdump(tmp_path):
    from pgqc.taxonomy import Taxonomy
    d = _taxdump(str(tmp_path / "td"))
    tax = Taxonomy(d)
    assert tax.division(9606) == "Primates"
    assert tax.division(10090) == "Rodents"
    assert tax.division(424242) is None


def test_blast_div_table_is_read_next_to_the_gx_db(tmp_path):
    db = os.path.join(str(tmp_path), "all.gxi")
    with open(db, "wb") as fh:
        fh.write(b"")
    with gzip.open(os.path.join(str(tmp_path), "all.blast_div.tsv.gz"), "wt",
                   encoding="utf-8", newline="\n") as fh:
        fh.write("9606\tprimates\n10090\trodents\n")
    assert Q2._lookup_blast_div(db, 9606) == "primates"
    assert Q2._lookup_blast_div(db, 10090) == "rodents"
    assert Q2._lookup_blast_div(db, 562) is None


def test_blast_div_maps_through_the_gx_table(tmp_path):
    p = os.path.join(str(tmp_path), "blast_names_mapping.tsv")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("#BLAST-div\tGX-div\nprimates\tanml:primates\n")
    cfg = _cfg()
    cfg["qc2"]["gx_blast_names_map"] = p
    gx, how = Q2._map_blast_to_gx("primates", cfg, {"gx": "gx"}, "")
    assert gx == "anml:primates"
    assert how == "blast_names_mapping.tsv"


def test_blast_div_falls_back_to_the_builtin_table(tmp_path):
    cfg = _cfg()
    cfg["qc2"]["gx_blast_names_map"] = os.path.join(str(tmp_path), "nope.tsv")
    gx, how = Q2._map_blast_to_gx("rodents", cfg, {"gx": "nope"}, "")
    assert gx == "anml:rodents"
    assert "built-in" in how


def test_division_from_gx_db_table_wins(tmp_path):
    db = os.path.join(str(tmp_path), "all.gxi")
    with open(db, "wb") as fh:
        fh.write(b"")
    with gzip.open(os.path.join(str(tmp_path), "all.blast_div.tsv.gz"), "wt",
                   encoding="utf-8", newline="\n") as fh:
        fh.write("9606\tprimates\n")
    md, out = _project(tmp_path, vcf=True)
    from pgqc.metadata import load as load_metadata
    cfg = _cfg()
    cfg["databases"]["fcs_gx"] = db
    div, src = Q2._resolve_gx_division(cfg, load_metadata(md), {"gx": "nope"})
    assert div == "anml:primates"
    assert "gx db" in src


def test_division_falls_back_to_the_taxdump(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    from pgqc.metadata import load as load_metadata
    td = _taxdump(str(tmp_path / "td"))
    cfg = _cfg()
    cfg["databases"]["taxdump"] = td
    div, src = Q2._resolve_gx_division(cfg, load_metadata(md), {"gx": "nope"})
    assert div == "anml:primates"
    assert "taxdump" in src


def test_explicit_gx_division_wins(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    from pgqc.metadata import load as load_metadata
    cfg = _cfg(gx_division="anml:rodents")
    div, src = Q2._resolve_gx_division(cfg, load_metadata(md), {"gx": "nope"})
    assert div == "anml:rodents"
    assert src == "config qc2.gx_division"


def test_unmapped_division_is_reported_not_guessed(tmp_path):
    # taxid 9606 with a taxdump that has no Primates division
    md, out = _project(tmp_path, vcf=True)
    from pgqc.metadata import load as load_metadata
    d = str(tmp_path / "td2")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "nodes.dmp"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("9606\t|\t9605\t|\tspecies\t|\t\t|\t4\t|\t0\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\t\t|\t\t|\t\t|\n")
    with open(os.path.join(d, "division.dmp"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("4\t|\tPLN\t|\tPlants and Fungi\t|\t \t|\n")
    cfg = _cfg()
    cfg["databases"]["taxdump"] = d
    div, src = Q2._resolve_gx_division(cfg, load_metadata(md), {"gx": "nope"})
    assert div == ""
    assert "taxid 9606" in src


def test_run_records_the_derived_division_in_metrics(tmp_path):
    md, out = _project(tmp_path, vcf=True)
    td = _taxdump(str(tmp_path / "td"))
    cfg = _cfg()
    cfg["databases"]["taxdump"] = td
    res = Q2.run(_args(md, out), cfg, None, None)
    assert res.metrics["gx_division"]["value"] == "anml:primates"
