#!/usr/bin/env python3
"""Verify a real PGQC example run against its planted events and tool products."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

MODULES = ("prepare","stats","qc1","qc2","qc3","qc4","qc5")
EXPECTED = {
    "ISOLATED_NODES": ("stats","FAIL",None),
    "LOOP_FRACTION": ("stats","WARN",None),
    "E_REFERENCE_PATH_MISMATCH": ("qc1","FAIL",None),
    "CONTAINMENT_LOW": ("qc1","FAIL","HG2_h2"),
    "CONTAM_CROSS_PHYLUM": ("qc2","FAIL","HG2"),
    "W_LENGTH_RATIO_DIPLOID_SUSPECT": ("qc3","WARN","HG1"),
    "E_GENOME_SIZE": ("qc4","FAIL","HG3"),
    "E_SHORT_SEQUENCE": ("qc5","FAIL","HG3"),
}


def table(path):
    op = gzip.open if path.suffix == ".gz" else open
    # The allele list in the 1 Mb example exceeds Python's default CSV limit.
    previous = csv.field_size_limit()
    try:
        csv.field_size_limit(max(previous, 64 * 1024 * 1024))
        with op(path,"rt",encoding="utf-8") as f:
            return list(csv.DictReader(f,delimiter="\t"))
    finally:
        csv.field_size_limit(previous)


def insert_support(probes, clusters, sample="HG2"):
    """Match an insertion-bearing allele and its probe-local GX evidence.

    Probe metadata uses a zero-based exclusive end. GX cluster coordinates
    are 1-based inclusive. A long projected interval on another probe can
    never satisfy this test.
    """
    inserts = {r["probe_id"]: r for r in probes
               if sample in r["sample"].split(",") and
               int(r["variant_region_end"]) - int(r["variant_region_start"]) > 1000}
    matches = []
    for c in clusters:
        probe = inserts.get(c["probe_id"])
        if not probe or sample not in c["sample"].split(","):
            continue
        a, b = int(probe["variant_region_start"]), int(probe["variant_region_end"])
        left, right = int(c["cluster_start_in_probe"]) - 1, int(c["cluster_end_in_probe"])
        if not 0 <= left < right <= int(probe["sequence_length"]):
            raise ValueError("GX cluster exceeds probe length")
        overlap = max(0, min(b, right) - max(a, left))
        matches.append(dict(probe=c["probe_id"], start1=left+1, end1=right,
                            allele_bp=b-a, overlap_bp=overlap, taxon=c["s_name"],
                            sufficient=5*overlap >= 4*(b-a)))
    return matches


def check(out: Path, variant: str, genus: str = "", require_preflight: bool = False):
    problems, observations, checks = [], [], {}
    defective = variant=="defective"
    findings = {}
    for name in (*MODULES,"validate"):
        file = out/name/"summary.json"
        if name=="validate" and not require_preflight and not file.is_file():
            continue
        data=json.loads(file.read_text(encoding="utf8"))
        if data["module"]!=name or not data.get("findings"):
            problems.append(f"{name}: missing findings")
        findings[name]=data["findings"]
        for rec in findings[name]:
            status=rec["status"]
            code=rec.get("reason_code") or ""
            target=(rec.get("scope") or {}).get("sample")
            check_id=rec["check_id"]
            label=f"{name} {check_id} {code} {status} {target or ''}".strip()
            if status!="PASS":
                observations.append(label)
            if (status=="SKIPPED" or code in {"E_TOOL_FAILED","W_SYLPH_FAILED","E_DB_MISSING"}
                    or check_id.endswith(".CRASH")):
                problems.append(label)
            elif status=="FAIL":
                expect=EXPECTED.get(code) if defective else None
                if not expect or expect[:2]!=(name,status) or (expect[2] and target!=expect[2]):
                    problems.append("unexpected failure "+label)
            if not defective and status=="WARN":
                problems.append("unexpected warning "+label)

    if defective:
        for code,(module,status,sample) in EXPECTED.items():
            checks[code]=any(f.get("reason_code")==code and f["status"]==status and
                (not sample or (f.get("scope") or {}).get("sample")==sample) for f in findings[module])
        if "validate" in findings:
            checks["short_reference_preflight"]=any(f["check_id"]=="VALIDATE.REFERENCE.LENGTH" and
                f["status"]=="WARN" for f in findings["validate"])
    coverage=table(out/"qc1/qc1_containment.tsv")
    expected={"HG1_h1","HG1_h2","HG2_h1","HG2_h2"}
    if defective:
        expected.add("HG3_h1")
    checks["all_sketches"]=(len(coverage)==len(expected) and {r["sample"] for r in coverage}==expected
                         and all(int(r["n_sample_hashes"])>=2000 for r in coverage))
    checks["containment_specificity"]=all(r["verdict"]==("FAIL" if defective and r["sample"]=="HG2_h2" else "PASS")
                                              for r in coverage)
    if defective:
        assigned=table(out/"qc1/qc1_species.tsv")
        checks["sylph_ran"]=any(r["sample"]=="HG2_h2" for r in assigned)
        if genus:
            checks["expected_genus"]=any(r["sample"]=="HG2_h2" and r["top_genus"]==genus for r in assigned)
    else:
        assigned=[]

    probes=table(out/"qc2/probes.meta.tsv.gz")
    calls=table(out/"qc2/samples.tsv")
    clusters=table(out/"qc2/clusters.tsv")
    support=insert_support(probes, clusters)
    checks["probes"]=bool(probes)
    if defective:
        checks["insert_probe"]=any("HG2" in r["sample"].split(",") and
            int(r["variant_region_end"])-int(r["variant_region_start"])>1000 for r in probes)
    checks["gx_calls"]=({r["sample"] for r in calls}==({"HG2"} if defective else set()))
    if defective:
        # A hit on a short unrelated part of the graph cannot satisfy the test.
        insert = max(int(r["variant_region_end"])-int(r["variant_region_start"]) for r in probes)
        checks["gx_length"]=any(r["sample"]=="HG2" and int(r["span_length"])>=insert*0.8 for r in calls)
        checks["gx_insert_allele"]=any(m["sufficient"] for m in support)
        if genus:
            checks["gx_genus"]=any(m["sufficient"] and m["taxon"].startswith(genus+" ") for m in support)
    else:
        checks["no_gx_clusters"]=not clusters
    for name in ("gx_hits.tsv","gx_out_report.tsv"):
        with (out/"qc2"/name).open(encoding="utf8") as f:
            checks[name]=f.readline().startswith("##") and any(x.strip() and not x.startswith("#") for x in f)
    checks["adapter_ran"]=any(r["check_id"]=="QC2.ADAPTER" and r["status"] in {"PASS","WARN"}
                             for r in findings["qc2"])
    checks["adapter_output"]=(out/"qc2/adapter_hits.tsv").read_text(encoding="utf8").startswith("seq\tstart\tend\t")
    if defective:
        checks["vector_marker"] = any(
            r["seq"] == "11" and int(r["start"]) == 0 and int(r["end"]) == 58
            and int(r["seq_len"]) == 58 and int(r["run_len"]) == 58
            for r in table(out/"qc2/adapter_hits.tsv"))
    checks["qc3_ran"]=any(f["check_id"]=="QC3.LENGTH" and f["status"] in {"PASS","WARN"}
                          for f in findings["qc3"])
    overall=json.loads((out/"summary.json").read_text(encoding="utf8"))
    checks["aggregate_verdict"]=overall["exit_code"]==(2 if defective else 0)
    checks["complete"]=bool(overall["complete"]) and not overall["not_run"]
    checks["offline_report"]=all(p.is_file() and p.stat().st_size>500 for p in
        [out/"report.html", *(out/name/"report.html" for name in MODULES)])
    problems.extend(k for k,v in checks.items() if not v)
    return dict(variant=variant,ok=not problems,problems=problems,checks=checks,observations=observations,
                containment=coverage,calls=calls,insert_support=support,assignment=[
                    {k:r.get(k) for k in ("sample","source","top_genus","top_species")} for r in assigned])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--outdir",required=True,type=Path,help="the same output directory passed to pgqc run")
    p.add_argument("--variant",required=True,choices=("clean","defective"))
    p.add_argument("--require-genus",default="",help="add an optional genus assertion for a long insert")
    p.add_argument("--require-preflight",action="store_true")
    a=p.parse_args(argv)
    try:
        result=check(a.outdir,a.variant,a.require_genus,a.require_preflight)
    except (OSError,ValueError,IndexError,KeyError,TypeError,EOFError,csv.Error) as exc:
        result=dict(ok=False,variant=a.variant,problems=[f"incomplete or invalid run: {exc}"])
    print(json.dumps(result,ensure_ascii=False,indent=2))
    return 0 if result["ok"] else 1


if __name__=="__main__":
    raise SystemExit(main())
