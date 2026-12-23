"""Regression tests for provenance across repeated probes and multiple contigs."""
from __future__ import annotations

import csv
import gzip
import importlib.util
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import pytest

from pgqc.scripts import qc2_pan_fcs_report as gx


@pytest.fixture
def writer_module(monkeypatch):
    # Exercise pure file/metadata code in Windows CI without the optional VCF dependency.
    if importlib.util.find_spec("pysam") is None:
        monkeypatch.setitem(sys.modules,"pysam",SimpleNamespace(FastaFile=object,VariantRecord=object))
    path=Path(gx.__file__).with_name("qc2_vcf_to_fcs_gx_probes.py")
    spec=importlib.util.spec_from_file_location("_pgqc_probe_writer",path)
    mod=importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules,spec.name,mod)
    spec.loader.exec_module(mod)
    return mod


def probe(writer, pos, carrier, chrom="scaffold_1"):
    return writer.add_probe("AACCGG",probe_type="alt_allele",chrom=chrom,
        probe_start0=pos-2,probe_end0=pos+3,variant_start0=pos,variant_end0=pos+1,
        sample=carrier,haplotype=".",allele_ids="1",variant_list=f"{chrom}:{pos+1}:C>CC",
        variant_region_start0=2,variant_region_end0=4)


def test_repeated_sequence_preserves_both_origins(tmp_path,writer_module):
    fa,meta=tmp_path/"probes.fa", tmp_path/"meta.tsv"
    writer=writer_module.FastProbeWriter(str(fa),str(meta))
    one,_=probe(writer,100,"S1")
    two,_=probe(writer,10000,"S2")
    writer.close()
    assert one!=two and writer.unique_probe_count==2
    assert fa.read_text().count(">PGGX")==2
    loaded=gx.load_metadata(str(meta))
    assert (loaded[one].sample,loaded[one].variant_start)==("S1",101)
    assert (loaded[two].sample,loaded[two].variant_start)==("S2",10001)
    raw=meta.read_text()
    meta.write_text(raw.replace(two,one))
    with pytest.raises(ValueError,match="duplicate probe ID"):
        gx.load_metadata(str(meta))


def test_worker_files_in_submission_order_with_underscores(tmp_path,writer_module):
    files=[]
    names=["chr1_alt_contig_1","chr1_alt_contig_2"]
    for i,name in enumerate(names):
        fa,meta=tmp_path/f"f_{i}.fa",tmp_path/f"d_{i}.tsv"
        wr=writer_module.FastProbeWriter(str(fa),str(meta),start_id=i+1)
        probe(wr,100+i,"S1",name)
        wr.close()
        files.append((str(fa),str(meta)))
    fasta,meta=tmp_path/"all.fa.gz",tmp_path/"all.tsv.gz"
    _,n=writer_module.fast_concatenate_files(files,str(fasta),str(meta),names)
    assert n==2
    with gzip.open(fasta,"rt") as f:
        assert [r.strip().split("chrom=")[1] for r in f if r.startswith(">")]==names
    assert [m.chrom for m in gx.load_metadata(str(meta)).values()]==names


def test_real_multicontig_vcf_to_probes(tmp_path):
    pysam=pytest.importorskip("pysam")
    ref=tmp_path/"sample with spaces.fa"
    names=["scaffold_1_primary","scaffold_1_secondary"]
    ref.write_text("".join(">"+name+"\n"+"ACGT"*100+"\n" for name in names))
    pysam.faidx(str(ref))
    path=tmp_path/"sample.vcf"
    path.write_text("##fileformat=VCFv4.2\n"+
        "".join(f"##contig=<ID={name},length=400>\n" for name in names)+
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"+
        "".join(f"{name}\t{pos}\t.\tA\tAGG\t.\tPASS\t.\tGT\t{gt}\n"
            for name in names for pos,gt in [(81,"1|0\t0|0"),(161,"0|0\t0|1")]))
    bg=pysam.tabix_index(str(path),preset="vcf",force=True)
    outputs=[]
    for threads in ("1","2"):
        fa=tmp_path/f"probes{threads}.fa"
        meta=tmp_path/f"probes{threads}.tsv"
        subprocess.run([sys.executable,"-m","pgqc.scripts.qc2_vcf_to_fcs_gx_probes",
                str(ref),str(bg),"--threads",threads,"--flank","10","--mode","allele","--pass-only",
                "--output-fasta",str(fa),"--metadata",str(meta)],check=True)
        with meta.open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        assert len(rows)==len(gx.load_metadata(str(meta)))==4
        assert len({r["sequence_digest"] for r in rows})==1
        assert [(r["chrom"],r["sample"]) for r in rows]==[(n,s) for n in names for s in ("S1","S2")]
        assert [r.split("|")[0][1:] for r in fa.read_text().splitlines() if r.startswith(">")]==[
               r["probe_id"] for r in rows]
        outputs.append((fa.read_bytes(),meta.read_bytes()))
    assert outputs[0]==outputs[1]
