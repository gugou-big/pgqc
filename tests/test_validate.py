"""Tests for ``pgqc validate``.

The module had never been run before these tests, so they are written to exercise
the real code path -- a metadata file, a real GFA on disk, a real taxdump -- rather
than mocking it.  Every reason code the module can emit is asserted here, because
a code that no test reaches is a code that has never been rendered.
"""
import json
import os
import subprocess
import sys
import tempfile

import pytest

from pgqc import config as config_mod
from pgqc.metadata import load as load_metadata, write_example
from pgqc.modules import validate as V
from pgqc.naming import PathScheme
from pgqc.status import Status

# ── fixtures ────────────────────────────────────────────────────────────────

#: minimal but real GFA 1.0: two samples plus a PanSN reference path (HAP 0)
GFA = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT
S\ts2\tTTTTGGGGCCCCAAAATTTT
S\ts3\tGATTACAGATTACAGATTAC
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts3\t+\t0M
P\tCHM13#0#chr1\ts1,s2,s3\t*
P\tHG1#1#chr1\ts1,s2\t*
P\tHG2#1#chr1\ts2,s3\t*
"""

#: rGFA: S/L only, rank-0 backbone forming a contiguous walk
RGFA = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tTTTTGGGGCCCCAAAATTTT\tSN:Z:chr1\tSO:i:20\tSR:i:0
S\tv3\tGATTACAGATTACAGATTAC\tSN:Z:chr1\tSO:i:40\tSR:i:1
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\tv3\t+\t0M
"""

#: broken backbone: SO jumps, so s1 -> s3 is not a contiguous walk
RGFA_BROKEN = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts3\tGATTACAGATTACAGATTAC\tSN:Z:chr1\tSO:i:500\tSR:i:0
L\ts1\t+\ts3\t+\t0M
"""

#: graph with path lines whose names no PanSN scheme can attribute
GFA_BAD_NAMES = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT
P\tjustaname\ts1\t*
"""

#: only S/L lines, no tags -> detected as rGFA with nothing to rebuild
GFA_NO_PATHS = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT
S\ts2\tTTTTGGGGCCCCAAAATTTT
L\ts1\t+\ts2\t+\t0M
"""

TAXDUMP_NODES = """\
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
562\t|\t11\t|\tspecies\t|
"""

TAXDUMP_NAMES = """\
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
562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|
"""


def _write(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path


def _taxdump(d):
    os.makedirs(d, exist_ok=True)
    _write(os.path.join(d, "nodes.dmp"), TAXDUMP_NODES)
    _write(os.path.join(d, "names.dmp"), TAXDUMP_NAMES)
    return d


def _cfg(**over):
    cfg = json.loads(json.dumps(config_mod.DEFAULTS))
    for k, v in over.items():
        cfg["databases"][k] = v
    return cfg


def _meta(tmp, graph_text=GFA, samples=None, reference="CHM13",
          ref_fasta=None, taxid=9606, species="Homo sapiens",
          graph_name="graph.gfa", extra=None):
    """Write a metadata file plus its graph; return the metadata path."""
    d = str(tmp)
    _write(os.path.join(d, graph_name), graph_text)
    lines = ["schema_version: 1", "", "species:", f"  name: {species}",
             f"  taxid: {taxid}", "", "graph:", f"  file: {graph_name}",
             "  format: auto"]
    if reference:
        lines.append("  reference:")
        lines.append(f"    name: {reference}")
        if ref_fasta is not None:
            lines.append(f"    fasta: {ref_fasta}")
    else:
        lines.append("  reference: null")
    lines += ["", "naming:", "  scheme: pansn", "", "samples:"]
    for s in (samples if samples is not None else ["HG1", "HG2"]):
        if isinstance(s, str):
            lines.append(f"  - name: {s}")
        else:
            lines.append(f"  - name: {s['name']}")
            for k in ("ploidy", "haplotypes", "assembly"):
                if k in s:
                    v = s[k]
                    if isinstance(v, dict):
                        lines.append(f"    {k}:")
                        for hk, hv in v.items():
                            lines.append(f'      "{hk}": {hv}')
                    elif isinstance(v, list):
                        lines.append("    %s: [%s]" % (k, ", ".join(f'"{x}"' for x in v)))
                    else:
                        lines.append(f"    {k}: {v}")
    lines += ["", "excluded:", "  organelle_contigs: [chrM]"]
    if extra:
        lines += [""] + extra
    return _write(os.path.join(d, "md.yaml"), "\n".join(lines) + "\n")


def _args(metadata, outdir, skip_resources=True):
    class A:
        pass
    a = A()
    a.metadata = metadata
    a.outdir = outdir
    a.skip_resources = skip_resources
    return a


def _run(tmp, **kw):
    """Load metadata, run validate, return the ModuleResult."""
    md_path = _meta(tmp, **kw)
    outdir = os.path.join(str(tmp), "out")
    os.makedirs(outdir, exist_ok=True)
    cfg = _cfg(taxdump=_taxdump(os.path.join(str(tmp), "taxdump")))
    return V.run(_args(md_path, outdir), cfg, None, None)


def _codes(res):
    return [f.reason_code for f in res.findings if f.reason_code]


def _by_id(res, check_id):
    return [f for f in res.findings if f.check_id == check_id]


# ── the happy path ──────────────────────────────────────────────────────────

def test_clean_graph_passes(tmp_path):
    res = _run(tmp_path)
    assert res.module == "validate"
    assert "E_TAXID_MISMATCH" not in _codes(res)
    assert _by_id(res, "VALIDATE.GRAPH.FORMAT")[0].status is Status.PASS
    assert _by_id(res, "VALIDATE.SAMPLES.SET")[0].status is Status.PASS
    assert _by_id(res, "VALIDATE.REFERENCE.IN_GRAPH")[0].status is Status.PASS


def test_paths_are_counted(tmp_path):
    res = _run(tmp_path)
    f = _by_id(res, "VALIDATE.GRAPH.PATHS")[0]
    assert f.status is Status.PASS
    assert f.observed == 3                      # CHM13#0#chr1 + two samples


def test_metrics_record_branches_and_samples(tmp_path):
    res = _run(tmp_path)
    b = res.metrics["branches"]
    assert b["has_reference_path"] is True
    assert b["has_graph_paths"] is True
    assert b["qc2_probe"] is True
    assert b["qc3"] is False                    # no assembly declared
    assert res.metrics["samples"]["declared"] == ["HG1", "HG2"]
    assert set(res.metrics["samples"]["in_graph"]) == {"CHM13", "HG1", "HG2"}


def test_reference_is_not_reported_as_an_extra_sample(tmp_path):
    # CHM13 is in the graph and declared as the reference, not as a sample
    res = _run(tmp_path)
    assert "E_SAMPLE_EXTRA_IN_GRAPH" not in _codes(res)


# ── species / taxonomy ──────────────────────────────────────────────────────

def test_taxid_mismatch_fails(tmp_path):
    res = _run(tmp_path, taxid=562, species="Homo sapiens")
    f = _by_id(res, "VALIDATE.SPECIES.TAXID")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_TAXID_MISMATCH"
    assert "Escherichia coli" in f.message


def test_unknown_taxid_fails(tmp_path):
    res = _run(tmp_path, taxid=999999)
    assert _by_id(res, "VALIDATE.SPECIES.TAXID")[0].reason_code == "E_TAXID_MISMATCH"


def test_missing_taxdump_fails(tmp_path):
    md_path = _meta(tmp_path)
    outdir = os.path.join(str(tmp_path), "out")
    os.makedirs(outdir, exist_ok=True)
    res = V.run(_args(md_path, outdir), _cfg(taxdump=""), None, None)
    f = _by_id(res, "VALIDATE.SPECIES.TAXDUMP")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_TAXDUMP_MISSING"


def test_taxdump_pointing_at_a_missing_directory_fails(tmp_path):
    md_path = _meta(tmp_path)
    outdir = os.path.join(str(tmp_path), "out")
    os.makedirs(outdir, exist_ok=True)
    res = V.run(_args(md_path, outdir),
                _cfg(taxdump=os.path.join(str(tmp_path), "nope")), None, None)
    assert "E_TAXDUMP_MISSING" in _codes(res)


# ── graph file ──────────────────────────────────────────────────────────────

def test_missing_graph_fails(tmp_path):
    d = str(tmp_path)
    md_path = _write(os.path.join(d, "md.yaml"), (
        "schema_version: 1\nspecies:\n  name: Homo sapiens\n  taxid: 9606\n"
        "graph:\n  file: absent.gfa\n  format: auto\nnaming:\n  scheme: pansn\n"
        "samples:\n  - name: HG1\n"))
    outdir = os.path.join(d, "out")
    os.makedirs(outdir, exist_ok=True)
    res = V.run(_args(md_path, outdir),
                _cfg(taxdump=_taxdump(os.path.join(d, "taxdump"))), None, None)
    f = _by_id(res, "VALIDATE.GRAPH.FILE")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_GRAPH_MISSING"
    # no graph means no path checks, but the run still completes
    assert res.metrics["graph"] is None


def test_empty_graph_file_fails(tmp_path):
    res = _run(tmp_path, graph_text="")
    assert "E_GRAPH_MISSING" in _codes(res)


def test_unrecognised_format_fails(tmp_path):
    res = _run(tmp_path, graph_text="this is not a graph at all\n")
    assert "E_FORMAT_UNKNOWN" in _codes(res)


def test_declared_format_that_disagrees_warns(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "graph.gfa"), GFA)
    md_path = _write(os.path.join(d, "md.yaml"), (
        "schema_version: 1\nspecies:\n  name: Homo sapiens\n  taxid: 9606\n"
        "graph:\n  file: graph.gfa\n  format: gfa1.1\nnaming:\n  scheme: pansn\n"
        "samples:\n  - name: HG1\n  - name: HG2\n"))
    outdir = os.path.join(d, "out")
    os.makedirs(outdir, exist_ok=True)
    res = V.run(_args(md_path, outdir),
                _cfg(taxdump=_taxdump(os.path.join(d, "taxdump"))), None, None)
    f = _by_id(res, "VALIDATE.GRAPH.FORMAT_DECLARED")[0]
    assert f.status is Status.WARN
    assert f.observed == "gfa1.1" and f.threshold == "gfa1.0"


# ── paths / naming ──────────────────────────────────────────────────────────

def test_names_no_scheme_can_parse_is_a_fail(tmp_path):
    # The design makes this FAIL: a scheme that attributes nothing means every
    # per-sample step downstream silently loses its sample.
    res = _run(tmp_path, graph_text=GFA_BAD_NAMES, samples=["HG1"], reference=None)
    f = _by_id(res, "VALIDATE.NAMING")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_NAMING_NO_MATCH"


def test_partially_unparsed_names_warn(tmp_path):
    # Some samples are known, so the per-sample checks still mean something:
    # this is a warning, not the "scheme matches nothing" failure.
    gfa = GFA + "P\tnotpansn\ts1\t*\n"
    res = _run(tmp_path, graph_text=gfa)
    f = _by_id(res, "VALIDATE.NAMING")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "W_NAMING_PARTIAL"
    assert f.observed == 1


def test_graph_without_path_lines_warns(tmp_path):
    res = _run(tmp_path, graph_text=GFA_NO_PATHS, reference=None)
    assert "W_NO_PATHS_RGFA" in _codes(res)
    assert res.metrics["paths"] is None


def test_odgi_reports_paths_unreadable_not_rgfa(tmp_path):
    # An ODGI graph must not be described as an rGFA: the fix is different.
    d = str(tmp_path)
    _write(os.path.join(d, "graph.og"), "not really odgi\n")
    md_path = _write(os.path.join(d, "md.yaml"), (
        "schema_version: 1\nspecies:\n  name: Homo sapiens\n  taxid: 9606\n"
        "graph:\n  file: graph.og\n  format: auto\nnaming:\n  scheme: pansn\n"
        "samples:\n  - name: HG1\n"))
    outdir = os.path.join(d, "out")
    os.makedirs(outdir, exist_ok=True)
    res = V.run(_args(md_path, outdir),
                _cfg(taxdump=_taxdump(os.path.join(d, "taxdump"))), None, None)
    codes = _codes(res)
    assert "W_PATHS_UNREADABLE" in codes
    assert "W_NO_PATHS_RGFA" not in codes


# ── rGFA ────────────────────────────────────────────────────────────────────

def test_rgfa_backbone_is_reconstructed(tmp_path):
    res = _run(tmp_path, graph_text=RGFA, samples=["HG1"], reference=None)
    f = _by_id(res, "VALIDATE.RGFA.BACKBONE")[0]
    assert f.status is Status.PASS
    assert f.observed == 1                      # one stable sequence
    # the reference-only caveat is reported, not a generic "no paths"
    assert "W_RGFA_PROBE_REFERENCE_ONLY" in _codes(res)
    assert res.metrics["rgfa_backbone"]["ok"] is True


def test_rgfa_backbone_length_is_the_sum_of_rank0_segments(tmp_path):
    res = _run(tmp_path, graph_text=RGFA, samples=["HG1"], reference=None)
    assert res.metrics["rgfa_backbone"]["lengths"]["chr1"] == 40


def test_broken_rgfa_backbone_fails(tmp_path):
    res = _run(tmp_path, graph_text=RGFA_BROKEN, samples=["HG1"], reference=None)
    f = _by_id(res, "VALIDATE.RGFA.BACKBONE")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_RGFA_BACKBONE_BROKEN"
    assert res.metrics["rgfa_backbone"]["ok"] is False


def test_rgfa_does_not_claim_sample_paths(tmp_path):
    res = _run(tmp_path, graph_text=RGFA, samples=["HG1"], reference=None)
    assert res.metrics["branches"]["has_graph_paths"] is False


# ── samples ─────────────────────────────────────────────────────────────────

def test_sample_missing_from_graph_fails(tmp_path):
    res = _run(tmp_path, samples=["HG1", "HG2", "HG3"])
    f = _by_id(res, "VALIDATE.SAMPLES.MISSING")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_SAMPLE_MISSING_IN_GRAPH"
    assert "HG3" in f.message


def test_extra_sample_in_graph_fails(tmp_path):
    res = _run(tmp_path, samples=["HG1"])
    f = _by_id(res, "VALIDATE.SAMPLES.EXTRA")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_SAMPLE_EXTRA_IN_GRAPH"
    assert "HG2" in f.message


def test_sample_names_are_matched_case_insensitively(tmp_path):
    res = _run(tmp_path, samples=["hg1", "HG2"])
    assert "E_SAMPLE_MISSING_IN_GRAPH" not in _codes(res)
    assert "E_SAMPLE_EXTRA_IN_GRAPH" not in _codes(res)


def test_haplotype_set_mismatch_fails(tmp_path):
    res = _run(tmp_path, samples=[{"name": "HG1", "haplotypes": ["1", "2"]},
                                  "HG2"])
    f = _by_id(res, "VALIDATE.SAMPLES.HAPLOTYPES")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_HAPLOTYPE_COUNT_MISMATCH"
    assert f.scope["sample"] == "HG1"
    assert f.observed == ["1"] and f.threshold == ["1", "2"]


def test_ploidy_mismatch_warns(tmp_path):
    res = _run(tmp_path, samples=[{"name": "HG1", "ploidy": 2}, "HG2"])
    f = _by_id(res, "VALIDATE.SAMPLES.HAPLOTYPES")[0]
    assert f.status is Status.WARN
    assert f.observed == 1 and f.threshold == 2


def test_reference_hap_zero_is_not_counted_as_a_sample_haplotype(tmp_path):
    # CHM13 has only HAP 0; if it were declared as a sample it must not be
    # reported as having zero haplotypes because of the reference path
    res = _run(tmp_path, samples=["CHM13", "HG1", "HG2"])
    assert not _by_id(res, "VALIDATE.SAMPLES.HAPLOTYPES")


# ── reference ───────────────────────────────────────────────────────────────

def test_declared_reference_absent_from_graph_fails(tmp_path):
    res = _run(tmp_path, reference="NOSUCH")
    f = _by_id(res, "VALIDATE.REFERENCE.IN_GRAPH")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_SAMPLE_MISSING_IN_GRAPH"


def test_no_reference_declared_warns(tmp_path):
    res = _run(tmp_path, reference=None)
    f = _by_id(res, "VALIDATE.REFERENCE.DECLARED")[0]
    assert f.status is Status.WARN
    assert res.metrics["branches"]["qc2_probe"] is False


def test_missing_reference_fasta_fails(tmp_path):
    # Declared but absent: the declaration is wrong and nothing else reads it
    res = _run(tmp_path, ref_fasta="absent.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.FASTA")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_REFERENCE_FASTA_MISSING"


def test_reference_length_mismatch_warns(tmp_path):
    # graph reference path = 60 bp (s1+s2+s3), FASTA is 600 bp -> 90% apart
    d = str(tmp_path)
    fa = _write(os.path.join(d, "ref.fa"), ">chr1\n" + "ACGT" * 150 + "\n")
    res = _run(tmp_path, ref_fasta="ref.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.LENGTH")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "W_REFERENCE_LENGTH_MISMATCH"
    assert f.observed == 60 and f.threshold == 600


def test_reference_length_match_passes(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "ref.fa"), ">chr1\n" + "A" * 60 + "\n")
    res = _run(tmp_path, ref_fasta="ref.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.LENGTH")[0]
    assert f.status is Status.PASS
    assert f.observed == 60


def test_reference_length_uses_fai_when_present(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "ref.fa"), ">chr1\n" + "A" * 60 + "\n")
    _write(os.path.join(d, "ref.fa.fai"), "chr1\t60\t6\t60\t61\n")
    res = _run(tmp_path, ref_fasta="ref.fa")
    assert _by_id(res, "VALIDATE.REFERENCE.FASTA")[0].status is Status.PASS


def test_reference_path_visiting_an_unknown_segment_fails(tmp_path):
    gfa = GFA.replace("P\tCHM13#0#chr1\ts1,s2,s3\t*",
                      "P\tCHM13#0#chr1\ts1,s2,ghost\t*")
    d = str(tmp_path)
    _write(os.path.join(d, "ref.fa"), ">chr1\n" + "A" * 60 + "\n")
    res = _run(tmp_path, graph_text=gfa, ref_fasta="ref.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.LENGTH")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_PATH_LENGTH_MISMATCH"


def test_reference_length_is_checked_against_the_rgfa_backbone(tmp_path):
    # An rGFA's reference IS the rank-0 backbone, so its length is known and the
    # check is worth running rather than reported as NA.
    d = str(tmp_path)
    _write(os.path.join(d, "ref.fa"), ">chr1\n" + "A" * 40 + "\n")
    res = _run(tmp_path, graph_text=RGFA, samples=["HG1"], reference="CHM13",
               ref_fasta="ref.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.LENGTH")[0]
    assert f.status is Status.PASS
    assert f.observed == 40 and f.threshold == 40


def test_rgfa_reference_length_mismatch_warns(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "ref.fa"), ">chr1\n" + "A" * 400 + "\n")
    res = _run(tmp_path, graph_text=RGFA, samples=["HG1"], reference="CHM13",
               ref_fasta="ref.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.LENGTH")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "W_REFERENCE_LENGTH_MISMATCH"
    assert f.observed == 40 and f.threshold == 400


def test_reference_length_is_na_when_the_backbone_is_broken(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "ref.fa"), ">chr1\n" + "A" * 40 + "\n")
    res = _run(tmp_path, graph_text=RGFA_BROKEN, samples=["HG1"], reference="CHM13",
               ref_fasta="ref.fa")
    f = _by_id(res, "VALIDATE.REFERENCE.LENGTH")[0]
    assert f.status is Status.NA
    assert f.reason_code == "NA_REFERENCE_LENGTH_UNAVAILABLE"


# ── assemblies ──────────────────────────────────────────────────────────────

def test_no_assembly_is_na_not_a_failure(tmp_path):
    res = _run(tmp_path)
    f = _by_id(res, "VALIDATE.ASSEMBLY.NONE")[0]
    assert f.status is Status.NA
    assert f.reason_code == "NA_NO_ASSEMBLY"


def test_missing_assembly_file_fails(tmp_path):
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"1": "absent.fa"}},
                                  "HG2"])
    f = _by_id(res, "VALIDATE.ASSEMBLY.FILE")[0]
    assert f.status is Status.FAIL
    assert f.reason_code == "E_ASSEMBLY_MISSING"
    assert f.scope["sample"] == "HG1" and f.scope["hap"] == "1"


def test_empty_assembly_file_fails(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "a.fa"), "")
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"1": "a.fa"}}, "HG2"])
    assert "E_ASSEMBLY_MISSING" in _codes(res)


def test_assembly_haplotype_with_no_graph_path_warns(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "a.fa"), ">chr1\nACGT\n")
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"2": "a.fa"}}, "HG2"])
    f = _by_id(res, "VALIDATE.ASSEMBLY.PATHS")[0]
    assert f.status is Status.WARN
    assert f.reason_code == "W_ASSEMBLY_PATH_UNMATCHED"


def test_assembly_matched_to_graph_paths_passes(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "a.fa"), ">chr1\nACGT\n")
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"1": "a.fa"}}, "HG2"])
    f = _by_id(res, "VALIDATE.ASSEMBLY.PATHS")[0]
    assert f.status is Status.PASS
    assert f.observed == 1


# ── databases ───────────────────────────────────────────────────────────────

def test_missing_required_database_fails(tmp_path):
    res = _run(tmp_path)
    fails = [f for f in res.findings
             if f.reason_code == "E_DB_MISSING" and f.status is Status.FAIL]
    # sylph_gtdb/sylph_euk/fcs_gx/univec are unconfigured here
    assert {f.check_id for f in fails} >= {"VALIDATE.DB.SYLPH_GTDB"}
    assert res.metrics["required_databases"] == ["taxdump", "sylph_gtdb",
                                                "sylph_euk", "fcs_gx", "univec"]


def test_rgfa_backbone_requires_the_qc2_databases(tmp_path):
    # The backbone IS the reference for an rGFA, so the probe branch runs and
    # the FCS-GX database must be required even without a declared reference.
    res = _run(tmp_path, graph_text=RGFA, samples=["HG1"], reference=None)
    assert "fcs_gx" in res.metrics["required_databases"]
    assert res.metrics["branches"]["qc2_probe"] is True
    assert res.metrics["branches"]["has_reference_path"] is True


def test_broken_rgfa_backbone_does_not_require_qc2(tmp_path):
    # Nothing was reconstructed, so there is no reference to probe.
    res = _run(tmp_path, graph_text=RGFA_BROKEN, samples=["HG1"], reference=None)
    assert "fcs_gx" not in res.metrics["required_databases"]
    assert res.metrics["branches"]["qc2_probe"] is False


def test_no_reference_path_does_not_require_fcs_gx(tmp_path):
    # A run that never reaches QC2 must not be told to fetch 464 GiB
    res = _run(tmp_path, reference=None)
    assert "fcs_gx" not in res.metrics["required_databases"]
    assert "univec" not in res.metrics["required_databases"]
    ids = {f.check_id for f in res.findings if f.reason_code == "E_DB_MISSING"}
    assert "VALIDATE.DB.FCS_GX" not in ids


def test_unused_databases_are_listed_as_na(tmp_path):
    res = _run(tmp_path)
    f = _by_id(res, "VALIDATE.DB.UNUSED")[0]
    assert f.status is Status.NA
    assert "sylph_viral" in f.observed


def test_optional_database_absent_is_na_not_fail(tmp_path):
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"1": "a.fa"}}, "HG2"])
    d = str(tmp_path)
    _write(os.path.join(d, "a.fa"), ">chr1\nACGT\n")
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"1": "a.fa"}}, "HG2"])
    viral = [f for f in res.findings if f.check_id == "VALIDATE.DB.SYLPH_VIRAL"]
    # viral is optional and not in the required list at all, so no finding
    assert not viral


def test_configured_database_passes(tmp_path):
    d = str(tmp_path)
    gtdb = _write(os.path.join(d, "gtdb.syldb"), "x")
    md_path = _meta(tmp_path)
    outdir = os.path.join(d, "out")
    os.makedirs(outdir, exist_ok=True)
    cfg = _cfg(taxdump=_taxdump(os.path.join(d, "taxdump")), sylph_gtdb=gtdb)
    res = V.run(_args(md_path, outdir), cfg, None, None)
    f = _by_id(res, "VALIDATE.DB.SYLPH_GTDB")[0]
    assert f.status is Status.PASS
    assert f.observed == gtdb


def test_assembly_run_requires_genome_size(tmp_path):
    d = str(tmp_path)
    _write(os.path.join(d, "a.fa"), ">chr1\nACGT\n")
    res = _run(tmp_path, samples=[{"name": "HG1", "assembly": {"1": "a.fa"}}, "HG2"])
    assert "genome_size" in res.metrics["required_databases"]


# ── resources ───────────────────────────────────────────────────────────────

def test_resource_estimate_is_produced(tmp_path):
    d = str(tmp_path)
    md_path = _meta(tmp_path)
    outdir = os.path.join(d, "out")
    os.makedirs(outdir, exist_ok=True)
    cfg = _cfg(taxdump=_taxdump(os.path.join(d, "taxdump")))
    res = V.run(_args(md_path, outdir, skip_resources=False), cfg, None, None)
    est = res.metrics["resources"]
    assert est["peak_memory_gb"] > 0
    assert est["total_hours"] > 0
    assert "qc2" in est["memory_gb"]           # a reference path is declared
    assert "qc3" not in est["memory_gb"]        # no assembly declared


def test_resource_estimate_skips_qc2_without_reference(tmp_path):
    d = str(tmp_path)
    md_path = _meta(tmp_path, reference=None)
    outdir = os.path.join(d, "out")
    os.makedirs(outdir, exist_ok=True)
    cfg = _cfg(taxdump=_taxdump(os.path.join(d, "taxdump")))
    res = V.run(_args(md_path, outdir, skip_resources=False), cfg, None, None)
    assert "qc2" not in res.metrics["resources"]["memory_gb"]


def test_skip_resources_omits_the_estimate(tmp_path):
    res = _run(tmp_path)
    assert "resources" not in res.metrics


def test_result_is_json_serialisable(tmp_path):
    res = _run(tmp_path)
    text = json.dumps(res.to_dict(), ensure_ascii=False)
    assert "VALIDATE.GRAPH.FORMAT" in text


# ── every reason code the module emits must exist in both catalogues ────────

def test_every_emitted_code_is_translated(tmp_path):
    from pgqc import i18n
    seen = set()
    cases = [
        dict(taxid=562),                                    # E_TAXID_MISMATCH
        dict(graph_text="nope\n"),                          # E_FORMAT_UNKNOWN
        dict(samples=["HG1", "HG2", "HG3"]),                # E_SAMPLE_MISSING_IN_GRAPH
        dict(samples=["HG1"]),                              # E_SAMPLE_EXTRA_IN_GRAPH
        dict(samples=[{"name": "HG1", "haplotypes": ["1", "2"]}, "HG2"]),
        dict(graph_text=GFA_BAD_NAMES, samples=["HG1"], reference=None),
        dict(graph_text=GFA_NO_PATHS, reference=None),      # W_NO_PATHS_RGFA
        dict(graph_text=RGFA, samples=["HG1"], reference=None),
        dict(graph_text=RGFA_BROKEN, samples=["HG1"], reference=None),
        dict(ref_fasta="absent.fa"),                        # E_REFERENCE_FASTA_MISSING
        dict(graph_text=RGFA, samples=["HG1"], reference="CHM13", ref_fasta="r.fa"),
        dict(samples=[{"name": "HG1", "assembly": {"1": "absent.fa"}}, "HG2"]),
    ]
    for kw in cases:
        d = os.path.join(str(tmp_path), "c%d" % len(seen))
        os.makedirs(d, exist_ok=True)
        if kw.get("ref_fasta") == "r.fa":
            _write(os.path.join(d, "r.fa"), ">chr1\n" + "A" * 40 + "\n")
        seen |= set(_codes(_run(_PathLike(d), **kw)))

    # plus the ones only reachable through a direct call
    d = str(tmp_path)
    md_path = _meta(tmp_path)
    outdir = os.path.join(d, "out2")
    os.makedirs(outdir, exist_ok=True)
    seen |= set(_codes(V.run(_args(md_path, outdir), _cfg(taxdump=""), None, None)))

    assert seen, "no reason codes were collected -- the cases are wrong"
    known = set(i18n.reason_codes("en"))
    unknown = seen - known
    assert not unknown, f"validate emits codes with no catalogue entry: {sorted(unknown)}"
    for code in sorted(seen):
        for lang in ("en", "zh"):
            entry = i18n.entry(code, lang)
            assert entry is not None, (code, lang)
            assert entry["title"], (code, lang, "empty title")


class _PathLike:
    """A path that behaves like a pytest tmp_path for _meta()."""

    def __init__(self, p):
        self._p = p

    def __str__(self):
        return self._p

    def __fspath__(self):
        return self._p
