"""Tests for ``pgqc qc3``.

KMC, sourmash and vg are all absent here, so the parts that can be exercised
for real are the ones that need none of them: the length-ratio gate, the
assembly identity cross-check, the status mapping of a measured score, the
score-only summary, and the branch decisions the engine makes.  Everything that
needs a tool is asserted through the finding it produces, never by pretending
the tool ran.
"""

import json
import os

import pytest

from pgqc import config as config_mod
from pgqc import i18n
from pgqc.modules import qc3 as Q3
from pgqc.status import Status

# ── fixtures ────────────────────────────────────────────────────────────────


def _fasta(path, records):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    return path


def _metadata(tmp_path, assembly=None, sample="HG1", hap="1"):
    asm = ""
    if assembly:
        asm = (f"    assembly:\n      \"{hap}\": {assembly}\n")
    text = (
        "schema_version: 1\n"
        "species:\n"
        "  name: Homo sapiens\n"
        "  taxid: 9606\n"
        "graph:\n"
        "  file: graph.gfa\n"
        "samples:\n"
        f"  - name: {sample}\n"
        "    ploidy: 1\n"
        f"    haplotypes: ['{hap}']\n"
        f"{asm}"
    )
    path = os.path.join(str(tmp_path), "meta.yaml")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    with open(os.path.join(str(tmp_path), "graph.gfa"), "w") as fh:
        fh.write("H\tVN:Z:1.0\n")
    return path


def _prepare(outdir, products):
    pdir = os.path.join(outdir, "prepare")
    os.makedirs(pdir, exist_ok=True)
    with open(os.path.join(pdir, "prepare_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"products": products, "verifications": []}, fh)


def _paths_table(outdir, rows):
    """rows: (sample, hap, contig, length, path)."""
    pdir = os.path.join(outdir, "prepare")
    os.makedirs(pdir, exist_ok=True)
    path = os.path.join(pdir, "paths.tsv")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample\thap\tcontig\tlength\tpath\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    return path


class _Args:
    def __init__(self, metadata, outdir):
        self.metadata = metadata
        self.outdir = outdir


class _Log:
    def info(self, *a, **k):
        pass

    warning = error = debug = info


def _cfg(**over):
    cfg = config_mod.load(apply_env=False)
    for k, v in over.items():
        cfg["qc3"][k] = v
    return cfg


def _run(tmp_path, cfg=None, md=None, out=None):
    out = out or os.path.join(str(tmp_path), "out")
    os.makedirs(out, exist_ok=True)
    return Q3.run(_Args(md, out), cfg or _cfg(), _Log(), None)


def _by_check(res, check_id):
    return [f for f in res.findings if f.check_id == check_id]


# ── no assemblies ───────────────────────────────────────────────────────────

def test_without_assemblies_the_module_is_na(tmp_path):
    md = _metadata(tmp_path)
    res = _run(tmp_path, md=md)
    fs = _by_check(res, "QC3.ASM")
    assert len(fs) == 1
    assert fs[0].status is Status.NA
    assert fs[0].reason_code == "NA_NO_ASSEMBLY"


def test_without_prepare_output_it_says_so(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "HG1_h1.fa"), [("c1", "ACGT" * 40)])
    md = _metadata(tmp_path, assembly=asm)
    res = _run(tmp_path, md=md)
    fs = _by_check(res, "QC3.PREPARE")
    assert fs and fs[0].status is Status.SKIPPED
    assert "prepare" in fs[0].action


def test_declared_assembly_that_does_not_exist_fails(tmp_path):
    md = _metadata(tmp_path, assembly="absent.fa")
    out = os.path.join(str(tmp_path), "out")
    os.makedirs(out, exist_ok=True)
    _prepare(out, {})
    res = _run(tmp_path, md=md, out=out)
    fs = _by_check(res, "QC3.ASM.FILE")
    assert fs and fs[0].status is Status.FAIL
    assert fs[0].reason_code == "E_ASSEMBLY_MISSING"


def test_missing_assembly_index_without_samtools_is_skipped(tmp_path, monkeypatch):
    asm = _fasta(os.path.join(str(tmp_path), "HG1_h1.fa"), [("c1", "ACGT" * 40)])
    md = _metadata(tmp_path, assembly=asm)
    out = os.path.join(str(tmp_path), "out")
    os.makedirs(out, exist_ok=True)
    _prepare(out, {})
    monkeypatch.setattr(Q3.runner, "which", lambda c: None)
    res = _run(tmp_path, md=md, out=out)
    fs = _by_check(res, "QC3.ASM.INDEX")
    assert fs and fs[0].status is Status.SKIPPED
    assert "samtools faidx" in fs[0].action


# ── graph side ──────────────────────────────────────────────────────────────

def test_sample_missing_from_the_path_table_fails(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "HG1_h1.fa"), [("c1", "ACGT" * 40)])
    with open(asm + ".fai", "w") as fh:
        fh.write("c1\t160\t6\t60\t61\n")
    md = _metadata(tmp_path, assembly=asm)
    out = os.path.join(str(tmp_path), "out")
    os.makedirs(out, exist_ok=True)
    paths = _paths_table(out, [("HG2", "1", "chr1", 160, "HG2#1#chr1")])
    _prepare(out, {"paths.tsv": {"path": paths, "kind": "table"}})

    res = _run(tmp_path, md=md, out=out)
    fs = _by_check(res, "QC3.GRAPH.PATHS")
    assert fs and fs[0].status is Status.FAIL
    # An NA_ code with a FAIL status would misreport a real contradiction.
    assert fs[0].reason_code == "E_SAMPLE_MISSING_IN_GRAPH"


def test_graph_haplotype_absent_and_unextractable_is_skipped(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "HG1_h1.fa"), [("c1", "ACGT" * 40)])
    with open(asm + ".fai", "w") as fh:
        fh.write("c1\t160\t6\t60\t61\n")
    md = _metadata(tmp_path, assembly=asm)
    out = os.path.join(str(tmp_path), "out")
    os.makedirs(out, exist_ok=True)
    paths = _paths_table(out, [("HG1", "1", "chr1", 160, "HG1#1#chr1")])
    _prepare(out, {"paths.tsv": {"path": paths, "kind": "table"}})

    res = _run(tmp_path, md=md, out=out)
    fs = _by_check(res, "QC3.GRAPH.FASTA")
    assert fs and fs[0].status is Status.SKIPPED
    assert "keep-fa" in fs[0].action


# ── length ratio gate ───────────────────────────────────────────────────────

def _length_setup(tmp_path, graph_bp, asm_bp, sample="HG1", hap="1",
                  asm_name=None):
    """A kept graph haplotype and an assembly of the given sizes."""
    out = os.path.join(str(tmp_path), "out")
    hapdir = os.path.join(out, "prepare", "haplotypes")
    os.makedirs(hapdir, exist_ok=True)

    stem = f"{sample}_h{hap}"
    graph_fa = _fasta(os.path.join(hapdir, f"{stem}.fa"),
                      [("p1", "A" * graph_bp)])
    asm = _fasta(os.path.join(str(tmp_path), asm_name or f"{stem}.fa"),
                 [("c1", "C" * asm_bp)])
    with open(asm + ".fai", "w") as fh:
        fh.write(f"c1\t{asm_bp}\t5\t60\t61\n")

    _prepare(out, {
        f"haplotypes/{stem}.fa": {"path": graph_fa, "kind": "fasta"},
        "paths.tsv": {"path": _paths_table(
            out, [(sample, hap, "chr1", graph_bp, f"{sample}#{hap}#chr1")]),
            "kind": "table"},
    })
    return out, _metadata(tmp_path, assembly=asm, sample=sample, hap=hap)


def test_matching_lengths_pass_the_gate(tmp_path):
    out, md = _length_setup(tmp_path, 1000, 1000)
    findings = []
    ok, info = Q3._step_length_ratio(
        os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa"),
        os.path.join(str(tmp_path), "HG1_h1.fa"), _cfg(), "HG1", "1",
        findings, "en")
    assert ok
    assert info["ratio"] == 1.0
    assert findings[0].status is Status.PASS


def test_diploid_sized_assembly_fails_the_gate(tmp_path):
    # Just over 2x is the merged-diploid signature: the comparison would be
    # meaningless.  Exactly 2.0 is inside the closed interval -- see below.
    out, md = _length_setup(tmp_path, 1000, 2100)
    findings = []
    ok, info = Q3._step_length_ratio(
        os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa"),
        os.path.join(str(tmp_path), "HG1_h1.fa"), _cfg(), "HG1", "1",
        findings, "en")
    assert not ok
    assert findings[0].status is Status.FAIL
    assert findings[0].reason_code == "E_LENGTH_RATIO"
    # the caller's own sentence must survive the catalogue template
    assert "diploid" in findings[0].message
    assert "2100" in findings[0].message


def test_ratio_of_exactly_two_passes_the_gate_but_warns(tmp_path):
    # Design §5.5 makes the interval closed, so 2.0 is not a gate failure --
    # but a merged diploid sits exactly here, so it must not pass silently.
    out, md = _length_setup(tmp_path, 1000, 2000)
    findings = []
    ok, info = Q3._step_length_ratio(
        os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa"),
        os.path.join(str(tmp_path), "HG1_h1.fa"), _cfg(), "HG1", "1",
        findings, "en")
    assert ok
    assert info["ratio"] == 2.0
    warn = [f for f in findings
            if f.reason_code == "W_LENGTH_RATIO_DIPLOID_SUSPECT"]
    assert len(warn) == 1
    assert warn[0].status is Status.WARN
    assert any(f.status is Status.PASS for f in findings)


def test_ratio_below_the_suspect_line_does_not_warn(tmp_path):
    out, md = _length_setup(tmp_path, 1000, 1200)
    findings = []
    ok, _info = Q3._step_length_ratio(
        os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa"),
        os.path.join(str(tmp_path), "HG1_h1.fa"), _cfg(), "HG1", "1",
        findings, "en")
    assert ok
    assert not [f for f in findings
                if f.reason_code == "W_LENGTH_RATIO_DIPLOID_SUSPECT"]


def test_truncated_assembly_fails_the_gate(tmp_path):
    out, md = _length_setup(tmp_path, 2000, 400)
    findings = []
    ok, _info = Q3._step_length_ratio(
        os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa"),
        os.path.join(str(tmp_path), "HG1_h1.fa"), _cfg(), "HG1", "1",
        findings, "en")
    assert not ok
    assert findings[0].reason_code == "E_LENGTH_RATIO"
    assert "truncated" in findings[0].message

def test_ratio_bounds_are_configuration(tmp_path):
    out, md = _length_setup(tmp_path, 1000, 2500)
    graph_fa = os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa")
    asm_fa = os.path.join(str(tmp_path), "HG1_h1.fa")

    findings = []
    ok, _ = Q3._step_length_ratio(graph_fa, asm_fa, _cfg(), "HG1", "1",
                                  findings, "en")
    assert not ok, "2.5x is outside the default [0.5, 2.0] gate"

    findings = []
    ok, _ = Q3._step_length_ratio(graph_fa, asm_fa, _cfg(length_ratio_max=3.0),
                                  "HG1", "1", findings, "en")
    assert ok, "the widened interval accepts it"
    # 2.5x is still past the diploid suspect line, so a WARN accompanies the pass
    assert any(f.status is Status.PASS for f in findings)
    assert any(f.reason_code == "W_LENGTH_RATIO_DIPLOID_SUSPECT" for f in findings)


def test_empty_graph_haplotype_fails_rather_than_dividing_by_zero(tmp_path):
    out, md = _length_setup(tmp_path, 0, 1000)
    findings = []
    ok, info = Q3._step_length_ratio(
        os.path.join(out, "prepare", "haplotypes", "HG1_h1.fa"),
        os.path.join(str(tmp_path), "HG1_h1.fa"), _cfg(), "HG1", "1",
        findings, "en")
    assert not ok
    assert info["ratio"] == 0.0
    assert findings[0].status is Status.FAIL


def test_gate_failure_stops_the_comparison(tmp_path):
    # A 2.1x assembly fails the gate and must not reach the score step at all.
    out, md = _length_setup(tmp_path, 1000, 2100)
    res = _run(tmp_path, md=md, out=out)
    assert _by_check(res, "QC3.LENGTH")[0].status is Status.FAIL
    assert not _by_check(res, "QC3.SCORE")
    assert not _by_check(res, "QC3.LOCALISE")
    assert "score" not in res.metrics["samples"]["HG1_h1"]


def test_ratio_two_warns_but_still_runs_the_comparison(tmp_path, monkeypatch):
    # Exactly 2.0 is inside the documented gate; it warns and proceeds.  With
    # no sourmash here the engine then falls back to KMC, and with no KMC
    # either the localise step is SKIPPED -- the point is that the length gate
    # did not stop the run.
    monkeypatch.setattr(Q3.runner, "which", lambda _name: None)
    out, md = _length_setup(tmp_path, 1000, 2000)
    res = _run(tmp_path, md=md, out=out)
    length_findings = _by_check(res, "QC3.LENGTH")
    assert any(f.reason_code == "W_LENGTH_RATIO_DIPLOID_SUSPECT"
               for f in length_findings)
    assert any(f.status is Status.PASS for f in length_findings)
    # it got past the gate: the engine decision and the localise attempt ran
    assert _by_check(res, "QC3.ENGINE"), "the engine step should have been reached"
    assert _by_check(res, "QC3.LOCALISE")[0].status is Status.SKIPPED


# ── assembly identity ───────────────────────────────────────────────────────

def test_correctly_named_assembly_raises_no_identity_warning(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "HG1_h1.fa"), [("c1", "ACGT" * 40)])
    findings = []
    Q3._check_assembly_identity(asm, "HG1", "1", "HG1_h1", findings, "en")
    assert not findings


def test_path_style_headers_are_accepted(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "maternal.fa"),
                 [("HG1#1#JAHAMB010000008.1", "ACGT" * 40)])
    findings = []
    Q3._check_assembly_identity(asm, "HG1", "1", "HG1_h1", findings, "en")
    assert not findings


def test_unrelated_assembly_name_without_headers_warns(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "mystery.fa"), [("c1", "ACGT" * 40)])
    findings = []
    Q3._check_assembly_identity(asm, "HG1", "1", "HG1_h1", findings, "en")
    assert len(findings) == 1
    assert findings[0].status is Status.WARN
    assert findings[0].reason_code == "W_HAPLOTYPE_NAME_MISMATCH"


def test_identity_warning_names_the_haplotypes_it_saw(tmp_path):
    asm = _fasta(os.path.join(str(tmp_path), "mystery.fa"),
                 [("HG1#2#chr1", "ACGT" * 40), ("HG1#2#chr2", "ACGT" * 40)])
    findings = []
    Q3._check_assembly_identity(asm, "HG1", "1", "HG1_h1", findings, "en")
    assert len(findings) == 1
    assert "2" in findings[0].message


# ── score status mapping ────────────────────────────────────────────────────

def test_score_above_the_threshold_passes():
    findings = []
    st = Q3._score_finding({"asm_in_graph": 0.97}, _cfg(), "HG1", "1",
                           findings, "en")
    assert st is Status.PASS


def test_score_in_the_warn_band_warns():
    findings = []
    st = Q3._score_finding({"asm_in_graph": 0.85}, _cfg(), "HG1", "1",
                           findings, "en")
    assert st is Status.WARN
    assert findings[0].reason_code == "W_GRAPH_ASM_BORDERLINE"


def test_score_below_the_warn_band_fails():
    findings = []
    st = Q3._score_finding({"asm_in_graph": 0.62}, _cfg(), "HG1", "1",
                           findings, "en")
    assert st is Status.FAIL
    assert findings[0].reason_code == "GRAPH_ASM_DIVERGENT"


def test_missing_score_value_is_a_failure_not_a_pass():
    findings = []
    st = Q3._score_finding({"asm_in_graph": None}, _cfg(), "HG1", "1",
                           findings, "en")
    assert st is Status.FAIL


def test_warn_band_is_configuration():
    # 0.85 is a WARN at the default 0.90 pass threshold; lowering the pass
    # threshold to 0.80 makes the same score a PASS.
    findings = []
    st = Q3._score_finding({"asm_in_graph": 0.85},
                           _cfg(graph_vs_assembly=0.80), "HG1", "1",
                           findings, "en")
    assert st is Status.PASS


def test_fail_band_is_configuration():
    # warn_threshold sets where WARN becomes FAIL.
    findings = []
    st = Q3._score_finding({"asm_in_graph": 0.62}, _cfg(warn_threshold=0.50),
                           "HG1", "1", findings, "en")
    assert st is Status.WARN
    assert findings[0].reason_code == "W_GRAPH_ASM_BORDERLINE"


# ── score-only summary ──────────────────────────────────────────────────────

def test_score_only_summary_says_no_localisation_was_attempted(tmp_path):
    path = os.path.join(str(tmp_path), "s.tsv")
    Q3._write_score_only_summary(path, "SCORE_ONLY", 0.9123)
    with open(path, encoding="utf-8") as fh:
        body = fh.read()
    assert "status\tSCORE_ONLY" in body
    assert "score\t0.9123" in body
    assert "graph_mismatch_bp\t0" in body


def test_score_only_summary_handles_a_missing_score(tmp_path):
    path = os.path.join(str(tmp_path), "s.tsv")
    Q3._write_score_only_summary(path, "INPUT_MISMATCH", None)
    with open(path, encoding="utf-8") as fh:
        assert "score\t\n" in fh.read()


# ── KMC record size ─────────────────────────────────────────────────────────

def test_kmc_record_size_matches_the_shell_estimate_for_k31():
    # qc3_v2.sh divides the .kmc_suf size by 12 for k=31.
    assert Q3._kmc_record_bytes(31) == 12


def test_kmc_record_size_scales_with_k():
    assert Q3._kmc_record_bytes(21) == (21 + 3) // 4 + 4


def test_absent_kmc_database_reads_as_zero_not_an_error(tmp_path):
    assert Q3._approx_kmers(os.path.join(str(tmp_path), "nope"), 31) == 0


# ── parameters ──────────────────────────────────────────────────────────────

def test_within_graph_is_reported_as_unimplemented(tmp_path):
    md = _metadata(tmp_path)
    res = _run(tmp_path, cfg=_cfg(within_graph=0.99), md=md)
    fs = _by_check(res, "QC3.PARAMS")
    assert fs and fs[0].status is Status.NA
    assert "within_graph" in fs[0].message


def test_within_graph_default_does_not_nag(tmp_path):
    md = _metadata(tmp_path)
    res = _run(tmp_path, md=md)
    assert not _by_check(res, "QC3.PARAMS")


# ── reason codes ────────────────────────────────────────────────────────────

def test_every_reason_code_qc3_emits_exists_in_both_languages(tmp_path):
    seen = set()

    # no assembly
    res = _run(tmp_path, md=_metadata(tmp_path))
    seen |= {f.reason_code for f in res.findings if f.reason_code}

    # missing assembly file
    d = tmp_path / "absent"
    d.mkdir()
    out = os.path.join(str(d), "out")
    os.makedirs(out, exist_ok=True)
    _prepare(out, {})
    res = _run(d, md=_metadata(d, assembly="absent.fa"), out=out)
    seen |= {f.reason_code for f in res.findings if f.reason_code}

    # length gate, both directions
    for i, (g, a) in enumerate(((1000, 1000), (1000, 2000), (2000, 400))):
        d = tmp_path / f"len{i}"
        d.mkdir()
        out, md = _length_setup(d, g, a)
        res = _run(d, md=md, out=out)
        seen |= {f.reason_code for f in res.findings if f.reason_code}

    # identity warning
    findings = []
    Q3._check_assembly_identity(
        _fasta(os.path.join(str(tmp_path), "mystery.fa"), [("c1", "ACGT")]),
        "HG1", "1", "HG1_h1", findings, "en")
    seen |= {f.reason_code for f in findings if f.reason_code}

    # score mapping
    for value in (0.97, 0.85, 0.62, None):
        findings = []
        Q3._score_finding({"asm_in_graph": value}, _cfg(), "HG1", "1",
                          findings, "en")
        seen |= {f.reason_code for f in findings if f.reason_code}

    # within_graph
    res = _run(tmp_path, cfg=_cfg(within_graph=0.99), md=_metadata(tmp_path))
    seen |= {f.reason_code for f in res.findings if f.reason_code}

    assert seen, "no reason codes collected -- the cases are wrong"
    known = set(i18n.reason_codes("en"))
    assert not (seen - known), f"uncatalogued: {sorted(seen - known)}"
    for code in sorted(seen):
        for lang in ("en", "zh"):
            entry = i18n.entry(code, lang)
            assert entry is not None and entry["title"], (code, lang)


def test_status_prefix_matches_the_reason_code(tmp_path):
    """An ``NA_``/``W_``/``E_`` code must not be paired with another status.

    This is the rule the QC1 audit found broken twice; it is checked here
    because QC3 introduces several new codes.
    """
    prefix_status = {"E_": Status.FAIL, "W_": Status.WARN, "NA_": Status.NA}
    findings = []
    for value in (0.97, 0.85, 0.62):
        Q3._score_finding({"asm_in_graph": value}, _cfg(), "HG1", "1",
                          findings, "en")
    d = tmp_path / "gate"
    d.mkdir()
    out, md = _length_setup(d, 1000, 2000)
    res = _run(d, md=md, out=out)
    findings.extend(res.findings)
    findings.extend([f for f in res.findings if f.reason_code])

    for f in findings:
        if not f.reason_code:
            continue
        for prefix, status in prefix_status.items():
            if f.reason_code.startswith(prefix):
                assert f.status is status, (f.reason_code, f.status)
