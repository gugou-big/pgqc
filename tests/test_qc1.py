"""Tests for ``pgqc qc1``.

The containment step is pure Python over sourmash's JSON signature format, so
unlike the sylph and vg steps it can be exercised end to end here: real
signature files on disk, the real script run as a subprocess, the real status
mapping.  The other steps are tested where they can be: the verdict parsing of
``compare_ref`` against the tokens the script prints, and the missing-dependency
path of the variant score against the real script's own message.
"""

import json
import os

import pytest

from pgqc import config as config_mod
from pgqc import i18n
from pgqc.modules import qc1 as Q
from pgqc.modules import _script as S
from pgqc.runner import CmdResult
from pgqc.status import Status

# ── fixtures ────────────────────────────────────────────────────────────────

#: max_hash for scaled=30000: 2**64 / 30000
MAX_HASH = (1 << 64) // 30000


def _sig(path, mins, ksize=31):
    """A sourmash signature in the layout ``qc1_containment.read_sig`` reads."""
    rec = {"ksize": ksize, "max_hash": MAX_HASH, "mins": sorted(mins)}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump([{"class": "SourmashSignature", "signatures": [rec]}], fh)
    return path


def _metadata(tmp_path, reference=False):
    ref = ""
    if reference:
        ref = "  reference:\n    name: CHM13\n    fasta: ref.fa\n"
    text = (
        "schema_version: 1\n"
        "species:\n"
        "  name: Homo sapiens\n"
        "  taxid: 9606\n"
        "graph:\n"
        "  file: graph.gfa\n"
        f"{ref}"
        "samples:\n"
        "  - name: HG1\n"
        "    ploidy: 1\n"
        "    haplotypes: ['1']\n"
    )
    path = os.path.join(str(tmp_path), "meta.yaml")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    # the graph file is never read by qc1 (it works off prepare products), but
    # the metadata refers to it and validate-style paths are resolved from it
    with open(os.path.join(str(tmp_path), "graph.gfa"), "w") as fh:
        fh.write("H\tVN:Z:1.0\n")
    return path


class _Args:
    def __init__(self, metadata, outdir):
        self.metadata = metadata
        self.outdir = outdir


class _Log:
    def info(self, *a, **k):
        pass

    warning = error = debug = info


def _prepare(outdir, sigs, products=None):
    """A minimal prepare output: a manifest plus the files it points at."""
    pdir = os.path.join(outdir, "prepare")
    os.makedirs(os.path.join(pdir, "sigs"), exist_ok=True)
    entries = {}
    for key, path in sigs:
        entries[key] = {"path": path, "kind": "sketch"}
    entries.update(products or {})
    with open(os.path.join(pdir, "prepare_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"products": entries, "verifications": []}, fh)
    return pdir


def _run(tmp_path, cfg_over=None, sigs=None, products=None, reference=False,
         ref_fasta=None):
    out = os.path.join(str(tmp_path), "out")
    os.makedirs(out, exist_ok=True)
    md = _metadata(tmp_path, reference=reference)
    cfg = config_mod.load(apply_env=False)
    if ref_fasta is not None:
        cfg["qc1"]["reference_fasta"] = ref_fasta
    for k, v in (cfg_over or {}).items():
        cfg["qc1"][k] = v
    if sigs is not None:
        _prepare(out, sigs, products)
    return Q.run(_Args(md, out), cfg, _Log(), None)


def _by_check(res, check_id):
    return [f for f in res.findings if f.check_id == check_id]


def _statuses(findings):
    return [f.status for f in findings]


# ── containment: the real script, end to end ────────────────────────────────

def _containment_setup(tmp_path, shares, min_hashes=1000):
    """One reference sketch (cached) and one sample per entry of ``shares``.

    ``shares`` maps a stem to the number of its 1,000 hashes that also occur in
    the reference, so containment comes out as exactly ``share / 1000``.
    """
    out = os.path.join(str(tmp_path), "out")
    qdir = os.path.join(out, "qc1")
    os.makedirs(qdir, exist_ok=True)

    ref = set(range(1, 2001))
    _sig(os.path.join(qdir, "qc1_ref.sig"), ref)

    ref_fa = os.path.join(str(tmp_path), "external_ref.fa")
    with open(ref_fa, "w", encoding="utf-8") as fh:
        fh.write(">chr1\nACGT\n")

    sigs = []
    for stem, n_shared in shares.items():
        sample = set(range(1, n_shared + 1)) | set(range(10_000, 11_000 - n_shared))
        path = _sig(os.path.join(out, "prepare", "sigs", f"{stem}.sig")
                    if os.path.isdir(os.path.join(out, "prepare", "sigs"))
                    else os.path.join(str(tmp_path), f"{stem}.sig"), sample)
        sigs.append((f"sigs/{stem}.sig", path))
    return out, ref_fa, sigs, min_hashes


def _run_containment(tmp_path, shares, **kw):
    out, ref_fa, sigs, min_hashes = _containment_setup(tmp_path, shares, **kw)
    md = _metadata(tmp_path)
    cfg = config_mod.load(apply_env=False)
    cfg["qc1"]["reference_fasta"] = ref_fa
    cfg["qc1"]["min_sketch_size"] = min_hashes
    # the manifest is written after the sketches, so the paths above exist
    _prepare(out, sigs)
    return Q.run(_Args(md, out), cfg, _Log(), None)


def test_clean_sample_passes_containment(tmp_path):
    res = _run_containment(tmp_path, {"HG1_h1": 1000})
    fs = _by_check(res, "QC1.CONTAINMENT")
    assert fs, res.findings
    assert fs[0].status is Status.PASS
    assert abs(fs[0].observed - 1.0) < 1e-9


def test_ten_percent_foreign_is_a_warning(tmp_path):
    # 0.90 sits between the warn (0.80) and pass (0.95) thresholds
    res = _run_containment(tmp_path, {"HG1_h1": 900})
    fs = _by_check(res, "QC1.CONTAINMENT")
    assert fs[0].status is Status.WARN
    assert fs[0].reason_code == "W_CONTAINMENT_BORDERLINE"
    assert abs(fs[0].observed - 0.9) < 1e-9


def test_thirty_percent_foreign_fails(tmp_path):
    res = _run_containment(tmp_path, {"HG1_h1": 700})
    fs = _by_check(res, "QC1.CONTAINMENT")
    assert fs[0].status is Status.FAIL
    assert fs[0].reason_code == "CONTAINMENT_LOW"


def test_small_sketch_is_reported_even_when_the_sample_passes(tmp_path):
    # 500 hashes is below the 1,000 this fixture asks for, and containment is
    # 1.0 -- the verdict must not hide the fact that it rests on few hashes.
    out = os.path.join(str(tmp_path), "out")
    qdir = os.path.join(out, "qc1")
    os.makedirs(qdir, exist_ok=True)
    _sig(os.path.join(qdir, "qc1_ref.sig"), set(range(1, 2001)))
    ref_fa = os.path.join(str(tmp_path), "external_ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(">chr1\nACGT\n")
    small = _sig(os.path.join(str(tmp_path), "small.sig"), set(range(1, 501)))
    _prepare(out, [("sigs/HG1_h1.sig", small)])

    cfg = config_mod.load(apply_env=False)
    cfg["qc1"]["reference_fasta"] = ref_fa
    cfg["qc1"]["min_sketch_size"] = 2000
    res = Q.run(_Args(_metadata(tmp_path), out), cfg, _Log(), None)

    assert _by_check(res, "QC1.CONTAINMENT")[0].status is Status.PASS
    small_fs = [f for f in res.findings if f.reason_code == "W_SMALL_SKETCH"]
    assert len(small_fs) == 1
    assert small_fs[0].observed == 500


def test_containment_metrics_carry_the_measured_values(tmp_path):
    res = _run_containment(tmp_path, {"HG1_h1": 950})
    rows = res.metrics["containment"]
    assert len(rows) == 1
    row = rows[0]
    assert row["sample"] == "HG1_h1"
    assert row["n_sample_hashes"] == 1000
    assert row["n_shared"] == 950
    assert abs(row["containment"] - 0.95) < 1e-6
    assert abs(row["foreign_fraction"] - 0.05) < 1e-6


def test_two_samples_get_independent_verdicts(tmp_path):
    res = _run_containment(tmp_path, {"HG1_h1": 1000, "HG2_h1": 600})
    fs = {f.scope.get("sample") or f.message.split(":")[0]: f for f in
          _by_check(res, "QC1.CONTAINMENT")}
    statuses = sorted(f.status.value for f in _by_check(res, "QC1.CONTAINMENT"))
    assert statuses == ["FAIL", "PASS"]
    assert len(res.metrics["containment"]) == 2


def test_containment_needs_an_external_reference(tmp_path):
    # Not the graph: containment of a sample in the pangenome that contains it
    # is circular.  Unset must be NA, never a pass.
    res = _run(tmp_path, sigs=[])
    fs = [f for f in res.findings
          if f.reason_code == "NA_NO_EXTERNAL_REFERENCE"]
    assert len(fs) == 1
    assert fs[0].status is Status.NA


def test_missing_external_reference_file_fails(tmp_path):
    res = _run(tmp_path, sigs=[], ref_fasta="/nonexistent/ref.fa")
    fs = _by_check(res, "QC1.CONTAINMENT")
    assert fs[0].status is Status.FAIL
    assert fs[0].reason_code == "E_DB_MISSING"


def test_no_sample_sketch_is_skipped_not_passed(tmp_path):
    ref_fa = os.path.join(str(tmp_path), "ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(">chr1\nACGT\n")
    res = _run(tmp_path, sigs=[], ref_fasta=ref_fa)
    fs = _by_check(res, "QC1.CONTAINMENT")
    assert fs[0].status is Status.SKIPPED
    assert "prepare" in fs[0].action


def test_mismatched_scaled_is_reported(tmp_path):
    out, ref_fa, sigs, _ = _containment_setup(tmp_path, {"HG1_h1": 1000})
    _prepare(out, sigs)
    cfg = config_mod.load(apply_env=False)
    cfg["qc1"]["reference_fasta"] = ref_fa
    cfg["qc1"]["scaled"] = 10000          # prepare built the samples at 30000
    cfg["qc1"]["min_sketch_size"] = 1000
    res = Q.run(_Args(_metadata(tmp_path), out), cfg, _Log(), None)
    assert any("scaled" in f.message for f in res.findings
               if f.status is Status.WARN)


# ── no prepare output ───────────────────────────────────────────────────────

def test_without_prepare_the_module_says_so(tmp_path):
    res = _run(tmp_path)
    assert res.findings
    assert all(f.status in (Status.SKIPPED, Status.NA) for f in res.findings)
    assert any("prepare" in (f.action or "") for f in res.findings)


# ── step 1: compare_ref verdict mapping ─────────────────────────────────────

def _fake_compare_ref(monkeypatch, stdout, returncode):
    def fake(name, args, logdir, label, inputs=(), outputs=(), check=True,
             timeout=None):
        return CmdResult(cmd=[name], returncode=returncode, stdout=stdout,
                         stderr="")
    monkeypatch.setattr(S, "run_script", fake)


def _with_gbz_and_reference(tmp_path):
    out = os.path.join(str(tmp_path), "out")
    gbz = os.path.join(str(tmp_path), "graph.gbz")
    with open(gbz, "wb") as fh:
        fh.write(b"not a real gbz")
    ref_fa = os.path.join(str(tmp_path), "ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(">chr1\nACGTACGT\n")
    _prepare(out, [], products={"graph.gbz": {"path": gbz, "kind": "gbz"}})
    return out, ref_fa


def test_matching_reference_path_passes(tmp_path, monkeypatch):
    out, _ = _with_gbz_and_reference(tmp_path)
    _fake_compare_ref(monkeypatch,
                      "OK\tchr1\traw_path=CHM13#0#chr1\tlength=8\tsha256=ab\n",
                      0)
    md = _metadata(tmp_path, reference=True)
    cfg = config_mod.load(apply_env=False)
    cfg["tools"] = {"vg": "vg"}          # the fake replaces the run anyway
    monkeypatch.setattr(Q.runner, "which", lambda c: "/usr/bin/" + c)
    res = Q.run(_Args(md, out), cfg, _Log(), None)
    fs = _by_check(res, "QC1.REF.CHECK")
    assert fs[0].status is Status.PASS


def test_length_mismatch_fails_and_names_the_path(tmp_path, monkeypatch):
    out, _ = _with_gbz_and_reference(tmp_path)
    _fake_compare_ref(
        monkeypatch,
        "LENGTH_MISMATCH\tchr1\traw_path=CHM13#0#chr1\t"
        "reference_len=248956422\tgraph_len=248956000\tdiff=422\t"
        "diff_percent=0.0002\n",
        1)
    monkeypatch.setattr(Q.runner, "which", lambda c: "/usr/bin/" + c)
    cfg = config_mod.load(apply_env=False)
    res = Q.run(_Args(_metadata(tmp_path, reference=True), out), cfg, _Log(),
                None)
    fs = _by_check(res, "QC1.REF.CHECK")
    assert fs[0].status is Status.FAIL
    assert fs[0].reason_code == "E_REFERENCE_PATH_MISMATCH"
    assert "LENGTH_MISMATCH" in fs[0].message
    assert "chr1" in fs[0].message


def test_exit_2_is_a_tool_failure_not_a_verdict(tmp_path, monkeypatch):
    out, _ = _with_gbz_and_reference(tmp_path)
    _fake_compare_ref(monkeypatch, "", 2)
    monkeypatch.setattr(Q.runner, "which", lambda c: "/usr/bin/" + c)
    cfg = config_mod.load(apply_env=False)
    res = Q.run(_Args(_metadata(tmp_path, reference=True), out), cfg, _Log(),
                None)
    fs = _by_check(res, "QC1.REF.CHECK")
    assert fs[0].status is Status.FAIL
    assert fs[0].reason_code == "E_TOOL_FAILED"


def test_compare_ref_without_vg_is_skipped(tmp_path, monkeypatch):
    out, _ = _with_gbz_and_reference(tmp_path)
    monkeypatch.setattr(Q.runner, "which", lambda c: None)
    cfg = config_mod.load(apply_env=False)
    res = Q.run(_Args(_metadata(tmp_path, reference=True), out), cfg, _Log(),
                None)
    fs = _by_check(res, "QC1.REF.CHECK")
    assert fs[0].status is Status.SKIPPED
    assert "vg" in fs[0].message


def test_excluded_unplaced_prefixes_are_expanded_to_real_contigs(tmp_path,
                                                                monkeypatch):
    # compare_ref matches names exactly, so a prefix has to be turned into the
    # FASTA's own contig names before it is handed over.
    out = os.path.join(str(tmp_path), "out")
    gbz = os.path.join(str(tmp_path), "graph.gbz")
    with open(gbz, "wb") as fh:
        fh.write(b"x")
    ref_fa = os.path.join(str(tmp_path), "ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(">chr1\nACGT\n>chrUn_KI270742v1\nACGT\n")
    with open(ref_fa + ".fai", "w") as fh:
        fh.write("chr1\t4\t6\t4\t5\nchrUn_KI270742v1\t4\t16\t4\t5\n")
    _prepare(out, [], products={"graph.gbz": {"path": gbz, "kind": "gbz"}})

    md_path = _metadata(tmp_path, reference=True)
    with open(md_path, "a", encoding="utf-8") as fh:
        fh.write("excluded:\n  unplaced_prefix: [chrUn_]\n")

    seen = {}

    def fake(name, args, logdir, label, inputs=(), outputs=(), check=True,
             timeout=None):
        seen["args"] = list(args)
        return CmdResult(cmd=[name], returncode=0,
                         stdout="OK\tchr1\traw_path=CHM13#0#chr1\n", stderr="")
    monkeypatch.setattr(S, "run_script", fake)
    monkeypatch.setattr(Q.runner, "which", lambda c: "/usr/bin/" + c)

    cfg = config_mod.load(apply_env=False)
    Q.run(_Args(md_path, out), cfg, _Log(), None)
    assert "--ignore-paths" in seen["args"]
    ignored = seen["args"][seen["args"].index("--ignore-paths") + 1]
    assert "chrUn_KI270742v1" in ignored


# ── step 2: variant score ───────────────────────────────────────────────────

def test_variant_score_reports_a_missing_python_package(tmp_path, monkeypatch):
    # The real script is run: pysam is absent here, and its own message is what
    # has to be recognised, so the step says SKIPPED rather than "tool failed".
    # Shadow the optional package even on machines/CI where it is installed.
    shadow = tmp_path / "no_pysam"
    shadow.mkdir()
    (shadow / "pysam.py").write_text(
        "raise ModuleNotFoundError(\"No module named 'pysam'\", name='pysam')\n",
        encoding="utf-8")
    old = os.environ.get("PYTHONPATH", "")
    monkeypatch.setenv("PYTHONPATH", str(shadow) + (os.pathsep + old if old else ""))
    out = os.path.join(str(tmp_path), "out")
    vcf = os.path.join(str(tmp_path), "v.vcf.gz")
    with open(vcf, "wb") as fh:
        fh.write(b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00")
    ref_fa = os.path.join(str(tmp_path), "ref.fa")
    with open(ref_fa, "w") as fh:
        fh.write(">chr1\nACGT\n")
    with open(ref_fa + ".fai", "w") as fh:
        fh.write("chr1\t4\t6\t4\t5\n")
    _prepare(out, [], products={
        "graph.deconstruct.vcf.gz": {"path": vcf, "kind": "vcf"}})

    cfg = config_mod.load(apply_env=False)
    res = Q.run(_Args(_metadata(tmp_path, reference=True), out), cfg, _Log(),
                None)
    fs = _by_check(res, "QC1.VCF.SCORE")
    assert fs, res.findings
    assert fs[0].status is Status.SKIPPED
    assert "pysam" in fs[0].message


def test_variant_score_without_a_vcf_is_na(tmp_path):
    res = _run(tmp_path, sigs=[])
    fs = _by_check(res, "QC1.VCF.SCORE")
    assert fs[0].status is Status.NA


# ── step 4: sylph ───────────────────────────────────────────────────────────

def test_clean_run_does_not_profile_anything(tmp_path):
    res = _run_containment(tmp_path, {"HG1_h1": 1000})
    fs = _by_check(res, "QC1.SPECIES")
    assert fs and fs[0].status is Status.NA


def test_flagged_samples_without_a_database_are_reported(tmp_path):
    res = _run_containment(tmp_path, {"HG1_h1": 600})
    fs = _by_check(res, "QC1.SPECIES")
    assert fs[0].status is Status.SKIPPED
    assert "sylph" in fs[0].action.lower()
    assert res.metrics["flagged_samples"] == ["HG1_h1"]


# ── parameters ──────────────────────────────────────────────────────────────

def test_skip_taxid_is_reported_as_unimplemented(tmp_path):
    # No step of the validated pipeline filters by TaxID; silently accepting the
    # option would suggest a sample was excluded when it was not.
    res = _run(tmp_path, sigs=[], cfg_over={"skip_taxids": ["9606"]})
    fs = _by_check(res, "QC1.PARAMS")
    assert fs and fs[0].status is Status.NA
    assert "9606" in fs[0].observed


def test_family_rank_level_is_not_offered(tmp_path):
    res = _run(tmp_path, sigs=[], cfg_over={"rank_level": "family"})
    fs = _by_check(res, "QC1.PARAMS")
    assert fs and fs[0].status is Status.NA


def test_species_rank_level_is_reference_only(tmp_path):
    res = _run(tmp_path, sigs=[], cfg_over={"rank_level": "species"})
    fs = _by_check(res, "QC1.PARAMS")
    assert fs and fs[0].status is Status.NA


# ── every reason code is in the catalogues ──────────────────────────────────

def test_every_reason_code_qc1_emits_exists_in_both_languages(tmp_path,
                                                            monkeypatch):
    seen = set()

    out, _ = _with_gbz_and_reference(tmp_path)
    _fake_compare_ref(monkeypatch, "LENGTH_MISMATCH\tchr1\tdiff=1\n", 1)
    monkeypatch.setattr(Q.runner, "which", lambda c: "/usr/bin/" + c)
    cfg = config_mod.load(apply_env=False)
    res = Q.run(_Args(_metadata(tmp_path, reference=True), out), cfg, _Log(),
                None)
    seen |= {f.reason_code for f in res.findings if f.reason_code}
    # The fake replaces run_script for EVERY script, and containment goes
    # through it too -- undo it before the real containment runs below.
    monkeypatch.undo()

    for i, shares in enumerate(({"HG1_h1": 1000}, {"HG1_h1": 900},
                                {"HG1_h1": 600})):
        d = tmp_path / f"case{i}"
        d.mkdir()
        res = _run_containment(d, shares)
        seen |= {f.reason_code for f in res.findings if f.reason_code}

    d = tmp_path / "missing_ref"
    d.mkdir()
    res = _run(d, sigs=[], ref_fasta="/nonexistent/ref.fa")
    seen |= {f.reason_code for f in res.findings if f.reason_code}

    assert seen, "no reason codes collected -- the cases are wrong"
    known = set(i18n.reason_codes("en"))
    assert not (seen - known), f"uncatalogued: {sorted(seen - known)}"
    for code in sorted(seen):
        for lang in ("en", "zh"):
            entry = i18n.entry(code, lang)
            assert entry is not None and entry["title"], (code, lang)


# ── ranking: abundance first, ANI only breaks near-ties ─────────────────────

def test_ani_only_breaks_abundance_ties():
    from pgqc.scripts import qc1_sylph_assign as A

    items = [("Alpha", 50.0, 95.0), ("Beta", 49.5, 98.0)]
    # within 1 pp of the top abundance -> the higher ANI wins
    assert A.rank_with_tiebreak(items, 1.0)[0][0] == "Beta"
    # tie-break disabled -> plain abundance order
    assert A.rank_with_tiebreak(items, 0)[0][0] == "Alpha"
    # outside the window -> abundance still decides
    assert A.rank_with_tiebreak(items, 0.2)[0][0] == "Alpha"


def test_ani_never_overrides_a_real_abundance_difference():
    from pgqc.scripts import qc1_sylph_assign as A

    items = [("Alpha", 80.0, 95.0), ("Beta", 60.0, 99.0)]
    assert A.rank_with_tiebreak(items, 1.0)[0][0] == "Alpha"


def test_tie_break_keeps_the_second_place_consistent():
    from pgqc.scripts import qc1_sylph_assign as A

    items = [("Alpha", 50.0, 96.0), ("Beta", 49.8, 98.0), ("Gamma", 10.0, 99.0)]
    ranked = A.rank_with_tiebreak(items, 1.0)
    assert [r[0] for r in ranked] == ["Beta", "Alpha", "Gamma"]


def test_placeholder_genus_can_be_resolved_from_genome_description():
    """A placeholder GTDB genus must not erase the named genus in a RefSeq description.

    The R232 classification puts the E. coli strains CP178306.1 / CP178308.1 in
    placeholder genera G047199095 / G047199115.  The raw calls stay visible,
    but the active ranking may use the named binomial already present in the
    local genome header; otherwise a 100% E. coli sample becomes unassigned.
    """
    from pgqc.scripts import qc1_sylph_assign as A

    tax = {
        "GCA_047199095.1": "d__Bacteria;p__Pseudomonadota;g__G047199095;s__G047199095 sp047199095",
        "GCF_000005845.2": "d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia coli",
    }
    recs = [
        {"genome": "GCA_047199095.1_genomic.fna.gz", "abund": 53.48, "ani": 97.82,
         "source": "gtdb", "desc": "CP178306.1 Escherichia coli strain ECGI0523 chromosome"},
    ]
    got = A.summarise(recs, tax, 90.0, "Archaea")
    assert A.clean(got[0]) == "Escherichia"
    assert got[1] == 53.48
    assert A.clean(got[3]) == "Escherichia coli"
    assert got[12] == 0  # nothing was dropped: this evidence was recovered
    assert A.clean(got[13]) == "G047199095"
    assert A.clean(got[14]) == "G047199095 sp047199095"
    assert "resolved from genome description" in got[9]


def test_unrecognised_placeholder_description_still_abstains():
    """Free-text placeholders without a known published genus stay unassigned."""
    from pgqc.scripts import qc1_sylph_assign as A

    tax = {
        "GCA_001": "d__Bacteria;p__Pseudomonadota;g__G047199095;s__G047199095 sp047199095",
        "GCA_002": "d__Bacteria;p__Bacillota;g__Bacillus;s__Bacillus subtilis",
    }
    recs = [
        {"genome": "GCA_001", "abund": 80.0, "ani": 99.0, "source": "gtdb", "desc": "uncultured bacterium"},
    ]
    got = A.summarise(recs, tax, 90.0, "Archaea")
    assert got[0] == "" and got[3] == ""
    assert got[12] == 1
    assert A.clean(got[13]) == "G047199095"


def test_abundance_is_summed_across_distinct_reference_genomes_within_database():
    """Species abundance must recover a taxon's split mass in one profile."""
    from pgqc.scripts import qc1_sylph_assign as A

    tax = {
        "GCF_000001": "d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia coli",
        "GCF_000002": "d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia coli",
        "GCF_000003": "d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia albertii",
    }
    records = [
        {"genome": "GCF_000001", "abund": 53.2158, "ani": 97.82,
         "source": "gtdb", "desc": "Escherichia coli strain A"},
        {"genome": "GCF_000002", "abund": 46.7842, "ani": 100.0,
         "source": "gtdb", "desc": "Escherichia coli strain B"},
        {"genome": "GCF_000003", "abund": 0.5, "ani": 96.0,
         "source": "gtdb", "desc": "Escherichia albertii"},
    ]

    got = A.summarise(records, tax, 90.0, "Archaea")
    assert A.clean(got[0]) == "Escherichia"
    assert got[1] == pytest.approx(100.5)
    assert A.clean(got[3]) == "Escherichia coli"
    assert got[4] == pytest.approx(100.0)
    assert got[5] == pytest.approx((53.2158 * 97.82 + 46.7842 * 100.0) / 100.0)

    per_db = A.per_database_top(records, tax, 90.0, "Archaea", [], n=3)
    species = per_db["gtdb"]["species"]
    assert species[0] == ("Escherichia coli", pytest.approx(100.0))


def test_abundance_is_not_added_across_independent_databases_and_duplicate_genomes():
    """One genome is counted once, and independent DB percentages stay separate."""
    from pgqc.scripts import qc1_sylph_assign as A

    tax = {
        "GCF_000001": "d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia coli",
        "GCF_000002": "d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia coli",
    }
    records = [
        {"genome": "GCF_000001", "abund": 53.0, "ani": 97.0,
         "source": "gtdb", "desc": "Escherichia coli strain A"},
        {"genome": "GCF_000001", "abund": 53.5, "ani": 97.2,
         "source": "gtdb", "desc": "Escherichia coli strain A duplicate"},
        {"genome": "GCF_000002", "abund": 46.5, "ani": 99.0,
         "source": "gtdb", "desc": "Escherichia coli strain B"},
        {"genome": "GCF_000001", "abund": 90.0, "ani": 96.0,
         "source": "euk", "desc": "Escherichia coli strain A"},
    ]

    got = A.summarise(records, tax, 90.0, "Archaea")
    assert got[4] == pytest.approx(100.0)
    assert got[9] == ""
