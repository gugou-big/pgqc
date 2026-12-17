"""Tests for ``pgqc qc4`` (genome size) and ``pgqc qc5`` (short paths).

Both call ``qc45_genome_size_check``, which is pure Python over GFA text, so
these run end to end: a real GFA, a real genome-size table, the real script as
a subprocess, and the real status mapping.
"""

import json
import os

import pytest

from pgqc import config as config_mod
from pgqc import i18n
from pgqc.modules import _qc45
from pgqc.modules import qc4 as Q4
from pgqc.modules import qc5 as Q5
from pgqc.status import Status

# ── fixtures ────────────────────────────────────────────────────────────────

#: HG1 diploid: two 200 bp haplotype paths -> 400 bp / 2 = 200 bp (in range)
#: HG2 haploid: one 30 bp path -> 30 bp (too short, and a short path)
GFA = """\
H\tVN:Z:1.0
S\ts1\t{s1}
S\ts2\t{s2}
S\ts3\t{s3}
P\tHG1#1#chr1\ts1\t*
P\tHG1#2#chr1\ts2\t*
P\tHG2#1#chr1\ts3\t*
"""

SIZES = "#taxid\tmin\tmax\texpected\tn\tmethod\n9606\t120\t300\t150\t10\treported\n"

#: HG1 alone: two 200 bp paths -> 400 / 2 = 200 bp, nothing short
GFA_HG1 = """\
H\tVN:Z:1.0
S\ts1\t{s1}
S\ts2\t{s2}
P\tHG1#1#chr1\ts1\t*
P\tHG1#2#chr1\ts2\t*
"""

#: HG2 alone: one 30 bp path
GFA_HG2 = """\
H\tVN:Z:1.0
S\ts3\t{s3}
P\tHG2#1#chr1\ts3\t*
"""


def _project(tmp_path, gfa=None, sizes=SIZES, samples=None, taxid=9606,
             reference=None):
    d = str(tmp_path)
    os.makedirs(d, exist_ok=True)
    gfa_path = os.path.join(d, "g.gfa")
    with open(gfa_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(gfa or GFA.format(s1="A" * 200, s2="C" * 200, s3="G" * 30))

    db_path = os.path.join(d, "sizes.tsv")
    with open(db_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(sizes)

    out = os.path.join(d, "out")
    os.makedirs(os.path.join(out, "prepare"), exist_ok=True)
    with open(os.path.join(out, "prepare", "prepare_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"products": {"graph.p.gfa": {"path": gfa_path}}}, fh)

    md = os.path.join(d, "meta.yaml")
    with open(md, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("schema_version: 1\nspecies:\n  name: Homo sapiens\n"
                 f"  taxid: {taxid}\ngraph:\n  file: g.gfa\n")
        if reference:
            fh.write(f"  reference:\n    name: {reference}\n")
        fh.write("samples:\n")
        for s in (samples if samples is not None else [
                {"name": "HG1", "ploidy": 2, "haplotypes": ["1", "2"]},
                {"name": "HG2", "ploidy": 1, "haplotypes": ["1"]}]):
            fh.write(f"  - name: {s['name']}\n")
            if s.get("ploidy") is not None:
                fh.write(f"    ploidy: {s['ploidy']}\n")
            fh.write(f"    haplotypes: {json.dumps(s.get('haplotypes', ['1']))}\n")
    return md, out, db_path


class _Args:
    def __init__(self, metadata, outdir):
        self.metadata = metadata
        self.outdir = outdir


class _Log:
    def info(self, *a, **k):
        pass

    warning = error = debug = info


def _cfg(db_path=None, **over):
    cfg = config_mod.load(apply_env=False)
    if db_path:
        cfg["qc4"]["genome_size_db"]["tsv"] = db_path
    for dot, value in over.items():
        section, key = dot.split("__")
        cfg[section][key] = value
    return cfg


def _run(module, tmp_path, cfg=None, **kw):
    md, out, db = _project(tmp_path, **kw)
    fn = {"qc4": Q4.run, "qc5": Q5.run}[module]
    res = fn(_Args(md, out), cfg or _cfg(db), _Log(), None)
    return res, out, db


def _by(res, check_id):
    return [f for f in res.findings if f.check_id == check_id]


# ── the report parser ───────────────────────────────────────────────────────

def test_parse_report_reads_counts_and_rows(tmp_path):
    res, out, _ = _run("qc4", tmp_path)
    report = os.path.join(out, "qc4", "report_ploidy1.txt")
    with open(report, encoding="utf-8") as fh:
        parsed = _qc45.parse_report(fh.read())
    assert parsed["header"]["Taxid"] == "9606"
    assert parsed["header"]["Ploidy"] == "1"
    assert parsed["counts"]["genome size abnormal"] >= 1
    assert parsed["abnormal"]
    assert parsed["abnormal"][0]["flag"] in ("TOO_SHORT", "TOO_LONG")


def test_parse_report_handles_a_report_with_no_findings(tmp_path):
    res, out, _ = _run("qc5", tmp_path)
    # ploidy 2 group: HG1 has two 200 bp paths, nothing short
    report = os.path.join(out, "qc5", "report_ploidy2.txt")
    with open(report, encoding="utf-8") as fh:
        parsed = _qc45.parse_report(fh.read())
    assert parsed["short"] == []
    assert parsed["counts"]["abnormally short paths"] == 0


def test_bp_values_reads_the_units():
    assert _qc45.bp_values("10 bp 1.2 kb 3.4 Mb") == [10, 1200, 3_400_000]


# ── qc4: genome size ────────────────────────────────────────────────────────

def test_genome_size_in_range_passes(tmp_path):
    res, _, _ = _run("qc4", tmp_path,
                     gfa=GFA_HG1.format(s1="A" * 200, s2="C" * 200),
                     samples=[{"name": "HG1", "ploidy": 2,
                               "haplotypes": ["1", "2"]}])
    fs = _by(res, "QC4.GENOME")
    assert [f.status for f in fs] == [Status.PASS]


def test_genome_size_too_short_fails(tmp_path):
    res, _, _ = _run("qc4", tmp_path,
                     samples=[{"name": "HG2", "ploidy": 1,
                               "haplotypes": ["1"]}])
    fs = _by(res, "QC4.GENOME")
    assert fs[0].status is Status.FAIL
    assert fs[0].reason_code == "E_GENOME_SIZE"
    assert "TOO_SHORT" in fs[0].message


def test_ploidy_divides_the_summed_length(tmp_path):
    # HG1 is diploid: 2 * 200 bp / 2 = 200 bp, inside 120..300.
    res, _, _ = _run("qc4", tmp_path,
                     gfa=GFA_HG1.format(s1="A" * 200, s2="C" * 200),
                     samples=[{"name": "HG1", "ploidy": 2,
                               "haplotypes": ["1", "2"]}])
    assert _by(res, "QC4.GENOME")[0].status is Status.PASS


def test_ploidy_group_is_run_separately(tmp_path):
    res, out, _ = _run("qc4", tmp_path)
    assert sorted(os.listdir(os.path.join(out, "qc4"))) == [
        "report_ploidy1.txt", "report_ploidy2.txt"]


def test_undeclared_ploidy_is_reported(tmp_path):
    res, _, _ = _run("qc4", tmp_path,
                     samples=[{"name": "HG1", "haplotypes": ["1", "2"]}])
    warn = [f for f in res.findings if f.reason_code == "W_PLOIDY_ASSUMED"]
    assert warn and warn[0].status is Status.WARN


def test_the_reference_path_is_not_counted_as_a_sample(tmp_path):
    """A declared reference must not contribute to the genome size or to QC5.

    The reference path is in the graph like any other path, so without an
    explicit skip it lands in whichever ploidy group it happens to match and is
    summed into that group's genome size.  Here HG1 is the only sample (two
    200 bp paths, 200 bp per haploid copy, in range); counting the reference's
    400 bp would make it 400 bp per copy and push it out of range.
    """
    gfa = ("H\tVN:Z:1.0\n"
           "S\ts1\t{s1}\n"
           "S\ts2\t{s2}\n"
           "P\tCHM13#0#chr1\ts1\t*\n"          # reference: 400 bp
           "P\tHG1#1#chr1\ts2\t*\n"            # sample: 200 bp
           "P\tHG1#2#chr1\ts2\t*\n")
    md, out, db = _project(
        tmp_path, gfa=gfa.format(s1="A" * 400, s2="C" * 200),
        sizes=("#taxid\tmin\tmax\texpected\tn\tmethod\n"
               "9606\t150\t250\t200\t10\treported\n"),
        samples=[{"name": "HG1", "ploidy": 2, "haplotypes": ["1", "2"]}],
        reference="CHM13")
    res = Q4.run(_Args(md, out), _cfg(db), _Log(), None)
    with open(os.path.join(out, "qc4", "report_ploidy2.txt"),
              encoding="utf-8") as fh:
        text = fh.read()
    assert "Skipped samples: 1 (CHM13)" in text, text
    assert "CHM13" not in _section_body(text), text
    fs = _by(res, "QC4.GENOME")
    assert [f.status for f in fs] == [Status.PASS], [f.message for f in fs]


def _section_body(report_text):
    """The report without its "Skipped samples" header line."""
    return "\n".join(line for line in report_text.splitlines()
                     if not line.startswith("Skipped samples:"))


def test_missing_genome_db_is_skipped(tmp_path):
    md, out, _ = _project(tmp_path)
    cfg = config_mod.load(apply_env=False)      # no db configured
    res = Q4.run(_Args(md, out), cfg, _Log(), None)
    fs = _by(res, "QC4.DB")
    assert fs[0].status is Status.SKIPPED
    assert "genome-size" in fs[0].message or "genome_size" in fs[0].message


def test_mysql_backend_is_reported_as_unimplemented(tmp_path):
    md, out, db = _project(tmp_path)
    cfg = _cfg(db)
    cfg["qc4"]["genome_size_db"]["backend"] = "mysql"
    res = Q4.run(_Args(md, out), cfg, _Log(), None)
    fs = _by(res, "QC4.DB")
    assert fs[0].status is Status.SKIPPED
    assert "mysql" in fs[0].message


def test_taxon_absent_from_the_table_is_na(tmp_path):
    res, _, _ = _run("qc4", tmp_path, sizes=(
        "#taxid\tmin\tmax\texpected\tn\tmethod\n"
        "10090\t100\t200\t150\t5\treported\n"))
    fs = _by(res, "QC4.GENOME")
    assert fs[0].status is Status.NA
    assert fs[0].reason_code == "NA_GENOME_SIZE_DB"


def test_no_gfa_is_skipped(tmp_path):
    md, out, db = _project(tmp_path)
    # drop the prepare manifest -> no graph.p.gfa and the input is not GFA text
    os.remove(os.path.join(out, "prepare", "prepare_manifest.json"))
    with open(os.path.join(str(tmp_path), "g.gfa"), "rb") as fh:
        pass
    # replace the graph with something that is not a graph
    with open(os.path.join(str(tmp_path), "g.gfa"), "wb") as fh:
        fh.write(b"\x00\x01not a graph")
    res = Q4.run(_Args(md, out), _cfg(db), _Log(), None)
    fs = _by(res, "QC4.INPUT")
    assert fs[0].status is Status.SKIPPED


# ── qc5: short paths ────────────────────────────────────────────────────────

def test_short_path_fails(tmp_path):
    res, _, _ = _run("qc5", tmp_path)
    fs = _by(res, "QC5.SHORT")
    fails = [f for f in fs if f.status is Status.FAIL]
    assert fails
    assert fails[0].reason_code == "E_SHORT_SEQUENCE"
    assert "30" in fails[0].message


def test_no_short_path_passes(tmp_path):
    res, _, _ = _run("qc5", tmp_path,
                     gfa=GFA_HG1.format(s1="A" * 200, s2="C" * 200),
                     samples=[{"name": "HG1", "ploidy": 2,
                               "haplotypes": ["1", "2"]}])
    fs = _by(res, "QC5.SHORT")
    assert fs[0].status is Status.PASS


def test_threshold_is_configuration(tmp_path):
    # lower the threshold below 30 bp: HG2's path is no longer short
    res, _, _ = _run("qc5", tmp_path, cfg=None,
                     samples=[{"name": "HG2", "ploidy": 1,
                               "haplotypes": ["1"]}])
    assert any(f.status is Status.FAIL for f in _by(res, "QC5.SHORT"))

    md, out, db = _project(tmp_path)
    cfg = _cfg(db, qc5__short_threshold_bp=10)
    res = Q5.run(_Args(md, out), cfg, _Log(), None)
    assert not [f for f in _by(res, "QC5.SHORT") if f.status is Status.FAIL]


def test_qc5_does_not_need_the_genome_size_table(tmp_path):
    md, out, _ = _project(tmp_path)
    cfg = config_mod.load(apply_env=False)     # no db at all
    res = Q5.run(_Args(md, out), cfg, _Log(), None)
    assert not _by(res, "QC5.DB")


def test_min_depth_is_reported_as_unimplemented(tmp_path):
    md, out, db = _project(tmp_path)
    cfg = _cfg(db, qc5__min_depth=5)
    res = Q5.run(_Args(md, out), cfg, _Log(), None)
    fs = _by(res, "QC5.PARAMS")
    assert fs[0].status is Status.NA
    assert "min_depth" in fs[0].message


# ── shared ──────────────────────────────────────────────────────────────────

def test_qc4_and_qc5_are_wired():
    from pgqc.modules import registry

    assert "qc4" in registry and "qc5" in registry


def test_reason_codes_are_catalogued(tmp_path):
    seen = set()
    for module, check in (("qc4", "QC4.GENOME"), ("qc5", "QC5.SHORT")):
        res, _, _ = _run(module, tmp_path / module)
        seen |= {f.reason_code for f in res.findings if f.reason_code}
    known = set(i18n.reason_codes("en"))
    assert not (seen - known), f"uncatalogued: {sorted(seen - known)}"
    for code in sorted(seen):
        for lang in ("en", "zh"):
            entry = i18n.entry(code, lang)
            assert entry is not None and entry["title"], (code, lang)
