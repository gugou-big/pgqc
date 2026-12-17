"""Tests for :mod:`pgqc.modules._script`, the helpers every QC module shares.

The one that earns its own test is :func:`finding`: it decides what text a
finding carries.  A bug there is invisible in any single module's own tests --
the finding still appears, with a plausible generic sentence -- while the
specific information the caller computed (the measured ratio, the offending
path name, the reason a step was skipped) is thrown away.
"""

import json
import os

import pytest

from pgqc.modules import _script as S
from pgqc.status import Status


# ── finding: the caller's detail is never dropped ───────────────────────────

def test_detail_is_kept_when_the_template_has_the_placeholder():
    # E_HAPLOTYPE_TRUNCATED takes {detail}
    f = S.finding("X", Status.FAIL, "E_HAPLOTYPE_TRUNCATED", "en",
                  detail="the extracted file was 1.2 Mb")
    assert "the extracted file was 1.2 Mb" in f.message


def test_detail_is_appended_when_the_template_has_no_placeholder():
    # E_LENGTH_RATIO's template has no {detail}: it would be dropped
    f = S.finding("X", Status.FAIL, "E_LENGTH_RATIO", "en",
                  sample="HG1", observed=1000, threshold=2000,
                  detail="the assembly looks diploid or merged")
    assert "the assembly looks diploid or merged" in f.message
    # the template's own sentence is still there
    assert "1000" in f.message and "2000" in f.message


def test_detail_is_not_duplicated_when_the_template_already_includes_it():
    f = S.finding("X", Status.FAIL, "E_HAPLOTYPE_TRUNCATED", "en",
                  detail="exactly this text")
    assert f.message.count("exactly this text") == 1


def test_no_detail_leaves_the_template_alone():
    f = S.finding("X", Status.FAIL, "E_LENGTH_RATIO", "en", sample="HG1",
                  observed=1, threshold=2)
    assert f.message.endswith(".")


def test_empty_detail_leaves_the_template_alone():
    f = S.finding("X", Status.FAIL, "E_LENGTH_RATIO", "en", sample="HG1",
                  observed=1, threshold=2, detail="")
    assert "  " not in f.message


def test_unknown_code_still_keeps_the_detail():
    # A code with no catalogue entry renders its own name as the title; the
    # caller's detail must still be there rather than nothing at all.
    f = S.finding("X", Status.FAIL, "NO_SUCH_CODE", "en", detail="something real")
    assert "something real" in f.message


def test_finding_scope_only_takes_sample_hap_contig():
    f = S.finding("X", Status.FAIL, "E_LENGTH_RATIO", "en",
                  sample="S1", hap="2", contig="chr1", observed=7,
                  detail="why")
    assert f.scope == {"sample": "S1", "hap": "2", "contig": "chr1"}


def test_finding_accepts_a_status_string():
    f = S.finding("X", "WARN", "W_SMALL_SKETCH", "en", sample="S", observed=10,
                  threshold=100)
    assert f.status is Status.WARN


def test_plain_has_no_reason_code():
    f = S.plain("X", Status.PASS, "all good", observed=3)
    assert f.reason_code == ""
    assert f.message == "all good"
    assert f.observed == 3


# ── reading tables ──────────────────────────────────────────────────────────

def test_read_tsv_returns_header_and_rows(tmp_path):
    p = os.path.join(str(tmp_path), "t.tsv")
    with open(p, "w", encoding="utf-8", newline="") as fh:
        fh.write("a\tb\n1\t2\n3\t4\n")
    header, rows = S.read_tsv(p)
    assert header == ["a", "b"]
    assert rows == [{"a": "1", "b": "2"}, {"a": "3", "b": "4"}]


def test_read_tsv_on_an_empty_file_is_empty_not_an_error(tmp_path):
    p = os.path.join(str(tmp_path), "t.tsv")
    open(p, "w").close()
    assert S.read_tsv(p) == ([], [])


def test_read_whitespace_table_skips_the_header_and_rule(tmp_path):
    p = os.path.join(str(tmp_path), "t.txt")
    with open(p, "w", encoding="utf-8") as fh:
        fh.write("%-25s%15s%12s\n" % ("Sample", "Raw_Score", "QC_Status"))
        fh.write("-" * 52 + "\n")
        fh.write("%-25s%15d%12s\n" % ("HG1", 12, "PASS"))
        fh.write("%-25s%15d%12s  <<<\n" % ("HG2", 900, "WARNING"))
    rows = S.read_whitespace_table(p)
    assert rows == [["HG1", "12", "PASS"], ["HG2", "900", "WARNING", "<<<"]]


# ── number parsing ──────────────────────────────────────────────────────────

def test_as_float_and_as_int_tolerate_junk():
    assert S.as_float("0.95") == 0.95
    assert S.as_float("n/a", default=-1.0) == -1.0
    assert S.as_int("42") == 42
    assert S.as_int("42.0") == 42
    assert S.as_int("", default=0) == 0


# ── prepare manifest ────────────────────────────────────────────────────────

def _manifest(outdir, products):
    pdir = os.path.join(outdir, "prepare")
    os.makedirs(pdir, exist_ok=True)
    with open(os.path.join(pdir, "prepare_manifest.json"), "w",
              encoding="utf-8") as fh:
        json.dump({"products": products}, fh)


def test_product_path_ignores_a_deleted_product(tmp_path):
    # prepare deletes the FASTA after sketching; the manifest keeps the entry
    # and marks it deleted.  Returning the path would hand a caller a file that
    # is not there.
    out = str(tmp_path)
    real = os.path.join(out, "kept.fa")
    with open(real, "w") as fh:
        fh.write(">x\nA\n")
    _manifest(out, {"haplotypes/A_h1.fa": {"path": real, "deleted": True},
                    "haplotypes/B_h1.fa": {"path": real}})
    assert S.product_path(out, "haplotypes/A_h1.fa") is None
    assert S.product_path(out, "haplotypes/B_h1.fa") == real


def test_product_path_is_none_when_the_file_vanished(tmp_path):
    out = str(tmp_path)
    _manifest(out, {"x": {"path": os.path.join(out, "gone.fa")}})
    assert S.product_path(out, "x") is None


def test_manifest_absent_reads_as_none_not_an_error(tmp_path):
    assert S.prepare_manifest(str(tmp_path)) is None
    assert S.prepare_products(str(tmp_path)) == {}


def test_usable_products_skips_deleted_and_missing(tmp_path):
    out = str(tmp_path)
    real = os.path.join(out, "ok.txt")
    with open(real, "w") as fh:
        fh.write("x")
    _manifest(out, {"sigs/a.sig": {"path": real},
                    "sigs/b.sig": {"path": real, "deleted": True},
                    "sigs/c.sig": {"path": os.path.join(out, "gone")},
                    "other/d": {"path": real}})
    assert S.usable_products(out, "sigs/") == [("sigs/a.sig", real)]


def test_products_with_prefix_is_sorted(tmp_path):
    out = str(tmp_path)
    _manifest(out, {"sigs/z.sig": {"path": "z"},
                    "sigs/a.sig": {"path": "a"},
                    "other/x": {"path": "x"}})
    assert [k for k, _ in S.products_with_prefix(out, "sigs/")] == \
        ["sigs/a.sig", "sigs/z.sig"]


def test_stem_of_strips_prefix_and_suffix():
    assert S.stem_of("sigs/HG1_h1.sig", "sigs/", ".sig") == "HG1_h1"


# ── paths_by_stem ───────────────────────────────────────────────────────────

def test_paths_by_stem_groups_paths_and_sums_lengths(tmp_path):
    out = str(tmp_path)
    pdir = os.path.join(out, "prepare")
    os.makedirs(pdir, exist_ok=True)
    table = os.path.join(pdir, "paths.tsv")
    with open(table, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample\thap\tcontig\tlength\tpath\n")
        fh.write("HG1\t1\tchr1\t100\tHG1#1#chr1\n")
        fh.write("HG1\t1\tchr2\t50\tHG1#1#chr2\n")
        fh.write("CHM13\t0\tchr1\t200\tCHM13#0#chr1\n")
    _manifest(out, {"paths.tsv": {"path": table}})

    got = S.paths_by_stem(out)
    names, bp, known = got["HG1_h1"]
    assert names == ["HG1#1#chr1", "HG1#1#chr2"]
    assert bp == 150
    assert known
    # the reference path (hap 0) is not a sample haplotype
    assert "CHM13_h0" not in got


def test_paths_by_stem_marks_unknown_length(tmp_path):
    out = str(tmp_path)
    pdir = os.path.join(out, "prepare")
    os.makedirs(pdir, exist_ok=True)
    table = os.path.join(pdir, "paths.tsv")
    with open(table, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample\thap\tcontig\tlength\tpath\n")
        fh.write("HG1\t1\tchr1\t-1\tHG1#1#chr1\n")
    _manifest(out, {"paths.tsv": {"path": table}})

    _names, _bp, known = S.paths_by_stem(out)["HG1_h1"]
    # "unknown" must not be handed to a caller as "0 bp"
    assert known is False


def test_paths_by_stem_without_a_manifest_is_empty(tmp_path):
    assert S.paths_by_stem(str(tmp_path)) == {}
