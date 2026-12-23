"""End-to-end check of ``pgqc report`` on a synthetic output directory.

The report is the last thing a submitter reads and the thing a database
ingests, so its failure modes are tested rather than assumed:

* a module that never ran must not disappear from the report, and must not let
  the overall status read PASS;
* an unreadable ``summary.json`` must surface as a FAIL, not as "no findings";
* the HTML must be self-contained (no URL to fetch) and bilingual;
* the exit code must be the aggregate's.
"""

import json
import os
import re

import pytest

from pgqc import cli
from pgqc.report import html as H
from pgqc.report import summary as S
from pgqc.status import (EXIT_FAIL, EXIT_OK, EXIT_SKIP, EXIT_WARN, Finding,
                         ModuleResult, Status)


def _write_result(outdir, module, findings=(), metrics=None, databases=()):
    d = os.path.join(outdir, module)
    os.makedirs(d, exist_ok=True)
    res = ModuleResult(module=module, metrics=dict(metrics or {}),
                       databases=list(databases))
    for f in findings:
        res.add(f)
    res.write_json(os.path.join(d, "summary.json"))
    return os.path.join(d, "summary.json")


def _write_record(outdir, module, **fields):
    logdir = os.path.join(outdir, "logs")
    os.makedirs(logdir, exist_ok=True)
    rec = {"module": module, "started": "2026-12-17T10:00:00+0800",
           "finished": "2026-12-17T10:05:00+0800", "elapsed_s": 300.0,
           "peak_rss_mb": 1024.0, "exit_code": 0,
           "tool_versions": {"vg": "vg v1.78.0", "sylph": None}}
    rec.update(fields)
    with open(os.path.join(logdir, f"{module}.run.json"), "w",
              encoding="utf-8") as fh:
        json.dump(rec, fh)


def _payload(outdir):
    with open(os.path.join(outdir, "summary.json"), encoding="utf-8") as fh:
        return json.load(fh)


# ── collect ─────────────────────────────────────────────────────────────────

def test_collect_lists_every_expected_module(tmp_path):
    out = str(tmp_path)
    _write_result(out, "stats", [Finding(check_id="STATS.X", status=Status.PASS)])
    entries, records = S.collect(out)
    names = [e["module"] for e in entries]
    assert names == ["validate"] + S.PIPELINE
    by = {e["module"]: e for e in entries}
    assert by["stats"]["ran"] and by["stats"]["expected"]
    assert not by["qc2"]["ran"] and by["qc2"]["expected"]


def test_a_module_that_never_ran_gets_a_skipped_finding(tmp_path):
    out = str(tmp_path)
    entries, _ = S.collect(out)
    qc2 = next(e for e in entries if e["module"] == "qc2")
    assert qc2["status"] == "SKIPPED"
    assert qc2["counts"]["SKIPPED"] == 1
    assert qc2["findings"][0]["check_id"] == "REPORT.NOT_RUN.QC2"


def test_a_missing_validate_result_is_not_an_incomplete_run(tmp_path):
    # validate is a pre-flight that `pgqc run` does not execute
    out = str(tmp_path)
    for m in S.PIPELINE:
        _write_result(out, m, [Finding(check_id=f"{m.upper()}.X",
                                       status=Status.PASS)])
    entries, _ = S.collect(out)
    v = next(e for e in entries if e["module"] == "validate")
    assert not v["ran"] and not v["expected"]
    assert v["findings"] == []
    payload = S.build_summary(entries, [])
    assert payload["complete"] is True
    assert payload["not_run"] == []


def test_pass_and_na_show_applicable_checks_as_passed(tmp_path):
    _write_result(tmp_path, "validate", [Finding("OPT", Status.NA),
                                         Finding("INPUT", Status.PASS)])
    for module in S.PIPELINE:
        _write_result(tmp_path, module, [Finding("OK", Status.PASS)])
    entries, records = S.collect(tmp_path)
    payload = S.build_summary(entries, records)
    assert payload["status"] == "PASS" and payload["exit_code"] == EXIT_OK
    assert payload["counts"]["NA"] == 1 and payload["complete"]
    page = H.render_index(payload, entries, records, lang="zh")
    assert "适用项均通过" in page and "All applicable checks passed" in page


def test_an_unreadable_result_is_a_failure_not_an_absence(tmp_path):
    out = str(tmp_path)
    d = os.path.join(out, "qc1")
    os.makedirs(d)
    with open(os.path.join(d, "summary.json"), "w", encoding="utf-8") as fh:
        fh.write("{not json")
    entries, _ = S.collect(out)
    qc1 = next(e for e in entries if e["module"] == "qc1")
    assert qc1["status"] == "FAIL"
    assert "could not be read" in qc1["findings"][0]["message"]
    assert qc1["problem"]


def test_an_unreadable_result_with_wrong_types_is_a_failure(tmp_path):
    out = str(tmp_path)
    d = os.path.join(out, "qc3")
    os.makedirs(d)
    with open(os.path.join(d, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump({"module": "qc3", "findings": [{"check_id": "X"}]}, fh)
    entries, _ = S.collect(out)
    qc3 = next(e for e in entries if e["module"] == "qc3")
    assert qc3["status"] == "FAIL"


def test_run_records_are_read_and_labelled(tmp_path):
    out = str(tmp_path)
    _write_record(out, "stats")
    _, records = S.collect(out)
    assert [r["module"] for r in records] == ["stats"]
    assert records[0]["tool_versions"]["vg"] == "vg v1.78.0"


def test_an_unreadable_run_record_is_ignored(tmp_path):
    out = str(tmp_path)
    logdir = os.path.join(out, "logs")
    os.makedirs(logdir)
    with open(os.path.join(logdir, "stats.run.json"), "w", encoding="utf-8") as fh:
        fh.write("{")
    _, records = S.collect(out)
    assert records == []


# ── aggregate payload ───────────────────────────────────────────────────────

def test_problems_are_worst_first_and_the_status_is_the_worst(tmp_path):
    out = str(tmp_path)
    _write_result(out, "stats", [
        Finding(check_id="STATS.W", status=Status.WARN),
        Finding(check_id="STATS.P", status=Status.PASS)])
    _write_result(out, "qc2", [
        Finding(check_id="QC2.F", status=Status.FAIL)])
    entries, _ = S.collect(out)
    payload = S.build_summary(entries, [])
    assert payload["status"] == "FAIL"
    assert payload["exit_code"] == EXIT_FAIL
    assert [p["check_id"] for p in payload["problems"]] == ["QC2.F", "STATS.W"]
    assert payload["counts"]["FAIL"] == 1
    assert payload["counts"]["WARN"] == 1


def test_a_partial_run_cannot_read_as_complete(tmp_path):
    out = str(tmp_path)
    _write_result(out, "stats", [Finding(check_id="STATS.X", status=Status.PASS)])
    entries, _ = S.collect(out)
    payload = S.build_summary(entries, [])
    assert payload["complete"] is False
    assert "qc1" in payload["not_run"]
    # a module that did not run is SKIPPED, so the overall status is not PASS
    assert payload["status"] != "PASS"
    assert payload["exit_code"] == EXIT_SKIP


def test_a_complete_clean_run_is_pass(tmp_path):
    out = str(tmp_path)
    for m in S.PIPELINE:
        _write_result(out, m, [Finding(check_id=f"{m.upper()}.X",
                                       status=Status.PASS)])
    entries, _ = S.collect(out)
    payload = S.build_summary(entries, [])
    assert payload["status"] == "PASS"
    assert payload["exit_code"] == EXIT_OK
    assert payload["complete"] is True


def test_databases_are_deduplicated_across_modules(tmp_path):
    out = str(tmp_path)
    db = {"key": "taxdump", "path": "/db/taxdump", "exists": True}
    _write_result(out, "qc1", [Finding(check_id="A", status=Status.PASS)],
                  databases=[db])
    _write_result(out, "qc2", [Finding(check_id="B", status=Status.PASS)],
                  databases=[db, {"key": "fcs_gx", "path": "/db/gx"}])
    entries, _ = S.collect(out)
    payload = S.build_summary(entries, [])
    assert [d["key"] for d in payload["databases"]] == ["taxdump", "fcs_gx"]


# ── HTML ────────────────────────────────────────────────────────────────────

def test_html_is_self_contained(tmp_path):
    out = str(tmp_path)
    _write_result(out, "qc2", [Finding(
        check_id="QC2.CONTAM", status=Status.FAIL,
        reason_code="CONTAM_CROSS_PHYLUM", observed=128456, threshold=0.95)])
    _write_record(out, "qc2")
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records, {"species": "Homo sapiens"})
    text = H.render_index(payload, entries, records)
    # nothing may be fetched: no src/href to an external resource
    assert not re.search(r'(?:src|href)\s*=\s*["\'](?:https?:)?//', text)
    assert "<style>" in text and "<script>" in text
    assert "cdn" not in text.lower()


def test_html_carries_both_languages_and_toggles(tmp_path):
    out = str(tmp_path)
    _write_result(out, "qc1", [Finding(
        check_id="QC1.X", status=Status.WARN, reason_code="W_SMALL_SKETCH",
        observed=304, threshold=2000, scope={"sample": "HG1"})])
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    text = H.render_index(payload, entries, records, lang="zh")
    assert 'data-default-lang="zh"' in text
    assert 'data-lang-btn="en"' in text and 'data-lang-btn="zh"' in text
    # the toggle only switches elements carrying data-i18n
    assert text.count("data-i18n") > 50
    assert re.search(r'data-i18n data-en="[^"]*" data-zh="[^"]*"', text)
    # the finding is rendered from the catalogue in both languages
    assert "W_SMALL_SKETCH" in text
    assert "304" in text and "2000" in text


def test_bilingual_elements_show_the_requested_language_without_js(tmp_path):
    """With JavaScript off the visible text must already be the right language."""
    out = str(tmp_path)
    _write_result(out, "qc1", [Finding(check_id="QC1.X", status=Status.FAIL)])
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    en = H.render_index(payload, entries, records, lang="en")
    zh = H.render_index(payload, entries, records, lang="zh")
    assert "<html lang=\"en\"" in en and "<html lang=\"zh\"" in zh
    assert ">Findings<" in en and ">检查结果<" in zh
    assert ">检查结果<" not in en and ">Findings<" not in zh
    # the other language is present only as an attribute, never as visible text
    assert 'data-zh="检查结果"' in en
    assert 'data-en="Findings"' in zh


def test_pager_phrase_is_whole_in_each_language(tmp_path):
    out = str(tmp_path)
    _write_result(out, "qc2", [
        Finding(check_id=f"QC2.{i}", status=Status.FAIL) for i in range(40)])
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    text = H.render_index(payload, entries, records, page_size=10)
    assert 'data-page-en="Page {p} of {n}"' in text
    assert 'data-page-zh="第 {p} 页 / 共 {n} 页"' in text
    assert 'data-rows-en="rows"' in text and 'data-rows-zh="行"' in text


def test_html_escapes_markup_in_values(tmp_path):
    out = str(tmp_path)
    _write_result(out, "qc1", [Finding(
        check_id="QC1.X", status=Status.FAIL,
        message='<script>alert("x")</script>', observed="<b>1</b>")])
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    text = H.render_index(payload, entries, records)
    assert "<script>alert" not in text
    assert "&lt;script&gt;alert" in text


def test_fail_rows_are_marked_and_the_pager_is_present(tmp_path):
    out = str(tmp_path)
    _write_result(out, "qc2", [
        Finding(check_id=f"QC2.{i}", status=Status.FAIL) for i in range(120)])
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    text = H.render_index(payload, entries, records, page_size=10)
    assert 'class="r-FAIL"' in text
    assert "data-paged" in text and 'data-page-size="10"' in text
    assert "data-pager-next" in text


def test_module_page_is_written_per_ran_module(tmp_path):
    out = str(tmp_path)
    _write_result(out, "stats", [Finding(check_id="STATS.X", status=Status.PASS)])
    entries, _ = S.collect(out)
    text = H.render_module(next(e for e in entries if e["module"] == "stats"))
    assert "pgqc stats" in text
    assert "STATS.X" in text


def test_finding_text_falls_back_when_there_is_no_reason_code():
    f = Finding(check_id="X", status=Status.PASS,
                message="written at the call site", action="do a thing")
    msg_en, act_en = H._finding_text(f.to_dict(), "en")
    msg_zh, act_zh = H._finding_text(f.to_dict(), "zh")
    assert msg_en == msg_zh == "written at the call site"
    assert act_en == act_zh == "do a thing"


def test_finding_text_is_rerendered_per_language():
    f = Finding(check_id="X", status=Status.FAIL, reason_code="E_GRAPH_MISSING",
                observed="/tmp/x.gfa", detail="it was moved")
    en, _ = H._finding_text(f.to_dict(), "en")
    zh, _ = H._finding_text(f.to_dict(), "zh")
    assert en != zh
    assert "/tmp/x.gfa" in en and "/tmp/x.gfa" in zh
    assert "it was moved" in en and "it was moved" in zh


def test_a_template_with_an_unfillable_placeholder_falls_back_to_the_message():
    """A reason code whose template is only {detail} must not show the token.

    ISOLATED_NODES's template is "{detail}"; stats builds its findings with a
    message and no detail, so re-rendering from the catalogue would leave the
    user looking at the literal text "{detail}".
    """
    f = Finding(check_id="STATS.TOPOLOGY.ISOLATED", status=Status.FAIL,
                reason_code="ISOLATED_NODES", observed=12, threshold=0,
                message="12 isolated node(s)")
    for lang in ("en", "zh"):
        msg, act = H._finding_text(f.to_dict(), lang)
        assert "{detail}" not in msg
        assert msg == "12 isolated node(s)"
        assert act  # the catalogue's action still applies


def test_no_rendered_finding_shows_a_placeholder_token(tmp_path):
    """Whole-report guard: no cell may contain a literal {placeholder}."""
    out = str(tmp_path)
    _write_result(out, "stats", [
        Finding(check_id="STATS.TOPOLOGY.ISOLATED", status=Status.FAIL,
                reason_code="ISOLATED_NODES", observed=12, message="12 nodes"),
        Finding(check_id="STATS.TOPOLOGY.LOOP", status=Status.WARN,
                reason_code="LOOP_FRACTION", observed=0.07, threshold=0.05),
        Finding(check_id="VALIDATE.SPECIES.TAXID", status=Status.FAIL,
                reason_code="E_TAXID_MISMATCH", observed=9606,
                detail="Homo sapiens"),
    ])
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    for lang in ("en", "zh"):
        text = H.render_index(payload, entries, records, lang=lang)
        body = re.sub(r"<script>.*?</script>", "", text, flags=re.S)
        body = re.sub(r"data-page-(?:en|zh)=\"[^\"]*\"", "", body)
        assert not re.search(r"\{[a-z_]+\}", body), lang


def test_provenance_is_shown_with_its_caveat(tmp_path):
    out = str(tmp_path)
    _write_result(out, "qc2", [Finding(check_id="QC2.X", status=Status.PASS)],
                  metrics={"provenance": {"source": "panel 261208",
                                          "date": "2026-12-08"}})
    entries, records = S.collect(out)
    payload = S.build_summary(entries, records)
    text = H.render_index(payload, entries, records)
    assert "panel 261208" in text
    assert "not been verified" in text


# ── the command ─────────────────────────────────────────────────────────────

def test_report_command_writes_summary_and_html(tmp_path, capsys):
    out = str(tmp_path / "out")
    _write_result(out, "stats", [Finding(check_id="STATS.X", status=Status.PASS)])
    _write_record(out, "stats")
    code = cli.main(["report", "--outdir", out])
    capsys.readouterr()
    assert os.path.exists(os.path.join(out, "summary.json"))
    assert os.path.exists(os.path.join(out, "report.html"))
    assert os.path.exists(os.path.join(out, "stats", "report.html"))
    assert os.path.exists(os.path.join(out, "report", "summary.json"))
    # stats ran, the rest did not: SKIPPED wins over PASS
    assert code == EXIT_SKIP


def test_report_command_works_without_metadata(tmp_path, capsys):
    # the report reads what the modules wrote; it must not require the metadata
    out = str(tmp_path / "out")
    _write_result(out, "qc1", [Finding(check_id="QC1.X", status=Status.PASS)])
    assert cli.main(["report", "--outdir", out]) == EXIT_SKIP
    capsys.readouterr()
    data = _payload(out)
    assert data["run"]["outdir"] == os.path.abspath(out)
    assert "species" not in data["run"]


def test_report_command_uses_the_metadata_when_given(tmp_path, capsys):
    d = tmp_path
    md = d / "md.yaml"
    md.write_text("schema_version: 1\nspecies:\n  name: Homo sapiens\n"
                  "  taxid: 9606\ngraph:\n  file: g.gfa\nsamples:\n"
                  "  - name: HG1\n    ploidy: 2\n    haplotypes: ['1','2']\n",
                  encoding="utf-8")
    out = str(d / "out")
    _write_result(out, "qc1", [Finding(check_id="QC1.X", status=Status.PASS)])
    cli.main(["report", "--outdir", out, "--metadata", str(md)])
    capsys.readouterr()
    data = _payload(out)
    assert data["run"]["species"] == "Homo sapiens"
    assert data["run"]["taxid"] == 9606
    assert data["run"]["n_samples"] == 1


def test_report_command_exit_code_is_the_aggregates(tmp_path, capsys):
    out = str(tmp_path / "out")
    for m in S.PIPELINE:
        _write_result(out, m, [Finding(check_id=f"{m.upper()}.X",
                                       status=Status.WARN)])
    assert cli.main(["report", "--outdir", out]) == EXIT_WARN
    capsys.readouterr()
    assert _payload(out)["status"] == "WARN"


def test_report_command_max_table_rows_reaches_the_html(tmp_path, capsys):
    out = str(tmp_path / "out")
    _write_result(out, "qc2", [
        Finding(check_id=f"QC2.{i}", status=Status.FAIL) for i in range(30)])
    cli.main(["report", "--outdir", out, "--max-table-rows", "7"])
    capsys.readouterr()
    with open(os.path.join(out, "report.html"), encoding="utf-8") as fh:
        assert 'data-page-size="7"' in fh.read()


def test_report_command_does_not_touch_the_checkpoint(tmp_path, capsys):
    from pgqc.checkpoint import Checkpoint
    out = str(tmp_path / "out")
    _write_result(out, "stats", [Finding(check_id="STATS.X", status=Status.PASS)])
    cli.main(["report", "--outdir", out])
    capsys.readouterr()
    assert not Checkpoint(out).is_done("report")


def test_report_command_is_not_skipped_as_unimplemented(tmp_path, capsys):
    out = str(tmp_path / "out")
    code = cli.main(["report", "--outdir", out])
    capsys.readouterr()
    with open(os.path.join(out, "report", "summary.json"), encoding="utf-8") as fh:
        data = json.load(fh)
    assert not [f for f in data["findings"]
                if f["check_id"].endswith("NOT_IMPLEMENTED")]
    assert code == EXIT_SKIP
