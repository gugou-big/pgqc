"""Tests for the status model and exit-code mapping."""

import json

import pytest

from pgqc.status import (EXIT_FAIL, EXIT_OK, EXIT_SKIP, EXIT_WARN, Finding,
                         ModuleResult, Status, aggregate, exit_code, worst)


def test_status_is_closed_and_stringifies():
    assert {s.value for s in Status} == {"PASS", "WARN", "FAIL", "SKIPPED", "NA"}
    assert str(Status.FAIL) == "FAIL"


def test_worst_orders_by_severity():
    assert worst([Status.PASS, Status.WARN]) is Status.WARN
    assert worst([Status.WARN, Status.FAIL]) is Status.FAIL
    assert worst([Status.NA, Status.PASS]) is Status.NA
    assert worst([Status.SKIPPED, Status.NA]) is Status.SKIPPED
    assert worst([]) is Status.PASS


def test_exit_codes_follow_the_design():
    assert exit_code([Status.PASS, Status.PASS]) == EXIT_OK
    assert exit_code([Status.PASS, Status.WARN]) == EXIT_WARN
    assert exit_code([Status.PASS, Status.WARN, Status.FAIL]) == EXIT_FAIL
    assert exit_code([Status.SKIPPED, Status.NA]) == EXIT_SKIP
    assert exit_code([]) == EXIT_SKIP


def test_na_alone_is_not_a_pass():
    # NA means "not applicable"; it must not be reported as a clean run.
    assert exit_code([Status.NA]) == EXIT_SKIP
    assert worst([Status.NA]) is Status.NA


@pytest.mark.parametrize("outcomes,overall,code", [
    ([], Status.SKIPPED, EXIT_SKIP),
    ([Status.NA], Status.NA, EXIT_SKIP),
    ([Status.PASS, Status.NA], Status.PASS, EXIT_OK),
    ([Status.PASS, Status.SKIPPED, Status.NA], Status.SKIPPED, EXIT_SKIP),
    ([Status.NA, Status.WARN], Status.WARN, EXIT_WARN),
    ([Status.FAIL, Status.NA, Status.SKIPPED], Status.FAIL, EXIT_FAIL),
])
def test_applicability_in_module_and_aggregate(outcomes, overall, code):
    res = ModuleResult("validate", [
        Finding(f"CHECK.{n}", status) for n, status in enumerate(outcomes)])
    assert res.status is overall
    payload = aggregate([res])
    assert payload["exit_code"] == code
    assert payload["status"] == overall.value
    assert payload["counts"]["NA"] == outcomes.count(Status.NA)


def test_finding_roundtrips_through_json():
    f = Finding(check_id="QC2.CONTAM.CLUSTER", status=Status.FAIL,
                reason_code="CONTAM_CROSS_PHYLUM",
                observed={"contam_bp": 128456}, threshold={"min_score": 500},
                evidence="HIGH", scope={"sample": "HG01106"})
    back = Finding.from_dict(json.loads(json.dumps(f.to_dict())))
    assert back == f
    assert back.status is Status.FAIL


def test_finding_accepts_status_as_string():
    assert Finding(check_id="X", status="WARN").status is Status.WARN


def test_finding_requires_a_check_id():
    with pytest.raises(ValueError):
        Finding(check_id="", status=Status.PASS)


def test_module_result_aggregates_its_findings():
    r = ModuleResult(module="qc2")
    r.add(Finding(check_id="A", status=Status.PASS))
    r.add(Finding(check_id="B", status=Status.WARN))
    assert r.status is Status.WARN
    assert r.counts()["PASS"] == 1
    assert r.counts()["WARN"] == 1
    assert r.counts()["FAIL"] == 0


def test_module_result_writes_readable_json(tmp_path):
    r = ModuleResult(module="stats", metrics={"nodes": 42})
    r.add(Finding(check_id="STATS.TOPOLOGY.ISOLATED", status=Status.FAIL,
                  reason_code="ISOLATED_NODES", observed=3))
    path = tmp_path / "summary.json"
    r.write_json(path)
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["module"] == "stats"
    assert data["status"] == "FAIL"
    assert data["findings"][0]["reason_code"] == "ISOLATED_NODES"
    assert data["metrics"]["nodes"] == 42


def test_aggregate_lists_problems_worst_first():
    a = ModuleResult(module="stats")
    a.add(Finding(check_id="STATS.WARN_ITEM", status=Status.WARN))
    b = ModuleResult(module="qc2")
    b.add(Finding(check_id="QC2.FAIL_ITEM", status=Status.FAIL))
    payload = aggregate([a, b])
    assert payload["status"] == "FAIL"
    assert payload["exit_code"] == EXIT_FAIL
    assert [p["check_id"] for p in payload["problems"]] == ["QC2.FAIL_ITEM", "STATS.WARN_ITEM"]
    assert payload["counts"]["FAIL"] == 1
    assert payload["counts"]["WARN"] == 1
