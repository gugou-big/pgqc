"""Tests for the checkpoint: reuse is only allowed when it is still valid."""

import json
import os

from pgqc.checkpoint import STATE_FILE, Checkpoint, params_hash


def test_first_run_has_nothing_to_reuse(tmp_path):
    ck = Checkpoint(str(tmp_path))
    assert not ck.is_done("qc2")
    assert "no previous run" in ck.why_not_reused("qc2")


def test_done_module_with_matching_params_is_reused(tmp_path):
    ck = Checkpoint(str(tmp_path))
    params = {"qc2": {"min_rank": "cross_phylum"}}
    out = tmp_path / "qc2" / "summary.json"
    out.parent.mkdir()
    out.write_text("{}", encoding="utf-8")
    ck.start("qc2", params)
    ck.finish("qc2", outputs=["qc2/summary.json"])
    assert ck.is_done("qc2", params)


def test_replaced_action_table_invalidates_cached_qc2(tmp_path):
    ck = Checkpoint(str(tmp_path))
    out = tmp_path / "action.tsv"
    out.write_text("complete output\n")
    ck.start("qc2", {})
    ck.finish("qc2", outputs=[out.name])
    out.write_text("partial")
    loaded = Checkpoint(str(tmp_path))
    assert not loaded.is_done("qc2", {})
    assert "changed" in loaded.why_not_reused("qc2", {})


def test_changed_params_invalidate(tmp_path):
    ck = Checkpoint(str(tmp_path))
    ck.start("qc2", {"min_rank": "cross_phylum"})
    ck.finish("qc2")
    assert not ck.is_done("qc2", {"min_rank": "cross_class"})
    assert "parameters changed" in ck.why_not_reused("qc2", {"min_rank": "cross_class"})


def test_missing_output_invalidates(tmp_path):
    ck = Checkpoint(str(tmp_path))
    params = {"a": 1}
    ck.start("qc1", params)
    ck.finish("qc1", outputs=["qc1/summary.json"])     # never created
    assert not ck.is_done("qc1", params)
    assert "outputs missing" in ck.why_not_reused("qc1", params)


def test_failed_module_is_not_reused(tmp_path):
    ck = Checkpoint(str(tmp_path))
    ck.start("qc3", {})
    ck.fail("qc3", "KMC crashed")
    assert not ck.is_done("qc3")
    assert "failed" in ck.why_not_reused("qc3")


def test_state_survives_a_new_object(tmp_path):
    ck = Checkpoint(str(tmp_path))
    ck.start("prepare", {"x": 1})
    ck.finish("prepare", outputs=[])
    again = Checkpoint(str(tmp_path))
    assert again.is_done("prepare", {"x": 1})


def test_corrupt_state_file_does_not_block_a_run(tmp_path):
    (tmp_path / STATE_FILE).write_text("{not json", encoding="utf-8")
    ck = Checkpoint(str(tmp_path))
    assert not ck.is_done("qc2")
    ck.start("qc2", {})
    ck.finish("qc2")
    assert ck.is_done("qc2")


def test_state_file_records_versions(tmp_path):
    from pgqc import OUTPUT_FORMAT_VERSION, __version__
    ck = Checkpoint(str(tmp_path))
    ck.start("stats", {})
    ck.finish("stats")
    data = json.loads((tmp_path / STATE_FILE).read_text(encoding="utf-8"))
    assert data["pgqc_version"] == __version__
    assert data["output_format_version"] == OUTPUT_FORMAT_VERSION
    assert data["modules"]["stats"]["status"] == "done"


def test_future_output_format_is_not_reused(tmp_path):
    from pgqc import OUTPUT_FORMAT_VERSION
    (tmp_path / STATE_FILE).write_text(json.dumps({
        "pgqc_version": "9.9.9",
        "output_format_version": OUTPUT_FORMAT_VERSION + 1,
        "modules": {"qc2": {"status": "done", "params_hash": "", "outputs": []}},
    }), encoding="utf-8")
    ck = Checkpoint(str(tmp_path))
    assert not ck.is_done("qc2")


def test_invalidate_drops_one_module(tmp_path):
    ck = Checkpoint(str(tmp_path))
    for m in ("prepare", "stats", "qc1"):
        ck.start(m, {})
        ck.finish(m)
    ck.invalidate("stats")
    assert ck.is_done("prepare")
    assert not ck.is_done("stats")
    assert ck.is_done("qc1")


def test_invalidate_from_drops_downstream(tmp_path):
    # Changing an early module invalidates everything computed from its output.
    ck = Checkpoint(str(tmp_path))
    for m in ("prepare", "stats", "qc1", "qc2"):
        ck.start(m, {})
        ck.finish(m)
    ck.invalidate_from(["stats"])
    assert ck.is_done("prepare")
    assert not ck.is_done("stats")
    assert not ck.is_done("qc1")
    assert not ck.is_done("qc2")


def test_params_hash_is_order_independent():
    assert params_hash({"a": 1, "b": 2}) == params_hash({"b": 2, "a": 1})
    assert params_hash({"a": 1}) != params_hash({"a": 2})


def test_params_hash_handles_nested_and_non_json_values():
    h = params_hash({"a": [1, 2], "b": {"c": 3}, "d": os.getcwd()})
    assert len(h) == 16


def test_start_resets_a_previous_failure(tmp_path):
    ck = Checkpoint(str(tmp_path))
    ck.start("qc2", {})
    ck.fail("qc2", "boom")
    ck.start("qc2", {})
    assert ck.modules["qc2"].error == ""
    assert ck.modules["qc2"].status == "running"
