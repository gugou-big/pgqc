"""Tests for the subprocess wrapper.

The behaviour under test — deleting declared outputs when a command fails — is
what prevents a truncated file from being reused by a later "output exists,
skip" check.  That is exactly how the 261214 linear run ended up scoring 1.23 Mb
consensuses.
"""

import os
import sys

import pytest

from pgqc.runner import (CmdResult, ToolError, peak_rss_of,
                         peak_rss_of_children, require_all, run, which)


def test_successful_command_captures_output():
    r = run([sys.executable, "-c", "print('hello')"], label="ok")
    assert r.ok
    assert r.returncode == 0
    assert "hello" in r.stdout
    assert r.elapsed_s >= 0


def test_missing_input_is_reported_before_running(tmp_path):
    with pytest.raises(ToolError, match="input missing"):
        run([sys.executable, "-c", "pass"], label="x",
            inputs=[str(tmp_path / "absent")], check=False)


def test_failing_command_raises_with_context():
    with pytest.raises(ToolError) as exc:
        run([sys.executable, "-c", "import sys; sys.stderr.write('boom\\n'); "
                                   "sys.exit(3)"], label="fails")
    msg = str(exc.value)
    assert "exit 3" in msg
    assert "boom" in msg
    assert "cmd:" in msg


def test_failing_command_removes_declared_outputs(tmp_path):
    out = tmp_path / "partial.txt"
    out.write_text("half written", encoding="utf-8")
    with pytest.raises(ToolError):
        run([sys.executable, "-c", "import sys; sys.exit(1)"],
            label="fails", outputs=[str(out)])
    assert not out.exists(), "a failed command must not leave its outputs behind"


def test_failing_command_does_not_touch_other_files(tmp_path):
    keep = tmp_path / "keep.txt"
    keep.write_text("mine", encoding="utf-8")
    with pytest.raises(ToolError):
        run([sys.executable, "-c", "import sys; sys.exit(1)"],
            label="fails", outputs=[str(tmp_path / "other.txt")])
    assert keep.exists()


def test_successful_command_keeps_outputs(tmp_path):
    out = tmp_path / "made.txt"
    run([sys.executable, "-c", f"open(r'{out}', 'w').write('done')"],
        label="writes", outputs=[str(out)])
    assert out.read_text(encoding="utf-8") == "done"


def test_check_false_returns_the_result(tmp_path):
    r = run([sys.executable, "-c", "import sys; sys.exit(7)"],
            label="rc", check=False)
    assert not r.ok
    assert r.returncode == 7


def test_command_not_found_is_a_tool_error():
    with pytest.raises(ToolError, match="command not found"):
        run(["definitely-not-a-real-tool-xyz"], label="missing")


def test_stdout_redirect_to_file(tmp_path):
    target = tmp_path / "sub" / "out.txt"
    r = run([sys.executable, "-c", "print('redirected')"],
            label="redir", stdout_path=str(target))
    assert r.ok
    assert "redirected" in target.read_text(encoding="utf-8")


def test_log_file_captures_the_command(tmp_path):
    logdir = tmp_path / "logs"
    r = run([sys.executable, "-c", "import sys; sys.stderr.write('note\\n')"],
            label="logged", logdir=str(logdir))
    assert r.log_path
    assert "note" in open(r.log_path, encoding="utf-8").read()


def test_tail_returns_the_last_lines():
    r = CmdResult(cmd=["x"], returncode=1,
                  stderr="\n".join(f"line{i}" for i in range(50)))
    assert r.tail(5).splitlines() == [f"line{i}" for i in range(45, 50)]


def test_tail_falls_back_to_stdout():
    r = CmdResult(cmd=["x"], returncode=1, stdout="only stdout")
    assert r.tail() == "only stdout"


def test_require_all_reports_every_missing_tool_at_once():
    with pytest.raises(ToolError) as exc:
        require_all(["definitely-absent-a", "definitely-absent-b"])
    msg = str(exc.value)
    assert "definitely-absent-a" in msg and "definitely-absent-b" in msg


def test_require_all_accepts_present_tools():
    found = require_all([os.path.basename(sys.executable).replace(".exe", "")])
    assert found


def test_which_returns_none_for_absent_tools():
    assert which("definitely-not-a-real-tool-xyz") is None


# ── peak memory of the tools ────────────────────────────────────────────────

def test_child_peak_rss_is_measured_after_a_child_runs():
    """The tools decide whether a run fits on a machine, not pgqc itself.

    ``peak_rss_mb`` in the run record is pgqc's own RSS, which is small; without
    this figure there is no baseline for the QC2 memory question at all.
    """
    before = peak_rss_of_children()
    run([sys.executable, "-c", "x = bytearray(64 * 1024 * 1024)"], label="alloc")
    after = peak_rss_of_children()
    if before is None:
        # Windows has no ``resource``; the value must be absent, never a fake 0.
        assert after is None
        return
    assert after is not None and after > 0
    assert after >= before


def test_peak_rss_of_a_pid_is_none_on_a_missing_process():
    # a pid that cannot exist: the function must say "unknown", not raise
    assert peak_rss_of(2 ** 31 - 1) is None


def test_run_record_carries_the_child_peak(tmp_path):
    from pgqc.logging import RunLogger
    lg = RunLogger(str(tmp_path), "qc2", argv=["pgqc", "qc2"])
    rec = lg.close(0)
    d = rec.to_dict()
    assert "child_peak_rss_mb" in d
    # None where the OS does not expose it; a number otherwise
    assert d["child_peak_rss_mb"] is None or d["child_peak_rss_mb"] > 0
