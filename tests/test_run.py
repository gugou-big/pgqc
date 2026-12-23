"""``pgqc run`` and the checkpoint wiring.

The checkpoint was written in stage 1 but never called by the CLI, so
``--resume`` silently did nothing; these tests pin the wiring down.  They also
pin two behaviours a pipeline gets wrong easily:

* a module that fails stops the QC modules after it, but the report is still
  written -- otherwise a partial run produces no summary at all;
* the printed payload is built from what is on disk, so a module skipped by
  ``--resume`` is still part of the run instead of vanishing from the output.
"""

import json
import os

import pytest

from pgqc import cli, modules
from pgqc.checkpoint import Checkpoint
from pgqc.status import EXIT_FAIL, EXIT_OK, EXIT_SKIP, Finding, ModuleResult, Status

MINIMAL_MD = """\
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: graph.gfa
samples:
  - name: HG1
    ploidy: 2
    haplotypes: ["1", "2"]
"""


@pytest.fixture
def md_file(tmp_path):
    p = tmp_path / "md.yaml"
    p.write_text(MINIMAL_MD, encoding="utf-8")
    return str(p)


def _fake(module, status=Status.PASS, raises=None):
    """A registry entry that returns one finding (or raises)."""
    def impl(args, cfg, logger, ckpt):
        if raises is not None:
            raise raises
        return ModuleResult(module=module).add(
            Finding(check_id=f"{module.upper()}.X", status=status))
    return impl


def _install(monkeypatch, table):
    for name, impl in table.items():
        monkeypatch.setitem(modules.registry, name, impl)


def _payload(capsys):
    out = capsys.readouterr().out
    return json.loads(out[out.index("{"):])


# ── a single module records itself ──────────────────────────────────────────

def test_a_finished_module_is_recorded_in_the_checkpoint(tmp_path, md_file, capsys):
    out = str(tmp_path / "out")
    from pgqc import modules as M
    orig = M.registry["stats"]
    M.registry["stats"] = _fake("stats")
    try:
        assert cli.main(["stats", "--metadata", md_file, "--outdir", out]) == EXIT_OK
    finally:
        M.registry["stats"] = orig
    capsys.readouterr()
    ck = Checkpoint(out)
    assert ck.is_done("stats")
    assert ck.modules["stats"].outputs == [os.path.join("stats", "summary.json")]


def test_a_crashed_module_is_recorded_as_failed_and_still_explained(
        tmp_path, md_file, capsys):
    out = str(tmp_path / "out")
    from pgqc import modules as M
    orig = M.registry["qc4"]
    M.registry["qc4"] = _fake("qc4", raises=RuntimeError("KMC exploded"))
    try:
        code = cli.main(["qc4", "--metadata", md_file, "--outdir", out])
    finally:
        M.registry["qc4"] = orig
    capsys.readouterr()
    assert code == EXIT_FAIL
    # not reusable: --resume must rerun a crash
    assert not Checkpoint(out).is_done("qc4")
    assert "KMC exploded" in Checkpoint(out).modules["qc4"].error
    # ... but the reason is on disk for the report
    with open(os.path.join(out, "qc4", "summary.json"), encoding="utf-8") as fh:
        data = json.load(fh)
    assert data["status"] == "FAIL"
    assert data["findings"][0]["check_id"] == "QC4.CRASH"
    assert "KMC exploded" in data["findings"][0]["message"]


def test_a_module_that_writes_nothing_is_not_marked_done(tmp_path, md_file, capsys):
    out = str(tmp_path / "out")
    from pgqc import modules as M
    orig = M.registry["qc5"]
    M.registry["qc5"] = lambda args, cfg, logger, ckpt: ModuleResult(module="qc5")
    try:
        cli.main(["qc5", "--metadata", md_file, "--outdir", out])
    finally:
        M.registry["qc5"] = orig
    capsys.readouterr()
    assert not Checkpoint(out).is_done("qc5")


# ── resume ──────────────────────────────────────────────────────────────────

def test_resume_skips_a_finished_module(tmp_path, md_file, capsys, monkeypatch):
    out = str(tmp_path / "out")
    calls = []
    from pgqc import modules as M
    orig = M.registry["stats"]

    def counting(args, cfg, logger, ckpt):
        calls.append("stats")
        return _fake("stats")(args, cfg, logger, ckpt)

    M.registry["stats"] = counting
    try:
        cli.main(["stats", "--metadata", md_file, "--outdir", out])
        capsys.readouterr()
        assert calls == ["stats"]
        assert cli.main(["stats", "--metadata", md_file, "--outdir", out]) == EXIT_OK
        capsys.readouterr()
        assert calls == ["stats"], "a finished module must not run again"
        # --force reruns it
        cli.main(["stats", "--metadata", md_file, "--outdir", out, "--force"])
        capsys.readouterr()
        assert calls == ["stats", "stats"]
    finally:
        M.registry["stats"] = orig


def test_changed_parameters_invalidate_the_checkpoint(tmp_path, md_file, capsys):
    from pgqc import config as C
    from pgqc.checkpoint import params_hash
    from pgqc.metadata import load

    out = str(tmp_path / "out")
    md = load(md_file)
    cfg = C.load(apply_env=False)
    old_hash = params_hash(cli._module_params("qc5", cfg, md))

    from pgqc import modules as M
    orig = M.registry["qc5"]
    M.registry["qc5"] = _fake("qc5")
    try:
        cli.main(["qc5", "--metadata", md_file, "--outdir", out])
        capsys.readouterr()
        assert Checkpoint(out).modules["qc5"].params_hash == old_hash

        cli.main(["qc5", "--metadata", md_file, "--outdir", out,
                  "--short-threshold", "500"])
        capsys.readouterr()
        # it ran again under the new threshold, and is recorded for that one
        st = Checkpoint(out).modules["qc5"]
        assert st.status == "done"
        assert st.params_hash != old_hash
        cfg["qc5"]["short_threshold_bp"] = 500
        assert st.params_hash == params_hash(cli._module_params("qc5", cfg, md))
    finally:
        M.registry["qc5"] = orig


def test_deleting_the_result_invalidates_the_checkpoint(tmp_path, md_file, capsys):
    out = str(tmp_path / "out")
    from pgqc import modules as M
    orig = M.registry["stats"]
    M.registry["stats"] = _fake("stats")
    try:
        cli.main(["stats", "--metadata", md_file, "--outdir", out])
        capsys.readouterr()
        os.remove(os.path.join(out, "stats", "summary.json"))
        assert not Checkpoint(out).is_done("stats")
        assert "outputs missing" in Checkpoint(out).why_not_reused("stats")
    finally:
        M.registry["stats"] = orig


# ── run ─────────────────────────────────────────────────────────────────────

def test_run_continues_past_a_failure_and_still_writes_the_report(
        tmp_path, md_file, capsys, monkeypatch):
    """The default: a FAIL does not hide the remaining QC points.

    Each module is an independent verdict, so a seconds-long stats FAIL says
    nothing about whether QC2/QC3 would pass.  Stopping there cost a rerun
    that can be hours long.
    """
    out = str(tmp_path / "out")
    table = {m: _fake(m) for m in cli.PIPELINE if m != "report"}
    table["qc1"] = _fake("qc1", status=Status.FAIL)
    table["report"] = modules.registry["report"]
    _install(monkeypatch, table)

    code = cli.main(["run", "--metadata", md_file, "--outdir", out])
    payload = _payload(capsys)
    assert code == EXIT_FAIL
    # every module ran, including the ones after the failure
    for m in ("qc2", "qc3"):
        assert os.path.exists(os.path.join(out, m, "summary.json"))
    assert os.path.exists(os.path.join(out, "report.html"))
    assert os.path.exists(os.path.join(out, "summary.json"))
    by = {m["module"]: m for m in payload["modules"]}
    assert by["qc2"]["ran"] is True
    assert by["qc1"]["status"] == "FAIL"
    # a FAIL is still a FAIL: the exit code and the status do not soften
    assert payload["status"] == "FAIL"
    # nothing is listed as not run, because everything ran
    assert payload["not_run"] == []


def test_stop_on_fail_restores_the_old_behaviour(
        tmp_path, md_file, capsys, monkeypatch):
    out = str(tmp_path / "out")
    table = {m: _fake(m) for m in cli.PIPELINE if m != "report"}
    table["qc1"] = _fake("qc1", status=Status.FAIL)
    table["report"] = modules.registry["report"]
    _install(monkeypatch, table)

    code = cli.main(["run", "--metadata", md_file, "--outdir", out,
                     "--stop-on-fail"])
    payload = _payload(capsys)
    assert code == EXIT_FAIL
    # prepare, stats, qc4, qc5 ran; qc1 failed; qc2 and qc3 were not attempted
    assert not os.path.exists(os.path.join(out, "qc2", "summary.json"))
    assert not os.path.exists(os.path.join(out, "qc3", "summary.json"))
    # the report was still written
    assert os.path.exists(os.path.join(out, "report.html"))
    assert os.path.exists(os.path.join(out, "summary.json"))
    by = {m["module"]: m for m in payload["modules"]}
    assert by["qc2"]["ran"] is False
    assert by["qc1"]["status"] == "FAIL"
    assert payload["complete"] is False
    assert "qc2" in payload["not_run"]


def test_run_payload_keeps_modules_skipped_by_resume(
        tmp_path, md_file, capsys, monkeypatch):
    out = str(tmp_path / "out")
    table = {m: _fake(m) for m in cli.PIPELINE if m != "report"}
    table["report"] = modules.registry["report"]
    _install(monkeypatch, table)

    cli.main(["run", "--metadata", md_file, "--outdir", out, "--until", "stats"])
    capsys.readouterr()
    second = cli.main(["run", "--metadata", md_file, "--outdir", out])
    payload = _payload(capsys)
    by = {m["module"]: m for m in payload["modules"]}
    # prepare and stats were reused, not rerun, and are still in the payload
    assert by["prepare"]["ran"] and by["stats"]["ran"]
    assert by["prepare"]["status"] == "PASS"
    assert payload["complete"] is True
    assert second == EXIT_OK


def test_run_reports_not_run_modules_as_not_run(
        tmp_path, md_file, capsys, monkeypatch):
    out = str(tmp_path / "out")
    table = {m: _fake(m) for m in cli.PIPELINE if m != "report"}
    table["report"] = modules.registry["report"]
    _install(monkeypatch, table)
    code = cli.main(["run", "--metadata", md_file, "--outdir", out,
                     "--until", "stats"])
    payload = _payload(capsys)
    by = {m["module"]: m for m in payload["modules"]}
    assert by["qc1"]["ran"] is False
    assert "qc1" in payload["not_run"]
    # a partial run cannot exit 0
    assert code == EXIT_SKIP


def test_run_with_bad_metadata_is_an_error_not_a_traceback(tmp_path, capsys):
    bad = tmp_path / "bad.yaml"
    bad.write_text("schema_version: 1\nspecies: {}\n", encoding="utf-8")
    out = str(tmp_path / "out")
    code = cli.main(["run", "--metadata", str(bad), "--outdir", out])
    err = capsys.readouterr().err
    assert code == 3
    assert "species.name is required" in err


@pytest.mark.parametrize("switch", [("--skip", "qc1"), ("--until", "stats")])
def test_new_partial_run_never_counts_older_full_results(
        tmp_path, md_file, capsys, monkeypatch, switch):
    out = tmp_path / "result"
    table = {m: _fake(m) for m in cli.PIPELINE if m != "report"}
    table["report"] = modules.registry["report"]
    _install(monkeypatch, table)
    args = ["run", "--metadata", md_file, "--outdir", str(out)]
    assert cli.main(args) == EXIT_OK
    capsys.readouterr()
    old = (out / "qc1/summary.json").read_bytes()
    assert cli.main(args + list(switch)) == EXIT_SKIP
    for payload in (_payload(capsys), json.loads((out/"summary.json").read_text(encoding="utf8"))):
        assert "qc1" in payload["not_run"]
        assert payload["complete"] is False
        assert payload["exit_code"] == 4
    assert (out / "qc1/summary.json").read_bytes() == old
    assert cli.main(["report","--outdir",str(out),"--lang","zh"])==EXIT_SKIP
    rerendered=json.loads((out/"summary.json").read_text(encoding="utf8"))
    assert "qc1" in rerendered["not_run"] and not rerendered["complete"]
    if switch[0]=="--skip":
        assert cli.main(["qc1","--outdir",str(out),"--metadata",md_file,"--force"])==EXIT_OK
        assert cli.main(["report","--outdir",str(out)])==EXIT_OK
        assert json.loads((out/"summary.json").read_text(encoding="utf8"))["complete"]


def test_run_does_not_show_preflight_for_previous_graph(tmp_path,md_file,monkeypatch,capsys):
    out=tmp_path/"reuse"
    table={m:_fake(m) for m in cli.PIPELINE if m!="report"}
    table["validate"]=_fake("validate",status=Status.FAIL)
    _install(monkeypatch,table)
    args=["--metadata",md_file,"--outdir",str(out)]
    assert cli.main(["validate",*args])==EXIT_FAIL
    assert cli.main(["run",*args])==EXIT_FAIL
    capsys.readouterr()
    (tmp_path/"graph.gfa").write_text("new graph file")
    assert cli.main(["run",*args])==EXIT_OK
    result=_payload(capsys)
    assert not next(r for r in result["modules"] if r["module"]=="validate")["ran"]
    assert (out/"validate/summary.json").is_file()
    assert cli.main(["report","--outdir",str(out)])==EXIT_OK
    assert cli.main(["validate",*args])==EXIT_FAIL
    assert cli.main(["report","--outdir",str(out)])==EXIT_FAIL


def test_prepare_options_distinguish_cache_entries(tmp_path, md_file):
    def params(*switch):
        parsed = cli.build_parser().parse_args(["prepare", "--metadata", md_file, *switch])
        return cli._plan(parsed, cli._resolve_config(parsed), "prepare")["params"]
    default = params()
    assert params("--no-vcf") != default
    assert params("--sketch-only") != default
    walk = tmp_path / "walks.gfa"
    walk.write_text("A\n")
    p = params("--rgfa-walks", str(walk))
    walk.write_text("B\nmore\n")
    assert p != default and p != params("--rgfa-walks", str(walk))


def test_refresh_prepare_after_product_removed(tmp_path, md_file, capsys, monkeypatch):
    root = tmp_path / "out"
    ran = []
    def prepare(args, cfg, logger, ckpt):
        ran.append("prepare")
        folder = root / "prepare"
        folder.mkdir(parents=True, exist_ok=True)
        artifact = folder / "input.vcf.gz"
        artifact.write_bytes(b"example")
        (folder / "prepare_manifest.json").write_text("{}")
        result = ModuleResult("prepare").add(Finding("PREPARE.TEST", Status.PASS))
        result.metrics["manifest"] = {"products": {
            "input": {"path": str(artifact)},
            "fasta": {"deleted": True, "path": str(folder / "not_kept.fa")}}}
        return result
    monkeypatch.setitem(modules.registry, "prepare", prepare)
    args = ["prepare", "--metadata", md_file, "--outdir", str(root)]
    assert cli.main(args) == EXIT_OK and len(ran) == 1
    assert cli.main(args) == EXIT_OK and len(ran) == 1
    (root / "prepare/input.vcf.gz").unlink()
    assert cli.main(args) == EXIT_OK and len(ran) == 2
