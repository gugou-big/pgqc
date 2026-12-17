"""Tests for the CLI skeleton: parsing, planning, init, db, util formats."""

import json
import os

import pytest

from pgqc import cli
from pgqc.status import (EXIT_ERROR, EXIT_OK, EXIT_SKIP, Finding, ModuleResult,
                         Status)

MINIMAL_MD = """\
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: graph.gfa
samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
"""


@pytest.fixture
def md_file(tmp_path):
    p = tmp_path / "md.yaml"
    p.write_text(MINIMAL_MD, encoding="utf-8")
    return str(p)


# ── parser ──────────────────────────────────────────────────────────────────

def test_every_documented_command_exists():
    parser = cli.build_parser()
    actions = [a for a in parser._actions if a.dest == "command"]
    assert actions, "no subparsers registered"
    names = set(actions[0].choices)
    assert {"validate", "prepare", "stats", "qc1", "qc2", "qc3", "qc4", "qc5",
            "report", "run", "db", "util", "init"} <= names


def test_common_options_are_on_each_module_subcommand():
    parser = cli.build_parser()
    sub = next(a for a in parser._actions if a.dest == "command")
    for name in ("validate", "prepare", "stats", "qc1", "qc2", "qc3", "qc4",
                 "qc5", "report", "run"):
        opts = {o for act in sub.choices[name]._actions for o in act.option_strings}
        for expected in ("--metadata", "--outdir", "--tmpdir", "--threads",
                         "--config", "--log-level", "--lang", "--resume",
                         "--force", "--dry-run"):
            assert expected in opts, f"{name} is missing {expected}"


def test_no_command_prints_help_and_skips(capsys):
    assert cli.main([]) == EXIT_SKIP
    assert "COMMAND" in capsys.readouterr().out


def test_qc2_exposes_the_design_parameters():
    parser = cli.build_parser()
    sub = next(a for a in parser._actions if a.dest == "command")
    opts = {o for act in sub.choices["qc2"]._actions for o in act.option_strings}
    assert {"--mode", "--probe-length", "--probe-mode", "--min-rank",
            "--thresholds"} <= opts


def test_qc2_min_rank_choices_cover_the_calibrated_ranks():
    parser = cli.build_parser()
    sub = next(a for a in parser._actions if a.dest == "command")
    act = next(a for a in sub.choices["qc2"]._actions
               if a.dest == "min_rank")
    assert "cross_phylum" in act.choices
    assert "cross_kingdom" in act.choices


# ── init ────────────────────────────────────────────────────────────────────

def test_init_writes_metadata_and_config(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    assert cli.main(["init"]) == EXIT_OK
    assert (tmp_path / "pgqc-metadata.yaml").exists()
    assert (tmp_path / "pgqc-config.yaml").exists()
    out = capsys.readouterr().out
    assert "wrote pgqc-metadata.yaml" in out


def test_init_does_not_overwrite_without_force(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "pgqc-metadata.yaml").write_text("keep me", encoding="utf-8")
    assert cli.main(["init"]) == EXIT_OK
    assert (tmp_path / "pgqc-metadata.yaml").read_text(encoding="utf-8") == "keep me"
    assert "not overwritten" in capsys.readouterr().err


def test_init_force_overwrites(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "pgqc-metadata.yaml").write_text("old", encoding="utf-8")
    assert cli.main(["init", "--force"]) == EXIT_OK
    assert (tmp_path / "pgqc-metadata.yaml").read_text(encoding="utf-8") != "old"


def test_init_metadata_passes_its_own_validation(tmp_path, monkeypatch):
    from pgqc.metadata import load
    monkeypatch.chdir(tmp_path)
    cli.main(["init"])
    md = load(str(tmp_path / "pgqc-metadata.yaml"))
    assert md.taxid == 9606


def test_init_config_is_loadable(tmp_path, monkeypatch):
    from pgqc import config as C
    monkeypatch.chdir(tmp_path)
    cli.main(["init"])
    cfg = C.load(str(tmp_path / "pgqc-config.yaml"), apply_env=False)
    assert cfg["qc2"]["min_rank"] == "cross_phylum"


# ── db ──────────────────────────────────────────────────────────────────────

def test_db_list_covers_every_required_database(capsys):
    assert cli.main(["db", "list"]) == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    keys = {d["key"] for d in data}
    assert {"taxdump", "sylph_gtdb", "sylph_euk", "sylph_viral", "fcs_gx",
            "univec", "genome_size"} == keys
    gx = next(d for d in data if d["key"] == "fcs_gx")
    assert gx["size"] == "464 GiB"
    assert not gx["configured"]


def test_db_list_marks_the_viral_database_optional(capsys):
    cli.main(["db", "list"])
    data = json.loads(capsys.readouterr().out)
    viral = next(d for d in data if d["key"] == "sylph_viral")
    assert viral["required"] is False


def test_db_info_needs_a_name(capsys):
    assert cli.main(["db", "info"]) == EXIT_ERROR
    assert "needs a database name" in capsys.readouterr().err


def test_db_info_reports_the_source(capsys):
    assert cli.main(["db", "info", "fcs_gx"]) == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["key"] == "fcs_gx"
    assert "464 GiB" in data["size"]
    assert "memory" in data["notes"]


def test_db_check_reports_unconfigured_required_databases(capsys):
    code = cli.main(["db", "check"])
    assert code == EXIT_ERROR
    data = json.loads(capsys.readouterr().out)
    assert data["all_ok"] is False
    gx = next(d for d in data["databases"] if d["key"] == "fcs_gx")
    assert "not configured" in gx["problem"]


def test_db_check_passes_when_only_optional_are_missing(capsys):
    assert cli.main(["db", "check", "sylph_viral"]) == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["all_ok"] is True


def test_db_check_detects_a_configured_existing_path(tmp_path, capsys):
    p = tmp_path / "taxdump"
    p.mkdir()
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(f"databases:\n  taxdump: {p.as_posix()}\n", encoding="utf-8")
    assert cli.main(["db", "check", "taxdump", "--config", str(cfg)]) == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["databases"][0]["ok"] is True


def test_db_check_detects_a_configured_missing_path(tmp_path, capsys):
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text("databases:\n  taxdump: /definitely/not/here\n", encoding="utf-8")
    assert cli.main(["db", "check", "taxdump", "--config", str(cfg)]) == EXIT_ERROR
    data = json.loads(capsys.readouterr().out)
    assert "does not exist" in data["databases"][0]["problem"]


def test_db_download_gives_instructions_and_fetches_nothing(capsys):
    assert cli.main(["db", "download", "fcs_gx"]) == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["source"]
    assert any("pgqc db check" in s for s in data["instructions"])
    assert data["current_path"] == ""


def test_db_download_needs_a_name(capsys):
    assert cli.main(["db", "download"]) == EXIT_ERROR


# ── util formats ────────────────────────────────────────────────────────────

def test_util_formats_detects_a_file(tmp_path, capsys):
    p = tmp_path / "g.gfa"
    p.write_text("H\tVN:Z:1.1\nS\ts1\tACGT\nW\ts\t1\tchr1\t0\t4\t>s1\n",
                 encoding="utf-8")
    assert cli.main(["util", "formats", str(p)]) == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["format"] == "gfa1.1"


def test_util_formats_needs_a_file(capsys):
    assert cli.main(["util", "formats"]) == EXIT_ERROR


def test_unimplemented_util_action_says_so(capsys):
    assert cli.main(["util", "clip", "x"]) == EXIT_SKIP
    assert "not implemented" in capsys.readouterr().err


# ── dry run / plan ──────────────────────────────────────────────────────────

def test_dry_run_prints_the_plan_without_running(tmp_path, md_file, capsys):
    out = tmp_path / "out"
    code = cli.main(["qc2", "--metadata", md_file, "--outdir", str(out),
                     "--dry-run"])
    assert code == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["module"] == "qc2"
    assert data["species"] == {"name": "Homo sapiens", "taxid": 9606}
    assert data["n_samples"] == 1
    assert data["has_reference"] is False
    assert data["params"]["qc2"]["min_rank"] == "cross_phylum"
    assert data["params"]["has_reference"] is False
    # A dry run must not leave a checkpoint claiming work was done.
    from pgqc.checkpoint import Checkpoint
    assert not Checkpoint(str(out)).is_done("qc2")


def test_dry_run_records_the_command_line_and_params(tmp_path, md_file, capsys):
    out = tmp_path / "out"
    cli.main(["stats", "--metadata", md_file, "--outdir", str(out),
              "--threads", "4", "--dry-run"])
    capsys.readouterr()
    rec = json.loads((out / "logs" / "stats.run.json").read_text(encoding="utf-8"))
    assert rec["module"] == "stats"
    assert "--threads 4" in rec["command"]
    assert rec["params"]["topology"]["hub_degree"]["max_degree"] == 32
    assert rec["exit_code"] == EXIT_OK
    assert rec["pgqc_version"]


def test_cli_overrides_reach_the_config(tmp_path, md_file, capsys):
    out = tmp_path / "out"
    cli.main(["qc2", "--metadata", md_file, "--outdir", str(out),
              "--min-rank", "cross_class", "--probe-length", "3000",
              "--dry-run"])
    data = json.loads(capsys.readouterr().out)
    assert data["params"]["qc2"]["min_rank"] == "cross_class"
    assert data["params"]["qc2"]["probe_length"] == 3000


def test_missing_metadata_is_an_error_not_a_traceback(tmp_path, capsys):
    out = tmp_path / "out"
    code = cli.main(["qc2", "--outdir", str(out), "--dry-run"])
    assert code == EXIT_ERROR
    assert "--metadata is required" in capsys.readouterr().err


def test_broken_metadata_is_an_error_not_a_traceback(tmp_path, capsys):
    bad = tmp_path / "bad.yaml"
    bad.write_text("schema_version: 1\nspecies: {}\n", encoding="utf-8")
    out = tmp_path / "out"
    code = cli.main(["qc1", "--metadata", str(bad), "--outdir", str(out),
                     "--dry-run"])
    assert code == EXIT_ERROR
    err = capsys.readouterr().err
    assert "species.name is required" in err


def test_module_result_add_returns_self_for_chaining():
    r = ModuleResult(module="qc2")
    assert r.add(Finding(check_id="A", status=Status.PASS)) is r
    assert r.add(Finding(check_id="B", status=Status.WARN)) is r
    assert len(r.findings) == 2


def test_unimplemented_module_reports_skipped_not_a_clean_pass(tmp_path, md_file, capsys,
                                                                 monkeypatch):
    """A module with no implementation must not look like a passing run.

    An empty result would give exit 0 and read as "nothing wrong"; the explicit
    SKIPPED finding gives exit 4, which is what the design asks for.  Every
    module is wired now, so the gap is injected rather than borrowed.
    """
    from pgqc import modules
    monkeypatch.delitem(modules.registry, "qc2", raising=False)
    out = tmp_path / "out"
    code = cli.main(["qc2", "--metadata", md_file, "--outdir", str(out)])
    assert code == EXIT_SKIP
    capsys.readouterr()
    data = json.loads((out / "qc2" / "summary.json").read_text(encoding="utf-8"))
    assert data["status"] == "SKIPPED"
    assert data["counts"]["SKIPPED"] == 1
    assert data["findings"][0]["check_id"] == "QC2.NOT_IMPLEMENTED"


def test_unimplemented_module_is_recorded_in_the_log(tmp_path, md_file, capsys,
                                                      monkeypatch):
    from pgqc import modules
    monkeypatch.delitem(modules.registry, "qc4", raising=False)
    out = tmp_path / "out"
    cli.main(["qc4", "--metadata", md_file, "--outdir", str(out)])
    capsys.readouterr()
    rec = json.loads((out / "logs" / "qc4.run.json").read_text(encoding="utf-8"))
    assert rec["exit_code"] == EXIT_SKIP
    assert rec["finished"]
    assert rec["elapsed_s"] >= 0


def test_run_dry_run_lists_the_pipeline(tmp_path, md_file, capsys):
    out = tmp_path / "out"
    code = cli.main(["run", "--metadata", md_file, "--outdir", str(out),
                     "--dry-run"])
    assert code == EXIT_OK
    data = json.loads(capsys.readouterr().out)
    assert data["module"] == "run"


def test_run_until_limits_the_pipeline():
    assert cli.PIPELINE[0] == "prepare"
    assert cli.PIPELINE[-1] == "report"
    assert cli.PIPELINE.index("qc2") < cli.PIPELINE.index("qc3")
