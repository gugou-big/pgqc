"""Tests for configuration loading, overrides and the thread budget."""

import os

import pytest
import yaml

from pgqc import config as C


def test_defaults_contain_every_module():
    for section in ("resources", "databases", "prepare", "stats", "qc1", "qc2",
                    "qc3", "qc4", "qc5", "report"):
        assert section in C.DEFAULTS


def test_shipped_defaults_match_the_design_decisions():
    # D5: fixed 5 kb probe, explicit --probe-length, no auto-scaling.
    assert C.DEFAULTS["qc2"]["probe_length"] == 5000
    assert C.DEFAULTS["qc2"]["probe_mode"] == "allele"
    # The min-rank default was changed after the cross_kingdom run dropped every
    # same-kingdom contaminant (fruit fly: 10/10 samples at recall 0).
    assert C.DEFAULTS["qc2"]["min_rank"] == "cross_phylum"
    # D6: merge is a fallback, not the default mode.
    assert C.DEFAULTS["qc2"]["mode"] == "probe"
    # D4: topology thresholds are config items with conservative defaults.
    topo = C.DEFAULTS["stats"]["topology"]
    assert topo["isolated_nodes"]["level"] == "FAIL"
    assert topo["loop_fraction"]["max_fraction"] == 0.05
    assert topo["hub_degree"]["max_degree"] == 32
    assert topo["report_observed"] is True
    # QC1 verdict at genus level, as decided.
    assert C.DEFAULTS["qc1"]["rank_level"] == "genus"
    # Viral sylph database off by default.
    assert C.DEFAULTS["databases"]["sylph_viral"] == ""


def test_deep_merge_does_not_mutate_the_base():
    base = {"a": {"b": 1, "c": 2}, "d": 3}
    out = C.deep_merge(base, {"a": {"b": 9}})
    assert out == {"a": {"b": 9, "c": 2}, "d": 3}
    assert base["a"]["b"] == 1


def test_load_without_path_returns_defaults():
    cfg = C.load(None, apply_env=False)
    assert cfg == C.DEFAULTS


def test_load_merges_a_user_file(tmp_path):
    p = tmp_path / "cfg.yaml"
    p.write_text(yaml.safe_dump({"qc2": {"min_rank": "cross_class"},
                                 "databases": {"fcs_gx": "/db/all.gxi"}}),
                 encoding="utf-8")
    cfg = C.load(str(p), apply_env=False)
    assert cfg["qc2"]["min_rank"] == "cross_class"
    assert cfg["qc2"]["probe_length"] == 5000          # untouched default
    assert cfg["databases"]["fcs_gx"] == "/db/all.gxi"


def test_load_rejects_a_non_mapping(tmp_path):
    p = tmp_path / "cfg.yaml"
    p.write_text("- just\n- a\n- list\n", encoding="utf-8")
    with pytest.raises(ValueError, match="mapping"):
        C.load(str(p), apply_env=False)


# ── relative paths in a config file ─────────────────────────────────────────

def test_relative_paths_resolve_against_the_config_file(tmp_path):
    """A config that ships with a dataset must work from any directory."""
    sub = tmp_path / "ds"
    sub.mkdir()
    p = sub / "cfg.yaml"
    p.write_text("databases:\n  taxdump: taxdump\n"
                 "qc4:\n  genome_size_db:\n    tsv: sizes.tsv\n",
                 encoding="utf-8")
    cfg = C.load(str(p), apply_env=False)
    assert cfg["databases"]["taxdump"] == os.path.join(str(sub), "taxdump")
    assert cfg["qc4"]["genome_size_db"]["tsv"] == os.path.join(str(sub),
                                                                "sizes.tsv")


def test_absolute_paths_are_left_untouched(tmp_path):
    p = tmp_path / "cfg.yaml"
    p.write_text("databases:\n  fcs_gx: /db/all.gxi\n", encoding="utf-8")
    cfg = C.load(str(p), apply_env=False)
    assert cfg["databases"]["fcs_gx"] == "/db/all.gxi"


def test_a_windows_path_stays_absolute_on_every_platform(tmp_path):
    # os.path.isabs() answers for the running platform only; a drive path read
    # on Linux must not be joined onto the config directory.
    p = tmp_path / "cfg.yaml"
    p.write_text("databases:\n  fcs_gx: C:/db/all.gxi\n", encoding="utf-8")
    cfg = C.load(str(p), apply_env=False)
    assert cfg["databases"]["fcs_gx"] == "C:/db/all.gxi"


def test_empty_and_missing_path_settings_are_not_touched(tmp_path):
    p = tmp_path / "cfg.yaml"
    p.write_text("databases:\n  taxdump: ''\n", encoding="utf-8")
    cfg = C.load(str(p), apply_env=False)
    assert cfg["databases"]["taxdump"] == ""
    assert cfg["databases"]["sylph_viral"] == ""       # untouched default


def test_only_path_keys_are_resolved(tmp_path):
    # a tool name and a command-line string are not paths
    p = tmp_path / "cfg.yaml"
    p.write_text("tools:\n  vg: vg\nqc2:\n  mode: probe\n", encoding="utf-8")
    cfg = C.load(str(p), apply_env=False)
    assert cfg["tools"]["vg"] == "vg"
    assert cfg["qc2"]["mode"] == "probe"


def test_every_path_key_exists_in_the_defaults():
    # a key the defaults do not define could never be set by a user file
    for dotted in C.PATH_KEYS:
        node = C.DEFAULTS
        for part in dotted.split("."):
            assert isinstance(node, dict) and part in node, dotted
            node = node[part]


def test_an_environment_override_is_taken_as_written(tmp_path, monkeypatch):
    # the caller's environment is explicit; it is not joined onto the config dir
    p = tmp_path / "cfg.yaml"
    p.write_text("databases:\n  taxdump: taxdump\n", encoding="utf-8")
    monkeypatch.setenv("PGQC_DATABASES_TAXDUMP", "elsewhere")
    cfg = C.load(str(p))
    assert cfg["databases"]["taxdump"] == "elsewhere"


def test_get_walks_dotted_paths():
    cfg = C.load(None, apply_env=False)
    assert C.get(cfg, "qc2.min_rank") == "cross_phylum"
    assert C.get(cfg, "qc2.nope", "fallback") == "fallback"
    assert C.get(cfg, "nope.nope") is None


# ── environment overrides ───────────────────────────────────────────────────

def test_env_override_casts_to_the_default_type(monkeypatch):
    monkeypatch.setenv("PGQC_QC2_MIN_RANK", "cross_class")
    monkeypatch.setenv("PGQC_QC2_PROBE_LENGTH", "3000")
    monkeypatch.setenv("PGQC_RESOURCES_KEEP_INTERMEDIATE", "true")
    cfg = C.load(None)
    assert cfg["qc2"]["min_rank"] == "cross_class"      # str
    assert cfg["qc2"]["probe_length"] == 3000           # int
    assert cfg["resources"]["keep_intermediate"] is True  # bool


def test_env_override_of_a_list(monkeypatch):
    monkeypatch.setenv("PGQC_QC1_SKIP_TAXIDS", "9606, 10090")
    cfg = C.load(None)
    assert cfg["qc1"]["skip_taxids"] == ["9606", "10090"]


def test_env_override_ignores_unknown_keys(monkeypatch):
    # A typo must not create a setting nothing reads.
    monkeypatch.setenv("PGQC_QC2_MIN_RANKK", "cross_class")
    cfg = C.load(None)
    assert cfg["qc2"]["min_rank"] == "cross_phylum"
    assert "min_rankk" not in cfg["qc2"]


def test_env_override_reaches_one_nested_level(monkeypatch):
    monkeypatch.setenv("PGQC_STATS_TOPOLOGY_HUB_DEGREE_MAX_DEGREE", "64")
    cfg = C.load(None)
    assert cfg["stats"]["topology"]["hub_degree"]["max_degree"] == 64


def test_bad_numeric_env_value_is_kept_as_string(monkeypatch):
    monkeypatch.setenv("PGQC_QC2_PROBE_LENGTH", "not-a-number")
    cfg = C.load(None)
    assert cfg["qc2"]["probe_length"] == "not-a-number"   # caller validates


# ── provenance ──────────────────────────────────────────────────────────────

def test_shipped_defaults_all_carry_provenance():
    assert C.validate_provenance(C.load(None, apply_env=False)) == []


def test_missing_provenance_is_reported():
    cfg = C.load(None, apply_env=False)
    del cfg["qc2"]["provenance"]
    problems = C.validate_provenance(cfg)
    assert any(section == "qc2" and "no provenance" in msg for section, msg in problems)


def test_empty_provenance_field_is_reported():
    cfg = C.load(None, apply_env=False)
    cfg["qc1"]["provenance"]["dataset"] = ""
    problems = C.validate_provenance(cfg)
    assert any(section == "qc1" and "dataset" in msg for section, msg in problems)


def test_caveat_is_recorded_for_the_uncalibrated_qc2_ranks():
    cfg = C.load(None, apply_env=False)
    caveat = cfg["qc2"]["provenance"]["caveat"]
    assert "cross_order" in caveat and "not calibrated" in caveat


# ── thread budget ───────────────────────────────────────────────────────────

def test_budget_never_exceeds_the_total():
    for total in (1, 2, 7, 8, 16, 40, 64):
        for per_job in (1, 4, 8, 16):
            jobs, t = C.thread_budget(total, per_job)
            assert jobs >= 1 and t >= 1
            assert jobs * t <= total, (total, per_job, jobs, t)


def test_budget_uses_all_threads_when_divisible():
    assert C.thread_budget(16, 8) == (2, 8)
    assert C.thread_budget(40, 8) == (5, 8)
    assert C.thread_budget(8, 8) == (1, 8)


def test_budget_degrades_gracefully_when_too_few_threads():
    # Fewer threads than one job wants: one job, all the threads.
    assert C.thread_budget(4, 8) == (1, 4)


def test_budget_zero_means_auto():
    jobs, t = C.thread_budget(0, 4)
    assert jobs >= 1 and t >= 1


def test_auto_threads_is_capped():
    assert 1 <= C.auto_threads() <= 40
