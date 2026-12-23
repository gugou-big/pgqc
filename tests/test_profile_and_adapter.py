"""Regressions for profile input selection and advisory UniVec matches."""
import csv
from pathlib import Path
import random
from types import SimpleNamespace

import pytest

from pgqc import cli, runner
from pgqc.modules import qc1, qc2
from pgqc.scripts import qc1_sylph_assign as assign
from pgqc.scripts.vector_tiered import parse_tiers
from pgqc.status import Status, verdict


@pytest.mark.parametrize("command", ["qc1", "run"])
@pytest.mark.parametrize("minimum", [1, 3])
def test_correction_reaches_checks_and_profiles(tmp_path, monkeypatch, command, minimum):
    cfg = cli._resolve_config(cli.build_parser().parse_args(
        [command, "--sylph-min-count-correct", str(minimum)]))
    sample = tmp_path / "hap.fa"
    sample.write_text(">h\nACGT\n")
    table = tmp_path / "containment.tsv"
    table.write_text("sample\tverdict\nA.1_h1\tWARN\n")
    for tag in ("gtdb", "euk"):
        db = tmp_path / (tag + ".db")
        db.touch()
        cfg["databases"]["sylph_" + tag] = str(db)
    tax = tmp_path / "tax.tsv"
    tax.write_text("g1\td__Eukaryota;g__Alpha;s__Alpha one\n"
                   "g2\td__Bacteria;g__Beta;s__Beta two\n")
    cfg["qc1"]["taxonomy_euk"] = str(tax)
    gather = tmp_path / "gather"
    gather.mkdir()
    head = "Genome_file\tSequence_abundance\tAdjusted_ANI\n"
    (gather / "A.1_h1.viral.sylph.tsv").write_text(head + "g2\t100\t100\n")
    monkeypatch.setattr(qc1, "_missing", lambda *a: [])
    monkeypatch.setattr(qc1.S, "product_path", lambda *a: str(sample))
    original = runner.run
    calls = []

    def profile(cmd, **kwargs):
        if cmd[0] != "sylph":
            return original(cmd, **kwargs)
        calls.append(cmd)
        target = Path(cmd[cmd.index("-o")+1])
        target.write_text(head + "g1\t21\t98\n")
        return runner.CmdResult(cmd, 0)

    monkeypatch.setattr(runner, "run", profile)
    metrics = {}
    md = SimpleNamespace(reference_name="", species_name="Host species")
    qc1._step_sylph(md, cfg, str(tmp_path), str(tmp_path), str(tmp_path),
                    {"sylph": "sylph"}, None, str(table), [], "en", metrics, 2)
    assert len(calls) == 4
    for cmd in calls:
        if cmd[2].endswith("euk.db"):
            assert cmd[cmd.index("--min-count-correct") + 1] == str(minimum)
        else:
            assert "--min-count-correct" not in cmd
    assert metrics["species"][0]["top_genus"] == "Alpha"
    assert metrics["species"][0]["genus_abund"] == "21.00"
    assert "viral" not in (tmp_path / "current_profiles.txt").read_text()


def test_profile_schema_when_first_database_is_missing(tmp_path):
    (tmp_path / "samples").write_text("A\nB\n")
    for name in ("A.gtdb", "B.euk"):
        (tmp_path / (name + ".sylph.tsv")).write_text(
            "Genome_file\tSequence_abundance\tAdjusted_ANI\ng\t85\t97\n")
    (tmp_path / "taxonomy").write_text("g\td__Bacteria;g__Alpha;s__Alpha one\n")
    out = tmp_path / "out.tsv"
    assert assign.main(["--profile-dir", str(tmp_path), "--samples", str(tmp_path / "samples"),
                        "--taxonomy", str(tmp_path / "taxonomy"), "--out", str(out)]) == 0
    with out.open() as f:
        first, second = csv.DictReader(f, delimiter="\t")
    assert first["gtdb_genus_top1"] == second["euk_genus_top1"] == "Alpha"
    assert first["euk_genus_top1"] == second["gtdb_genus_top1"] == ""
    assert None not in first.values()


def test_resolved_host_excluded_and_no_placeholder_species():
    tax = {"g": "d__Bacteria;g__G000001;s__G000001 sp000001",
           "t": "d__Bacteria;g__Alpha;s__Alpha one"}
    reads = [{"genome": "g", "ani": 99, "abund": 60, "source": "db", "desc": "Alpha one"}]
    assert not assign.summarise(reads, tax, 90, "", ["Alpha one"])[0]
    assert not assign.per_database_top(reads, tax, 90, "", ["Alpha one"])
    reads[0]["desc"] = "Alpha strain ABC"
    row = assign.summarise(reads, tax, 90, "")
    assert (row[0], row[3], row[11]) == ("g__Alpha", "", "db")
    assert "species" not in assign.per_database_top(reads, tax, 90, "", [])["db"]


@pytest.mark.parametrize("invalid", ["0:1", "50:0", "50:nan", "50:120", "50:98,50:93", "", None])
def test_invalid_adapter_thresholds(invalid):
    with pytest.raises(ValueError):
        parse_tiers(invalid)


def test_correction_and_review_switches():
    p = cli.build_parser()
    with pytest.raises(ValueError, match="positive integer"):
        cli._resolve_config(p.parse_args(["qc1", "--sylph-min-count-correct", "0"]))
    assert cli._resolve_config(p.parse_args(["run"]))["qc1"]["sylph_min_count_correct"] == 1
    for cmd in ("run", "qc2"):
        assert not cli._resolve_config(p.parse_args([cmd, "--no-adapter-short-review"]))["qc2"]["adapter_short_review"]


@pytest.mark.parametrize("long_hit", [False, True])
def test_advisory_short_matches_with_real_scanner(tmp_path, long_hit, monkeypatch):
    rng = random.Random(532)
    vector = "".join(rng.choices("ACGT", k=220))
    ref = tmp_path / "adapter.fa"
    ref.write_text(">adapter\n" + vector + "\n")
    graph = tmp_path / "graph.gfa"
    seqs = [vector[:28], vector[50:99], vector[80:107]]
    if long_hit:
        long_seq = list(vector[100:200])
        for pos in (18, 33, 66, 81):
            long_seq[pos] = "A" if long_seq[pos] != "A" else "T"
        seqs.append("".join(long_seq))
    graph.write_text("".join(f"S\t{i}\t{s}\n" for i, s in enumerate(seqs)))
    cfg = {"databases": {"univec": str(ref)}, "qc2": {"adapter_match_mode": "tiered"}}
    monkeypatch.setattr(qc2.S, "product_path", lambda *args: str(graph))
    hits = tmp_path / "adapter_hits.tsv"
    short = tmp_path / "adapter_short_candidates.tsv"
    for enabled in (True, False):
        cfg["qc2"]["adapter_short_review"] = enabled
        findings, metrics = [], {}
        qc2._run_adapter(None, cfg, str(tmp_path), str(tmp_path), str(tmp_path),
                         findings, "zh", 1, metrics)
        assert verdict(f.status for f in findings) == (Status.WARN if long_hit else Status.PASS)
        assert short.exists() == enabled
        if enabled:
            assert metrics["adapter_short_count"] == 2
            with short.open() as f:
                assert [int(r["run_len"]) for r in csv.DictReader(f, delimiter="\t")] == [28, 49]
            expected = hits.read_bytes()
            assert len(expected.splitlines()) == 1 + long_hit
        else:
            assert hits.read_bytes() == expected
