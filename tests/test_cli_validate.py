"""``pgqc validate`` driven through ``cli.main`` -- the path a user takes.

``tests/test_validate.py`` calls the module directly.  This file goes through the
CLI so the parts that only exist at that level are covered too: argument parsing,
config resolution, the summary.json written to ``<outdir>/validate/``, the run
record, and the exit code.

It is deliberately platform-independent (no console-script path), so it runs in
CI on Linux as well as here.
"""
import json
import os

from pgqc import cli
from pgqc.status import EXIT_ERROR, EXIT_FAIL, EXIT_OK, EXIT_SKIP

# ── fixtures ────────────────────────────────────────────────────────────────

GFA = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT
S\ts2\tTTTTGGGGCCCCAAAATTTT
S\ts3\tGATTACAGATTACAGATTAC
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\ts3\t+\t0M
P\tCHM13#0#chr1\ts1,s2,s3\t*
P\tHG1#1#chr1\ts1,s2\t*
P\tHG2#1#chr1\ts2,s3\t*
"""

#: real minigraph style: the three tags are on segments only, plain L lines
RGFA = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts2\tTTTTGGGGCCCCAAAATTTT\tSN:Z:chr1\tSO:i:20\tSR:i:0
S\tv3\tGATTACAGATTACAGATTAC\tSN:Z:chr1\tSO:i:40\tSR:i:1
L\ts1\t+\ts2\t+\t0M
L\ts2\t+\tv3\t+\t0M
"""

RGFA_BROKEN = """\
H\tVN:Z:1.0
S\ts1\tACGTACGTACGTACGTACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\ts3\tGATTACAGATTACAGATTAC\tSN:Z:chr1\tSO:i:500\tSR:i:0
L\ts1\t+\ts3\t+\t0M
"""

NODES = """\
1\t|\t1\t|\tno rank\t|
2\t|\t1\t|\tsuperkingdom\t|
4\t|\t2\t|\tkingdom\t|
6\t|\t4\t|\tphylum\t|
8\t|\t6\t|\tclass\t|
9\t|\t8\t|\torder\t|
10\t|\t9\t|\tfamily\t|
11\t|\t10\t|\tgenus\t|
12\t|\t11\t|\tspecies\t|
9606\t|\t12\t|\tspecies\t|
"""

NAMES = """\
1\t|\troot\t|\t\t|\tscientific name\t|
2\t|\tBacteria\t|\t\t|\tscientific name\t|
4\t|\tMetazoa\t|\t\t|\tscientific name\t|
6\t|\tChordata\t|\t\t|\tscientific name\t|
8\t|\tMammalia\t|\t\t|\tscientific name\t|
9\t|\tPrimates\t|\t\t|\tscientific name\t|
10\t|\tHominidae\t|\t\t|\tscientific name\t|
11\t|\tHomo\t|\t\t|\tscientific name\t|
12\t|\tHomo sapiens\t|\t\t|\tscientific name\t|
9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|
"""


def _w(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def _project(tmp_path, graph=GFA, reference="CHM13", samples=("HG1", "HG2")):
    """Write graph + metadata + taxdump + config; return (metadata, config)."""
    d = str(tmp_path)
    _w(os.path.join(d, "graph.gfa"), graph)
    lines = ["schema_version: 1", "species:", "  name: Homo sapiens",
             "  taxid: 9606", "graph:", "  file: graph.gfa", "  format: auto"]
    if reference:
        lines += ["  reference:", f"    name: {reference}"]
    else:
        lines += ["  reference: null"]
    lines += ["naming:", "  scheme: pansn", "samples:"]
    lines += ["  - name: %s" % s for s in samples]
    _w(os.path.join(d, "md.yaml"), "\n".join(lines) + "\n")

    tax = os.path.join(d, "taxdump")
    os.makedirs(tax, exist_ok=True)
    _w(os.path.join(tax, "nodes.dmp"), NODES)
    _w(os.path.join(tax, "names.dmp"), NAMES)

    cfg = os.path.join(d, "cfg.yaml")
    _w(cfg, "databases:\n  taxdump: %s\n" % tax.replace("\\", "/"))
    return os.path.join(d, "md.yaml"), cfg


def _validate(tmp_path, **kw):
    md, cfg = _project(tmp_path, **kw)
    out = os.path.join(str(tmp_path), "out")
    code = cli.main(["validate", "--metadata", md, "--outdir", out,
                     "--config", cfg, "--skip-resources"])
    return code, out


def _summary(out):
    with open(os.path.join(out, "validate", "summary.json"), encoding="utf-8") as fh:
        return json.load(fh)


def _codes(data):
    return {f["reason_code"] for f in data["findings"] if f["reason_code"]}


# ── validate is wired ───────────────────────────────────────────────────────

def test_validate_is_no_longer_skipped(tmp_path):
    code, out = _validate(tmp_path)
    data = _summary(out)
    # a wired module must never report the stage-1 NOT_IMPLEMENTED placeholder
    assert not [f for f in data["findings"]
                if f["check_id"].endswith("NOT_IMPLEMENTED")]
    assert code != EXIT_SKIP
    assert data["module"] == "validate"


def test_clean_graph_fails_only_on_the_unconfigured_databases(tmp_path):
    code, out = _validate(tmp_path)
    data = _summary(out)
    assert data["status"] == "FAIL"
    # NA_SUBMISSION_NOT_REQUESTED is the normal state for a QC run: the
    # metadata declares no submission: block, so submission fields are not checked.
    assert _codes(data) == {"E_DB_MISSING", "NA_NO_ASSEMBLY",
                            "NA_SUBMISSION_NOT_REQUESTED"}
    # a check that FAILed is exit 2; exit 3 would mean the run itself broke
    assert code == EXIT_FAIL


def test_summary_json_is_written_and_complete(tmp_path):
    _, out = _validate(tmp_path)
    data = _summary(out)
    assert data["counts"]["PASS"] > 0
    assert data["metrics"]["branches"]["has_graph_paths"] is True
    assert data["metrics"]["required_databases"]
    assert data["databases"]                    # version record for the report


def test_run_record_names_the_pgqc_invocation(tmp_path):
    _, out = _validate(tmp_path)
    rec = os.path.join(out, "logs", "validate.run.json")
    assert os.path.exists(rec)
    with open(rec, encoding="utf-8") as fh:
        command = json.load(fh).get("command", "")
    assert command.startswith("pgqc validate"), command
    assert "pgqc validate validate" not in command


def test_log_file_is_written(tmp_path):
    _, out = _validate(tmp_path)
    assert os.path.exists(os.path.join(out, "logs", "validate.log"))


# ── rGFA through the CLI ────────────────────────────────────────────────────

def test_minigraph_style_rgfa_reconstructs_and_reaches_qc2(tmp_path):
    # The regression that mattered: untagged L lines used to be dropped, so no
    # real minigraph rGFA could reconstruct its backbone.
    code, out = _validate(tmp_path, graph=RGFA, reference=None, samples=("HG1",))
    data = _summary(out)
    assert "W_RGFA_PROBE_REFERENCE_ONLY" in _codes(data)
    assert "E_RGFA_BACKBONE_BROKEN" not in _codes(data)
    assert data["metrics"]["rgfa_backbone"]["ok"] is True
    # the backbone is the reference, so QC2 databases are required
    assert "fcs_gx" in data["metrics"]["required_databases"]
    assert data["metrics"]["branches"]["qc2_probe"] is True


def test_broken_rgfa_backbone_fails(tmp_path):
    code, out = _validate(tmp_path, graph=RGFA_BROKEN, reference=None,
                          samples=("HG1",))
    data = _summary(out)
    assert "E_RGFA_BACKBONE_BROKEN" in _codes(data)
    assert data["metrics"]["rgfa_backbone"]["ok"] is False
    assert "fcs_gx" not in data["metrics"]["required_databases"]
    assert code == EXIT_FAIL


# ── other commands stay honestly unwired ────────────────────────────────────

def test_unwired_module_still_returns_skip(tmp_path):
    md, cfg = _project(tmp_path)
    out = os.path.join(str(tmp_path), "out2")
    code = cli.main(["prepare", "--metadata", md, "--outdir", out,
                     "--config", cfg])
    assert code == EXIT_SKIP


def test_dry_run_does_not_execute(tmp_path):
    md, cfg = _project(tmp_path)
    out = os.path.join(str(tmp_path), "out3")
    code = cli.main(["validate", "--metadata", md, "--outdir", out,
                     "--config", cfg, "--dry-run"])
    assert code == EXIT_OK
    assert not os.path.exists(os.path.join(out, "validate", "summary.json"))


def test_bad_metadata_is_a_configuration_error(tmp_path):
    md = os.path.join(str(tmp_path), "broken.yaml")
    _w(md, "schema_version: 1\nspecies:\n  name: Homo sapiens\n")
    out = os.path.join(str(tmp_path), "out4")
    code = cli.main(["validate", "--metadata", md, "--outdir", out])
    assert code == EXIT_ERROR
