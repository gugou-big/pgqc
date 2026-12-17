"""Tests for the submission metadata (03-元信息规范 v2) and its GWH export.

The catalogue is data: it is what a submitter reads to know what is required.
So the tests pin the shape of that data -- the 38 template columns in template
order, the three-level scheme, the vocabularies -- as well as the behaviour of
the checks.
"""

import os

import pytest

from pgqc import submission as SUB
from pgqc.metadata import load as load_metadata
from pgqc.modules import validate as V
from pgqc.status import Status

# ── the catalogue ───────────────────────────────────────────────────────────

def test_the_gwh_export_has_all_38_columns_in_template_order():
    assert len(SUB.GWH_COLUMNS) == 38
    assert SUB.GWH_COLUMNS[0] == "* Biosample Accession"
    assert SUB.GWH_COLUMNS[-1] == "#Haplotype BioProject"
    # the asterisk / hash prefixes are part of the header the template uses
    assert sum(1 for c in SUB.GWH_COLUMNS if c.startswith("* ")) == 10
    assert sum(1 for c in SUB.GWH_COLUMNS if c.startswith("# ")) >= 20


def test_every_field_has_a_level_and_a_source():
    for f in SUB.FIELDS:
        assert f.level in ("required", "conditional", "optional"), f
        assert f.source in ("template", "proposal", "transfer"), f
        assert f.rule.strip(), f


def test_conditional_fields_state_their_condition():
    for f in SUB.fields_for("conditional"):
        assert f.condition.strip(), f
        assert f.path


def test_field_lookup_by_path():
    assert SUB.field("graph.file_md5") is not None
    assert SUB.field("no.such.field") is None


def test_level_filter():
    req = SUB.fields_for("required")
    assert any(f.path == "species.name" for f in req)
    assert not any(f.level != "required" for f in req)


def test_derived_fields_are_listed_so_they_are_not_asked_for():
    assert "node_count" in SUB.DERIVED_FIELDS
    # a derived field must not also be in the catalogue
    paths = {f.path for f in SUB.FIELDS}
    assert "node_count" not in paths


# ── the small validators ────────────────────────────────────────────────────

def test_md5_format():
    assert SUB.is_md5("20c57749b61edb0815ccd0418eb8f3b2")
    assert SUB.is_md5("20C57749B61EDB0815CCD0418EB8F3B2")
    assert not SUB.is_md5("20c57749")
    assert not SUB.is_md5("zz" * 16)
    assert not SUB.is_md5("")


def test_biosample_format():
    assert SUB.is_biosample("SAMC012208")
    assert SUB.is_biosample("SAMC1234")
    assert SUB.is_biosample("SAMC1234567")
    assert not SUB.is_biosample("SAMN012208")
    assert not SUB.is_biosample("SAMC123")


def test_haplotype_name_suffix():
    assert SUB.is_haplotype_name("HG01106.pat")
    assert SUB.is_haplotype_name("HG01106.hap1")
    assert SUB.is_haplotype_name("X.mat")
    assert not SUB.is_haplotype_name("HG01106.hap5")
    assert not SUB.is_haplotype_name("HG01106")


# ── submission names ────────────────────────────────────────────────────────

def test_generated_name_is_always_template_legal():
    name = SUB.submission_name("HG01106", "1")
    assert name == "HG01106.hap1"
    assert SUB.is_haplotype_name(name)


def test_explicit_name_wins():
    assert SUB.submission_name("HG01106", "1", {"1": "HG01106.mat"}) \
        == "HG01106.mat"


def test_haplotype_suffix_marks_haplotype_level_data():
    assert SUB.is_haplotype_submission("HG01106", "1")
    assert SUB.is_haplotype_submission("HG01106", "1", {"1": "x.pat"})


# ── fixtures for metadata-driven tests ──────────────────────────────────────

V2 = """\
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: graph.gfa
  file_md5: 20c57749b61edb0815ccd0418eb8f3b2
  file_format: gfa
  compression: none
  path_lines: P
  build_method: minigraph-cactus
  build_version: "2.8.1"
  reference:
    name: CHM13
    fasta: chm13.fa
    fasta_md5: 09de5349b61edb0815ccd0418eb8f3b2
samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
    biosample_accession: SAMC012208
    assembly:
      "1": HG01106_mat.fa
    assembly_md5:
      "1": 5a1b2c3d4e5f60718293a4b5c6d7e8f9
    haplotype_bioproject: PRJCA000001
excluded:
  organelle_contigs: [chrM]
  unplaced_prefixes: [HLA-, chrUn_]
submission:
  assembly_type: pan genome
  assembly_level: "2"
  sequencing_technology: "PacBio; Illumina HiSeq 4000"
  sequencing_depth: "42.0; 120"
"""


def _write(tmp_path, text, name="md.yaml"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return str(p)


def test_v2_fields_parse(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    assert md.graph_file_md5 == "20c57749b61edb0815ccd0418eb8f3b2"
    assert md.graph_format == "gfa"
    assert md.graph_compression == "none"
    assert md.graph_path_lines == "P"
    assert md.reference_fasta_md5 == "09de5349b61edb0815ccd0418eb8f3b2"
    assert md.unplaced_prefixes == ["HLA-", "chrUn_"]
    s = md.samples[0]
    assert s.biosample_accession == "SAMC012208"
    assert s.haplotype_bioproject == "PRJCA000001"
    assert s.assembly_md5 == {"1": "5a1b2c3d4e5f60718293a4b5c6d7e8f9"}
    assert md.submission is not None
    assert md.submission.assembly_type == "pan genome"
    assert md.submission.sequencing_depth == "42.0; 120"


def test_no_submission_block_means_none(tmp_path):
    md = load_metadata(_write(tmp_path, V2.split("submission:")[0]))
    assert md.submission is None


def test_old_key_spellings_still_load(tmp_path):
    text = V2.replace("file_format: gfa", "format: gfa1.0") \
             .replace("unplaced_prefixes:", "unplaced_prefix:")
    md = load_metadata(_write(tmp_path, text))
    assert md.graph_format == "gfa1.0"
    assert md.unplaced_prefixes == ["HLA-", "chrUn_"]


def test_three_column_samples_manifest(tmp_path):
    (tmp_path / "samples.tsv").write_text(
        "biosample_accession\tpansn_name\tassembly_accession\n"
        "SAMC012208\tHG01106\tGCA_000001405.1\n"
        "SAMC012209\tHG01071\tGCA_000001405.2\n", encoding="utf-8")
    text = """\
schema_version: 1
species: {name: Homo sapiens, taxid: 9606}
graph: {file: g.gfa}
samples:
  file: samples.tsv
"""
    md = load_metadata(_write(tmp_path, text))
    assert md.sample_names == ["HG01106", "HG01071"]
    s = md.samples[0]
    assert s.biosample_accession == "SAMC012208"
    assert s.assembly_accession == "GCA_000001405.1"


# ── GWH rows ────────────────────────────────────────────────────────────────

def test_gwh_row_has_every_column(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    row = SUB.gwh_row(md, md.samples[0], "1", md.submission)
    assert set(row) == set(SUB.GWH_COLUMNS)
    assert row["* Biosample Accession"] == "SAMC012208"
    assert row["* Assembly name"] == "HG01106.hap1"
    assert row["* Assembly method"] == "minigraph-cactus"
    assert row["* Program version or release date"] == "2.8.1"
    assert row["* Sequencing technology"] == "PacBio; Illumina HiSeq 4000"
    assert row["* Genome composition"] == "1"
    assert row["* Assembly level"] == "2"
    assert row["* Genome sequence file name"] == "HG01106_mat.fa"
    assert row["* Genome sequence file MD5 code"] == "5a1b2c3d4e5f60718293a4b5c6d7e8f9"
    assert row["Assembly type"] == "pan genome"
    assert row["#Haplotype BioProject"] == "PRJCA000001"


def test_gwh_row_leaves_unknown_columns_empty(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    row = SUB.gwh_row(md, md.samples[0], "1", md.submission)
    assert row["# Metagenome assembly data type"] == ""
    assert row["# Completeness score(%)"] == ""


def test_gwh_tsv_writes_one_row_per_haplotype(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    text = SUB.gwh_tsv(md, md.submission)
    lines = text.strip().splitlines()
    assert lines[0].split("\t") == list(SUB.GWH_COLUMNS)
    # HG01106 declares two haplotypes
    assert len(lines) == 1 + 2
    assert "HG01106.hap1" in lines[1]
    assert "HG01106.hap2" in lines[2]


def test_iter_haplotypes_uses_declared_haplotypes():
    from pgqc.metadata import iter_haplotypes

    class S:
        name = "A"
        haplotypes = ["1", "2"]
        ploidy = 2

    class M:
        samples = [S()]

    assert [(s.name, h) for s, h in iter_haplotypes(M())] == \
        [("A", "1"), ("A", "2")]


# ── validate's submission checks ────────────────────────────────────────────

class _Idx:
    """Only the attributes check_submission reads."""

    def __init__(self, samples):
        self.n_paths = len(samples)

        class P:
            def __init__(self, s):
                self.sample = s

        self.paths = [P(s) for s in samples]


def _sub_findings(md, idx=None):
    return V.check_submission(md, idx, "en")


def _codes(findings):
    return {f.reason_code for f in findings if f.reason_code}


def test_no_submission_block_is_na(tmp_path):
    md = load_metadata(_write(tmp_path, V2.split("submission:")[0]))
    fs = _sub_findings(md)
    assert len(fs) == 1
    assert fs[0].status is Status.NA
    assert fs[0].reason_code == "NA_SUBMISSION_NOT_REQUESTED"


def test_complete_submission_passes(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    fails = [f for f in fs if f.status is Status.FAIL]
    assert not fails, [(f.check_id, f.message) for f in fails]


def test_missing_required_field_fails(tmp_path):
    text = V2.replace("  file_md5: 20c57749b61edb0815ccd0418eb8f3b2\n", "")
    md = load_metadata(_write(tmp_path, text))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    hits = [f for f in fs if f.reason_code == "E_SUBMISSION_FIELD_MISSING"]
    assert hits
    assert "graph.file_md5" in hits[0].message


def test_bad_md5_fails(tmp_path):
    text = V2.replace("20c57749b61edb0815ccd0418eb8f3b2", "not-a-digest")
    md = load_metadata(_write(tmp_path, text))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    assert "E_SUBMISSION_MD5_FORMAT" in _codes(fs)


def test_bad_biosample_fails(tmp_path):
    text = V2.replace("SAMC012208", "SAMN00001")
    md = load_metadata(_write(tmp_path, text))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    assert "E_SUBMISSION_BIOSAMPLE_FORMAT" in _codes(fs)


def test_missing_conditional_field_fails(tmp_path):
    # path_lines is required because file_format is gfa
    text = V2.replace("  path_lines: P\n", "")
    md = load_metadata(_write(tmp_path, text))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    hits = [f for f in fs if f.reason_code == "E_SUBMISSION_CONDITION_UNMET"]
    assert any("path_lines" in f.message for f in hits)


def test_haplotype_bioproject_is_required_for_a_haplotype_name(tmp_path):
    text = V2.replace("    haplotype_bioproject: PRJCA000001\n", "")
    md = load_metadata(_write(tmp_path, text))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    assert "E_SUBMISSION_CONDITION_UNMET" in _codes(fs)


def test_illegal_explicit_name_fails_the_suffix_rule(tmp_path):
    text = V2.replace(
        '      "1": HG01106_mat.fa\n',
        '      "1": HG01106_mat.fa\n    assembly_name:\n      "1": HG01106_weird\n')
    md = load_metadata(_write(tmp_path, text))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    assert "E_SUBMISSION_NAME_SUFFIX" in _codes(fs)


def test_sample_not_in_the_graph_fails(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    fs = _sub_findings(md, _Idx(["OTHER"]))
    assert "E_SUBMISSION_FIELD_MISSING" in _codes(fs)
    assert any("HG01106" in f.message for f in fs
               if f.check_id == "VALIDATE.SUBMISSION.SAMPLE_NAME")


def test_optional_fields_empty_is_only_a_warning(tmp_path):
    md = load_metadata(_write(tmp_path, V2))
    fs = _sub_findings(md, _Idx(["HG01106"]))
    warns = [f for f in fs if f.reason_code == "W_SUBMISSION_FIELD_EMPTY"]
    assert len(warns) == 1
    assert warns[0].status is Status.WARN


# ── every submission reason code is in both catalogues ──────────────────────

def test_submission_reason_codes_are_catalogued(tmp_path):
    from pgqc import i18n

    md = load_metadata(_write(tmp_path, V2))
    seen = set()
    for f in _sub_findings(md, _Idx(["OTHER"])):
        if f.reason_code:
            seen.add(f.reason_code)

    # the NA path
    md2 = load_metadata(_write(tmp_path, V2.split("submission:")[0], "md2.yaml"))
    seen |= {f.reason_code for f in _sub_findings(md2) if f.reason_code}

    known = set(i18n.reason_codes("en"))
    assert not (seen - known), f"uncatalogued: {sorted(seen - known)}"
    for code in sorted(seen):
        for lang in ("en", "zh"):
            entry = i18n.entry(code, lang)
            assert entry is not None and entry["title"], (code, lang)


# ── the CLI export ──────────────────────────────────────────────────────────

def test_cli_emit_gwh_tsv(tmp_path, capsys):
    from pgqc import cli

    md = _write(tmp_path, V2)
    code = cli.main(["validate", "--metadata", md, "--emit-gwh-tsv",
                     "--outdir", str(tmp_path / "out")])
    out = capsys.readouterr().out
    assert code == 0
    lines = out.strip().splitlines()
    assert lines[0].split("\t") == list(SUB.GWH_COLUMNS)
    assert len(lines) == 3


def test_cli_emit_gwh_tsv_to_a_file(tmp_path):
    from pgqc import cli

    md = _write(tmp_path, V2)
    target = str(tmp_path / "gwh.tsv")
    code = cli.main(["validate", "--metadata", md, "--emit-gwh-tsv",
                     "--gwh-out", target,
                     "--outdir", str(tmp_path / "out")])
    assert code == 0
    with open(target, encoding="utf-8") as fh:
        assert fh.readline().rstrip("\n").split("\t") == list(SUB.GWH_COLUMNS)
