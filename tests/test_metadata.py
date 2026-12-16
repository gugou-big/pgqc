"""Tests for metadata parsing and structural validation."""

import os

import pytest
import yaml

from pgqc.metadata import (MetadataError, Sample, load, structural_problems,
                           write_example)

MINIMAL = """\
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: graph.gfa
naming:
  scheme: pansn
samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
    assembly:
      "1": HG01106_mat.fa
      "2": HG01106_pat.fa
"""


def _write(tmp_path, text, name="md.yaml"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return str(p)


def test_minimal_metadata_loads(tmp_path):
    md = load(_write(tmp_path, MINIMAL))
    assert md.species_name == "Homo sapiens"
    assert md.taxid == 9606
    assert md.naming_scheme == "pansn"
    assert md.sample_names == ["HG01106"]
    assert md.samples[0].assembly == {"1": "HG01106_mat.fa", "2": "HG01106_pat.fa"}
    assert md.has_reference is False
    assert md.any_assembly is True


def test_missing_file_is_an_error(tmp_path):
    with pytest.raises(MetadataError, match="not found"):
        load(str(tmp_path / "absent.yaml"))


def test_non_mapping_is_an_error(tmp_path):
    with pytest.raises(MetadataError, match="mapping"):
        load(_write(tmp_path, "- a\n- b\n"))


def test_unsupported_schema_version_is_rejected(tmp_path):
    with pytest.raises(MetadataError, match="schema_version"):
        load(_write(tmp_path, MINIMAL.replace("schema_version: 1", "schema_version: 2")))


@pytest.mark.parametrize("text,match", [
    (MINIMAL.replace("  name: Homo sapiens\n", ""), "species.name"),
    (MINIMAL.replace("  taxid: 9606\n", ""), "species.taxid"),
    (MINIMAL.replace("  file: graph.gfa\n", ""), "graph.file"),
    (MINIMAL.replace("samples:\n  - name: HG01106\n    ploidy: 2\n"
                     "    haplotypes: [\"1\", \"2\"]\n"
                     "    assembly:\n      \"1\": HG01106_mat.fa\n"
                     "      \"2\": HG01106_pat.fa\n", ""), "no samples"),
])
def test_required_fields(tmp_path, text, match):
    with pytest.raises(MetadataError, match=match):
        load(_write(tmp_path, text))


def test_custom_naming_without_regex_is_rejected(tmp_path):
    text = MINIMAL.replace("  scheme: pansn", "  scheme: custom")
    with pytest.raises(MetadataError, match="naming"):
        load(_write(tmp_path, text))


def test_custom_naming_regex_must_define_sample(tmp_path):
    text = MINIMAL.replace("  scheme: pansn",
                           "  scheme: custom\n  regex: '^(?P<contig>.+)$'")
    with pytest.raises(MetadataError, match="sample"):
        load(_write(tmp_path, text))


def test_custom_naming_regex_is_kept(tmp_path):
    text = MINIMAL.replace(
        "  scheme: pansn",
        "  scheme: custom\n  regex: '^(?P<sample>[^_]+)_(?P<hap>\\d+)_(?P<contig>.+)$'")
    md = load(_write(tmp_path, text))
    assert md.scheme().split("HG01106_2_chr10") == ("HG01106", "2", "chr10")


# ── samples ─────────────────────────────────────────────────────────────────

def test_samples_may_be_plain_names(tmp_path):
    text = MINIMAL.split("samples:")[0] + "samples: [HG01106, HG01071]\n"
    md = load(_write(tmp_path, text))
    assert md.sample_names == ["HG01106", "HG01071"]
    assert md.any_assembly is False


def test_duplicate_sample_names_are_rejected(tmp_path):
    text = MINIMAL.split("samples:")[0] + "samples: [A, A]\n"
    with pytest.raises(MetadataError, match="duplicate"):
        load(_write(tmp_path, text))


def test_sample_without_a_name_is_rejected(tmp_path):
    text = MINIMAL.split("samples:")[0] + "samples:\n  - ploidy: 2\n"
    with pytest.raises(MetadataError, match="name"):
        load(_write(tmp_path, text))


def test_more_haplotypes_than_ploidy_is_rejected(tmp_path):
    text = MINIMAL.split("samples:")[0] + (
        "samples:\n  - name: A\n    ploidy: 1\n    haplotypes: [\"1\", \"2\"]\n")
    with pytest.raises(MetadataError, match="ploidy"):
        load(_write(tmp_path, text))


def test_assembly_for_an_undeclared_haplotype_is_rejected(tmp_path):
    text = MINIMAL.split("samples:")[0] + (
        "samples:\n  - name: A\n    haplotypes: [\"1\"]\n"
        "    assembly:\n      \"2\": a.fa\n")
    with pytest.raises(MetadataError, match="haplotype"):
        load(_write(tmp_path, text))


def test_assembly_as_a_single_string_maps_to_haplotype_one(tmp_path):
    text = MINIMAL.split("samples:")[0] + (
        "samples:\n  - name: A\n    assembly: a.fa\n")
    md = load(_write(tmp_path, text))
    assert md.samples[0].assembly == {"1": "a.fa"}


def test_samples_file_with_header(tmp_path):
    (tmp_path / "samples.tsv").write_text(
        "sample\tploidy\thaplotypes\tassembly\n"
        "HG01106\t2\t1,2\t1=mat.fa;2=pat.fa\n"
        "HG01071\t2\t1,2\t\n",
        encoding="utf-8")
    text = MINIMAL.split("samples:")[0] + "samples_file: samples.tsv\n"
    md = load(_write(tmp_path, text))
    assert md.sample_names == ["HG01106", "HG01071"]
    assert md.samples[0].assembly == {"1": "mat.fa", "2": "pat.fa"}
    assert md.samples[1].assembly == {}
    assert md.samples[0].ploidy == 2


def test_samples_file_without_header_is_a_name_list(tmp_path):
    (tmp_path / "samples.tsv").write_text("HG01106\nHG01071\n", encoding="utf-8")
    text = MINIMAL.split("samples:")[0] + "samples_file: samples.tsv\n"
    md = load(_write(tmp_path, text))
    assert md.sample_names == ["HG01106", "HG01071"]


def test_missing_samples_file_is_an_error(tmp_path):
    text = MINIMAL.split("samples:")[0] + "samples_file: absent.tsv\n"
    with pytest.raises(MetadataError, match="samples_file"):
        load(_write(tmp_path, text))


# ── reference / excluded ────────────────────────────────────────────────────

def test_reference_block(tmp_path):
    text = MINIMAL.replace(
        "  file: graph.gfa\n",
        "  file: graph.gfa\n  reference:\n    name: CHM13\n    fasta: chm13.fa\n")
    md = load(_write(tmp_path, text))
    assert md.has_reference
    assert md.reference_name == "CHM13"
    assert md.reference_fasta == "chm13.fa"


def test_reference_fasta_without_a_name_is_rejected(tmp_path):
    text = MINIMAL.replace(
        "  file: graph.gfa\n",
        "  file: graph.gfa\n  reference:\n    fasta: chm13.fa\n")
    with pytest.raises(MetadataError, match="reference"):
        load(_write(tmp_path, text))


def test_excluded_lists_accept_scalars_and_lists(tmp_path):
    text = MINIMAL + ("excluded:\n  organelle_contigs: chrM, MT\n"
                      "  sex_chromosomes: [chrX, chrY]\n"
                      "  unplaced_prefix: [HLA-, chrUn_]\n")
    md = load(_write(tmp_path, text))
    assert md.organelle_contigs == ["chrM", "MT"]
    assert md.sex_chromosomes == ["chrX", "chrY"]
    assert md.unplaced_prefixes == ["HLA-", "chrUn_"]


# ── path resolution ─────────────────────────────────────────────────────────

def test_paths_resolve_against_the_metadata_directory(tmp_path):
    text = MINIMAL.replace("file: graph.gfa", "file: sub/graph.gfa")
    md = load(_write(tmp_path, text))
    resolved = md.resolve(md.graph_file)
    assert resolved.endswith("graph.gfa")
    assert "sub" in resolved


def test_absolute_paths_are_left_alone(tmp_path):
    md = load(_write(tmp_path, MINIMAL))
    assert md.resolve("C:/abs/graph.gfa") == "C:/abs/graph.gfa"


#: (path, is-absolute) -- the answer must not depend on the host platform.
#: ``os.path.isabs`` answers only for the platform it runs on, and the two
#: disagree in both directions: POSIX calls ``C:/abs`` relative, and since
#: Python 3.13 ``ntpath.isabs("/abs")`` is False too.  These cases are therefore
#: checked against the helper directly so they are verified on Windows as well.
_ABSOLUTE_CASES = [
    ("C:/abs/graph.gfa", True),
    ("C:\\abs\\graph.gfa", True),
    ("d:/x/y.gfa", True),
    ("/abs/graph.gfa", True),
    ("//server/share/graph.gfa", True),
    ("\\\\server\\share\\graph.gfa", True),
    ("sub/graph.gfa", False),
    ("graph.gfa", False),
    ("./x.gfa", False),
    ("a:b.gfa", False),          # colon not in the drive position
    ("C:", False),               # bare drive letter, no separator
    ("1:/x.gfa", False),         # digit before the colon
]


@pytest.mark.parametrize("path,expected", _ABSOLUTE_CASES)
def test_absolute_detection_is_platform_independent(path, expected):
    from pgqc.metadata import _is_absolute_any_platform
    assert _is_absolute_any_platform(path) is expected, path


def test_resolve_leaves_every_absolute_form_alone(tmp_path):
    md = load(_write(tmp_path, MINIMAL))
    for path, expected in _ABSOLUTE_CASES:
        if expected:
            assert md.resolve(path) == path, path


def test_relative_paths_still_resolve(tmp_path):
    md = load(_write(tmp_path, MINIMAL))
    base = os.path.dirname(os.path.abspath(md.path))
    for path, expected in _ABSOLUTE_CASES:
        if expected:
            continue
        resolved = md.resolve(path)
        # normpath uses the host separator, so compare through normpath too
        assert resolved == os.path.normpath(os.path.join(base, path)), path


def test_assembly_paths_are_resolved(tmp_path):
    md = load(_write(tmp_path, MINIMAL))
    paths = md.assembly_paths()
    assert paths["HG01106"]["1"].endswith("HG01106_mat.fa")


# ── structural_problems / example ───────────────────────────────────────────

def test_structural_problems_is_empty_for_a_valid_file(tmp_path):
    md = load(_write(tmp_path, MINIMAL))
    assert structural_problems(md) == []


def test_example_file_is_itself_loadable(tmp_path):
    """The shipped example must not be a template that fails its own validation."""
    p = tmp_path / "example.yaml"
    write_example(str(p))
    md = load(str(p))
    assert md.species_name == "Homo sapiens"
    assert md.taxid == 9606
    assert md.sample_names == ["HG01106", "HG01071"]
    assert md.has_reference
    # The regex in the comment must not be parsed as a value.
    assert md.naming_regex is None


def test_example_is_valid_yaml(tmp_path):
    p = tmp_path / "example.yaml"
    write_example(str(p))
    data = yaml.safe_load(p.read_text(encoding="utf-8"))
    assert data["schema_version"] == 1
    assert data["naming"]["scheme"] == "pansn"
