"""Tests for the naming rules.

Each case here corresponds to an input that broke one of the earlier copies of
these rules, so they are regression tests as much as unit tests.
"""

import pytest

from pgqc.naming import (PathScheme, contig_key, contig_of, find_contig,
                         hap_label, haplotypes_from_paths, is_reference_hap,
                         make_stem, match_sample, parse_stem, paths_of,
                         ref_paths, same_contig, split_path,
                         strip_contig_prefix, unique_samples)


# ── PanSN splitting ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("name,expected", [
    ("CHM13#0#chr10", ("CHM13", "0", "chr10")),
    ("HG00438#1#JAHBCB010000012.1", ("HG00438", "1", "JAHBCB010000012.1")),
    ("S#H#C#off", ("S", "H", "C#off")),
    ("HG01106#2", ("HG01106", "2", "")),
    ("CHM13#chr10", ("CHM13", "0", "chr10")),      # reference-sense path from vg
    ("chr10", ("", "", "chr10")),
])
def test_split_path(name, expected):
    assert split_path(name) == expected


def test_two_segment_non_numeric_second_field_is_a_contig_not_a_haplotype():
    # The original bug: "CHM13#chr10" produced haplotype "chr10" of length 134758134.
    sample, hap, contig = split_path("CHM13#chr10")
    assert (sample, hap, contig) == ("CHM13", "0", "chr10")
    # "0" is the reference marker, so it must never be extracted as a sample haplotype.
    assert is_reference_hap("0")
    assert not is_reference_hap("1")


def test_two_segment_haplike_second_field_is_a_haplotype():
    assert split_path("HG01106#h2") == ("HG01106", "h2", "")
    assert split_path("HG01106#2") == ("HG01106", "2", "")


# ── contig keys ─────────────────────────────────────────────────────────────

@pytest.mark.parametrize("a,b", [
    ("chr10", "10"),
    ("chr10", "CHR10"),
    ("CHM13#0#chr10", "chr10"),
    ("Chr10", "chr10"),
])
def test_same_contig_ignores_prefix_and_case(a, b):
    assert same_contig(a, b)


def test_contig_key_keeps_chr_only_when_it_is_the_whole_name():
    assert contig_key("chr10") == "10"
    assert contig_key("chr") == "chr"            # too short to strip
    assert contig_key("chrUn_1") == "un_1"


def test_printed_contig_is_not_normalised():
    assert contig_of("CHM13#0#Chr10") == "Chr10"


def test_find_contig_prefers_exact_then_unique_key():
    assert find_contig("chr10", ["10", "chr10"]) == "chr10"
    assert find_contig("chr10", ["10", "chr11"]) == "10"
    # Ambiguous: two different names share one key -> no guess.
    assert find_contig("chr10", ["10", "CHR10"]) is None


# ── haplotypes and stems ────────────────────────────────────────────────────

def test_hap_label_drops_one_leading_h():
    assert hap_label("1") == "1"
    assert hap_label("h1") == "1"
    assert hap_label("hA") == "A"
    assert hap_label("h") == "h"                 # nothing to drop


def test_stem_roundtrip():
    assert make_stem("HG01106", "2") == "HG01106_h2"
    assert parse_stem("HG01106_h2") == ("HG01106", "2")
    assert parse_stem("HG01106_h2.graph") == ("HG01106", "2")
    assert parse_stem("HG01106_h2.asm.fa") == ("HG01106", "2")
    assert parse_stem("HG01106_h2.fa.gz") == ("HG01106", "2")
    assert parse_stem("HG01106_h2.sig") == ("HG01106", "2")


def test_stem_is_parsed_from_the_right():
    # A sample name containing "_h" must not be mistaken for the haplotype tail.
    assert parse_stem("NA_hybrid_h1") == ("NA_hybrid", "1")
    assert parse_stem("X") == ("X", "")


def test_reference_haplotype_zero_is_excluded_by_default():
    paths = ["CHM13#0#chr10", "HG01106#1#chr10", "HG01106#2#chr10"]
    assert haplotypes_from_paths(paths) == [("HG01106", "1"), ("HG01106", "2")]
    assert ("CHM13", "0") in haplotypes_from_paths(paths, keep_reference=True)


def test_paths_of_tolerates_h_prefix():
    paths = ["HG01106#1#chr10", "HG01106#2#chr10", "HG01106#1#chr11"]
    assert paths_of(paths, "HG01106", "1") == ["HG01106#1#chr10", "HG01106#1#chr11"]
    assert paths_of(paths, "HG01106", "h1") == ["HG01106#1#chr10", "HG01106#1#chr11"]
    assert paths_of(paths, "HG01106", "3") == []


def test_ref_paths_and_match_sample():
    paths = ["CHM13#0#chr10", "HG01106#1#chr10"]
    assert ref_paths(paths, "CHM13") == ["CHM13#0#chr10"]
    assert match_sample("chm13", ["CHM13", "HG01106"]) == "CHM13"
    assert match_sample("nope", ["CHM13"]) is None


# ── custom schemes ──────────────────────────────────────────────────────────

def test_custom_scheme_parses_named_groups():
    s = PathScheme("custom", r"^(?P<sample>[^_]+)_(?P<hap>\d+)_(?P<contig>.+)$")
    assert s.split("HG01106_2_chr10") == ("HG01106", "2", "chr10")
    assert s.split("nonsense") == ("", "", "nonsense")
    assert s.matches("HG01106_2_chr10")
    assert not s.matches("nonsense")


def test_custom_scheme_defaults_missing_hap_to_one():
    s = PathScheme("custom", r"^(?P<sample>[^.]+)\.(?P<contig>.+)$")
    assert s.split("HG01106.chr10") == ("HG01106", "1", "chr10")


def test_custom_scheme_requires_a_sample_group():
    with pytest.raises(ValueError, match="sample"):
        PathScheme("custom", r"^(?P<contig>.+)$")


def test_custom_scheme_rejects_unknown_groups():
    with pytest.raises(ValueError, match="unexpected"):
        PathScheme("custom", r"^(?P<sample>\w+)_(?P<chrom>\w+)$")


def test_custom_scheme_requires_a_regex():
    with pytest.raises(ValueError):
        PathScheme("custom")


def test_unknown_scheme_is_rejected():
    with pytest.raises(ValueError):
        PathScheme("pansn-ish")


def test_unique_samples_under_both_schemes():
    paths = ["CHM13#0#chr10", "HG01106#1#chr10", "HG01106#2#chr11"]
    assert unique_samples(paths) == ["CHM13", "HG01106"]
    s = PathScheme("custom", r"^(?P<sample>[^_]+)_(?P<hap>\d+)_(?P<contig>.+)$")
    assert unique_samples(["HG01106_1_chr10", "HG01071_1_chr10"], s) == ["HG01071", "HG01106"]


# ── VCF rewriting ───────────────────────────────────────────────────────────

def test_strip_contig_prefix_rewrites_body_and_header():
    lines = [
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=CHM13#0#chr10,length=134758134>\n",
        "#CHROM\tPOS\tID\tREF\tALT\n",
        "CHM13#0#chr10\t100\t.\tA\tG\n",
        "chr11\t200\t.\tA\tG\n",
    ]
    out, mapping = strip_contig_prefix(lines)
    assert "##contig=<ID=chr10,length=134758134>\n" in out
    assert out[3] == "chr10\t100\t.\tA\tG\n"
    assert out[4] == "chr11\t200\t.\tA\tG\n"          # no '#', left alone
    assert mapping["CHM13#0#chr10"] == "chr10"


def test_strip_contig_prefix_honours_explicit_mapping():
    out, _ = strip_contig_prefix(["X#0#chr10\t1\t.\tA\tG\n"], names={"X#0#chr10": "ten"})
    assert out[0].startswith("ten\t")
