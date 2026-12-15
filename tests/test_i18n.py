"""The two catalogues must define exactly the same reason codes.

A code present in one language only means some users get a bare identifier
instead of an explanation, so this is enforced rather than reviewed by hand.
"""

import re

import pytest

from pgqc import i18n

_META_KEYS = {"meta", "status"}


def _codes(lang):
    return {k for k in i18n.load(lang) if k not in _META_KEYS}


def test_both_languages_load():
    for lang in i18n.LANGUAGES:
        data = i18n.load(lang)
        assert data["meta"]["language"] == lang
        assert set(data["status"]) == {"PASS", "WARN", "FAIL", "SKIPPED", "NA"}


def test_catalogue_keys_are_identical_across_languages():
    en, zh = _codes("en"), _codes("zh")
    assert en == zh, (
        f"only in en: {sorted(en - zh)}\nonly in zh: {sorted(zh - en)}")


def test_every_entry_has_all_fields():
    for lang in i18n.LANGUAGES:
        for code in _codes(lang):
            block = i18n.entry(code, lang)
            assert block is not None, code
            for field in ("title", "detail", "action"):
                assert block[field].strip(), f"{lang}/{code} has an empty {field}"


def test_no_code_leaks_into_the_meta_namespace():
    # A reason code accidentally named "status" would silently become metadata.
    for lang in i18n.LANGUAGES:
        data = i18n.load(lang)
        for key in _META_KEYS:
            assert key in data
        assert not any(k in data for k in ("Status", "STATUS"))


def test_reason_codes_are_sorted_and_unique():
    codes = i18n.reason_codes("en")
    assert codes == sorted(set(codes))


def test_expected_codes_from_the_design_are_present():
    """The codes named in the design document must exist, not be invented later."""
    codes = _codes("en")
    for expected in (
        # validate (design §3.1)
        "E_TAXID_MISMATCH", "E_TAXDUMP_MISSING", "E_GRAPH_MISSING",
        "E_FORMAT_UNKNOWN", "E_SAMPLE_MISSING_IN_GRAPH", "E_SAMPLE_EXTRA_IN_GRAPH",
        "E_HAPLOTYPE_COUNT_MISMATCH", "E_ASSEMBLY_MISSING", "E_NAMING_NO_MATCH",
        "W_ASSEMBLY_PATH_UNMATCHED", "W_REFERENCE_LENGTH_MISMATCH",
        "W_NO_PATHS_RGFA", "W_RESOURCE_INSUFFICIENT", "E_DB_MISSING",
        # rGFA (design §4.3)
        "E_RGFA_BACKBONE_BROKEN", "W_RGFA_PROBE_REFERENCE_ONLY",
        "NA_SINGLE_REFERENCE_PATH",
        # qc2 (design §5.4)
        "W_LOW_SENSITIVITY_MODE", "E_MERGE_MODE_REQUIRES_NO_REFERENCE",
        "NA_RANK_NOT_CALIBRATED", "CONTAM_CROSS_PHYLUM",
        # qc3 (design §5.5)
        "E_LENGTH_RATIO", "NA_NO_ASSEMBLY", "NA_NO_GRAPH_PATHS",
        # stats (design §5.2)
        "ISOLATED_NODES", "LOOP_FRACTION", "HUB_DEGREE",
        # qc4 / qc5
        "E_GENOME_SIZE", "E_SHORT_SEQUENCE", "NA_GENOME_SIZE_DB",
    ):
        assert expected in codes, f"missing reason code: {expected}"


def test_placeholder_sets_match_across_languages():
    """A placeholder used in one language but not the other renders as a literal."""
    token = re.compile(r"\{(\w+)\}")
    for code in _codes("en"):
        en = i18n.entry(code, "en")
        zh = i18n.entry(code, "zh")
        for field in ("title", "detail", "action"):
            assert set(token.findall(en[field])) == set(token.findall(zh[field])), \
                f"{code}.{field}: {token.findall(en[field])} vs {token.findall(zh[field])}"


def test_only_known_placeholders_are_used():
    allowed = {"observed", "threshold", "sample", "detail"}
    token = re.compile(r"\{(\w+)\}")
    for lang in i18n.LANGUAGES:
        for code in _codes(lang):
            block = i18n.entry(code, lang)
            for field in ("title", "detail", "action"):
                unknown = set(token.findall(block[field])) - allowed
                assert not unknown, f"{lang}/{code}.{field}: {unknown}"


def test_unknown_language_falls_back_to_english():
    # lru_cache keys on the argument, so the two calls are separate cache
    # entries holding equal content rather than the same object.
    assert i18n.load("fr") == i18n.load("en")
    assert i18n.entry("E_GRAPH_MISSING", "fr") == i18n.entry("E_GRAPH_MISSING", "en")


def test_unknown_code_returns_none_rather_than_raising():
    assert i18n.entry("NO_SUCH_CODE") is None
    assert i18n.render("NO_SUCH_CODE")["title"] == "NO_SUCH_CODE"


def test_render_fills_placeholders():
    out = i18n.render("E_GRAPH_MISSING", "en", observed="/tmp/x.gfa")
    assert "/tmp/x.gfa" in out["detail"]
    assert "{observed}" not in out["detail"]


def test_render_keeps_unfilled_placeholders_instead_of_raising():
    out = i18n.render("E_GRAPH_MISSING", "en")
    assert "{observed}" in out["detail"]


def test_status_labels_are_translated():
    assert i18n.status_label("FAIL", "en") == "Fail"
    assert i18n.status_label("FAIL", "zh") == "不通过"
    assert i18n.status_label("NA", "zh") == "不适用"


def test_unknown_status_label_returns_the_raw_value():
    assert i18n.status_label("WEIRD", "en") == "WEIRD"
