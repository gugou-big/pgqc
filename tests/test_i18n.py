"""The two catalogues must define exactly the same reason codes.

A code present in one language only means some users get a bare identifier
instead of an explanation, so this is enforced rather than reviewed by hand.
"""

import re

import pytest

from pgqc import i18n


def _codes(lang):
    return {k for k in i18n.load(lang) if k not in i18n.META_KEYS}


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
        for key in i18n.META_KEYS:
            assert key in data
        assert not any(k in data for k in ("Status", "STATUS"))


def test_ui_labels_exist_in_both_languages():
    """The report's own labels must be translatable, not English-only."""
    en = i18n.load("en")["ui"]
    zh = i18n.load("zh")["ui"]
    assert set(en) == set(zh)
    assert set(en["module_desc"]) == set(zh["module_desc"])
    for key in en:
        if isinstance(en[key], dict):
            continue
        assert en[key].strip() and zh[key].strip(), key
    # A label the report asks for must exist, not fall back to the key name.
    for key in ("report_title", "overall_status", "problems", "findings",
                "col_status", "col_action", "pager_next", "lang_toggle"):
        assert i18n.ui(key, "en") == en[key]
        assert i18n.ui(key, "zh") == zh[key]
    assert i18n.ui("module_desc.qc2", "en") == en["module_desc"]["qc2"]


def test_ui_lookup_of_an_unknown_key_returns_the_key():
    # A missing label must not take the report down.
    assert i18n.ui("no.such.label", "en") == "no.such.label"
    assert i18n.ui("no.such.label", "en", default="x") == "x"


def test_text_for_keeps_the_callers_detail():
    out = i18n.text_for("E_LENGTH_RATIO", "en", detail="the assembly looks diploid",
                        sample="HG1", observed=1000, threshold=2000)
    assert "the assembly looks diploid" in out["message"]
    assert "1000" in out["message"] and "2000" in out["message"]
    # a template that does take {detail} must not repeat it
    once = i18n.text_for("E_HAPLOTYPE_TRUNCATED", "en", detail="exactly this")
    assert once["message"].count("exactly this") == 1


def test_text_for_fills_the_detail_placeholder_in_the_template():
    # E_TAXID_MISMATCH's template takes {detail}: it must be substituted, not
    # left as a literal token with the sentence appended after it
    out = i18n.text_for("E_TAXID_MISMATCH", "en", detail="Homo sapiens",
                        observed=9606)
    assert "{detail}" not in out["message"]
    assert out["message"].count("Homo sapiens") == 1
    assert "9606" in out["message"]


def test_no_code_leaves_a_literal_detail_token_when_a_detail_is_given():
    """Every catalogue entry that takes {detail} must have it substituted."""
    for lang in i18n.LANGUAGES:
        for code in _codes(lang):
            block = i18n.entry(code, lang)
            if "{detail}" not in block["detail"]:
                continue
            # every placeholder the entry needs must be supplied, or the
            # template is what leaves the token in place, not the detail
            fields = {k: "x" for k in set(re.findall(r"\{(\w+)\}", block["detail"]))
                      if k != "detail"}
            out = i18n.text_for(code, lang, detail="the caller's sentence",
                                **fields)
            assert "{detail}" not in out["message"], f"{lang}/{code}"
            assert "the caller's sentence" in out["message"], f"{lang}/{code}"


def test_text_for_leaves_no_unfilled_placeholder_when_all_are_given():
    out = i18n.text_for("E_LENGTH_RATIO", "en", sample="HG1", observed=1000,
                        threshold=2000, detail="why")
    for token in ("{sample}", "{observed}", "{threshold}", "{detail}"):
        assert token not in out["message"]


def test_text_for_without_a_code_keeps_the_detail():
    out = i18n.text_for("", "en", detail="something real")
    assert out["message"] == "something real"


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
        "E_LENGTH_RATIO", "NA_NO_ASSEMBLY",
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
    allowed = {"observed", "threshold", "sample", "detail", "contig"}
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
