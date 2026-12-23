"""Self-contained, bilingual HTML for the aggregate and per-module reports.

Requirements from the design, and how each is met here:

*Self-contained* -- CSS and JavaScript are inlined and no font, image or script
is fetched, so the file opens on an air-gapped machine and stays readable when
the output directory is archived.  The only data inlined is the report's own.

*Bilingual without a server* -- every label and every finding is rendered in
both languages and both are embedded; the toggle switches which one is visible.
A finding is re-rendered from its reason code and values rather than translated,
which is why :class:`~pgqc.status.Finding` keeps ``detail`` apart from the
finished ``message``.

*Large tables paginate* -- rows stay in the document and JavaScript shows one
page at a time (``report.max_table_rows`` rows), so a QC2 run with thousands of
findings does not produce an unreadable wall.

*FAIL stands out* -- FAIL rows are bold and red, WARN amber; the problems list
at the top repeats every FAIL and WARN so nothing important is buried in a
module section.

With JavaScript disabled the report still works: the default language is
rendered server-side and the pager shows the first page only.
"""

from __future__ import annotations

import html
from importlib.resources import files
import json
import os
import re
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .. import __version__, i18n
from ..status import Status

#: Statuses shown in the problems list, worst first.
PROBLEM_STATUSES = (Status.FAIL, Status.WARN)

# Package both resources in the wheel and inline them for offline reports.
_CSS = files(__package__).joinpath("report.css").read_text(encoding="utf-8")
_JS = files(__package__).joinpath("report.js").read_text(encoding="utf-8")



# ── small helpers ───────────────────────────────────────────────────────────

def _e(text: Any) -> str:
    """HTML-escape any value (None renders as an empty cell)."""
    return html.escape("" if text is None else str(text), quote=True)


def _bi(text_en: str, text_zh: str, tag: str = "span",
        attrs: str = "", lang: str = "en") -> str:
    """An element whose text switches with the language toggle.

    The default language's text is the element's own content, so the report is
    complete before JavaScript runs.  ``data-i18n`` is the hook the toggle looks
    for: without it the element would never be switched.
    """
    text = {"en": text_en, "zh": text_zh}[lang]
    data = " ".join(f'data-{code}="{_e(t)}"'
                    for code, t in (("en", text_en), ("zh", text_zh)))
    return (f'<{tag}{(" " + attrs) if attrs else ""} data-i18n {data}>'
            f'{_e(text)}</{tag}>')


def _t(key: str, lang: str = "en") -> str:
    """A label as a bilingual element."""
    return _bi(i18n.ui(key, "en"), i18n.ui(key, "zh"), lang=lang)


def _status_badge(status: str, lang: str = "en") -> str:
    return (f'<span class="badge s-{_e(status)}">'
            f'{_bi(i18n.status_label(status, "en"), i18n.status_label(status, "zh"), lang=lang)}'
            f'</span>')


def _compact(value: Any, limit: int = 160) -> str:
    """A value as short text; long structures collapse into a ``<details>``."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    if isinstance(value, str):
        text = value
    else:
        text = json.dumps(value, ensure_ascii=False, sort_keys=True)
    if len(text) <= limit:
        return f"<code>{_e(text)}</code>"
    return (f"<details><summary><code>{_e(text[:limit])}…</code></summary>"
            f"<pre>{_e(text)}</pre></details>")


def _scope_text(scope: Dict[str, Any]) -> str:
    if not scope:
        return ""
    return ", ".join(f"{k}={v}" for k, v in sorted(scope.items()))


def _issue_scope(scope: Dict[str, Any], lang: str) -> str:
    labels = {"sample": ("Sample", "样本"), "hap": ("Haplotype", "单倍型"),
              "contig": ("Contig", "序列"), "path": ("Path", "路径"),
              "chrom": ("Chromosome", "染色体"), "node": ("Node", "节点")}
    keys = sorted(scope, key=lambda k: (k != "sample", k))
    def caption(index: int) -> str:
        return " · ".join(f"{labels.get(k, (k,k))[index]} {scope[k]}" for k in keys)
    return _bi(caption(0), caption(1), lang=lang, attrs='class="issue-scope"')


def _issue_value(check: str, value: Any) -> str:
    """Compact summary text. Full values stay in the table and hover label."""
    raw = str(value)
    display = raw
    if isinstance(value, float) and len(raw) > 9:
        display = f"≈ {value:.6g}"
    elif raw.isascii() and raw.isdecimal() and len(raw) <= 15:
        bp = check in {"QC2.CONTAM", "QC2.ADAPTER", "QC4.GENOME", "QC5.SHORT",
                       "VALIDATE.REFERENCE.LENGTH"}
        display = f"{int(raw):,}" + (" bp" if bp else "")
    title = f' title="{_e(raw)}"' if display != raw else ""
    return f'<b{title}>{_e(display)}</b>'


#: A placeholder the catalogue left unfilled because the finding did not carry
#: the value it needs.
_TOKEN = re.compile(r"\{[a-z_]+\}")


def _finding_text(f: Dict[str, Any], lang: str) -> Tuple[str, str]:
    """``(message, action)`` of one finding in ``lang``.

    Findings with a reason code are re-rendered from the catalogue so the
    toggle switches language rather than repeating the language the module
    happened to run in.  A finding written at the call site (no reason code)
    has no catalogue entry, so its own text is used in both languages -- the
    alternative would be to invent a translation.

    Re-rendering can still lose the text: a catalogue entry whose template is
    only ``{detail}`` (or which needs a value this finding does not carry)
    renders as a literal token.  In that case the module's own ``message`` is
    used, because a message with ``{detail}`` in it is worse than the sentence
    the module actually wrote.
    """
    code = f.get("reason_code") or ""
    own_message = f.get("message", "") or ""
    own_action = f.get("action", "") or ""
    if not code:
        return own_message, own_action
    text = i18n.text_for(
        code, lang, detail=f.get("detail") or None,
        observed=f.get("observed"), threshold=f.get("threshold"),
        sample=(f.get("scope") or {}).get("sample"),
        contig=(f.get("scope") or {}).get("contig"))
    message = text["message"]
    if _TOKEN.search(message):
        message = own_message or text.get("title", "")
    action = text["action"] if not _TOKEN.search(text["action"]) else own_action
    return message, action


# ── tables ──────────────────────────────────────────────────────────────────

def _paged(rows: Sequence[str], header: str, page_size: int,
           empty_en: str = "", empty_zh: str = "", lang: str = "en") -> str:
    """A table with a client-side pager; ``rows`` are already ``<tr>`` strings."""
    if not rows:
        note = _bi(empty_en or "Nothing to show.", empty_zh or "没有内容。",
                   lang=lang)
        return f'<p class="muted">{note}</p>'
    # The pager's page line is built in JavaScript (it changes per page), so it
    # carries both languages as data attributes rather than as a bilingual
    # element.  The phrase is whole in each language because word order differs.
    pager = (
        f'<div class="pager">'
        f'<button type="button" data-pager-prev disabled>'
        f'{_bi(i18n.ui("pager_prev", "en"), i18n.ui("pager_prev", "zh"), lang=lang)}'
        f'</button>'
        f'<button type="button" data-pager-next>'
        f'{_bi(i18n.ui("pager_next", "en"), i18n.ui("pager_next", "zh"), lang=lang)}'
        f'</button>'
        f'<span data-pager-info'
        f' data-page-en="{_e(i18n.ui("pager_phrase", "en"))}"'
        f' data-page-zh="{_e(i18n.ui("pager_phrase", "zh"))}"'
        f' data-rows-en="{_e(i18n.ui("pager_rows", "en"))}"'
        f' data-rows-zh="{_e(i18n.ui("pager_rows", "zh"))}"></span>'
        f'</div>')
    return (f'<div data-paged data-page-size="{page_size}">{pager}'
            f'<table><thead>{header}</thead><tbody>'
            f'{"".join(rows)}</tbody></table></div>')


def _findings_table(findings: Sequence[Dict[str, Any]], page_size: int,
                    lang: str = "en") -> str:
    header = ("<tr>"
              f'<th>{_t("col_status", lang)}</th><th>{_t("col_check", lang)}</th>'
              f'<th>{_t("col_reason", lang)}</th><th>{_t("col_message", lang)}</th>'
              f'<th>{_t("col_observed", lang)}</th>'
              f'<th>{_t("col_threshold", lang)}</th>'
              f'<th>{_t("col_scope", lang)}</th><th>{_t("col_action", lang)}</th>'
              "</tr>")
    rows: List[str] = []
    for f in findings:
        status = f.get("status", "")
        msg_en, act_en = _finding_text(f, "en")
        msg_zh, act_zh = _finding_text(f, "zh")
        rows.append(
            f'<tr class="r-{_e(status)}">'
            f'<td>{_status_badge(status, lang)}</td>'
            f'<td><code>{_e(f.get("check_id"))}</code></td>'
            f'<td><code>{_e(f.get("reason_code") or "-")}</code></td>'
            f'<td>{_bi(msg_en, msg_zh, lang=lang)}</td>'
            f'<td>{_compact(f.get("observed"))}</td>'
            f'<td>{_compact(f.get("threshold"))}</td>'
            f'<td>{_compact(_scope_text(f.get("scope") or {}))}</td>'
            f'<td>{_bi(act_en, act_zh, lang=lang)}</td>'
            "</tr>")
    return _paged(rows, header, page_size,
                  i18n.ui("no_findings", "en"), i18n.ui("no_findings", "zh"),
                  lang=lang)


def _metrics_table(metrics: Dict[str, Any], page_size: int,
                   lang: str = "en") -> str:
    header = (f'<tr><th>{_t("col_key", lang)}</th>'
              f'<th>{_t("col_value", lang)}</th></tr>')
    rows = [f"<tr><td><code>{_e(k)}</code></td><td>{_compact(v)}</td></tr>"
            for k, v in sorted(metrics.items())]
    return _paged(rows, header, page_size,
                  i18n.ui("no_metrics", "en"), i18n.ui("no_metrics", "zh"),
                  lang=lang)


def _databases_table(databases: Sequence[Dict[str, Any]], page_size: int,
                     lang: str = "en") -> str:
    header = (f'<tr><th>{_t("col_key", lang)}</th><th>{_t("col_path", lang)}</th>'
              f'<th>{_t("col_exists", lang)}</th>'
              f'<th>{_t("col_version", lang)}</th></tr>')
    rows = []
    for db in databases:
        exists = db.get("exists")
        rows.append(
            f'<tr><td><code>{_e(db.get("key"))}</code></td>'
            f'<td>{_compact(db.get("path"))}</td>'
            f'<td>{"yes" if exists else ("no" if exists is not None else "-")}</td>'
            f'<td>{_compact(db.get("version_hint") or db.get("mtime"))}</td></tr>')
    return _paged(rows, header, page_size,
                  i18n.ui("no_databases", "en"), i18n.ui("no_databases", "zh"),
                  lang=lang)


def _records_table(records: Sequence[Dict[str, Any]], page_size: int,
                   lang: str = "en") -> str:
    header = (f'<tr><th>{_t("col_module", lang)}</th>'
              f'<th>{_t("col_started", lang)}</th>'
              f'<th>{_t("col_finished", lang)}</th>'
              f'<th>{_t("col_elapsed", lang)}</th>'
              f'<th>{_t("col_peak_rss", lang)}</th>'
              f'<th>{_t("col_exit", lang)}</th>'
              f'<th>{_t("col_tools", lang)}</th></tr>')
    rows = []
    for rec in records:
        tools = rec.get("tool_versions") or {}
        tool_text = "; ".join(f"{k}={v}" for k, v in sorted(tools.items())
                              if v) or "-"
        rows.append(
            f'<tr><td><code>{_e(rec.get("module"))}</code></td>'
            f'<td>{_e(rec.get("started"))}</td>'
            f'<td>{_e(rec.get("finished"))}</td>'
            f'<td class="num">{_e(rec.get("elapsed_s"))}</td>'
            f'<td class="num">{_e(rec.get("peak_rss_mb"))}</td>'
            f'<td class="num">{_e(rec.get("exit_code"))}</td>'
            f'<td>{_compact(tool_text, limit=120)}</td></tr>')
    return _paged(rows, header, page_size,
                  i18n.ui("no_run_records", "en"),
                  i18n.ui("no_run_records", "zh"), lang=lang)


def _provenance_block(provenance: Dict[str, Any], lang: str = "en") -> str:
    if not provenance:
        return ""
    items = "".join(
        f"<dt>{_e(k)}</dt><dd>{_compact(v)}</dd>"
        for k, v in sorted(provenance.items()))
    note = _bi(i18n.ui("provenance_unverified", "en"),
               i18n.ui("provenance_unverified", "zh"), lang=lang)
    return (f'<h3>{_t("provenance", lang)}</h3><dl class="kv">{items}</dl>'
            f'<p class="muted">{note}</p>')


# ── pages ───────────────────────────────────────────────────────────────────

def _page(title: str, body: str, lang: str) -> str:
    buttons = "".join(
        f'<button type="button" data-lang-btn="{code}" lang="{code}"'
        f'{" disabled" if code == lang else ""}>{label}</button>'
        for code, label in (("zh", "中文"), ("en", "EN")))
    return (
        "<!DOCTYPE html>\n"
        f'<html lang="{_e(lang)}"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{_e(title)}</title><style>{_CSS}</style></head>"
        f'<body data-default-lang="{_e(lang)}"><div class="shell">'
        '<header class="masthead"><div class="brand">'
        '<h1 class="brand-title">PGQC</h1>'
        '<span class="brand-sub">PANGENOME QUALITY CONTROL</span></div>'
        '<div class="actions">'
        f'<button class="print" type="button" data-print aria-label="{_e(i18n.ui("print",lang))}">'
        '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" '
        'stroke-linejoin="round" aria-hidden="true"><path d="M6 8V3h12v5M6 17H3V8h18v9h-3'
        'M6 14h12v7H6zM16 11h2"/></svg>'
        f'{_t("print", lang)}</button><div class="lang-switch" role="group" '
        f'aria-label="Language">{buttons}</div></div></header>'
        f'<main>{body}</main><footer><span>PGQC {_e(__version__)}</span>'
        f'{_t("self_contained", lang)}</footer>'
        f"</div><script>{_JS}</script></body></html>\n")


def _counts_cards(counts: Dict[str, int], lang: str = "en") -> str:
    cells, bars = [], []
    for s in (Status.FAIL, Status.WARN, Status.PASS, Status.SKIPPED, Status.NA):
        label = _bi(i18n.status_label(s.value, "en"),
                    i18n.status_label(s.value, "zh"), lang=lang)
        n = int(counts.get(s.value, 0))
        cells.append(f'<div class="s-{s.value}"><dt>{label}</dt><dd>{n:,}</dd></div>')
        if n:
            bars.append(f'<span class="s-{s.value}" style="flex:{n}"></span>')
    return (f'<div class="distribution"><dl class="metric-list">{"".join(cells)}</dl>'
            f'<div class="meter" aria-hidden="true">{"".join(bars)}</div></div>')


def _headline(f: Dict[str, Any], lang: str) -> str:
    """Use short catalog titles without dropping the original supporting text."""
    code = f.get("reason_code", "")
    entry = i18n.entry(code, lang) if code else None
    if entry and entry.get("title"):
        return entry["title"]
    message = _finding_text(f, lang)[0]
    return (message[:110] + "…" if len(message) > 111 else message) or f.get("check_id") or "-"


def _issue_cards(findings: Sequence[Dict[str, Any]], lang: str = "en",
                 empty_key: str = "no_module_problems", heading: str = "module_problems") -> str:
    counts = {s: sum(1 for f in findings if f.get("status") == s) for s in ("FAIL", "WARN")}
    filters = []
    for key in ("all", "FAIL", "WARN"):
        if key == "all":
            label = _t("all", lang)
        elif counts[key]:
            label = _bi(i18n.status_label(key, "en"), i18n.status_label(key, "zh"), lang=lang)
        else:
            continue
        filters.append(f'<button type="button" data-severity="{key}" '
                       f'aria-pressed="{str(key == "all").lower()}">{label}</button>')
    tools = f'<div class="filters">{"".join(filters)}</div>' if len(filters) > 2 else ""
    if len(findings) > 6:
        tools += (f'<label class="search">{_t("search", lang)}'
                  '<input type="search" data-issue-search></label>')
    title = (f'<div class="box-head"><h2>{_t(heading, lang)}'
             f'<span class="count" aria-live="polite">{len(findings)}</span></h2>'
             f'<div class="filter-bar">{tools}</div></div>')
    if not findings:
        return title + f'<div class="empty-state">{_t(empty_key, lang)}</div>'
    cards = []
    for f in sorted(findings, key=lambda x: x.get("status") != "FAIL"):
        status = str(f.get("status", ""))
        msg_en, act_en = _finding_text(f, "en")
        msg_zh, act_zh = _finding_text(f, "zh")
        check = str(f.get("check_id") or "-")
        head = _bi(_headline(f, "en"), _headline(f, "zh"),
                   attrs='class="issue-title"', lang=lang)
        chips = [f'<code>{_e(check)}</code>']
        scope = f.get("scope") or {}
        if scope:
            chips.append(_issue_scope(scope, lang))
        for key, field in (("col_observed", "observed"), ("col_threshold", "threshold")):
            value = f.get(field)
            if isinstance(value, (str, int, float)) and value != "" and len(str(value)) <= 36:
                chips.append(f'<span class="chip">{_t(key, lang)} {_issue_value(check, value)}</span>')
        detail = [f'<p>{_bi(msg_en, msg_zh, lang=lang)}</p>'] if msg_en or msg_zh else []
        if act_en or act_zh:
            detail.append(f'<p><span class="action-label">{_t("issue_action", lang)}</span>'
                          f'{_bi(act_en, act_zh, lang=lang)}</p>')
        if f.get("reason_code"):
            detail.append(f'<div class="issue-code">{_e(f["reason_code"])}</div>')
        cards.append(
            f'<details class="issue-card r-{_e(status)}" data-issue="{_e(status)}">'
            f'<summary><span class="issue-top">{_status_badge(status, lang)}{head}'
            f'<span class="arrow" aria-hidden="true"></span></span>'
            f'<span class="issue-meta">{"".join(chips)}</span></summary>'
            f'<div class="issue-body">{"".join(detail) or _e(check)}</div></details>')
    return (title + f'<div class="issue-list">{"".join(cards)}'
            f'<p class="filter-empty" hidden>{_t("no_matches", lang)}</p></div>')


def _tabs(entries: Sequence[Dict[str, Any]], lang: str = "en") -> str:
    parts = ['<nav class="tabs" role="tablist">',
             '<button type="button" class="tab-btn active" role="tab" id="tab-overview" '
             'aria-controls="overview" aria-selected="true" data-panel-target="overview">'
             f'{_t("nav_overview",lang)}</button>']
    for entry in entries:
        name = str(entry.get("module", ""))
        status = str(entry.get("status", ""))
        counts = entry.get("counts") or {}
        n = int(counts.get("FAIL", 0)) + int(counts.get("WARN", 0))
        bubble = f'<span class="tab-count s-{_e(status)}">{n}</span>' if n else ""
        parts.append(
            f'<button type="button" class="tab-btn" role="tab" id="tab-{_e(name)}" '
            f'aria-controls="panel-{_e(name)}" aria-selected="false" tabindex="-1" '
            f'data-panel-target="panel-{_e(name)}">{_e(name.upper())}{bubble}</button>')
    parts.append("</nav>")
    return "".join(parts)


def _overview_panel(payload: Dict[str, Any], entries: Sequence[Dict[str, Any]],
                    records: Sequence[Dict[str, Any]], page_size: int,
                    lang: str, generated: str) -> str:
    counts = payload.get("counts") or {}
    context = payload.get("run") or {}
    missing = any(not e.get("ran") for e in entries if e.get("expected", True))
    if counts.get("FAIL"):
        key = "action_required"
    elif counts.get("WARN"):
        key = "review_warnings"
    elif missing or counts.get("SKIPPED") or not counts.get("PASS"):
        key = "incomplete"
    elif counts.get("NA"):
        key = "applicable_passed"
    else:
        key = "all_clear"
    data = []
    if context.get("species"):
        data.append(f'<i>{_e(context["species"])}</i>')
    if context.get("graph"):
        data.append(f'<span class="file">{_e(str(context["graph"]).replace(chr(92), "/").split("/")[-1])}</span>')
    if generated:
        data.append(f'<time>{_e(generated[:10])}</time>')
    n_checks = sum(1 for e in entries if e.get("ran"))
    run_count = _bi(*(i18n.ui("steps_ran", code).format(n=n_checks, total=len(entries))
                      for code in ("en", "zh")), lang=lang)
    body = [
        '<section class="panel" id="overview" role="tabpanel" aria-labelledby="tab-overview">',
        f'<div class="hero"><div><div class="hero-caption">{_t("overall_status",lang)}'
        f' <span aria-hidden="true">/</span> {run_count}</div><h2>{_t(key,lang)}</h2>'
        f'<p class="dataset">{"".join(data)}</p></div>{_counts_cards(counts, lang)}</div>',
        '<div class="review-grid"><section class="box steps-box">'
        f'<div class="box-head"><h2>{_t("step_status",lang)}</h2></div><div class="steps">'
    ]
    for entry in entries:
        name = str(entry.get("module", ""))
        status = str(entry.get("status") or "NA")
        label = _bi(i18n.ui("step." + name, "en", ""), i18n.ui("step." + name, "zh", ""),
                    attrs='class="step-label"', lang=lang)
        body.append(
            f'<a class="step-link" href="#panel-{_e(name)}" data-panel-link="panel-{_e(name)}">'
            f'<b>{_e(name.upper())}</b>{label}{_status_badge(status, lang)}'
            '<span class="arrow" aria-hidden="true"></span></a>')
    body.append('</div></section><section class="box" data-issue-box>')
    body.append(_issue_cards(payload.get("problems") or [], lang,
                             "incomplete" if key == "incomplete" else "no_problems", "priority_issues"))
    body.append('</section></div>')

    body.append(
        f'<details class="fold"><summary>{_t("run_details", lang)}</summary>'
        f'<div class="fold-body">{_run_block(payload.get("run") or {}, generated, lang)}</div></details>')
    body.append(
        f'<details class="fold"><summary>{_t("reference_details", lang)}</summary>'
        f'<div class="fold-body"><h3>{_t("databases", lang)}</h3>'
        f'{_databases_table(payload.get("databases") or [], page_size, lang)}'
        f'<h3>{_t("run_records", lang)}</h3>{_records_table(records, page_size, lang)}'
        f'</div></details>')
    body.append("</section>")
    return "".join(body)


def _run_block(context: Dict[str, Any], generated: str, lang: str = "en") -> str:
    rows = [
        (_t("generated", lang), f"<code>{_e(generated)}</code>"),
        (_t("pgqc_version", lang), f"<code>{_e(__version__)}</code>"),
        (_t("outdir", lang), f"<code>{_e(context.get('outdir'))}</code>"),
    ]
    for key, label in (("species", "species"), ("taxid", "taxid"),
                       ("graph", "graph")):
        if context.get(key) not in (None, ""):
            rows.append((_t(label, lang), f"<code>{_e(context.get(key))}</code>"))
    if context.get("n_samples") is not None:
        rows.append((_t("samples", lang),
                     f"<code>{_e(context.get('n_samples'))}</code>"))
    body = "".join(f"<dt>{k}</dt><dd>{v}</dd>" for k, v in rows)
    return f'<dl class="kv">{body}</dl>'


def _module_section(entry: Dict[str, Any], page_size: int,
                    lang: str = "en") -> str:
    """One module panel: scannable issues first, audit detail folded away."""
    name = str(entry.get("module", ""))
    status = str(entry.get("status", ""))
    desc = _bi(i18n.ui(f"module_desc.{name}", "en", ""),
               i18n.ui(f"module_desc.{name}", "zh", ""), tag="p", lang=lang)
    findings = entry.get("findings") or []
    problems = [f for f in findings if f.get("status") in
                {s.value for s in PROBLEM_STATUSES}]
    parts = [
        f'<section class="panel" id="panel-{_e(name)}" role="tabpanel" '
        f'aria-label="{_e(name.upper())}">',
        f'<div class="hero"><div><div class="hero-caption">{_t("nav_steps",lang)}'
        f'<span aria-hidden="true">/</span>{_status_badge(status,lang)}</div>'
        f'<h2>{_e(name.upper())}</h2>{desc}</div>'
        f'{_counts_cards(entry.get("counts") or {}, lang)}</div>',
        '<section class="box module-findings" data-issue-box>',
    ]
    if entry.get("problem"):
        parts.append(f'<div class="empty-state"><code>{_e(entry["problem"])}</code></div>')
    empty = "not_run" if not entry.get("ran") else "no_module_problems"
    parts.append(_issue_cards(problems, lang, empty_key=empty))
    parts.append("</section>")
    n_findings = len(findings)
    parts.append(
        f'<details class="fold"><summary>{_t("full_findings", lang)} '
        f'<span class="count">{n_findings}</span></summary>'
        f'<div class="fold-body"><h3>{_t("findings", lang)}</h3>'
        f'{_findings_table(findings, page_size, lang)}</div></details>')
    metrics = {k: v for k, v in (entry.get("metrics") or {}).items() if k != "provenance"}
    provenance = (entry.get("metrics") or {}).get("provenance") or {}
    if metrics or provenance:
        parts.append(
            f'<details class="fold"><summary>{_t("metrics", lang)} '
            f'<span class="count">{len(metrics)}</span></summary><div class="fold-body">'
            f'{_metrics_table(metrics, page_size, lang)}'
            f'{_provenance_block(provenance, lang)}</div></details>')
    parts.append("</section>")
    return "".join(parts)


def render_index(payload: Dict[str, Any], entries: Sequence[Dict[str, Any]],
                 records: Sequence[Dict[str, Any]], lang: str = "en",
                 page_size: int = 500, generated: str = "") -> str:
    """The aggregate ``report.html``."""
    if lang not in i18n.LANGUAGES:
        lang = i18n.FALLBACK
    order = {name: i for i, name in enumerate(
        ("validate", "prepare", "stats", "qc1", "qc2", "qc3", "qc4", "qc5"))}
    entries = sorted(entries, key=lambda entry: order.get(entry.get("module"), len(order)))
    body = [_tabs(entries, lang),
            _overview_panel(payload, entries, records, page_size, lang, generated)]
    for entry in entries:
        body.append(_module_section(entry, page_size, lang))
    return _page(i18n.ui("report_title", lang), "".join(body), lang)


def render_module(entry: Dict[str, Any], lang: str = "en",
                  page_size: int = 500, context: Optional[Dict[str, Any]] = None,
                  generated: str = "") -> str:
    """One module's own ``<module>/report.html``."""
    if lang not in i18n.LANGUAGES:
        lang = i18n.FALLBACK
    name = entry.get("module", "")
    body = [_module_section(entry, page_size, lang)]
    if context:
        body.append(
            f'<details class="fold"><summary>{_t("run_details", lang)}</summary>'
            f'<div class="fold-body">{_run_block(context, generated, lang)}</div></details>')
    body.append(f'<footer><code>pgqc {_e(name)}</code></footer>')
    return _page(f"PGQC · {name.upper()}", "".join(body), lang)


def write(text: str, path: str) -> str:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path
