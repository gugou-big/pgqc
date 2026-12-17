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
import json
import os
import re
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .. import __version__, i18n
from ..status import Status

#: Statuses shown in the problems list, worst first.
PROBLEM_STATUSES = (Status.FAIL, Status.WARN)

_CSS = """
:root{--fg:#1f2328;--muted:#59636e;--bg:#fff;--card:#f6f8fa;--border:#d0d7de;
--pass:#1a7f37;--warn:#9a6700;--fail:#cf222e;--skip:#6e7781;--na:#57606a;
--accent:#0969da}
@media (prefers-color-scheme:dark){:root{--fg:#e6edf3;--muted:#9198a1;
--bg:#0d1117;--card:#161b22;--border:#30363d;--pass:#3fb950;--warn:#d29922;
--fail:#f85149;--skip:#8b949e;--na:#8b949e;--accent:#58a6ff}}
*{box-sizing:border-box}
body{margin:0;padding:24px;font:15px/1.55 -apple-system,BlinkMacSystemFont,
"Segoe UI",Roboto,"Noto Sans",Helvetica,Arial,sans-serif;color:var(--fg);
background:var(--bg)}
a{color:var(--accent)}
h1{font-size:24px;margin:0 0 4px}
h2{font-size:19px;margin:32px 0 8px;padding-bottom:6px;
border-bottom:1px solid var(--border)}
h3{font-size:16px;margin:20px 0 6px}
.wrap{max-width:1400px;margin:0 auto}
.muted{color:var(--muted)}
.topbar{display:flex;align-items:flex-start;gap:16px;flex-wrap:wrap}
.topbar .grow{flex:1 1 auto}
button{font:inherit;padding:4px 12px;border:1px solid var(--border);
border-radius:6px;background:var(--card);color:var(--fg);cursor:pointer}
button:disabled{opacity:.45;cursor:default}
button:hover:not(:disabled){border-color:var(--accent)}
table{border-collapse:collapse;width:100%;margin:8px 0;font-size:14px}
th,td{border:1px solid var(--border);padding:6px 8px;text-align:left;
vertical-align:top}
th{background:var(--card);font-weight:600;white-space:nowrap}
td.num{text-align:right;font-variant-numeric:tabular-nums}
code,pre{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
font-size:13px}
pre{margin:0;white-space:pre-wrap;word-break:break-word}
.badge{display:inline-block;padding:2px 10px;border-radius:999px;
font-weight:600;font-size:13px;border:1px solid currentColor}
.s-PASS{color:var(--pass)}.s-WARN{color:var(--warn)}.s-FAIL{color:var(--fail)}
.s-SKIPPED{color:var(--skip)}.s-NA{color:var(--na)}
tr.r-FAIL td{font-weight:700;color:var(--fail)}
tr.r-WARN td{color:var(--warn)}
.kv{display:grid;grid-template-columns:max-content 1fr;gap:2px 16px;
font-size:14px}
.kv dt{color:var(--muted)}.kv dd{margin:0;word-break:break-all}
.cards{display:flex;gap:10px;flex-wrap:wrap;margin:8px 0}
.card{border:1px solid var(--border);border-radius:8px;padding:8px 14px;
background:var(--card);min-width:104px}
.card .n{font-size:22px;font-weight:600;font-variant-numeric:tabular-nums}
.card .l{font-size:12px;color:var(--muted)}
nav.modules{display:flex;gap:8px;flex-wrap:wrap;margin:8px 0 16px}
nav.modules a{border:1px solid var(--border);border-radius:6px;
padding:4px 10px;text-decoration:none;background:var(--card)}
details>summary{cursor:pointer;color:var(--accent)}
.pager{display:flex;align-items:center;gap:8px;margin:4px 0 12px;
font-size:13px;color:var(--muted)}
.pager .sp{flex:1 1 auto}
section.module{border:1px solid var(--border);border-radius:8px;
padding:4px 16px 12px;margin:16px 0}
footer{margin-top:32px;padding-top:12px;border-top:1px solid var(--border);
font-size:13px;color:var(--muted)}
"""

_JS = """
(function(){
  "use strict";
  function applyLang(lang){
    document.documentElement.lang = lang;
    document.querySelectorAll("[data-i18n]").forEach(function(el){
      var v = el.getAttribute("data-" + lang);
      if (v !== null) { el.textContent = v; }
    });
    document.querySelectorAll("[data-lang-btn]").forEach(function(b){
      b.disabled = (b.getAttribute("data-lang-btn") === lang);
    });
    // the pager's "page 2 of 7" line is built at runtime, so it has to be
    // rebuilt when the language changes
    pagers.forEach(function(refresh){ refresh(); });
    try { localStorage.setItem("pgqc.lang", lang); } catch (e) {}
  }
  var pagers = [];
  function initPagers(){
    document.querySelectorAll("[data-paged]").forEach(function(box){
      var size = parseInt(box.getAttribute("data-page-size"), 10) || 50;
      var rows = Array.prototype.slice.call(
        box.querySelectorAll("tbody tr"));
      var info = box.querySelector("[data-pager-info]");
      var prev = box.querySelector("[data-pager-prev]");
      var next = box.querySelector("[data-pager-next]");
      if (rows.length <= size) {
        // one page: a pager with nothing to page is noise
        var bar = box.querySelector(".pager");
        if (bar) { bar.style.display = "none"; }
        return;
      }
      var page = 0, pages = Math.ceil(rows.length / size);
      function label(el, kind){
        var lang = document.documentElement.lang || "en";
        return el.getAttribute("data-" + kind + "-" + lang) ||
               el.getAttribute("data-" + kind + "-en");
      }
      function show(){
        rows.forEach(function(r, i){
          r.style.display = (i >= page*size && i < (page+1)*size) ? "" : "none";
        });
        if (info) {
          // each language carries its own page phrase: word order differs
          // (en "Page 2 of 7", zh "第 2 页 / 共 7 页"), so the pieces are not
          // concatenated in a fixed order
          info.textContent = label(info, "page").replace("{p}", page+1)
            .replace("{n}", pages) + " (" + rows.length + " " +
            label(info, "rows") + ")";
        }
        if (prev) { prev.disabled = (page === 0); }
        if (next) { next.disabled = (page >= pages - 1); }
      }
      if (prev) { prev.addEventListener("click", function(){
        if (page > 0) { page -= 1; show(); } }); }
      if (next) { next.addEventListener("click", function(){
        if (page < pages - 1) { page += 1; show(); } }); }
      pagers.push(show);
      show();
    });
  }
  document.addEventListener("DOMContentLoaded", function(){
    initPagers();
    var lang = document.body.getAttribute("data-default-lang") || "en";
    try { var s = localStorage.getItem("pgqc.lang"); if (s) { lang = s; } }
    catch (e) {}
    applyLang(lang);
    document.querySelectorAll("[data-lang-btn]").forEach(function(b){
      b.addEventListener("click", function(){
        applyLang(b.getAttribute("data-lang-btn"));
      });
    });
  });
})();
"""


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
        sample=(f.get("scope") or {}).get("sample"))
    message = text["message"]
    if _TOKEN.search(message):
        message = own_message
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
        f'<button type="button" data-lang-btn="{code}"'
        f'{" disabled" if code == lang else ""}>'
        f'{_e(i18n.ui("lang_toggle", code) or code)}</button>'
        for code in i18n.LANGUAGES)
    return (
        "<!DOCTYPE html>\n"
        f'<html lang="{_e(lang)}"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{_e(title)}</title><style>{_CSS}</style></head>"
        f'<body data-default-lang="{_e(lang)}"><div class="wrap">'
        f'<div class="topbar"><div class="grow"><h1>{_e(title)}</h1></div>'
        f'<div>{buttons}</div></div>'
        f"{body}"
        f'<footer>'
        f'{_bi(i18n.ui("self_contained", "en"), i18n.ui("self_contained", "zh"), lang=lang)}'
        f" · pgqc {_e(__version__)}</footer>"
        f"</div><script>{_JS}</script></body></html>\n")


def _counts_cards(counts: Dict[str, int], lang: str = "en") -> str:
    cards = "".join(
        f'<div class="card s-{s.value}"><div class="n">{int(counts.get(s.value, 0))}</div>'
        f'<div class="l">'
        f'{_bi(i18n.status_label(s.value, "en"), i18n.status_label(s.value, "zh"), lang=lang)}'
        f"</div></div>"
        for s in (Status.FAIL, Status.WARN, Status.SKIPPED, Status.NA, Status.PASS))
    return f'<div class="cards">{cards}</div>'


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
    name = entry.get("module", "")
    desc = _bi(i18n.ui(f"module_desc.{name}", "en", ""),
               i18n.ui(f"module_desc.{name}", "zh", ""), tag="p",
               attrs='class="muted"', lang=lang)
    parts = [f'<section class="module" id="module-{_e(name)}">',
             f"<h2>{_e(name)} {_status_badge(entry.get('status', ''), lang)}</h2>",
             desc]
    if not entry.get("ran"):
        parts.append(f'<p class="muted">{_t("not_run", lang)}</p>')
    if entry.get("problem"):
        parts.append(f'<p class="s-FAIL"><code>{_e(entry["problem"])}</code></p>')
    parts.append(f'<h3>{_t("findings", lang)}</h3>')
    parts.append(_findings_table(entry.get("findings") or [], page_size, lang))
    metrics = entry.get("metrics") or {}
    parts.append(f'<h3>{_t("metrics", lang)}</h3>')
    parts.append(_metrics_table(metrics, page_size, lang))
    parts.append(_provenance_block(metrics.get("provenance") or {}, lang))
    parts.append("</section>")
    return "".join(parts)


def render_index(payload: Dict[str, Any], entries: Sequence[Dict[str, Any]],
                 records: Sequence[Dict[str, Any]], lang: str = "en",
                 page_size: int = 500, generated: str = "") -> str:
    """The aggregate ``report.html``."""
    if lang not in i18n.LANGUAGES:
        lang = i18n.FALLBACK
    context = payload.get("run") or {}
    problems = payload.get("problems") or []
    body = [_run_block(context, generated, lang)]
    body.append(f'<h2>{_t("overall_status", lang)} '
                f'{_status_badge(payload.get("status", ""), lang)}</h2>')
    body.append(_counts_cards(payload.get("counts") or {}, lang))

    body.append(f'<h2>{_t("problems", lang)}</h2>')
    body.append(f'<p class="muted">{_t("problems_hint", lang)}</p>')
    body.append(_findings_table(problems, page_size, lang))

    body.append(f'<h2>{_t("modules", lang)}</h2>')
    nav = "".join(
        f'<a href="#module-{_e(e.get("module"))}">{_e(e.get("module"))} '
        f'{_status_badge(e.get("status", ""), lang)}</a>' for e in entries)
    body.append(f'<nav class="modules">{nav}</nav>')
    for entry in entries:
        body.append(_module_section(entry, page_size, lang))

    body.append(f'<h2>{_t("databases", lang)}</h2>')
    body.append(_databases_table(payload.get("databases") or [], page_size, lang))
    body.append(f'<h2>{_t("run_records", lang)}</h2>')
    body.append(_records_table(records, page_size, lang))
    return _page(i18n.ui("report_title", lang), "".join(body), lang)


def render_module(entry: Dict[str, Any], lang: str = "en",
                  page_size: int = 500, context: Optional[Dict[str, Any]] = None,
                  generated: str = "") -> str:
    """One module's own ``<module>/report.html``."""
    if lang not in i18n.LANGUAGES:
        lang = i18n.FALLBACK
    name = entry.get("module", "")
    body = [_run_block(context or {}, generated, lang),
            _counts_cards(entry.get("counts") or {}, lang),
            _module_section(entry, page_size, lang)]
    return _page(f"pgqc {name}", "".join(body), lang)


def write(text: str, path: str) -> str:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    return path
