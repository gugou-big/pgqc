"""``pgqc report``: turn what the modules wrote into one report.

This module runs no check of its own.  It reads every
``<outdir>/<module>/summary.json`` and ``<outdir>/logs/<module>.run.json``,
in pipeline order, and writes

* ``<outdir>/summary.json`` -- the aggregate payload (overall status, exit
  code, per-module status and counts, every problem worst-first, every finding,
  the databases used, the run records);
* ``<outdir>/report.html`` -- the aggregate report, self-contained and bilingual;
* ``<outdir>/<module>/report.html`` -- one report per module.

**A module that never ran is listed, not omitted.**  ``pgqc run --until qc2``
leaves ``qc3`` with no output directory; a report that silently dropped it would
make a partial run look complete.  A not-run module contributes a SKIPPED
finding, so the overall status cannot be PASS while something did not run, and
the exit code says so (4) instead of 0.

**An unreadable result is a failure, not an absence.**  A ``summary.json`` that
cannot be parsed becomes a FAIL finding naming the file, because the alternative
-- treating it as "no findings" -- is how a clean overall status gets invented.

The module's own result mirrors the aggregate (one finding per finding, plus one
per not-run module), so ``pgqc report`` exits with the aggregate exit code and
``<outdir>/report/summary.json`` is a complete copy for anyone who only collects
per-module files.
"""

from __future__ import annotations

import os
import time
from typing import Any, Dict, List, Optional

from .. import __version__
from ..status import Finding, ModuleResult, Status
from ..report import html as html_mod
from ..report import summary as summary_mod


def _context(args, cfg: Dict[str, Any], entries: List[Dict[str, Any]]
             ) -> Dict[str, Any]:
    """What the report says about the dataset, from the metadata when available.

    The metadata is optional here: a report can be produced from an output
    directory alone (the modules' own results are the source of truth), so a
    missing or unreadable metadata file degrades to what ``validate`` recorded
    rather than failing the report.
    """
    ctx: Dict[str, Any] = {"outdir": os.path.abspath(args.outdir)}
    md = None
    if getattr(args, "metadata", None):
        try:
            from ..metadata import load as load_metadata
            md = load_metadata(args.metadata)
        except Exception:                                  # noqa: BLE001
            md = None
    if md is not None:
        ctx["species"] = md.species_name
        ctx["taxid"] = md.taxid
        ctx["graph"] = md.graph_file
        ctx["n_samples"] = len(md.samples)
        ctx["metadata"] = os.path.abspath(md.path)
    for entry in entries:
        if entry.get("module") == "validate" and entry.get("ran"):
            metrics = entry.get("metrics") or {}
            if "species" not in ctx and isinstance(metrics.get("graph"), dict):
                ctx.setdefault("graph_format",
                               metrics["graph"].get("format"))
            break
    return ctx


def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc report``."""
    lang = cfg.get("report", {}).get("lang", "en")
    page_size = int(cfg.get("report", {}).get("max_table_rows") or 500)
    outdir = os.path.abspath(args.outdir)
    res = ModuleResult(module="report")
    res.params = {"report": dict(cfg.get("report") or {})}

    included = getattr(args, "_included", None)
    if included is None:
        excluded = summary_mod.excluded_outputs(outdir)
    else:
        skip = [m for m in summary_mod.PIPELINE if m not in included]
        if getattr(args, "_stale_preflight", False):
            skip.append("validate")
        excluded = summary_mod.excluded_outputs(outdir, skip)
    entries, records = summary_mod.collect(outdir, included=included, excluded_modules=excluded)
    context = _context(args, cfg, entries)
    context["lang"] = lang
    generated = time.strftime("%Y-%m-%d %H:%M:%S%z")

    payload = summary_mod.build_summary(entries, records, context)
    if excluded:
        payload["excluded_outputs"] = excluded
    payload["generated"] = generated
    # ``complete`` / ``not_run`` come from build_summary: it knows which modules
    # are expected (a missing ``validate`` result is not an incomplete run).
    not_run = payload["not_run"]

    written: List[str] = []
    top = summary_mod.write_summary(payload, os.path.join(outdir, "summary.json"))
    written.append(top)
    written.append(html_mod.write(
        html_mod.render_index(payload, entries, records, lang=lang,
                              page_size=page_size, generated=generated),
        os.path.join(outdir, "report.html")))
    for entry in entries:
        if not entry["ran"]:
            continue
        written.append(html_mod.write(
            html_mod.render_module(entry, lang=lang, page_size=page_size,
                                   context=context, generated=generated),
            os.path.join(outdir, entry["module"], "report.html")))

    res.metrics = {
        "outdir": outdir,
        "summary_json": top,
        "report_html": os.path.join(outdir, "report.html"),
        "module_reports": [p for p in written if p.endswith("report.html")],
        "overall_status": payload["status"],
        "exit_code": payload["exit_code"],
        "complete": payload["complete"],
        "not_run": not_run,
        "n_findings": len(payload["findings"]),
        "n_problems": len(payload["problems"]),
    }
    res.databases = payload["databases"]

    # Mirror the aggregate so this command's exit code is the aggregate's, and
    # so a collector that only reads per-module files still sees every finding.
    # The not-run findings are already in the entries (collect() puts them
    # there), so copying the entries' findings is the whole job.
    for entry in entries:
        for f in entry.get("findings") or []:
            res.findings.append(Finding.from_dict(f))

    logger.info("report: %s, %d finding(s), %d problem(s), %d module(s) not run",
                payload["status"], len(payload["findings"]),
                len(payload["problems"]), len(not_run))
    return res
