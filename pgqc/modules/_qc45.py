"""Shared implementation of ``pgqc qc4`` (genome size) and ``pgqc qc5`` (short paths).

Both are one run of ``pgqc.scripts.qc45_genome_size_check`` with ``--checks
genome`` or ``--checks short``.  They are separate commands because they answer
separate questions and fail separately; the work behind them is the same GFA
pass, so it lives here once.

Two things the wrapper has to get right that the script cannot know:

* **Which GFA to scan.**  ``prepare`` writes ``graph.p.gfa`` -- the input itself
  when it already has P lines, or the ``vg convert -W`` result otherwise.  That
  is the file with P lines, which is what the script's P-line mode reads.  When
  there is no prepare output the original graph is used if it is GFA text.
* **Ploidy is per sample, the script's is global.**  The script takes one
  ``--ploidy`` and divides every sample's summed path length by it, so samples
  are grouped by their declared ploidy and the script is run once per group,
  with the other samples excluded through ``--skip-paths``.  A sample that
  declares no ploidy is reported and treated as 1 rather than silently so.

The script's report is a text table; :func:`parse_report` reads the counts and
the two lists out of it.  That text is the script's own contract, so nothing is
re-derived here -- a number in the report is a number the script computed.
"""

from __future__ import annotations

import os
import re
from typing import Any, Dict, List, Optional, Tuple

from ..metadata import Metadata
from ..status import Finding, ModuleResult, Status
from . import _script as S

#: ploidy -> the assembly type name the script knows, so it can pick the same
#: ploidy from `--assembly-type` as we pass explicitly.  Any value outside this
#: map still works: `--ploidy` overrides the script's own derivation.
_PLOIDY_TO_ASSEMBLY_TYPE = {
    1: "Haploid",
    2: "Diploid",
    3: "Autotriploid",
    4: "Autotetraploid",
}

_HEADER_RE = re.compile(r"^([A-Za-z][A-Za-z ]*?):\s+(.*)$")
_SUMMARY_RE = re.compile(r"\[check (\d)\] ([^:]+):\s+(\d+)")

#: ``format_bp`` writes sizes as "10 bp" / "1.2 kb" / "3.4 Mb".  The report
#: carries them inside padded columns, so the numbers are read back by unit.
_UNIT = {"bp": 1, "kb": 1_000, "Mb": 1_000_000, "Gb": 1_000_000_000}
_BP_RE = re.compile(r"([\d.]+)\s*(bp|kb|Mb|Gb)")


def bp_values(text: str) -> List[int]:
    """Every ``<number><unit>`` in ``text``, in order, as bp."""
    out: List[int] = []
    for num, unit in _BP_RE.findall(str(text or "")):
        try:
            out.append(int(float(num) * _UNIT[unit]))
        except ValueError:
            continue
    return out


def _f(check_id: str, status: Status, code: str, lang: str = "en",
       **fields: Any) -> Finding:
    return S.finding(check_id, status, code, lang, **fields)


def _plain(check_id: str, status: Status, message: str, observed: Any = None,
           threshold: Any = None, action: str = "") -> Finding:
    return S.plain(check_id, status, message, observed, threshold, action)


# ── the report the script writes ────────────────────────────────────────────

def parse_report(text: str) -> Dict[str, Any]:
    """Read counts, the short-path list and the abnormal-size list out of a report.

    Returns a dict with ``header`` (the key/value block), ``counts`` (the two
    summary numbers), ``short`` (rows of the check-1 table) and ``abnormal``
    (rows of the check-2 table, each with its ``flag``).  A table that says
    "none" yields an empty list.
    """
    lines = text.splitlines()
    out: Dict[str, Any] = {"header": {}, "counts": {}, "short": [],
                           "abnormal": []}

    for line in lines:
        if line.startswith("-- summary"):
            break
        m = _HEADER_RE.match(line.strip())
        if m:
            out["header"][m.group(1).strip()] = m.group(2).strip()

    for line in lines:
        m = _SUMMARY_RE.search(line)
        if m:
            key = m.group(2).strip().lower()
            out["counts"][key] = int(m.group(3))

    def _section(marker: str, head_first: str) -> List[Tuple[str, List[str]]]:
        """Rows of the table under ``marker``: ``(raw text, split fields)``."""
        start = None
        for i, line in enumerate(lines):
            if marker in line:
                start = i
                break
        if start is None:
            return []
        rows: List[Tuple[str, List[str]]] = []
        i = start + 1
        n = len(lines)
        # skip to the table header
        while i < n and not lines[i].strip().startswith(head_first):
            if lines[i].strip().lower() == "none":
                return []
            i += 1
        if i >= n:
            return []
        i += 1
        while i < n and lines[i].strip().startswith("-"):
            i += 1
        while i < n:
            text_line = lines[i].rstrip()
            stripped = text_line.strip()
            if not stripped or stripped.startswith("--"):
                break
            rows.append((text_line, stripped.split()))
            i += 1
        return rows

    for raw, fields in _section("abnormally short sequences", "path"):
        if len(fields) >= 4:
            out["short"].append({
                "path": fields[0],
                "sample": fields[1],
                "type": fields[2],
                "length": " ".join(fields[3:]),
                "raw": raw,
            })
    for raw, fields in _section("genome size abnormal", "sample"):
        if len(fields) >= 2:
            out["abnormal"].append({
                "sample": fields[0],
                "flag": fields[-1],
                "raw": raw,
            })
    return out


# ── inputs ──────────────────────────────────────────────────────────────────

def _gfa_source(md: Metadata, outdir_root: str) -> Tuple[Optional[str], str]:
    """``(path, line_type)`` of the GFA to hand the script, or ``(None, "")``.

    ``prepare``'s ``graph.p.gfa`` first: it is the P-line file for every graph
    with paths, already converted when the input had only W lines.
    """
    p = S.product_path(outdir_root, "graph.p.gfa")
    if p:
        return p, "P"

    from ..graphfmt import detect

    src = md.resolve(md.graph_file)
    if src and os.path.exists(src):
        info = detect(src)
        if info.format in ("gfa1.0", "gfa1.1", "rgfa"):
            if info.p_lines:
                return src, "P"
            if info.w_lines:
                return src, "W"
    return None, ""


def _genome_size_db(cfg: Dict[str, Any], kind: str) -> Tuple[str, str]:
    """``(path, problem)`` for the genome-size table; ``("" , problem)`` if unusable.

    ``kind`` is ``"genome"`` (QC4) or ``"short"`` (QC5); only QC4 needs the
    table, so QC5 never reads it.
    """
    if kind != "genome":
        return "", ""

    block = cfg.get("qc4", {}).get("genome_size_db") or {}
    backend = str(block.get("backend") or "tsv").lower()
    if backend != "tsv":
        return "", (f"qc4.genome_size_db.backend is '{backend}', but only the "
                    f"'tsv' backend is implemented")
    path = str(block.get("tsv") or "") or str(
        cfg.get("databases", {}).get("genome_size") or "")
    if not path:
        return "", ("no genome-size table is configured "
                    "(set qc4.genome_size_db.tsv or databases.genome_size)")
    if not os.path.exists(path):
        return "", f"the genome-size table does not exist: {path}"
    return path, ""


# ── the run ─────────────────────────────────────────────────────────────────

def run_qc45(args, cfg: Dict[str, Any], logger, ckpt, kind: str) -> ModuleResult:
    """Implement QC4 (``kind='genome'``) or QC5 (``kind='short'``)."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="qc4" if kind == "genome" else "qc5")
    md = load_metadata(args.metadata)
    outdir = os.path.join(args.outdir, res.module)
    logdir = os.path.join(args.outdir, "logs")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)

    if kind == "genome":
        res.params = {"qc4": {k: v for k, v in cfg.get("qc4", {}).items()
                              if k != "provenance"}}
    else:
        res.params = {"qc5": {k: v for k, v in cfg.get("qc5", {}).items()
                              if k != "provenance"}}

    check_id = "QC4" if kind == "genome" else "QC5"

    if kind == "short" and cfg.get("qc5", {}).get("min_depth") is not None:
        res.add(_plain(
            f"{check_id}.PARAMS", Status.NA,
            "qc5.min_depth has no implementation: the path-length script has no "
            "per-node depth filter, so this setting is not used",
            observed=cfg["qc5"]["min_depth"],
            action="Drop qc5.min_depth"))

    gfa, line_type = _gfa_source(md, args.outdir)
    if gfa is None:
        res.add(_plain(
            f"{check_id}.INPUT", Status.SKIPPED,
            "no GFA text with path lines is available, so path lengths cannot "
            "be checked",
            action="Provide the graph as GFA text, or run 'pgqc prepare' with "
                   "vg so graph.p.gfa is produced"))
        res.metrics["outdir"] = outdir
        return res

    db_path, problem = _genome_size_db(cfg, kind)
    if problem:
        res.add(_plain(
            f"{check_id}.DB", Status.SKIPPED, problem,
            action="Configure qc4.genome_size_db.tsv (NCBI species_genome_size)"))
        res.metrics["outdir"] = outdir
        return res

    if kind == "genome" and md.taxid is None:
        res.add(_plain(
            f"{check_id}.DB", Status.SKIPPED,
            "no species taxid is declared, so no genome-size range can be looked up",
            action="Set species.taxid in the metadata"))
        res.metrics["outdir"] = outdir
        return res

    # ── ploidy per sample; group so one script call sees one ploidy ───────
    groups, undeclared = _ploidy_groups(md)
    if kind == "genome":
        for sample, assumed in undeclared:
            res.add(_f(
                f"{check_id}.PLOIDY", Status.WARN, "W_PLOIDY_ASSUMED", lang,
                sample=sample, observed=assumed, threshold=assumed,
                detail=f"sample {sample} declares no ploidy; the genome-size "
                       f"check assumed {assumed}"))

    if not groups:
        res.add(_plain(
            f"{check_id}.INPUT", Status.SKIPPED,
            "no sample is declared in the metadata"))
        res.metrics["outdir"] = outdir
        return res

    findings: List[Finding] = []
    reports: Dict[str, Any] = {}
    every_sample = [s.name for s in md.samples]
    # The reference is not a sample being quality-checked, so its paths must not
    # contribute to QC4's genome size or to QC5's short-path list.  The script
    # reads a P-line sample as "sample" and a W-line sample as "sample#hap", so
    # the spelling that matters is the one matching the line type.
    reference = md.reference_name or ""
    skip_reference = [reference if line_type == "P" else f"{reference}#0"] \
        if reference else []

    for ploidy in sorted(groups):
        members = groups[ploidy]
        skip = [n for n in every_sample if n not in set(members)] + skip_reference
        report_path = os.path.join(outdir, f"report_ploidy{ploidy}.txt")
        text, err, taxid_missing = _run_once(
            md, cfg, kind, gfa, line_type, db_path, ploidy,
            members, skip, report_path, logdir, args, res)
        if err is not None:
            findings.append(err)
            continue
        parsed = parse_report(text)
        reports[ploidy] = parsed
        findings.extend(_report_findings(parsed, cfg, kind, ploidy, lang,
                                         check_id, report_path, taxid_missing))

    res.findings.extend(findings)
    res.metrics["outdir"] = outdir
    res.metrics["line_type"] = line_type
    res.metrics["gfa"] = gfa
    res.metrics["ploidy_groups"] = {str(k): v for k, v in groups.items()}
    res.metrics["reports"] = {str(k): v for k, v in reports.items()}
    res.metrics["provenance"] = cfg.get("qc4" if kind == "genome" else "qc5",
                                        {}).get("provenance", {})
    return res


def _ploidy_groups(md: Metadata) -> Tuple[Dict[int, List[str]],
                                           List[Tuple[str, int]]]:
    """``{ploidy: [sample names]}`` and the samples whose ploidy was assumed."""
    groups: Dict[int, List[str]] = {}
    assumed: List[Tuple[str, int]] = []
    for s in md.samples:
        if s.ploidy is None:
            assumed.append((s.name, 1))
            ploidy = 1
        else:
            ploidy = int(s.ploidy)
        groups.setdefault(ploidy, []).append(s.name)
    return groups, assumed


def _assembly_type_for(ploidy: int) -> str:
    return _PLOIDY_TO_ASSEMBLY_TYPE.get(ploidy, "Other Polyploid")


def _run_once(md: Metadata, cfg: Dict[str, Any], kind: str, gfa: str,
              line_type: str, db_path: str, ploidy: int,
              members: List[str], skip: List[str], report_path: str,
              logdir: str, args, res: ModuleResult
              ) -> Tuple[str, Optional[Finding], bool]:
    """One invocation of the script for one ploidy group.

    Returns ``(report text, None, taxid_missing)`` on success, or
    ``("", finding, False)`` when the script could not produce a report.
    ``taxid_missing`` is true when the script reported that the taxid has no
    record in the genome-size table (it then switches the check off and the
    report reads "no sample was checked").
    """
    check_id = "QC4" if kind == "genome" else "QC5"
    lang = cfg.get("report", {}).get("lang", "en")
    script_args = ["--gfa", gfa, "--genome-db", db_path or os.devnull,
                   "--line-type", line_type,
                   "--assembly-type", _assembly_type_for(ploidy),
                   "--ploidy", str(ploidy), "--checks", kind,
                   "--taxid", str(md.taxid), "--output", report_path]
    if kind == "short":
        script_args += ["--short-threshold",
                        str(int(cfg.get("qc5", {}).get("short_threshold_bp", 200)))]
    if skip:
        script_args += ["--skip-paths"] + list(skip)

    try:
        run = S.run_script("qc45_genome_size_check", script_args, logdir,
                           f"qc45_{kind}_ploidy{ploidy}", inputs=[gfa],
                           outputs=[report_path], check=False)
    except Exception as exc:                        # noqa: BLE001
        return "", _f(check_id, Status.FAIL, "E_TOOL_FAILED", lang,
                      observed="qc45_genome_size_check", detail=str(exc)), False

    if run.returncode != 0 or not os.path.exists(report_path):
        tail = run.stderr.strip().splitlines()[-3:]
        return "", _f(check_id, Status.FAIL, "E_TOOL_FAILED", lang,
                      observed="qc45_genome_size_check",
                      detail=f"exit {run.returncode}: {' | '.join(tail)}"), False

    with open(report_path, "r", encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    taxid_missing = "not found in the database" in (run.stdout or "")
    return text, None, taxid_missing


def _fmt_bp(value: Any) -> str:
    """Turn a header value such as ``120 bp ~ 300 bp`` into something readable."""
    return str(value or "").strip()


def _range_text(value: Any) -> str:
    """``"120 bp ~ 300 bp  (from 10 genome(s), reported)"`` -> ``"120 bp ~ 300 bp"``.

    The provenance suffix belongs to the header line, not to the range, and
    repeating it inside every finding would bury the number.
    """
    text = _fmt_bp(value)
    if "  (" in text:
        text = text.split("  (", 1)[0].strip()
    return text


def _threshold_text(value: Any) -> str:
    """``"< 100 bp"`` -> ``"100 bp"``: the value, not the comparison."""
    return _fmt_bp(value).lstrip("<").strip()


def _report_findings(parsed: Dict[str, Any], cfg: Dict[str, Any], kind: str,
                     ploidy: int, lang: str, check_id: str,
                     report_path: str, taxid_missing: bool = False
                     ) -> List[Finding]:
    """Map one report onto findings."""
    out: List[Finding] = []
    header = parsed.get("header", {})
    counts = parsed.get("counts", {})

    if kind == "short":
        n_short = counts.get("abnormally short paths", 0)
        threshold_text = _threshold_text(header.get("Short threshold", ""))
        thr_vals = bp_values(threshold_text)
        threshold = thr_vals[0] if thr_vals else threshold_text
        if n_short:
            for row in parsed.get("short", []):
                vals = bp_values(row.get("raw", "") or row.get("length", ""))
                observed = vals[0] if vals else row.get("length", "")
                out.append(_f(
                    f"{check_id}.SHORT", Status.FAIL, "E_SHORT_SEQUENCE", lang,
                    sample=row.get("sample", ""), observed=observed,
                    threshold=threshold,
                    detail=f"ploidy {ploidy}: path {row.get('path','')} is "
                           f"{row.get('length','')} long, under the "
                           f"{threshold_text} threshold"))
        else:
            out.append(_plain(
                f"{check_id}.SHORT", Status.PASS,
                f"ploidy {ploidy}: no path is shorter than {threshold_text}",
                observed=0, threshold=threshold))
        return out

    # ── genome size ────────────────────────────────────────────────────────
    n_abnormal = counts.get("genome size abnormal", 0)
    n_normal = counts.get("genome size normal", 0)
    allowed = _range_text(header.get("Allowed range", ""))

    if taxid_missing:
        # the script switched the genome-size check off because the taxid has
        # no record; the report then carries no counts
        return [_f(
            f"{check_id}.GENOME", Status.NA, "NA_GENOME_SIZE_DB", lang,
            observed=header.get("Taxid", ""))]

    if "Reference data" in header and "not found" in header["Reference data"]:
        return [_f(
            f"{check_id}.GENOME", Status.NA, "NA_GENOME_SIZE_DB", lang,
            observed=header.get("Taxid", ""))]

    if n_abnormal:
        for row in parsed.get("abnormal", []):
            flag = row.get("flag", "")
            # the row is: sample, paths, total, normalised, expected, range, flag
            vals = bp_values(row.get("raw", ""))
            observed = vals[1] if len(vals) > 1 else flag
            out.append(_f(
                f"{check_id}.GENOME", Status.FAIL, "E_GENOME_SIZE", lang,
                sample=row.get("sample", ""), observed=observed,
                threshold=allowed,
                detail=f"ploidy {ploidy}: sample {row.get('sample','')} genome "
                       f"size is {flag} (normalised length {observed}; accepted "
                       f"range {allowed})"))
    if n_normal:
        out.append(_plain(
            f"{check_id}.GENOME", Status.PASS,
            f"ploidy {ploidy}: {n_normal} sample(s) are within {allowed}",
            observed=n_normal, threshold=allowed))
    if not n_abnormal and not n_normal:
        out.append(_plain(
            f"{check_id}.GENOME", Status.NA,
            f"ploidy {ploidy}: no sample was checked for genome size"))
    return out
