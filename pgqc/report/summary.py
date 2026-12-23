"""Reading what earlier commands wrote, and turning it into one run summary.

``pgqc report`` does no QC of its own: every module has already written
``<outdir>/<module>/summary.json`` (a :class:`~pgqc.status.ModuleResult`),
``<outdir>/logs/<module>.run.json`` (a :class:`~pgqc.logging.RunRecord`) and
``<outdir>/logs/*.log``.  This module collects those and produces the two things
a submitter and a database need:

``<outdir>/summary.json``
    One machine-readable payload: the overall status and exit code, per-module
    status and counts, every problem (FAIL/WARN, worst first), every finding,
    the databases that were used and the run records.

``<outdir>/report.html``
    The same content for a human, self-contained and bilingual.

Two rules shape the design:

*A module that never ran is listed, not omitted.*  ``pgqc run --until qc2``
    leaves ``qc3`` with no output directory; dropping it would make a partial run
    look complete.  An expected module with no result contributes one SKIPPED
    finding, so the overall status cannot be PASS while something did not run
    and the exit code says so (4) instead of 0.

*Nothing is recomputed, and nothing unreadable is dropped.*  The report reads
    the files the modules wrote.  A ``summary.json`` that cannot be parsed
    becomes a FAIL finding naming the file, because a silently missing module is
    how a clean overall status gets invented.
"""

from __future__ import annotations

import glob
import json
import os
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .. import __version__
from ..status import Finding, ModuleResult, Status, exit_code, verdict

#: Modules ``pgqc run`` executes, in order.  One of these with no result makes
#: the run incomplete.  Mirrors ``cli.PIPELINE`` (minus ``report`` itself);
#: the CLI imports this list rather than keeping a second copy.
PIPELINE = ["prepare", "stats", "qc4", "qc5", "qc1", "qc2", "qc3"]

#: ``validate`` is a pre-flight that ``pgqc run`` does not execute.  Its result
#: is included when present -- a failed pre-flight is a real finding -- but its
#: absence does not make a run incomplete, so it is never flagged as not run.
OPTIONAL = ["validate"]

#: Status shown for a module with no output: the closest member of the closed
#: status set, and the one the exit-code mapping already treats as "did not run".
NOT_RUN = Status.SKIPPED


class UnreadableResult(Exception):
    """A module wrote a ``summary.json`` that cannot be turned back into a result."""


def read_result(path: str) -> ModuleResult:
    """One module's ``summary.json`` as a :class:`ModuleResult`.

    Raises :class:`UnreadableResult` rather than returning an empty result: an
    empty result has no findings, which reads as "nothing wrong", and that is
    exactly the wrong conclusion when the file is corrupt.
    """
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        if not isinstance(data, dict) or not isinstance(data.get("findings"), list) or not data["findings"]:
            raise ValueError("missing or empty findings")
        if any(not isinstance(f, dict) or not isinstance(f.get("check_id"), str)
               for f in data["findings"]):
            raise ValueError("invalid finding or check ID")
        if (not isinstance(data.get("databases", []), list)
                or any(not isinstance(db, dict) for db in data.get("databases", []))):
            raise ValueError("invalid database list")
        return ModuleResult.from_dict(data)
    except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError) as exc:
        raise UnreadableResult(f"{path}: {exc}") from exc


def read_record(path: str) -> Optional[Dict[str, Any]]:
    """One ``<module>.run.json``; ``None`` when it is absent or unreadable."""
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, json.JSONDecodeError):
        return None
    return data if isinstance(data, dict) else None


def _not_run_finding(module: str, excluded: bool = False) -> Dict[str, Any]:
    return Finding(
        check_id=f"REPORT.NOT_RUN.{module.upper()}",
        status=NOT_RUN,
        message=(f"{module} was not included in this run" if excluded
                 else f"{module}: no result in this output directory"),
        action=f"Run 'pgqc {module}' (or 'pgqc run') to include it").to_dict()


def _unreadable_finding(module: str, problem: str) -> Dict[str, Any]:
    return Finding(
        check_id=f"{module.upper()}.RESULT",
        status=Status.FAIL,
        message=f"the result file could not be read: {problem}",
        action="re-run the module, or delete the file to drop it from the "
               "report").to_dict()


def collect(outdir: str, modules: Optional[Sequence[str]] = None,
            optional: Optional[Sequence[str]] = None,
            included: Optional[Sequence[str]] = None,
            excluded_modules: Sequence[str] = ()
            ) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """``(module entries, run records)`` for every module of the pipeline.

    Each entry is a serialised :class:`ModuleResult` plus:

    ``ran``
        whether ``<outdir>/<module>/summary.json`` exists;
    ``expected``
        whether the module is one ``pgqc run`` executes (and whose absence is
        therefore an incomplete run);
    ``problem``
        what was wrong with the result file, when it could not be read.

    Order is ``validate`` first, then pipeline order, so the report reads the
    way the run happened.
    """
    expected = list(modules if modules is not None else PIPELINE)
    extra = [m for m in (optional if optional is not None else OPTIONAL)
             if m not in expected]
    names = extra + expected

    entries: List[Dict[str, Any]] = []
    records: List[Dict[str, Any]] = []
    for name in names:
        path = os.path.join(outdir, name, "summary.json")
        # Previous results may exist after --skip, --until or --stop-on-fail.
        # Keep them on disk and constrain both the HTML and JSON to this invocation.
        excluded = (name in excluded_modules or
                    (included is not None and name in expected and name not in included))
        ran = not excluded and os.path.exists(path)
        problem = ""
        entry = ModuleResult(module=name).to_dict()
        if ran:
            try:
                entry = read_result(path).to_dict()
                if entry["module"] != name:
                    raise UnreadableResult(f"{path}: expected module {name}")
            except UnreadableResult as exc:
                problem = str(exc)
                entry["findings"] = [_unreadable_finding(name, problem)]
                entry["status"] = Status.FAIL.value
                entry["counts"] = {s.value: 0 for s in Status}
                entry["counts"][Status.FAIL.value] = 1
        elif name in expected:
            entry["findings"] = [_not_run_finding(name, excluded)]
            entry["status"] = NOT_RUN.value
            entry["counts"] = {s.value: 0 for s in Status}
            entry["counts"][NOT_RUN.value] = 1
        entry["ran"] = ran
        entry["expected"] = name in expected
        entry["problem"] = problem
        entries.append(entry)

        rec = None if excluded else read_record(os.path.join(outdir, "logs", f"{name}.run.json"))
        if rec is not None:
            rec = dict(rec)
            rec["module"] = name
            records.append(rec)
    return entries, records


def excluded_outputs(outdir: str, skip: Optional[Sequence[str]] = None) -> Dict[str, List[int]]:
    """Keep excluded summaries out of re-rendered reports until regenerated.

    A user can run an individual module after a partial pipeline. A newer
    module summary should then become visible without rerunning the pipeline.
    """
    previous = {}
    if skip is None:
        payload = read_record(os.path.join(outdir, "summary.json")) or {}
        previous = payload.get("excluded_outputs", {})
        if not isinstance(previous, dict):
            return {}
    marked = {}
    for name in PIPELINE + OPTIONAL:
        if name not in (previous if skip is None else skip):
            continue
        try:
            stat = os.stat(os.path.join(outdir, name, "summary.json"))
        except OSError:
            continue
        stamp = [stat.st_size, stat.st_mtime_ns]
        if skip is not None or previous.get(name) == stamp:
            marked[name] = stamp
    return marked


def build_summary(entries: List[Dict[str, Any]], records: List[Dict[str, Any]],
                  context: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """The payload written to ``<outdir>/summary.json``.

    ``context`` carries what only the caller knows: the species, the graph file,
    the output directory, the language.  It is copied verbatim under ``run`` so
    a reader of the JSON can tell which dataset the verdicts belong to.
    """
    results = [ModuleResult.from_dict(e) for e in entries]
    findings = [f for r in results for f in r.findings]
    overall = verdict(f.status for f in findings)
    problems = sorted(
        (f for f in findings if f.status in (Status.FAIL, Status.WARN)),
        key=lambda f: (0 if f.status is Status.FAIL else 1, f.check_id))
    not_run = [e["module"] for e in entries
               if e.get("expected") and not e.get("ran")]

    databases: List[Dict[str, Any]] = []
    seen = set()
    for e in entries:
        for db in e.get("databases") or []:
            # the same database is recorded by several modules; keep one row
            key = (db.get("key"), db.get("path"))
            if key in seen:
                continue
            seen.add(key)
            databases.append(db)
    return {
        "pgqc_version": __version__,
        "run": dict(context or {}),
        "status": overall.value,
        "exit_code": exit_code(f.status for f in findings),
        "complete": not not_run,
        "not_run": not_run,
        "counts": {s.value: sum(1 for f in findings if f.status is s)
                   for s in Status},
        "modules": [
            {"module": e["module"], "status": e["status"], "ran": e["ran"],
             "expected": e.get("expected", True), "counts": e["counts"],
             "problem": e.get("problem", "")}
            for e in entries
        ],
        "problems": [f.to_dict() for f in problems],
        "findings": [f.to_dict() for f in findings],
        "databases": databases,
        "run_records": records,
    }


def log_files(outdir: str) -> List[str]:
    """Every ``logs/*.log`` written by this output directory, sorted."""
    return sorted(glob.glob(os.path.join(outdir, "logs", "*.log")))


def write_summary(payload: Dict[str, Any], path: str) -> str:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)
        fh.write("\n")
    return path
