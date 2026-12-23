"""Status model and reason codes.

Every check in pgqc emits a :class:`Finding` carrying one of five statuses.
The status set is deliberately closed: a database ingestion pipeline has to be
able to branch on it without parsing prose.

Severity ordering (worst first) is used for sorting::

    FAIL > WARN > SKIPPED > NA > PASS

The verdict ignores NA when applicable checks exist. A failed execution
uses EXIT_ERROR separately from the five finding statuses.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from enum import Enum
from typing import Any, Dict, Iterable, List, Optional


class Status(str, Enum):
    """Closed set of check outcomes."""

    PASS = "PASS"
    WARN = "WARN"
    FAIL = "FAIL"
    SKIPPED = "SKIPPED"
    NA = "NA"

    def __str__(self) -> str:  # keeps f-strings and json.dumps readable
        return self.value


#: Worst first.  ``SEVERITY`` drives sorting and ``worst()``.
SEVERITY: Dict[Status, int] = {
    Status.FAIL: 0,
    Status.WARN: 1,
    Status.SKIPPED: 2,
    Status.NA: 3,
    Status.PASS: 4,
}

#: Process exit codes, as specified in the design.
EXIT_OK = 0        # at least one PASS and the remaining checks PASS or NA
EXIT_WARN = 1      # at least one WARN, no FAIL
EXIT_FAIL = 2      # at least one FAIL
EXIT_ERROR = 3     # the run itself broke (missing input, tool crash)
EXIT_SKIP = 4      # incomplete or no applicable checks, no FAIL or WARN


def worst(statuses: Iterable[Status]) -> Status:
    """Return the most severe status of ``statuses`` (PASS when empty)."""
    worst_seen = Status.PASS
    for s in statuses:
        if SEVERITY[s] < SEVERITY[worst_seen]:
            worst_seen = s
    return worst_seen


def verdict(statuses: Iterable[Status]) -> Status:
    """Summarise applicable checks while keeping an incomplete run visible."""
    seen = list(statuses)
    if not seen:
        return Status.SKIPPED
    applicable = [s for s in seen if s != Status.NA]
    return worst(applicable) if applicable else Status.NA


def exit_code(statuses: Iterable[Status]) -> int:
    """Map a set of statuses to the process exit code."""
    w = verdict(statuses)
    if w is Status.FAIL:
        return EXIT_FAIL
    if w is Status.WARN:
        return EXIT_WARN
    if w is Status.PASS:
        return EXIT_OK
    return EXIT_SKIP


@dataclass
class Finding:
    """One check result.

    ``reason_code`` is a stable identifier looked up in the i18n catalogues;
    ``message`` is an optional English fallback used when no catalogue entry
    exists.  ``observed`` and ``threshold`` are free-form so that a numeric
    check and a set-membership check can both be represented.

    ``detail`` is the caller's own sentence, kept apart from ``message`` on
    purpose: ``message`` is already rendered in one language, and a report that
    has to render the same finding in the other language needs the inputs
    (reason code, values, detail) rather than the finished text.
    """

    check_id: str
    status: Status
    reason_code: str = ""
    message: str = ""
    observed: Any = None
    threshold: Any = None
    action: str = ""
    evidence: Optional[str] = None
    scope: Dict[str, Any] = field(default_factory=dict)
    detail: str = ""

    def __post_init__(self) -> None:
        if isinstance(self.status, str):
            self.status = Status(self.status)
        if not self.check_id:
            raise ValueError("Finding.check_id must not be empty")

    def to_dict(self) -> Dict[str, Any]:
        d = asdict(self)
        d["status"] = self.status.value
        return d

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Finding":
        return cls(
            check_id=d["check_id"],
            status=Status(d["status"]),
            reason_code=d.get("reason_code", ""),
            message=d.get("message", ""),
            observed=d.get("observed"),
            threshold=d.get("threshold"),
            action=d.get("action", ""),
            evidence=d.get("evidence"),
            scope=dict(d.get("scope") or {}),
            detail=str(d.get("detail") or ""),
        )

    def __str__(self) -> str:
        return f"[{self.status}] {self.check_id} {self.reason_code}".rstrip()


@dataclass
class ModuleResult:
    """Everything one module produced: findings plus free-form metrics."""

    module: str
    findings: List[Finding] = field(default_factory=list)
    metrics: Dict[str, Any] = field(default_factory=dict)
    databases: List[Dict[str, Any]] = field(default_factory=list)
    params: Dict[str, Any] = field(default_factory=dict)

    def add(self, finding: Finding) -> "ModuleResult":
        """Append a finding and return *self*, so a result can be built inline."""
        self.findings.append(finding)
        return self

    @property
    def status(self) -> Status:
        return verdict(f.status for f in self.findings)

    def counts(self) -> Dict[str, int]:
        out = {s.value: 0 for s in Status}
        for f in self.findings:
            out[f.status.value] += 1
        return out

    def to_dict(self) -> Dict[str, Any]:
        return {
            "module": self.module,
            "status": self.status.value,
            "counts": self.counts(),
            "findings": [f.to_dict() for f in self.findings],
            "metrics": self.metrics,
            "databases": self.databases,
            "params": self.params,
        }

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "ModuleResult":
        r = cls(module=d["module"])
        r.findings = [Finding.from_dict(x) for x in d.get("findings", [])]
        r.metrics = dict(d.get("metrics") or {})
        r.databases = list(d.get("databases") or [])
        r.params = dict(d.get("params") or {})
        return r

    def write_json(self, path) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, ensure_ascii=False, indent=2, sort_keys=False)
            fh.write("\n")


def aggregate(results: Iterable[ModuleResult]) -> Dict[str, Any]:
    """Combine module results into the top-level summary payload."""
    rs = list(results)
    findings = [f for r in rs for f in r.findings]
    overall = verdict(f.status for f in findings)
    problems = sorted(
        (f for f in findings if f.status in (Status.FAIL, Status.WARN)),
        key=lambda f: (SEVERITY[f.status], f.check_id),
    )
    return {
        "status": overall.value,
        "exit_code": exit_code(f.status for f in findings),
        "counts": {s.value: sum(1 for f in findings if f.status is s) for s in Status},
        "modules": [
            {"module": r.module, "status": r.status.value, "counts": r.counts()}
            for r in rs
        ],
        "problems": [f.to_dict() for f in problems],
        "databases": [d for r in rs for d in r.databases],
    }
