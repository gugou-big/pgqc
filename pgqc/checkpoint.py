"""Checkpointing: skip work that is already done and still valid.

Chosen mechanism (design §6): a JSON state file per output directory, written
by pgqc itself.  Not Snakemake — the module graph is linear and parallelism
lives inside modules, so a workflow engine would add a dependency and a layer of
HPC friction for no gain.

A module is reused only when *all* of these hold:

* its recorded status is ``done``;
* its ``params_hash`` matches the current parameters;
* its recorded outputs still exist on disk and tracked files are unchanged.

The ``params_hash`` is what makes reuse safe: change ``qc2.min_rank`` and QC2 is
re-run rather than silently reporting a result produced under other settings.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional

from . import OUTPUT_FORMAT_VERSION, __version__

STATE_FILE = ".pgqc_state.json"


def _stable_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, ensure_ascii=False, default=str)


def params_hash(params: Dict[str, Any]) -> str:
    """Hash of the parameters that affect a module's output."""
    return hashlib.sha256(_stable_json(params).encode("utf-8")).hexdigest()[:16]


def file_digest(path: str, chunk: int = 1 << 20) -> str:
    """sha256 of a file's contents (used for outputs worth verifying)."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


@dataclass
class ModuleState:
    status: str = "pending"            # pending | running | done | failed
    params_hash: str = ""
    outputs: List[str] = field(default_factory=list)
    output_stamps: Dict[str, List[int]] = field(default_factory=dict)
    started: str = ""
    finished: str = ""
    error: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


class Checkpoint:
    """Read/write the state file of one output directory."""

    def __init__(self, outdir: str):
        self.outdir = outdir
        self.path = os.path.join(outdir, STATE_FILE)
        self.pgqc_version = __version__
        self.output_format_version = OUTPUT_FORMAT_VERSION
        self.modules: Dict[str, ModuleState] = {}
        self._load()

    # ── persistence ──────────────────────────────────────────────────────
    def _load(self) -> None:
        if not os.path.exists(self.path):
            return
        try:
            with open(self.path, "r", encoding="utf-8") as fh:
                data = json.load(fh)
        except (OSError, json.JSONDecodeError):
            # A corrupt state file must not block a run; it just means nothing
            # can be reused.
            return
        if data.get("output_format_version") != OUTPUT_FORMAT_VERSION:
            return
        for name, d in (data.get("modules") or {}).items():
            self.modules[name] = ModuleState(**{
                k: d.get(k) for k in ModuleState().to_dict()
                if k in d
            })

    def save(self) -> None:
        os.makedirs(self.outdir, exist_ok=True)
        payload = {
            "pgqc_version": self.pgqc_version,
            "output_format_version": self.output_format_version,
            "updated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "modules": {k: v.to_dict() for k, v in sorted(self.modules.items())},
        }
        tmp = self.path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, ensure_ascii=False, indent=2)
            fh.write("\n")
        os.replace(tmp, self.path)

    # ── queries ──────────────────────────────────────────────────────────
    def _stamp(self, name: str) -> List[int]:
        try:
            stat = os.stat(os.path.join(self.outdir, name))
        except OSError:
            return []
        return [stat.st_size, stat.st_mtime_ns]

    def is_done(self, module: str, params: Optional[Dict[str, Any]] = None) -> bool:
        """True when ``module`` can be skipped.

        With ``params`` given, the recorded hash must match.  Missing outputs
        invalidate the record even when the hash matches.
        """
        st = self.modules.get(module)
        if st is None or st.status != "done":
            return False
        if params is not None and st.params_hash != params_hash(params):
            return False
        return all((stamp := self._stamp(p)) and st.output_stamps.get(p, stamp) == stamp
                   for p in st.outputs)

    def why_not_reused(self, module: str, params: Optional[Dict[str, Any]] = None) -> str:
        """Human-readable reason a module is not being reused."""
        st = self.modules.get(module)
        if st is None:
            return "no previous run recorded"
        if st.status != "done":
            return f"previous run status was {st.status!r}"
        if params is not None and st.params_hash != params_hash(params):
            return "parameters changed since the previous run"
        missing = [p for p in st.outputs
                   if not os.path.exists(os.path.join(self.outdir, p))]
        if missing:
            return f"outputs missing: {missing[:3]}"
        if any(self._stamp(p) != value for p, value in st.output_stamps.items()):
            return "output size or modification time changed"
        return "reusable"

    # ── mutations ────────────────────────────────────────────────────────
    def start(self, module: str, params: Dict[str, Any]) -> None:
        st = self.modules.setdefault(module, ModuleState())
        st.status = "running"
        st.params_hash = params_hash(params)
        st.started = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        st.finished = ""
        st.error = ""
        self.save()

    def finish(self, module: str, outputs: Optional[List[str]] = None) -> None:
        st = self.modules.setdefault(module, ModuleState())
        st.status = "done"
        st.outputs = list(outputs or [])
        st.output_stamps = ({p: self._stamp(p) for p in st.outputs}
                            if module in ("qc1", "qc2") else {})
        st.finished = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        st.error = ""
        self.save()

    def fail(self, module: str, error: str) -> None:
        st = self.modules.setdefault(module, ModuleState())
        st.status = "failed"
        st.error = error
        st.finished = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        self.save()

    def invalidate(self, module: str) -> None:
        self.modules.pop(module, None)
        self.save()

    def invalidate_from(self, modules: List[str]) -> None:
        """Drop ``modules`` and everything downstream of the first one.

        ``modules`` must be in pipeline order; a change to an early module
        invalidates every later result that was computed from its output.
        """
        if not modules:
            return
        order = list(self.modules)
        try:
            first = order.index(modules[0])
        except ValueError:
            return
        for name in order[first:]:
            self.modules.pop(name, None)
        self.save()
