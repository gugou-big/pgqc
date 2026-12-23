"""Per-command logging: a log file plus a machine-readable run record.

Every command writes ``<outdir>/logs/<module>.log`` (human) and
``<outdir>/logs/<module>.run.json`` (command line, tool versions, parameters,
start/end time, peak memory), because a result whose provenance is not recorded
cannot be reproduced or defended later.
"""

from __future__ import annotations

import json
import logging
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional

LOG_FORMAT = "%(asctime)s %(levelname)-7s %(name)s: %(message)s"
_DATEFMT = "%Y-%m-%d %H:%M:%S"


def _now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%S%z")


def peak_rss_mb() -> Optional[float]:
    """Peak resident set size of this process in MiB.

    ``resource`` is Unix-only; on Windows the value is unavailable and reported
    as ``None`` rather than a fabricated zero.
    """
    try:
        import resource
    except ImportError:
        return None
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Linux reports KiB, macOS reports bytes.
    if sys.platform == "darwin":
        return ru / (1024 * 1024)
    return ru / 1024.0


def tool_version(cmd: List[str]) -> Optional[str]:
    """First line of ``cmd``'s output, or ``None`` when the tool is absent.

    Only the first line is kept: tools differ in how much banner they print,
    and the version is the only part worth recording.
    """
    exe = cmd[0]
    if shutil.which(exe) is None:
        return None
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return None
    out = (r.stdout or r.stderr or "").strip()
    if cmd[-1:] == ["--help"]:
        # GX prints its build revision below the subcommands. Its --version
        # response in v0.5.5 is an argument error.
        m = re.search(r"(?:^|;\s*)git:\s*([^;\s]+)", out, re.MULTILINE)
        return m.group(1) if m else None
    return out.splitlines()[0].strip() if out else None


@dataclass
class RunRecord:
    """What one command run did, in a form a script can read back."""

    module: str
    command: str
    argv: List[str] = field(default_factory=list)
    params: Dict[str, Any] = field(default_factory=dict)
    tool_versions: Dict[str, Optional[str]] = field(default_factory=dict)
    started: str = ""
    finished: str = ""
    elapsed_s: float = 0.0
    peak_rss_mb: Optional[float] = None
    #: High-water mark of the largest child process (vg, gx, kmc, ...) this
    #: command reaped.  ``peak_rss_mb`` measures pgqc itself, which is small;
    #: the memory that decides whether a run fits on a machine is the tools'.
    child_peak_rss_mb: Optional[float] = None
    exit_code: Optional[int] = None
    pgqc_version: str = ""
    python: str = ""
    platform: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


class RunLogger:
    """File + stderr logging for one command, plus its :class:`RunRecord`."""

    def __init__(self, outdir: str, module: str, level: str = "INFO",
                 argv: Optional[List[str]] = None):
        self.outdir = outdir
        self.module = module
        self.logdir = os.path.join(outdir, "logs")
        os.makedirs(self.logdir, exist_ok=True)
        self.log_path = os.path.join(self.logdir, f"{module}.log")
        self.record_path = os.path.join(self.logdir, f"{module}.run.json")

        from . import __version__
        self.record = RunRecord(
            module=module,
            command=" ".join(argv if argv is not None else sys.argv),
            argv=list(argv if argv is not None else sys.argv),
            started=_now(),
            pgqc_version=__version__,
            python=platform.python_version(),
            platform=platform.platform(),
        )
        self._t0 = time.time()

        self.logger = logging.getLogger(f"pgqc.{module}")
        self.logger.setLevel(getattr(logging, level.upper(), logging.INFO))
        self.logger.handlers.clear()
        self.logger.propagate = False

        fh = logging.FileHandler(self.log_path, mode="a", encoding="utf-8")
        fh.setFormatter(logging.Formatter(LOG_FORMAT, _DATEFMT))
        self.logger.addHandler(fh)

        sh = logging.StreamHandler(sys.stderr)
        sh.setFormatter(logging.Formatter(LOG_FORMAT, _DATEFMT))
        self.logger.addHandler(sh)

    # ── convenience ──────────────────────────────────────────────────────
    def info(self, msg: str, *args: Any) -> None:
        self.logger.info(msg, *args)

    def warning(self, msg: str, *args: Any) -> None:
        self.logger.warning(msg, *args)

    def error(self, msg: str, *args: Any) -> None:
        self.logger.error(msg, *args)

    def debug(self, msg: str, *args: Any) -> None:
        self.logger.debug(msg, *args)

    def record_params(self, params: Dict[str, Any]) -> None:
        self.record.params = dict(params)

    def record_tools(self, tools: Dict[str, List[str]]) -> None:
        """``tools`` maps a label to the command that prints its version."""
        self.record.tool_versions = {k: tool_version(v) for k, v in tools.items()}

    def close(self, exit_code: Optional[int] = None) -> RunRecord:
        self.record.finished = _now()
        self.record.elapsed_s = round(time.time() - self._t0, 3)
        self.record.peak_rss_mb = peak_rss_mb()
        from . import runner as runner_mod
        self.record.child_peak_rss_mb = runner_mod.peak_rss_of_children()
        self.record.exit_code = exit_code
        with open(self.record_path, "w", encoding="utf-8") as fh:
            json.dump(self.record.to_dict(), fh, ensure_ascii=False, indent=2)
            fh.write("\n")
        for h in list(self.logger.handlers):
            h.flush()
            h.close()
            self.logger.removeHandler(h)
        return self.record
