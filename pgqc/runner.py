"""Subprocess wrapper: runs external tools and records what happened.

Two things the research code did not have and that cost real time:

* a tool that fails leaves a partial output file behind, and the next run's
  "output exists, skip" check then reuses it — the 261214 linear run scored
  1.23 Mb consensuses this way.  :func:`run` therefore removes the declared
  outputs on failure;
* stdout/stderr of a long step is interleaved with the pipeline log and lost.
  Here it goes to ``<outdir>/logs/<label>.cmd.log`` and the tail is surfaced on
  failure.
"""

from __future__ import annotations

import os
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence


class ToolError(RuntimeError):
    """A required external tool failed or is missing."""


@dataclass
class CmdResult:
    cmd: List[str]
    returncode: int
    stdout: str = ""
    stderr: str = ""
    elapsed_s: float = 0.0
    log_path: str = ""

    @property
    def ok(self) -> bool:
        return self.returncode == 0

    def tail(self, n: int = 25) -> str:
        text = (self.stderr or self.stdout).strip().splitlines()
        return "\n".join(text[-n:])


def which(cmd: str) -> Optional[str]:
    return shutil.which(cmd)


def require(cmd: str) -> str:
    path = which(cmd)
    if not path:
        raise ToolError(f"required tool not found on PATH: {cmd}")
    return path


def require_all(cmds: Sequence[str]) -> Dict[str, str]:
    """Return ``{cmd: path}``; raise with *all* missing tools at once."""
    found, missing = {}, []
    for c in cmds:
        p = which(c)
        if p:
            found[c] = p
        else:
            missing.append(c)
    if missing:
        raise ToolError("required tool(s) not found on PATH: " + ", ".join(missing))
    return found


def run(cmd: Sequence[str],
        logdir: Optional[str] = None,
        label: str = "cmd",
        cwd: Optional[str] = None,
        env: Optional[Dict[str, str]] = None,
        stdout_path: Optional[str] = None,
        inputs: Sequence[str] = (),
        outputs: Sequence[str] = (),
        check: bool = True,
        timeout: Optional[float] = None) -> CmdResult:
    """Run ``cmd``, streaming its output to a log file.

    ``inputs`` are checked before the run (a missing input is a clear error
    rather than a tool-specific message).  ``outputs`` are deleted when the
    command fails, so a later "output exists, skip" check cannot mistake a
    truncated file for a finished one.
    """
    cmd = [str(c) for c in cmd]
    for p in inputs:
        if not os.path.exists(p):
            raise ToolError(f"{label}: input missing: {p}")

    log_path = ""
    log_fh = None
    if logdir:
        os.makedirs(logdir, exist_ok=True)
        log_path = os.path.join(logdir, f"{label}.cmd.log")
        log_fh = open(log_path, "a", encoding="utf-8")

    t0 = time.time()
    try:
        if stdout_path:
            os.makedirs(os.path.dirname(os.path.abspath(stdout_path)), exist_ok=True)
            with open(stdout_path, "wb") as out:
                proc = subprocess.run(cmd, cwd=cwd, env=env, stdout=out,
                                      stderr=log_fh or subprocess.PIPE,
                                      text=not log_fh, timeout=timeout)
            stdout, stderr = "", ""
            if log_fh:
                log_fh.flush()
                with open(log_path, "r", encoding="utf-8", errors="replace") as fh:
                    stderr = fh.read()
            else:
                stderr = proc.stderr or ""
        else:
            proc = subprocess.run(cmd, cwd=cwd, env=env,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  text=True, timeout=timeout)
            stdout, stderr = proc.stdout or "", proc.stderr or ""
            if log_fh and (stdout or stderr):
                log_fh.write(stdout)
                log_fh.write(stderr)
    except FileNotFoundError as exc:
        if log_fh:
            log_fh.close()
        raise ToolError(f"{label}: command not found: {cmd[0]}") from exc
    except subprocess.TimeoutExpired as exc:
        if log_fh:
            log_fh.close()
        _remove(outputs)
        raise ToolError(f"{label}: timed out after {timeout}s") from exc
    finally:
        if log_fh and not log_fh.closed:
            log_fh.close()

    res = CmdResult(cmd=cmd, returncode=proc.returncode, stdout=stdout, stderr=stderr,
                    elapsed_s=round(time.time() - t0, 3), log_path=log_path)
    if check and not res.ok:
        _remove(outputs)
        raise ToolError(
            f"{label}: exit {res.returncode}\n"
            f"  cmd: {shlex.join(cmd)}\n"
            f"  log: {log_path or '(none)'}\n"
            f"  tail:\n{_indent(res.tail())}")
    return res


def _remove(paths: Sequence[str]) -> None:
    for p in paths:
        try:
            if os.path.isdir(p):
                shutil.rmtree(p, ignore_errors=True)
            elif os.path.exists(p):
                os.remove(p)
        except OSError:
            pass


def _indent(text: str, prefix: str = "    ") -> str:
    return "\n".join(prefix + line for line in text.splitlines())


def peak_rss_of(pid: int) -> Optional[float]:
    """Peak RSS in MiB of a finished child process, when the OS exposes it.

    Only available on Linux (``/proc``); returns ``None`` elsewhere instead of
    guessing.
    """
    try:
        with open(f"/proc/{pid}/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024.0
    except OSError:
        return None
    return None


def peak_rss_of_children() -> Optional[float]:
    """Peak RSS in MiB of the largest child process this one has reaped.

    ``getrusage(RUSAGE_CHILDREN).ru_maxrss`` is the high-water mark over *all*
    waited-for children, so it answers "how much memory did the most demanding
    tool need" without having to sample ``/proc`` while a command runs.  It is
    cumulative for the life of the process, not per command, so it is a
    session-level figure rather than a per-step one.

    Linux reports KiB, macOS bytes.  ``None`` where ``resource`` is unavailable
    (Windows), rather than a fabricated zero.
    """
    try:
        import resource
    except ImportError:
        return None
    try:
        ru = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    except (OSError, ValueError):
        return None
    if sys.platform == "darwin":
        return ru / (1024.0 * 1024.0)
    return ru / 1024.0
