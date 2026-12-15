"""pgqc modules.

Stage 1 wires none of them: the registry exists so ``pgqc.cli`` has a single
dispatch point and each module can be added in stage 4 without touching the
CLI.  A module receives ``(args, cfg, logger, ckpt)`` and returns a
:class:`~pgqc.status.ModuleResult`.
"""

from __future__ import annotations

from typing import Callable, Dict

from ..status import ModuleResult

#: module name -> implementation
registry: Dict[str, Callable[..., ModuleResult]] = {}

__all__ = ["registry", "ModuleResult"]
