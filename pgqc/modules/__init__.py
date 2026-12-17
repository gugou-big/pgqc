"""pgqc modules.

Each module receives ``(args, cfg, logger, ckpt)`` and returns a
:class:`~pgqc.status.ModuleResult`.  ``pgqc.cli`` dispatches through
:data:`registry`, so a module is added by importing it here -- the CLI does not
change.

Every command is wired: the QC modules ``qc1``-``qc5`` plus ``validate``,
``prepare``, ``stats`` and ``report``.  A command with no entry in
:data:`registry` resolves to ``None`` and reports SKIPPED with exit code 4,
which is deliberate: an empty result would exit 0 and read as a clean pass.
"""

from __future__ import annotations

from typing import Callable, Dict

from ..status import ModuleResult
from . import prepare as _prepare
from . import qc1 as _qc1
from . import qc2 as _qc2
from . import qc3 as _qc3
from . import qc4 as _qc4
from . import qc5 as _qc5
from . import report as _report
from . import stats as _stats
from . import validate as _validate

#: module name -> implementation
registry: Dict[str, Callable[..., ModuleResult]] = {
    "validate": _validate.run,
    "prepare": _prepare.run,
    "stats": _stats.run,
    "qc1": _qc1.run,
    "qc2": _qc2.run,
    "qc3": _qc3.run,
    "qc4": _qc4.run,
    "qc5": _qc5.run,
    "report": _report.run,
}

__all__ = ["registry", "ModuleResult"]
