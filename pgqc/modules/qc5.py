"""``pgqc qc5``: does any single path look like a fragment?

A path shorter than ``qc5.short_threshold_bp`` is reported.  Two reasons this is
worth its own check rather than being folded into the graph statistics: a
fragment is usually a broken assembly or a local deletion, and it makes every
per-path comparison downstream meaningless for that path.

The threshold has no calibration behind it -- it is user-defined, the report
prints the value actually used, and the config's provenance block says so.

This is the ``--checks short`` half of ``qc45_genome_size_check``; QC4 is the
other half.
"""

from __future__ import annotations

from typing import Any, Dict

from ..status import ModuleResult
from . import _qc45


def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc qc5``."""
    return _qc45.run_qc45(args, cfg, logger, ckpt, kind="short")
