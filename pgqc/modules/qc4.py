"""``pgqc qc4``: is each sample's genome size what the species should be?

For every sample, all of its paths are summed and divided by the ploidy, giving
a haploid genome estimate; that estimate is compared against the accepted range
for the taxon in the NCBI ``species_genome_size`` table.  Outside the range is a
FAIL, either ``TOO_SHORT`` (contaminant removed, mis-assembly, or the ploidy is
wrong) or ``TOO_LONG`` (a merged or diploid assembly slipped in).

The check is the ``--checks genome`` half of ``qc45_genome_size_check``; QC5 is
the other half.  Ploidy comes from the metadata per sample, so samples are
grouped by it and the script is run once per group -- see
:mod:`pgqc.modules._qc45`.

``qc4.genome_size_db.backend: mysql`` is a placeholder from the design and is
not implemented; it is reported as skipped rather than silently treated as tsv.
"""

from __future__ import annotations

from typing import Any, Dict

from ..status import ModuleResult
from . import _qc45


def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc qc4``."""
    return _qc45.run_qc45(args, cfg, logger, ckpt, kind="genome")
