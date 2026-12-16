"""Algorithm scripts migrated from the research code.

These files carry the QC logic that was validated on real data, and they are
deliberately **not** rewritten (design section 8): ``qc2_pan_fcs_report.py``
alone is 2,453 lines whose thresholds were calibrated against a 72-sample panel.
The modules in :mod:`pgqc.modules` give them a stable CLI contract, resolve
their inputs from the metadata, and map their output onto the pgqc status model.

What was changed on the way in, and nothing else:

* comments, docstrings and help strings translated to English;
* author names removed;
* ``import names`` replaced by :mod:`pgqc.naming`, which is the single source of
  truth for path-name rules -- two implementations of the same rules is exactly
  what the audit flagged;
* no algorithm, threshold or output column was altered.

They are run as subprocesses (``python -m pgqc.scripts.<name>``) rather than
imported, so a script's own ``argparse`` stays the contract and a crash cannot
take the pgqc process down with it.
"""

__all__ = [
    "qc1_compare_ref",
    "qc1_containment",
    "qc1_sylph_assign",
    "qc1_vcf_score",
    "qc2_pan_fcs_report",
    "qc2_vcf_to_fcs_gx_probes",
    "qc3_build_asm_subset",
    "qc3_locate_mismatch",
    "qc3_sourmash_score",
    "qc45_genome_size_check",
    "vector_scan",
    "vector_tiered",
]
