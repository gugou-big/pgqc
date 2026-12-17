"""pgqc report generation.

:mod:`summary` reads what the modules wrote and builds the aggregate
``summary.json``; :mod:`html` renders the self-contained bilingual HTML.
``pgqc.modules.report`` is the command that ties them to ``<outdir>``.
"""

from __future__ import annotations

from . import html, summary

__all__ = ["html", "summary"]
