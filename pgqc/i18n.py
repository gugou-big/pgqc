"""Bilingual reason-code catalogue.

A reason code that exists in only one language is a code some users cannot read,
so the two catalogues are kept key-for-key identical and the tests enforce it.
"""

from __future__ import annotations

import os
from functools import lru_cache
from typing import Any, Dict, List, Optional

try:
    import yaml
except ImportError as exc:                              # pragma: no cover
    raise ImportError("pgqc needs PyYAML") from exc

_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "i18n")
LANGUAGES = ("en", "zh")
FALLBACK = "en"

#: Keys that are catalogue metadata rather than reason codes.
_META_KEYS = {"meta", "status"}
_FIELDS = ("title", "detail", "action")


@lru_cache(maxsize=None)
def load(lang: str) -> Dict[str, Any]:
    """Load one catalogue.  Unknown languages fall back to English."""
    if lang not in LANGUAGES:
        lang = FALLBACK
    path = os.path.join(_DIR, f"{lang}.yaml")
    with open(path, "r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ValueError(f"{path}: top level must be a mapping")
    return data


def reason_codes(lang: str = FALLBACK) -> List[str]:
    """Sorted reason codes defined in ``lang``."""
    return sorted(k for k in load(lang) if k not in _META_KEYS)


def entry(code: str, lang: str = FALLBACK) -> Optional[Dict[str, str]]:
    """The ``{title, detail, action}`` block of ``code``.

    Falls back to English when the code is missing from ``lang``; returns
    ``None`` when the code is unknown in both, so a caller can render the raw
    code instead of crashing.
    """
    for candidate in (lang, FALLBACK):
        if candidate not in LANGUAGES:
            continue
        block = load(candidate).get(code)
        if isinstance(block, dict):
            return {f: str(block.get(f, "")) for f in _FIELDS}
    return None


def status_label(status: str, lang: str = FALLBACK) -> str:
    """Translated label of a status value."""
    return str(load(lang).get("status", {}).get(status, status))


def render(code: str, lang: str = FALLBACK, **fields: Any) -> Dict[str, str]:
    """Format an entry's placeholders.

    A missing placeholder leaves the ``{name}`` token in place rather than
    raising, so a partially populated finding still renders.
    """
    block = entry(code, lang)
    if block is None:
        return {"title": code, "detail": "", "action": ""}
    out: Dict[str, str] = {}
    for key, template in block.items():
        try:
            out[key] = template.format(**fields)
        except (KeyError, IndexError, ValueError):
            out[key] = template
    return out
