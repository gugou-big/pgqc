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

#: Keys that are catalogue metadata rather than reason codes.  Public so the
#: tests guard the same set the code uses, instead of a copy that can drift.
META_KEYS = frozenset({"meta", "status", "ui"})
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
    return sorted(k for k in load(lang) if k not in META_KEYS)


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


def ui(key: str, lang: str = FALLBACK, default: str = "") -> str:
    """A report label.

    Dotted keys index into nested blocks (``module_desc.qc1``), so the report
    code can ask for a label without knowing how the catalogue groups them.
    An unknown key returns ``default`` rather than raising: a missing label must
    never take the report down.
    """
    node: Any = load(lang).get("ui", {})
    for part in key.split("."):
        if not isinstance(node, dict) or part not in node:
            return default or key
        node = node[part]
    return node if isinstance(node, str) else default or key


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


def text_for(code: str, lang: str = FALLBACK, detail: Any = None,
             **fields: Any) -> Dict[str, str]:
    """``render`` plus the one rule every caller relies on: keep the detail.

    Many catalogue templates describe the problem in general terms and take no
    ``{detail}`` placeholder.  Dropping the sentence the caller computed -- the
    measured ratio, the offending path name, the reason a step was skipped --
    would leave the user with a generic line, so it is appended here, once,
    instead of being re-implemented by each module and by the report.

    A template that *does* take ``{detail}`` gets it filled by ``render``; the
    append then sees the sentence is already present and does nothing, so the
    text appears once and no literal ``{detail}`` token survives.
    """
    if detail is not None:
        fields.setdefault("detail", detail)
    text = render(code, lang, **fields) if code else {"title": "", "detail": "",
                                                      "action": ""}
    message = text.get("detail", "")
    if detail and str(detail) not in message:
        message = f"{message} {detail}".strip() if message else str(detail)
    return {"title": text.get("title", ""), "message": message,
            "action": text.get("action", "")}
