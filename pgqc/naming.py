"""Path / contig / sample / haplotype naming rules.

Single source of truth.  Every module that has to turn a path name into
(sample, haplotype, contig) goes through here, so a rule is never re-derived
in awk, bash and Python with three slightly different edge cases.

The PanSN rules below were carried over from the research code (`names.py`)
because each of them corresponds to a real input that broke an earlier copy:

  * ``CHM13#0#chr10``          reference path, HAP ``0``
  * ``HG00438#1#JAHBCB010000012.1``  non-reference, contig is a scaffold
  * ``CHM13#chr10``            reference-sense path written by vg with the
                               haplotype index omitted; the second segment is
                               a *contig*, not a haplotype
  * ``HG01106#2``              two-segment form, second segment is a haplotype
  * ``chr10``                  plain contig / path, no sample

Custom schemes are supported through an explicit regular expression with named
groups ``sample`` / ``hap`` / ``contig``; pgqc never guesses a scheme it was not
told about.
"""

from __future__ import annotations

import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

PANSN = "pansn"
CUSTOM = "custom"

_NUMERIC = re.compile(r"\d+")
_HAPLIKE = re.compile(r"h\w{1,3}")

_STEM_EXTENSIONS = (".gz", ".fa", ".fasta", ".fna", ".sig")
_STEM_TAGS = (".graph", ".asm")


# ── PanSN ───────────────────────────────────────────────────────────────────

def split_path(name: str) -> Tuple[str, str, str]:
    """Split a PanSN-ish path name into ``(sample, hap, contig)``.

    ``'S#H#C#off'`` -> ``('S', 'H', 'C#off')``   three or more segments
    ``'S#3'``       -> ``('S', '3', '')``        two segments, 2nd is a haplotype
    ``'S#chr10'``   -> ``('S', '0', 'chr10')``   two segments, 2nd is a contig
    ``'chr10'``     -> ``('', '', 'chr10')``     plain contig / path

    The ``S#chr10`` form is what vg prints for a reference-sense path.  Reading
    its second segment as a haplotype produced the bug "haplotype chr10 of
    length 134758134", which is why a non-numeric second segment is treated as
    a contig and the haplotype defaults to ``0``.
    """
    parts = name.strip().split("#", 2)
    if len(parts) == 3:
        return parts[0], parts[1], parts[2]
    if len(parts) == 2:
        if _NUMERIC.fullmatch(parts[1]) or _HAPLIKE.fullmatch(parts[1]):
            return parts[0], parts[1], ""
        return parts[0], "0", parts[1]
    return "", "", parts[0]


def contig_of(name: str) -> str:
    """Printable contig of a path / contig string (last real segment)."""
    sample, hap, contig = split_path(name)
    if contig:
        return contig.split("#")[0]
    if hap and not sample:
        return hap
    return name.strip()


def contig_key(name: str) -> str:
    """Comparison key: last ``#`` segment, lower case, leading ``chr`` removed.

    ``chr10``, ``10``, ``CHR10`` and ``CHM13#0#chr10`` all map to ``10``, so a
    graph built with Ensembl contig names still matches a VCF written with
    ``chr``-prefixed ones.  The *printed* name is never normalised — only
    comparisons use this key.
    """
    contig = name.strip().rsplit("#", 1)[-1].lower()
    if contig.startswith("chr") and len(contig) > 3:
        return contig[3:]
    return contig


def same_contig(a: str, b: str) -> bool:
    return contig_key(a) == contig_key(b)


def find_contig(wanted: str, available: Iterable[str]) -> Optional[str]:
    """Return the entry of ``available`` denoting the same contig as ``wanted``.

    Exact match wins; otherwise a *unique* key match.  When two available names
    share a key the answer is ``None`` rather than a guess.
    """
    avail = list(available)
    if wanted in avail:
        return wanted
    key = contig_key(wanted)
    hits = [a for a in avail if contig_key(a) == key]
    return hits[0] if len(hits) == 1 else None


# ── haplotypes / stems ──────────────────────────────────────────────────────

def hap_label(hap: str) -> str:
    """``'1' -> '1'``, ``'h1' -> '1'``, ``'hA' -> 'A'`` (drops ONE leading ``h``)."""
    hap = str(hap).strip()
    if hap.startswith("h") and len(hap) > 1:
        return hap[1:]
    return hap


def make_stem(sample: str, hap: str) -> str:
    """``('HG01106', '2') -> 'HG01106_h2'`` — the file-name convention."""
    return f"{sample}_h{hap_label(hap)}"


def parse_stem(stem: str) -> Tuple[str, str]:
    """``'HG01106_h2.graph' -> ('HG01106', '2')``.

    Parsed from the right so sample names containing ``_h`` round-trip:
    ``'NA_hybrid_h1' -> ('NA_hybrid', '1')``.  A stem without a ``_h`` tail
    yields an empty haplotype.
    """
    s = stem.strip()
    for _ in range(2):                     # handles "X_h2.asm.fa" and "X.fa.gz"
        for ext in _STEM_EXTENSIONS:
            if s.lower().endswith(ext):
                s = s[: -len(ext)]
                break
    for tag in _STEM_TAGS:
        if s.lower().endswith(tag):
            s = s[: -len(tag)]
            break
    m = re.match(r"^(.*)_h([^_]+)$", s)
    if m:
        return m.group(1), m.group(2)
    return s, ""


def sample_of(stem: str) -> str:
    return parse_stem(stem)[0]


def is_reference_hap(hap: str) -> bool:
    """``HAP == '0'`` marks a reference / index path, not a sample haplotype."""
    return str(hap).strip() == "0"


def haplotypes_from_paths(path_names: Iterable[str],
                          keep_reference: bool = False) -> List[Tuple[str, str]]:
    """Unique ``(sample, hap)`` pairs from PanSN path names, sorted."""
    out = set()
    for p in path_names:
        sample, hap, _ = split_path(p)
        if not sample or not hap:
            continue
        if is_reference_hap(hap) and not keep_reference:
            continue
        out.add((sample, hap))
    return sorted(out)


def paths_of(path_names: Iterable[str], sample: str, hap: str) -> List[str]:
    """All paths of ``(sample, hap)``; tolerates an ``h`` prefix in ``hap``."""
    want = {str(hap), hap_label(hap), "h" + hap_label(hap)}
    return [p for p in path_names
            if split_path(p)[0] == sample and split_path(p)[1] in want]


def ref_paths(path_names: Iterable[str], ref_sample: str) -> List[str]:
    return [p for p in path_names if split_path(p)[0] == ref_sample]


def match_sample(wanted: str, available: Iterable[str]) -> Optional[str]:
    """Case-insensitive sample match returning the graph's own spelling."""
    avail = list(available)
    if wanted in avail:
        return wanted
    hits = [a for a in avail if a.lower() == wanted.lower()]
    return hits[0] if len(hits) == 1 else None


# ── custom schemes ──────────────────────────────────────────────────────────

class PathScheme:
    """How to turn a path name into (sample, hap, contig).

    ``scheme='pansn'`` uses :func:`split_path`.  ``scheme='custom'`` requires a
    regular expression with named groups; ``hap`` may be absent, in which case
    every path of a sample is treated as one haplotype labelled ``1``.
    """

    def __init__(self, scheme: str = PANSN, regex: Optional[str] = None):
        if scheme not in (PANSN, CUSTOM):
            raise ValueError(f"unknown naming scheme: {scheme!r} (expected {PANSN!r} or {CUSTOM!r})")
        self.scheme = scheme
        self.regex_src = regex
        self._re = None
        if scheme == CUSTOM:
            if not regex:
                raise ValueError("naming scheme 'custom' requires a regex")
            self._re = re.compile(regex)
            names = set(self._re.groupindex)
            if "sample" not in names:
                raise ValueError(
                    f"custom naming regex must define a named group 'sample' (has: {sorted(names)})")
            unknown = names - {"sample", "hap", "contig"}
            if unknown:
                raise ValueError(
                    f"custom naming regex has unexpected named groups: {sorted(unknown)} "
                    "(allowed: sample, hap, contig)")

    def split(self, name: str) -> Tuple[str, str, str]:
        """Return ``(sample, hap, contig)``; ``hap`` defaults to ``1``."""
        if self.scheme == PANSN:
            return split_path(name)
        m = self._re.match(name)
        if not m:
            return "", "", name
        d = m.groupdict()
        sample = d.get("sample") or ""
        if not sample:
            return "", "", name
        hap = d.get("hap")
        contig = d.get("contig")
        return sample, (hap if hap else "1"), (contig or "")

    def matches(self, name: str) -> bool:
        """True when ``name`` is parseable under this scheme (has a sample)."""
        return bool(self.split(name)[0])

    def describe(self) -> Dict[str, Optional[str]]:
        return {"scheme": self.scheme, "regex": self.regex_src}


def scheme_from_metadata(naming: Optional[Dict]) -> PathScheme:
    """Build a :class:`PathScheme` from the metadata ``naming:`` block."""
    naming = naming or {}
    return PathScheme(naming.get("scheme") or PANSN, naming.get("regex"))


def strip_contig_prefix(lines: Iterable[str], names: Optional[Dict[str, str]] = None) -> Tuple[List[str], Dict[str, str]]:
    """Rewrite VCF contig names to their printable contig.

    ``names`` may give an explicit old->new mapping; otherwise every contig
    containing ``#`` is replaced by :func:`contig_of`.  ``##contig`` header
    lines are rewritten the same way.  Returns the rewritten lines and the
    mapping applied.
    """
    mapping: Dict[str, str] = dict(names or {})

    def new(contig: str) -> str:
        if contig not in mapping:
            mapping[contig] = contig_of(contig) if "#" in contig else contig
        return mapping[contig]

    hdr = re.compile(r"(##contig=<ID=)([^,>]+)")
    out: List[str] = []
    for line in lines:
        if line.startswith("##contig="):
            out.append(hdr.sub(lambda m: m.group(1) + new(m.group(2)), line))
        elif not line.startswith("#") and "\t" in line:
            tab = line.find("\t")
            out.append(new(line[:tab]) + line[tab:])
        else:
            out.append(line)
    return out, mapping


def unique_samples(path_names: Sequence[str], scheme: Optional[PathScheme] = None) -> List[str]:
    """Sorted unique sample names under ``scheme`` (PanSN by default)."""
    scheme = scheme or PathScheme()
    return sorted({s for s, _, _ in (scheme.split(p) for p in path_names) if s})
