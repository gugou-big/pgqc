"""FASTA reading: contig names and lengths without loading sequences.

Several checks only need the headers — a reference path length, whether an
assembly contig has a graph path, a genome size.  Reading a 3 GiB assembly just
to collect its contig names is wasteful, so a ``.fai`` index is used when one
exists (which is the common case for anything that has been through samtools)
and only the headers are streamed otherwise.

Sequences are never held in memory here; callers that need sequence content are
the QC modules, which read it in their own streaming way.
"""

from __future__ import annotations

import os
from typing import Dict, Iterator, List, Optional, Tuple

from .graphfmt import open_text

#: Extensions stripped when looking for the index of a (possibly gzipped) FASTA.
_FAI_SUFFIXES = (".gz", ".bz2", ".xz", ".zst")


def index_path(fasta: str) -> str:
    """Path of the ``.fai`` that samtools would write for ``fasta``."""
    return fasta + ".fai"


def read_fai(fasta: str) -> Optional[Dict[str, int]]:
    """``{contig: length}`` from ``<fasta>.fai``, or ``None`` when absent.

    A truncated or malformed index is treated as absent rather than trusted:
    the caller then falls back to streaming, which is slow but correct.
    """
    fai = index_path(fasta)
    if not os.path.exists(fai):
        return None
    out: Dict[str, int] = {}
    try:
        with open(fai, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.rstrip("\n").rstrip("\r")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 2:
                    return None
                try:
                    out[parts[0]] = int(parts[1])
                except ValueError:
                    return None
    except OSError:
        return None
    return out or None


def iter_headers(fasta: str) -> Iterator[Tuple[str, int]]:
    """Yield ``(contig, length)`` for every record, streaming the file.

    The contig name is the first whitespace-delimited token after ``>``.
    Sequence lines are consumed but not stored.
    """
    name = ""
    length = 0
    with open_text(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, length
                name = line[1:].strip().split()[0] if line[1:].strip() else ""
                length = 0
            else:
                length += len(line.strip())
    if name:
        yield name, length


def contig_lengths(fasta: str, prefer_index: bool = True
                   ) -> Tuple[Dict[str, int], str]:
    """``({contig: length}, how)`` where ``how`` is ``"fai"`` or ``"stream"``.

    An empty dict with ``how == "missing"`` means the file could not be read.
    """
    if not fasta or not os.path.exists(fasta):
        return {}, "missing"
    if prefer_index:
        indexed = read_fai(fasta)
        if indexed is not None:
            return indexed, "fai"
    try:
        return dict(iter_headers(fasta)), "stream"
    except (OSError, UnicodeDecodeError, EOFError):
        return {}, "missing"


def contig_names(fasta: str, prefer_index: bool = True) -> List[str]:
    """Sorted contig names of ``fasta``."""
    lengths, _ = contig_lengths(fasta, prefer_index=prefer_index)
    return sorted(lengths)


def total_length(fasta: str, prefer_index: bool = True) -> int:
    lengths, _ = contig_lengths(fasta, prefer_index=prefer_index)
    return sum(lengths.values())
