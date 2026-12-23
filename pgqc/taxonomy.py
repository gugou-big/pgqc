"""NCBI taxonomy: lineage lookup, name resolution and taxonomic distance.

The ``nodes.dmp`` / ``names.dmp`` / ``division.dmp`` parsing and the distance
rule (first rank at which two lineages differ) are carried over from
``qc2_pan_fcs_report.py`` so that ``validate`` and QC2 agree on what
``cross_phylum`` means.  Two things differ deliberately:

* no pickle cache is written next to the taxdump — a shared database directory
  is often read-only, and a stale cache keyed on mtime+size is a poor trade for
  the few seconds of parsing a few dozen lineages costs;
* only the nodes actually needed are kept, so the common case (resolve one
  species, rank a handful of hits) does not load 2.5 million taxa.

A full load is still available via :meth:`Taxonomy.load_all` for callers that
need arbitrary lookups.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Set, Tuple

#: Walked far -> near.  The first rank where both lineages have a node and the
#: nodes differ determines the distance.
RANK_ORDER = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus"]

#: rank -> QC2 distance category
RANK_TO_CATEGORY = {
    "superkingdom": "cross_domain",
    "kingdom": "cross_kingdom",
    "phylum": "cross_phylum",
    "class": "cross_class",
    "order": "cross_order",
    "family": "within_order",      # same order, different family
    "genus": "within_family",      # same family, different genus
}

#: Far -> near, the order QC2's threshold table uses.
DISTANCE_ORDER = ["cross_domain", "cross_kingdom", "cross_phylum", "cross_class",
                  "cross_order", "within_order", "within_family", "within_genus",
                  "same_species"]


class TaxonomyError(RuntimeError):
    """The taxdump is missing or unreadable."""


@dataclass
class TaxonNode:
    taxid: int
    parent_taxid: int
    rank: str
    name: str = ""


def _split_dmp(line: str) -> List[str]:
    """Split a ``.dmp`` line on ``|`` and strip the padding spaces."""
    return [p.strip() for p in line.rstrip("\n").split("|")]


class Taxonomy:
    """Lineage queries against an NCBI taxdump directory.

    :meth:`name` reads just the requested scientific name after validating
    node membership. Lineage queries use :meth:`ensure` to resolve parents.
    """

    def __init__(self, taxonomy_dir: str):
        self.dir = taxonomy_dir
        self.nodes: Dict[int, TaxonNode] = {}
        self.names: Dict[int, str] = {}
        self._lineage_cache: Dict[int, List[TaxonNode]] = {}
        self._distance_cache: Dict[Tuple[int, int], str] = {}
        self._names_loaded = False
        self._direct_names: Dict[int, Optional[str]] = {}

    # ── loading ──────────────────────────────────────────────────────────
    def _path(self, name: str) -> str:
        return os.path.join(self.dir, name)

    def check_files(self) -> List[str]:
        """Names of the required ``.dmp`` files that are missing."""
        return [f for f in ("nodes.dmp", "names.dmp")
                if not os.path.exists(self._path(f))]

    def _require_files(self) -> None:
        missing = self.check_files()
        if missing:
            raise TaxonomyError(
                f"taxdump at {self.dir} is missing: {', '.join(missing)}")

    def load_all(self) -> "Taxonomy":
        """Load every node and scientific name (slow; needed for name search)."""
        self._require_files()
        with open(self._path("nodes.dmp"), encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split_dmp(line)
                try:
                    taxid = int(parts[0])
                    self.nodes[taxid] = TaxonNode(taxid, int(parts[1]), parts[2])
                except (ValueError, IndexError):
                    continue
        self._load_names()
        return self

    def _division_id(self, taxid: int) -> Optional[int]:
        """NCBI division id of one taxid (``nodes.dmp`` field 5)."""
        path = self._path("nodes.dmp")
        if not os.path.exists(path):
            return None
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split_dmp(line)
                if len(parts) < 5:
                    continue
                try:
                    if int(parts[0]) == int(taxid):
                        return int(parts[4])
                except ValueError:
                    continue
        return None

    def _division_name(self, division_id: int) -> Optional[str]:
        """``division.dmp`` id -> name (e.g. 5 -> ``Primates``)."""
        path = self._path("division.dmp")
        if not os.path.exists(path):
            return None
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split_dmp(line)
                if len(parts) < 3:
                    continue
                try:
                    if int(parts[0]) == int(division_id):
                        return parts[2]
                except ValueError:
                    continue
        return None

    def division(self, taxid: int) -> Optional[str]:
        """NCBI division name of ``taxid`` (e.g. ``Primates``), or None.

        ``nodes.dmp`` carries the division id (field 5) and ``division.dmp``
        maps it to a name.  The two files are streamed, so this works without
        loading the whole node table.
        """
        div_id = self._division_id(taxid)
        if div_id is None:
            return None
        return self._division_name(div_id)

    def _load_names(self) -> None:
        if self._names_loaded:
            return
        with open(self._path("names.dmp"), encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split_dmp(line)
                if len(parts) < 4 or parts[3] != "scientific name":
                    continue
                try:
                    taxid = int(parts[0])
                except ValueError:
                    continue
                self.names[taxid] = parts[1]
                if taxid in self.nodes:
                    self.nodes[taxid].name = parts[1]
        self._names_loaded = True

    def ensure(self, taxid: int) -> bool:
        """Make sure ``taxid`` and its ancestors are loaded.

        Returns False when the taxid is not in ``nodes.dmp``.  A single pass
        over ``nodes.dmp`` cannot follow the parent chain, because parents may
        appear *before* the child that points at them (and in a real dump they
        often do).  Passes are therefore repeated until no new parent is found;
        each extra pass is a cheap linear scan that usually terminates after
        two or three rounds.
        """
        if taxid in self.nodes:
            return True
        self._require_files()
        want: Set[int] = {taxid}
        with open(self._path("nodes.dmp"), encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = _split_dmp(line)
                try:
                    t = int(parts[0])
                except (ValueError, IndexError):
                    continue
                if t in want:
                    parent = int(parts[1])
                    self.nodes[t] = TaxonNode(t, parent, parts[2])
                    if parent != t and parent not in self.nodes:
                        want.add(parent)
        # Follow the chain until it closes; a node whose parent was already
        # loaded needs no further work.
        while True:
            missing = {n.parent_taxid for n in self.nodes.values()
                       if n.parent_taxid != n.taxid and n.parent_taxid not in self.nodes}
            if not missing:
                break
            found_any = False
            with open(self._path("nodes.dmp"), encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    parts = _split_dmp(line)
                    try:
                        t = int(parts[0])
                    except (ValueError, IndexError):
                        continue
                    if t in missing:
                        parent = int(parts[1])
                        self.nodes[t] = TaxonNode(t, parent, parts[2])
                        found_any = True
            if not found_any:
                break                     # dangling parent: nothing more to load
        found = taxid in self.nodes
        if found:
            # Names are only resolved for the lineages that are actually loaded.
            self._load_names_for(self._ancestors(taxid))
        return found

    def _ancestors(self, taxid: int) -> Set[int]:
        out: Set[int] = set()
        cur = taxid
        while cur in self.nodes and cur not in out:
            out.add(cur)
            parent = self.nodes[cur].parent_taxid
            if parent == cur:
                break
            cur = parent
        return out

    def _load_names_for(self, taxids: Iterable[int]) -> None:
        want = set(taxids)
        for taxid in list(want):
            if taxid in self.names:
                if taxid in self.nodes:
                    self.nodes[taxid].name = self.names[taxid]
                want.remove(taxid)
        if not want:
            return
        with open(self._path("names.dmp"), encoding="utf-8", errors="replace") as fh:
            for line in fh:
                try:
                    t = int(line.partition("|")[0])
                except ValueError:
                    continue
                if t not in want:
                    continue
                parts = _split_dmp(line)
                if len(parts) < 4 or parts[3] != "scientific name":
                    continue
                self.names[t] = parts[1]
                if t in self.nodes:
                    self.nodes[t].name = parts[1]
                want.remove(t)
                if not want:
                    break

    # ── queries ──────────────────────────────────────────────────────────
    def is_known(self, taxid: int) -> bool:
        return self.ensure(taxid)

    def name(self, taxid: int) -> Optional[str]:
        """Read one scientific name without walking the entire parent chain.

        Preflight only needs the ID and name. Keep the fast path separate from
        self.nodes, whose membership means that ensure() has walked the lineage.
        A names.dmp entry alone is insufficient evidence for a valid node.
        """
        if taxid in self.nodes:
            return self.names.get(taxid)
        if taxid in self._direct_names:
            return self._direct_names[taxid]
        self._require_files()
        name = None
        with open(self._path("nodes.dmp"), encoding="utf-8", errors="replace") as fh:
            for line in fh:
                try:
                    if int(line.partition("|")[0]) != taxid:
                        continue
                    parts = _split_dmp(line)
                    if len(parts) < 3:
                        continue
                    int(parts[1])  # require a numeric parent in a valid node row
                except ValueError:
                    continue
                self._load_names_for([taxid])
                name = self.names.get(taxid)
                break
        self._direct_names[taxid] = name
        return name

    def rank(self, taxid: int) -> Optional[str]:
        if not self.ensure(taxid):
            return None
        return self.nodes[taxid].rank or None

    def lineage(self, taxid: int) -> List[TaxonNode]:
        """Nodes from ``taxid`` up to the root (cached)."""
        cached = self._lineage_cache.get(taxid)
        if cached is not None:
            return cached
        if not self.ensure(taxid):
            self._lineage_cache[taxid] = []
            return []
        out: List[TaxonNode] = []
        cur = taxid
        seen: Set[int] = set()
        while cur in self.nodes and cur not in seen:
            node = self.nodes[cur]
            out.append(node)
            seen.add(cur)
            if node.parent_taxid == cur:
                break
            cur = node.parent_taxid
        self._lineage_cache[taxid] = out
        return out

    def rank_map(self, taxid: int) -> Dict[str, int]:
        """``{rank: taxid}`` for the lineage of ``taxid``."""
        m: Dict[str, int] = {}
        for node in self.lineage(taxid):
            current = "superkingdom" if node.rank == "domain" else node.rank
            if current:
                m.setdefault(current, node.taxid)
        return m

    def name_at_rank(self, taxid: int, rank: str) -> Optional[str]:
        """Scientific name of the ancestor of ``taxid`` at ``rank``."""
        for node in self.lineage(taxid):
            if node.rank == rank or {node.rank, rank} == {"superkingdom", "domain"}:
                return self.names.get(node.taxid) or node.name or None
        return None

    def genus(self, taxid: int) -> Optional[str]:
        return self.name_at_rank(taxid, "genus")

    def distance(self, a: int, b: int) -> str:
        """Taxonomic distance category between two taxids.

        Same rule as QC2: walk far -> near and stop at the first rank where both
        lineages have a node and the nodes differ.  Identical taxids are
        ``same_species``; a rank absent on one side is not informative and is
        skipped.
        """
        if a == b:
            return "same_species"
        key = (a, b) if a <= b else (b, a)
        cached = self._distance_cache.get(key)
        if cached is not None:
            return cached
        m1, m2 = self.rank_map(a), self.rank_map(b)
        result = "within_genus"                 # fallback: same genus lineage
        for rank in RANK_ORDER:
            t1, t2 = m1.get(rank), m2.get(rank)
            if t1 is None or t2 is None:
                continue
            if t1 != t2:
                result = RANK_TO_CATEGORY[rank]
                break
        self._distance_cache[key] = result
        return result

    def find_by_name(self, scientific_name: str) -> List[int]:
        """Taxids whose scientific name matches exactly.

        Needs a full name index: :meth:`load_all` is called when it is not
        there yet.  Used by ``validate`` to check that the declared species name
        belongs to the declared taxid, which is a lookup in the other direction
        from everything else here.
        """
        if not self._names_loaded or not self.nodes:
            self.load_all()
        target = scientific_name.strip().lower()
        return sorted(t for t, n in self.names.items() if n.lower() == target)
