#!/usr/bin/env python3
"""
Enhanced FCS-GX contamination analysis with sample-level reporting
and improved interval detection. Version 2.2

v2.2 changes
------------
* gx_out_report.tsv is parsed at SEGMENT level. The seq-id carries the
  sub-range of the probe that FCS-GX actually scored:
      PGGX000000000001|type=haplotype|chrom=chr10~~4227..7317
  v2.1 dropped "~~4227..7317", so a hit anywhere in the probe inherited the
  score of whichever segment was parsed last. Coordinates are now restored:
      genome_start = probe_start + seg_start - 1
* Report blocks are parsed with a dynamic block count (not a hard-coded 4)
  and a token-scan fallback for lines whose layout deviates.
* The report can drive the analysis on its own (--method report): the segment
  boundaries FCS-GX chose are better evidence than clusters reconstructed from
  raw hits.
* Hits and report results are normalised into SupportSegment records and
  merged by one code path, so intervals/samples are consistent either way.
"""

import argparse
import csv
import gzip
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from enum import Enum
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Set, TextIO, Tuple

csv.field_size_limit(sys.maxsize)


# ----------------------------------------------------------------------------
# Taxonomy distance model
# ----------------------------------------------------------------------------

class TaxonomicRank(Enum):
    """Taxonomic distance categories."""
    CROSS_DOMAIN = "cross_domain"
    CROSS_KINGDOM = "cross_kingdom"
    CROSS_PHYLUM = "cross_phylum"
    CROSS_CLASS = "cross_class"
    CROSS_ORDER = "cross_order"
    WITHIN_ORDER = "within_order"
    WITHIN_FAMILY = "within_family"
    WITHIN_GENUS = "within_genus"
    SAME_SPECIES = "same_species"


# Lower number = more distant = more interesting. Used for min-rank filtering.
RANK_SEVERITY = {
    TaxonomicRank.CROSS_DOMAIN: 0,
    TaxonomicRank.CROSS_KINGDOM: 1,
    TaxonomicRank.CROSS_PHYLUM: 2,
    TaxonomicRank.CROSS_CLASS: 3,
    TaxonomicRank.CROSS_ORDER: 4,
    TaxonomicRank.WITHIN_ORDER: 5,
    TaxonomicRank.WITHIN_FAMILY: 6,
    TaxonomicRank.WITHIN_GENUS: 7,
    TaxonomicRank.SAME_SPECIES: 8,
}

MIN_RANK_MAP = {
    'cross_domain': TaxonomicRank.CROSS_DOMAIN,
    'cross_kingdom': TaxonomicRank.CROSS_KINGDOM,
    'cross_phylum': TaxonomicRank.CROSS_PHYLUM,
    'cross_class': TaxonomicRank.CROSS_CLASS,
    'cross_order': TaxonomicRank.CROSS_ORDER,
    'within_order': TaxonomicRank.WITHIN_ORDER,
    'within_family': TaxonomicRank.WITHIN_FAMILY,
}

# Walked far -> near. The first level where both lineages have a node and the
# nodes differ determines the distance.
RANK_ORDER = ['superkingdom', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus']

RANK_TO_CATEGORY = {
    'superkingdom': TaxonomicRank.CROSS_DOMAIN,
    'kingdom': TaxonomicRank.CROSS_KINGDOM,
    'phylum': TaxonomicRank.CROSS_PHYLUM,
    'class': TaxonomicRank.CROSS_CLASS,
    'order': TaxonomicRank.CROSS_ORDER,
    'family': TaxonomicRank.WITHIN_ORDER,    # same order, different family
    'genus': TaxonomicRank.WITHIN_FAMILY,    # same family, different genus
}


class EvidenceLevel(Enum):
    HIGH = "HIGH"
    MEDIUM = "MEDIUM"
    LOW = "LOW"
    INFO = "INFO"


EVIDENCE_PRIORITY = {
    EvidenceLevel.HIGH: 0,
    EvidenceLevel.MEDIUM: 1,
    EvidenceLevel.LOW: 2,
    EvidenceLevel.INFO: 3,
}


@dataclass
class TaxonNode:
    taxid: int
    parent_taxid: int
    rank: str
    name: str = ""
    division: str = ""


class NCBITaxonomy:
    """NCBI Taxonomy with cached lineage / rank-map / distance lookups."""

    def __init__(self, taxonomy_dir: str):
        self.taxonomy_dir = Path(taxonomy_dir)
        self.nodes: Dict[int, TaxonNode] = {}
        self.names: Dict[int, str] = {}
        self.divisions: Dict[int, str] = {}

        self._lineage_cache: Dict[int, List[TaxonNode]] = {}
        self._rank_map_cache: Dict[int, Dict[str, int]] = {}
        self._distance_cache: Dict[Tuple[int, int], TaxonomicRank] = {}

        self._load_taxonomy()

    # -- loading -------------------------------------------------------------

    def _load_taxonomy(self):
        print("Loading NCBI Taxonomy database...", file=sys.stderr)
        start = time.time()

        # The taxdump is shared input. Parse the current source, keep all
        # lookup caches in memory and leave the database directory untouched.
        div_file = self.taxonomy_dir / "division.dmp"
        if div_file.exists():
            with open(div_file) as fh:
                for line in fh:
                    parts = line.rstrip("\n").split('|')
                    try:
                        self.divisions[int(parts[0].strip())] = parts[2].strip()
                    except (ValueError, IndexError):
                        continue

        with open(self.taxonomy_dir / "nodes.dmp") as fh:
            for line in fh:
                parts = [p.strip() for p in line.rstrip("\n").split('|')]
                try:
                    taxid = int(parts[0])
                    self.nodes[taxid] = TaxonNode(
                        taxid=taxid,
                        parent_taxid=int(parts[1]),
                        rank=parts[2],
                        division=self.divisions.get(int(parts[4]), ""),
                    )
                except (ValueError, IndexError):
                    continue

        with open(self.taxonomy_dir / "names.dmp") as fh:
            for line in fh:
                parts = [p.strip() for p in line.rstrip("\n").split('|')]
                if len(parts) < 4 or parts[3] != "scientific name":
                    continue
                try:
                    taxid = int(parts[0])
                except ValueError:
                    continue
                self.names[taxid] = parts[1]
                if taxid in self.nodes:
                    self.nodes[taxid].name = parts[1]

        print(f"Loaded {len(self.nodes):,} taxa in {time.time() - start:.1f}s", file=sys.stderr)

    # -- lookups -------------------------------------------------------------

    def get_lineage(self, taxid: int) -> List[TaxonNode]:
        cached = self._lineage_cache.get(taxid)
        if cached is not None:
            return cached

        lineage: List[TaxonNode] = []
        current = taxid
        visited: Set[int] = set()

        while current in self.nodes and current not in visited:
            node = self.nodes[current]
            lineage.append(node)
            visited.add(current)
            if current == node.parent_taxid:
                break
            current = node.parent_taxid

        self._lineage_cache[taxid] = lineage
        return lineage

    def _rank_map(self, taxid: int) -> Dict[str, int]:
        """rank -> taxid for one lineage. Built once per taxid."""
        m = self._rank_map_cache.get(taxid)
        if m is None:
            m = {}
            for node in self.get_lineage(taxid):
                rank = 'superkingdom' if node.rank == 'domain' else node.rank
                if rank:
                    m.setdefault(rank, node.taxid)
            self._rank_map_cache[taxid] = m
        return m

    def get_superkingdom(self, taxid: int) -> Optional[str]:
        for node in self.get_lineage(taxid):
            if node.rank in ('domain', 'superkingdom'):
                return node.name
        return None

    def is_known(self, taxid: int) -> bool:
        return taxid in self.nodes

    def calculate_distance(self, taxid1: int, taxid2: int) -> TaxonomicRank:
        """Distance between two taxa: walk far -> near, stop at first mismatch."""
        if taxid1 == taxid2:
            return TaxonomicRank.SAME_SPECIES

        key = (taxid1, taxid2) if taxid1 <= taxid2 else (taxid2, taxid1)
        cached = self._distance_cache.get(key)
        if cached is not None:
            return cached

        m1 = self._rank_map(taxid1)
        m2 = self._rank_map(taxid2)

        result = TaxonomicRank.WITHIN_GENUS  # fallback: same genus lineage
        for rank in RANK_ORDER:
            t1 = m1.get(rank)
            t2 = m2.get(rank)
            if t1 is None or t2 is None:
                continue          # level absent on one side -> not informative
            if t1 != t2:
                result = RANK_TO_CATEGORY[rank]
                break
            # identical at this level -> keep walking towards the tips

        self._distance_cache[key] = result
        return result

    def get_name(self, taxid: int) -> str:
        return self.names.get(taxid, f"Unknown taxid {taxid}")

# ----------------------------------------------------------------------------
# Coordinate convention
# ----------------------------------------------------------------------------

# Probe-internal coordinates in FCS-GX input/output are 1-based (the seq-id
# range "4227..7317" is inclusive on both ends). If the metadata's
# probe_start column is 0-based (BED convention), pass
# --probe-start-is-zero-based and this becomes 0.
PROBE_COORD_OFFSET = -1


def probed_to_genome(meta: "ProbeMetadata", pos_in_probe: int) -> int:
    """Probe-internal 1-based position -> genome coordinate."""
    return meta.probe_start + pos_in_probe + PROBE_COORD_OFFSET


def lift_to_genome_span(meta: "ProbeMetadata", start_in_probe: int,
                        end_in_probe: int) -> Optional[Tuple[int, int]]:
    """Probe-internal 1-based inclusive hit -> genome (start, end).

    Without alt_spans (old metadata, allele probes) this is the plain
    probe_start offset.  With alt_spans the hit is clipped to the carried ALT
    alleles and lifted as POS + (p - allele_start), matching the truth interval
    [POS, POS + len(ALT) - 1].  Hits only in flanks or in reference sequence
    between variants return None.
    """
    if not meta.alt_spans or len(meta.alt_refpos) != len(meta.alt_spans):
        return (probed_to_genome(meta, start_in_probe),
                probed_to_genome(meta, end_in_probe))
    lo, hi = None, None
    for (a, b), ref in zip(meta.alt_spans, meta.alt_refpos):
        cs, ce = max(start_in_probe, a), min(end_in_probe, b)
        if cs > ce:
            continue
        g1, g2 = ref + (cs - a), ref + (ce - a)
        lo = g1 if lo is None else min(lo, g1)
        hi = g2 if hi is None else max(hi, g2)
    if lo is None:
        return None
    return (lo, hi)


# ----------------------------------------------------------------------------
# Thresholds
# ----------------------------------------------------------------------------

@dataclass
class ThresholdSet:
    name: str
    min_length: int
    min_identity: float
    min_cluster_size: int
    max_cluster_gap: int
    min_coverage: float
    min_variant_overlap: float = 0.0       # fraction of the variant region (0 = off); see min_variant_overlap_bp
    min_score: int = 0          # FCS-GX score gate (0 = disabled)
    # Absolute overlap with the variant region, in bp.  The variant region of a probe is the whole variant block
    # (median ~50 kb), so a FRACTION of it caps the reachable value at event_length / block_length: a 5 kb event could
    # never reach 0.2 in most probes.  An absolute length does not depend on the block size.
    min_variant_overlap_bp: int = 0
    # A partial table must not lower the report gate of unrelated ranks.
    report_coverage: Optional[float] = None

    def __str__(self):
        return (f"{self.name}: len>={self.min_length}, id>={self.min_identity:.2%}, "
                f"size>={self.min_cluster_size}, cov>={self.min_coverage:.2%}, "
                f"score>={self.min_score}, "
                f"var_ovlp>={self.min_variant_overlap_bp}bp"
                + (f" and >={self.min_variant_overlap:.0%} of the variant region" if self.min_variant_overlap > 0 else ""))


THRESHOLDS = {
    TaxonomicRank.CROSS_DOMAIN: ThresholdSet(
        name="Cross-domain", min_length=300, min_identity=0.92,
        min_cluster_size=2, max_cluster_gap=5000, min_coverage=0.01,
        min_variant_overlap=0.0, min_variant_overlap_bp=1000,
    ),
    TaxonomicRank.CROSS_KINGDOM: ThresholdSet(
        name="Cross-kingdom", min_length=200, min_identity=0.90,
        min_cluster_size=2, max_cluster_gap=3000, min_coverage=0.02,
        min_variant_overlap=0.0, min_variant_overlap_bp=1000,
    ),
    TaxonomicRank.CROSS_PHYLUM: ThresholdSet(
        name="Cross-phylum", min_length=200, min_identity=0.90,
        min_cluster_size=2, max_cluster_gap=3000, min_coverage=0.02,
        min_variant_overlap=0.0, min_variant_overlap_bp=1000,
    ),
    TaxonomicRank.CROSS_CLASS: ThresholdSet(
        name="Cross-class", min_length=150, min_identity=0.88,
        min_cluster_size=2, max_cluster_gap=2000, min_coverage=0.02,
        min_variant_overlap=0.0, min_variant_overlap_bp=1000,
    ),
    TaxonomicRank.CROSS_ORDER: ThresholdSet(
        name="Cross-order", min_length=120, min_identity=0.90,
        min_cluster_size=3, max_cluster_gap=2000, min_coverage=0.03,
        min_variant_overlap=0.0, min_variant_overlap_bp=1000,
    ),
}

# Closer ranks are opt-in and exploratory. Use the closest available
# screening gates until the user supplies a measured row for that rank.
for _near in (TaxonomicRank.WITHIN_ORDER, TaxonomicRank.WITHIN_FAMILY):
    THRESHOLDS[_near] = replace(THRESHOLDS[TaxonomicRank.CROSS_ORDER],
                                name=_near.value + " (exploratory)")

REPORTABLE_RANKS = list(MIN_RANK_MAP.values())


def read_thresholds(path: str) -> Dict[TaxonomicRank, ThresholdSet]:
    """Parse a TSV without mutating any gates, including during preflight.

    min_coverage is the report taxon fraction. Legacy tables used it for
    the hit/probe fraction too. An explicit min_hit_coverage separates them.
    """
    updated = {}
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not {"rank", "min_length", "min_coverage"}.issubset(fields):
            raise ValueError("Threshold TSV needs unique columns including rank, min_length and min_coverage")
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"Wrong number of threshold fields on line {reader.line_num}")
            rank = MIN_RANK_MAP.get(row.get("rank"))
            if rank is None or rank in updated:
                raise ValueError(f"Unknown or duplicate threshold rank on line {reader.line_num}")
            base = THRESHOLDS[rank]
            try:
                length = int(row["min_length"])
                coverage = float(row["min_coverage"])
                hit_coverage = float(row.get("min_hit_coverage") or coverage)
                score = int(row.get("min_score") or 0)
                fraction = float(row.get("min_variant_overlap") or 0)
                bp = int(row.get("min_variant_overlap_bp") or base.min_variant_overlap_bp)
            except (ValueError, TypeError, KeyError) as exc:
                raise ValueError(f"Invalid threshold on line {reader.line_num}: {exc}") from exc
            if (length < 1 or score < 0 or bp < 0 or not 0 <= coverage <= 1
                    or not 0 <= hit_coverage <= 1 or not 0 <= fraction <= 1):
                raise ValueError(f"Threshold outside its range on line {reader.line_num}")
            updated[rank] = replace(base, min_length=length, report_coverage=coverage,
                                    min_coverage=hit_coverage, min_score=score,
                                    min_variant_overlap=fraction, min_variant_overlap_bp=bp)
    if not updated:
        raise ValueError(f"No usable thresholds in {path}")
    return updated


def load_thresholds(path: str) -> None:
    """Apply a validated partial TSV atomically. Unlisted ranks keep all defaults."""
    updated = read_thresholds(path)
    THRESHOLDS.update(updated)
    print(f"  thresholds loaded from {path} ({len(updated)} ranks)", file=sys.stderr)


# ----------------------------------------------------------------------------
# Data structures
# ----------------------------------------------------------------------------

@dataclass
class Hit:
    probe_id: str
    q_pos1: int
    s_taxid: int
    s_id: str
    s_pos1: int
    length: int
    mismatches: int
    query_length: int = 0
    fcs_score: Optional[int] = None
    fcs_div: Optional[str] = None

    @property
    def q_pos_end(self) -> int:
        return self.q_pos1 + self.length - 1

    @property
    def identity(self) -> float:
        return 1.0 - (self.mismatches / self.length) if self.length else 0.0

    @property
    def coverage(self) -> float:
        return self.length / self.query_length if self.query_length else 0.0


@dataclass
class SupportSegment:
    """One piece of evidence that a probe range belongs to a foreign taxon.

    Produced either from raw hits (clustered) or straight from an
    gx_out_report.tsv segment. Everything downstream works on this, so the two
    paths cannot drift apart.
    """
    probe_id: str
    taxid: int
    start_in_probe: int                 # 1-based, inclusive
    end_in_probe: int                   # 1-based, inclusive
    rank: TaxonomicRank
    source: str                         # "hits" | "report"
    query_length: int = 0
    avg_identity: Optional[float] = None
    unique_bases: int = 0
    support: int = 0                    # hits in cluster / report blocks
    max_hit_length: int = 0
    fcs_score: Optional[int] = None
    fcs_div: Optional[str] = None
    cvg_by_div: Optional[int] = None
    cvg_by_tax: Optional[int] = None
    seg_len: Optional[int] = None
    evidence: Optional[EvidenceLevel] = None

    @property
    def span(self) -> int:
        return self.end_in_probe - self.start_in_probe + 1

    @property
    def covered(self) -> int:
        return self.unique_bases or self.span

    @property
    def coverage(self) -> float:
        if not self.query_length:
            return 0.0
        return min(1.0, self.covered / self.query_length)

    @property
    def tax_coverage(self) -> Optional[float]:
        if not self.cvg_by_tax or not self.seg_len:
            return None
        return min(1.0, self.cvg_by_tax / self.seg_len)

    @property
    def scaled_fcs_score(self) -> Optional[float]:
        if self.fcs_score is None:
            return None
        denom = self.seg_len or self.query_length
        if not denom:
            return None
        return self.fcs_score / (denom ** 0.5)

    def overlap_with(self, meta: "ProbeMetadata") -> int:
        # With alt_spans, only bases inside a carried ALT allele count; hits in
        # the flanks or in reference sequence between variants do not.
        if meta.alt_spans:
            total = 0
            for a, b in meta.alt_spans:
                s = max(self.start_in_probe, a)
                e = min(self.end_in_probe, b)
                if e >= s:
                    total += e - s + 1
            return total
        s = max(self.start_in_probe, meta.variant_region_start)
        e = min(self.end_in_probe, meta.variant_region_end)
        return max(0, e - s + 1)

    def variant_coverage(self, meta: "ProbeMetadata") -> float:
        # With alt_spans: best fraction of a single inserted allele covered.
        if meta.alt_spans:
            best = 0.0
            for a, b in meta.alt_spans:
                alen = b - a + 1
                if alen <= 0:
                    continue
                s = max(self.start_in_probe, a)
                e = min(self.end_in_probe, b)
                if e >= s:
                    best = max(best, (e - s + 1) / alen)
            return min(1.0, best)
        vlen = meta.variant_region_end - meta.variant_region_start + 1
        if vlen <= 0:
            return 0.0
        return min(1.0, self.overlap_with(meta) / vlen)


@dataclass
class HitCluster:
    probe_id: str
    taxid: int
    hits: List[Hit] = field(default_factory=list)
    taxonomic_rank: Optional[TaxonomicRank] = None
    evidence_level: Optional[EvidenceLevel] = None

    @property
    def start(self) -> int:
        return min(h.q_pos1 for h in self.hits)

    @property
    def end(self) -> int:
        return max(h.q_pos_end for h in self.hits)

    @property
    def span(self) -> int:
        return self.end - self.start + 1

    @property
    def total_bases(self) -> int:
        return sum(h.length for h in self.hits)

    @property
    def unique_bases(self) -> int:
        if not self.hits:
            return 0
        ordered = sorted(self.hits, key=lambda h: h.q_pos1)
        merged = []
        cur_s, cur_e = ordered[0].q_pos1, ordered[0].q_pos_end
        for hit in ordered[1:]:
            if hit.q_pos1 <= cur_e + 1:
                cur_e = max(cur_e, hit.q_pos_end)
            else:
                merged.append((cur_s, cur_e))
                cur_s, cur_e = hit.q_pos1, hit.q_pos_end
        merged.append((cur_s, cur_e))
        return sum(e - s + 1 for s, e in merged)

    @property
    def deduplicated_hit_count(self) -> int:
        return len({(h.q_pos1, h.length) for h in self.hits})

    @property
    def avg_identity(self) -> float:
        total = sum(h.length for h in self.hits)
        if total == 0:
            return 0.0
        return sum(h.identity * h.length for h in self.hits) / total

    @property
    def query_coverage(self) -> float:
        if not self.hits or not self.hits[0].query_length:
            return 0.0
        return self.unique_bases / self.hits[0].query_length

    @property
    def max_hit_length(self) -> int:
        return max((h.length for h in self.hits), default=0)

    @property
    def fcs_score(self) -> Optional[int]:
        scores = [h.fcs_score for h in self.hits if h.fcs_score is not None]
        return max(scores) if scores else None

    @property
    def fcs_div(self) -> Optional[str]:
        divs = [h.fcs_div for h in self.hits if h.fcs_div]
        return Counter(divs).most_common(1)[0][0] if divs else None

    @property
    def scaled_fcs_score(self) -> Optional[float]:
        if self.fcs_score is None or not self.hits or not self.hits[0].query_length:
            return None
        return self.fcs_score / (self.hits[0].query_length ** 0.5)

    def to_segment(self, rank: TaxonomicRank) -> SupportSegment:
        return SupportSegment(
            probe_id=self.probe_id,
            taxid=self.taxid,
            start_in_probe=self.start,
            end_in_probe=self.end,
            rank=rank,
            source="hits",
            query_length=self.hits[0].query_length if self.hits else 0,
            avg_identity=self.avg_identity,
            unique_bases=self.unique_bases,
            support=self.deduplicated_hit_count,
            max_hit_length=self.max_hit_length,
            fcs_score=self.fcs_score,
            fcs_div=self.fcs_div,
        )


@dataclass
class ProbeMetadata:
    probe_id: str
    probe_type: str
    chrom: str
    probe_start: int
    probe_end: int
    variant_start: int
    variant_end: int
    sample: str
    haplotype: str
    variant_count: int
    variant_list: str
    sequence_length: int
    variant_region_start: int
    variant_region_end: int
    # Carried ALT alleles inside the probe sequence, as 1-based inclusive
    # (start, end) pairs.  Empty for old metadata or allele probes.
    alt_spans: Tuple[Tuple[int, int], ...] = ()
    # 1-based reference POS of the anchor of each alt span (same order as
    # alt_spans); used to lift hits inside an insertion to reference coordinates.
    alt_refpos: Tuple[int, ...] = ()


@dataclass
class ContaminationInterval:
    chrom: str
    start: int
    end: int
    taxid: int
    taxon_name: str
    rank: TaxonomicRank
    evidence: EvidenceLevel
    probe_count: int
    cluster_count: int
    span_length: int
    covered_bases: int
    avg_identity: float
    max_fcs_score: Optional[int]
    fcs_div: Optional[str]
    samples: Set[str] = field(default_factory=set)
    variant_ids: Set[str] = field(default_factory=set)


class FilterStats:
    def __init__(self):
        self.total_hits = 0
        self.target_hits = 0
        self.non_target_hits = 0
        self.filtered_unknown = 0
        self.filtered_unknown_taxonomy = 0
        self.unknown_taxid_examples: Set[int] = set()
        self.filtered_by_min_rank = defaultdict(int)
        self.filtered_short = defaultdict(int)
        self.filtered_low_identity = defaultdict(int)
        self.filtered_low_coverage = defaultdict(int)
        self.filtered_low_score = defaultdict(int)
        self.filtered_low_variant_overlap = defaultdict(int)
        self.filtered_isolated = defaultdict(int)
        self.filtered_repetitive = 0
        self.passed_hits_by_rank = defaultdict(int)
        self.passed_clusters_by_rank = defaultdict(int)
        self.clusters_by_evidence = defaultdict(int)
        self.metadata_missing = 0
        self.metadata_missing_ids: Set[str] = set()

        # report-path counters
        self.report_lines = 0
        self.report_lines_bad = 0
        self.report_blocks = 0
        self.report_blocks_no_coords = 0
        self.report_segments_kept = 0
        self.report_target_blocks = 0


# ----------------------------------------------------------------------------
# I/O helpers
# ----------------------------------------------------------------------------

def open_text_input(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf8")
    return open(path, "r", encoding="utf8")


def open_text_output(path: str) -> TextIO:
    if path == "-":
        return sys.stdout
    if path.endswith(".gz"):
        return gzip.open(path, "wt", encoding="utf8", newline="")
    return open(path, "w", encoding="utf8", newline="")

def validate_hits_format(hits_path: str) -> int:
    """Sanity-check the hits file header/columns; returns field count.

    Field layout expected:
        0 probe_id (may carry |... suffixes)
        1 q_pos1          (1-based position in the probe)
        2 s_taxid
        3 s_id
        4 s_pos1
        5 length
        6 (unused)
        7 mismatches
    """
    with open_text_input(hits_path) as fh:
        for i, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                print(f"ERROR: {hits_path} line {i}: {len(fields)} fields, "
                      f"expected >=8", file=sys.stderr)
                sys.exit(1)
            for idx, name in ((1, "q_pos1"), (2, "s_taxid"), (4, "s_pos1"),
                              (5, "length"), (7, "mismatches")):
                try:
                    int(fields[idx])
                except ValueError:
                    print(f"ERROR: {hits_path} line {i}: column {idx + 1} "
                          f"should be {name} (int), got {fields[idx]!r}",
                          file=sys.stderr)
                    sys.exit(1)
            print(f"Hits format OK: {len(fields)} columns.", file=sys.stderr)
            return len(fields)
    print(f"ERROR: {hits_path} contains no data lines.", file=sys.stderr)
    sys.exit(1)


def parse_alt_spans(text: Optional[str]) -> Tuple[Tuple[int, int], ...]:
    """'a-b-refpos-reflen;...' (0-based half-open in the probe) -> ((a+1, b), ...)
    as 1-based inclusive probe positions.  '.', '' or None -> ()."""
    if not text or text == ".":
        return ()
    spans = []
    for tok in text.split(";"):
        parts = tok.split("-")
        if len(parts) < 2:
            continue
        try:
            a, b = int(parts[0]), int(parts[1])
        except ValueError:
            continue
        if b > a:
            spans.append((a + 1, b))
    return tuple(spans)


def parse_alt_refpos(text: Optional[str]) -> Tuple[int, ...]:
    """Reference POS (1-based) of each alt span; same filtering as parse_alt_spans
    so the two tuples stay index-aligned."""
    if not text or text == ".":
        return ()
    out = []
    for tok in text.split(";"):
        parts = tok.split("-")
        if len(parts) < 3:
            continue
        try:
            a, b, pos0 = int(parts[0]), int(parts[1]), int(parts[2])
        except ValueError:
            continue
        if b > a:
            out.append(pos0 + 1)
    return tuple(out)


def load_metadata(metadata_path: str) -> Dict[str, ProbeMetadata]:
    metadata: Dict[str, ProbeMetadata] = {}
    print(f"Loading metadata from {metadata_path}...", file=sys.stderr)
    start = time.time()

    with open_text_input(metadata_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"probe_id", "probe_type", "chrom", "probe_start", "probe_end",
                    "variant_start", "variant_end", "sample", "haplotype",
                    "variant_count", "variant_list", "sequence_length",
                    "variant_region_start", "variant_region_end"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            print(f"ERROR: metadata is missing columns: {sorted(missing)}", file=sys.stderr)
            sys.exit(1)

        for i, row in enumerate(reader, 1):
            if i % 100000 == 0:
                print(f"  Loaded {i:,} probes...", file=sys.stderr)
            pid = row["probe_id"]
            if not pid or pid in metadata:
                raise ValueError(f"Empty or duplicate probe ID {pid!r} on metadata row {i}. "
                                 "Regenerate probes and GX evidence with one ID per origin.")
            metadata[pid] = ProbeMetadata(
                probe_id=pid,
                probe_type=row["probe_type"],
                chrom=row["chrom"],
                probe_start=int(row["probe_start"]),
                probe_end=int(row["probe_end"]),
                variant_start=int(row["variant_start"]),
                variant_end=int(row["variant_end"]),
                sample=row["sample"],
                haplotype=row["haplotype"],
                variant_count=int(row["variant_count"]),
                variant_list=row["variant_list"],
                sequence_length=int(row["sequence_length"]),
                # The writer stores a zero-based half-open span. GX uses
                # one-based inclusive positions. alt_spans already use GX units.
                variant_region_start=int(row["variant_region_start"]) + 1,
                variant_region_end=int(row["variant_region_end"]),
                alt_spans=parse_alt_spans(row.get("alt_spans")),
                alt_refpos=parse_alt_refpos(row.get("alt_spans")),
            )

    print(f"Loaded {len(metadata):,} probes in {time.time() - start:.1f}s", file=sys.stderr)
    return metadata


# ----------------------------------------------------------------------------
# FCS-GX report: segment-level parsing
# ----------------------------------------------------------------------------
#
# One report line looks like:
#
#   PGGX000000000001|type=haplotype|chrom=chr10~~4227..7317<TAB>3091<TAB>...
#   <TAB>0,2694,0,0,0,0,0<TAB>3091<TAB>|<TAB>Homo sapiens<TAB>9606<TAB>
#   anml:primates<TAB>2576<TAB>2262<TAB>336<TAB>|<TAB>...
#
# The seq-id suffix "~~4227..7317" is the 1-based inclusive sub-range of the
# probe that this line describes. Dropping it (as v2.1 did) makes it
# impossible to place the call on the genome.
#
# Blocks after the cvg-by-all column are:
#   [sep] tax-name | taxid | div | cvg-by-div | cvg-by-tax | score
# where any of the numeric fields may be missing, so a fixed column index is
# not safe across blocks.

_SEP_CHARS = set("|>")



def _is_separator(tok: str) -> bool:
    t = tok.strip()
    return t == "" or (set(t) <= _SEP_CHARS and len(t) > 0)


def parse_gx_seq_id(seq_id: str) -> Tuple[str, Optional[int], Optional[int], Optional[str]]:
    """'PGGX001|type=haplotype|chrom=chr10~~4227..7317'
       -> ('PGGX001', 4227, 7317, 'chr10')"""
    probe_id = seq_id.split("~~", 1)[0].split("|", 1)[0].strip()
    seg_start: Optional[int] = None
    seg_end: Optional[int] = None
    chrom: Optional[str] = None

    if "~~" not in seq_id:
        return probe_id, seg_start, seg_end, chrom

    head, rng = seq_id.rsplit("~~", 1)
    last_tag = head.rsplit("|", 1)[-1]
    if "=" in last_tag:
        chrom = last_tag.split("=", 1)[1].strip()

    rng = rng.strip()
    if ".." in rng:
        s, e = rng.split("..", 1)
        try:
            seg_start, seg_end = int(s), int(e)
        except ValueError:
            seg_start = seg_end = None

    return probe_id, seg_start, seg_end, chrom

@dataclass
class GXSegmentHit:
    """One foreign block of one report line == one scored probe segment.

    seg_start/seg_end are probe-internal 1-based inclusive coordinates taken
    from the seq-id suffix "~~4227..7317"; they are None if FCS-GX emitted a
    bare seq-id, in which case the record cannot be placed on the genome.
    """
    probe_id: str
    seg_start: Optional[int]
    seg_end: Optional[int]
    chrom: Optional[str]
    taxid: int
    tax_name: str
    div: str
    cvg_by_div: Optional[int]
    cvg_by_tax: Optional[int]
    score: Optional[int]
    cvg_by_all: int
    seg_len: int

    @property
    def has_coords(self) -> bool:
        return self.seg_start is not None and self.seg_end is not None

    @property
    def span(self) -> Optional[int]:
        if not self.has_coords:
            return None
        return self.seg_end - self.seg_start + 1

    @property
    def tax_coverage(self) -> Optional[float]:
        if self.cvg_by_tax is None or not self.seg_len:
            return None
        return min(1.0, self.cvg_by_tax / self.seg_len)


def load_hits(
        hits_path: str,
        target_taxid: int,
        metadata: Dict[str, ProbeMetadata],
        stats: FilterStats,
        report_records: Optional[List[GXSegmentHit]] = None,
        max_accessions_per_probe: int = 200,
) -> Dict[str, List[Hit]]:
    """Load FCS-GX hits, dropping target, unknown, and over-represented probes.

    fcs_score/fcs_div are attached per SEGMENT: the hit inherits the score of
    the report block that covers its query position, not the score of whatever
    block happened to be parsed last for that probe (v2.1 behaviour).
    """
    hits_by_probe: Dict[str, List[Hit]] = defaultdict(list)
    print(f"Loading hits from {hits_path}...", file=sys.stderr)
    start = time.time()

    report_index = GXReportIndex(report_records) if report_records else None

    dropped = set()
    with open_text_input(hits_path) as fh:
        for i, line in enumerate(fh, 1):
            if i % 500000 == 0:
                print(f"  {i:,} hit lines...", file=sys.stderr)
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue

            stats.total_hits += 1

            probe_id = fields[0].split("|")[0]
            try:
                taxid = int(fields[2])
            except ValueError:
                stats.filtered_unknown += 1
                continue

            if taxid == 0:
                stats.filtered_unknown += 1
                continue
            if taxid == target_taxid:
                stats.target_hits += 1
                continue

            stats.non_target_hits += 1
            if probe_id in dropped:
                continue

            meta = metadata.get(probe_id)
            if meta is None:
                stats.metadata_missing += 1
                if len(stats.metadata_missing_ids) < 10:
                    stats.metadata_missing_ids.add(probe_id)
                continue

            try:
                q_pos1 = int(fields[1])
                hit = Hit(
                    probe_id=probe_id,
                    q_pos1=q_pos1,
                    s_taxid=taxid,
                    s_id=fields[3],
                    s_pos1=int(fields[4]),
                    length=int(fields[5]),
                    mismatches=int(fields[7]),
                    query_length=meta.sequence_length,
                )
            except ValueError:
                continue

            # Release over-limit probes as soon as the (limit + 1)th
            # parseable non-target alignment arrives. GX files can be tens
            # of GB and delaying this guard until EOF can exhaust memory.
            if len(hits_by_probe[probe_id]) >= max_accessions_per_probe * 4:
                del hits_by_probe[probe_id]
                dropped.add(probe_id)
                continue
            if report_index:
                score, div, _cvd, _cvt = report_index.lookup(probe_id, q_pos1, taxid)
                hit.fcs_score = score
                hit.fcs_div = div

            hits_by_probe[probe_id].append(hit)

    over_limit = len(dropped)
    if over_limit:
        print(f"Dropped {over_limit:,} probes with >{max_accessions_per_probe * 4} raw hits",
              file=sys.stderr)

    if stats.metadata_missing:
        print(f"WARNING: {stats.metadata_missing:,} hits had no metadata "
              f"({len(stats.metadata_missing_ids)} example ids shown)", file=sys.stderr)
        for pid in list(stats.metadata_missing_ids)[:5]:
            print(f"  e.g. {pid}", file=sys.stderr)

    print(f"Loaded {stats.total_hits:,} hits across {len(hits_by_probe):,} probes "
          f"in {time.time() - start:.1f}s", file=sys.stderr)
    return hits_by_probe

def iter_hit_blocks(
        fields: List[str], start: int = 4
) -> Iterator[Tuple[str, int, str, Optional[int], Optional[int], Optional[int]]]:
    """Yield (tax_name, taxid, div, cvg_by_div, cvg_by_tax, score) for every
    block in one report line. Resynchronises on structural separators so that
    missing numeric fields cannot shift subsequent blocks."""
    i, n = start, len(fields)

    while i < n:
        if _is_separator(fields[i]):
            i += 1
            continue

        name = fields[i].strip()
        if not name:
            i += 1
            continue
        i += 1

        while i < n and _is_separator(fields[i]):
            i += 1
        if i >= n or not fields[i].strip().lstrip("-").isdigit():
            continue                                  # resync at next separator
        taxid = int(fields[i].strip())
        i += 1

        while i < n and _is_separator(fields[i]):
            i += 1
        div = ""
        if i < n and ":" in fields[i]:
            div = fields[i].strip()
            i += 1

        nums: List[int] = []
        while i < n and len(nums) < 3:
            tok = fields[i].strip()
            if _is_separator(tok):
                break
            if not tok.lstrip("-").isdigit():
                break
            nums.append(int(tok))
            i += 1

        yield (name, taxid, div,
               nums[0] if len(nums) > 0 else None,
               nums[1] if len(nums) > 1 else None,
               nums[2] if len(nums) > 2 else None)


def load_gx_report(
        path: Optional[str],
        debug: int = 0,
        stats: Optional[FilterStats] = None,
) -> List[GXSegmentHit]:
    if not path:
        return []

    records: List[GXSegmentHit] = []
    bad_lines = 0
    n_lines = 0

    print(f"Loading FCS-GX report {path}...", file=sys.stderr)
    start = time.time()

    with open_text_input(path) as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                bad_lines += 1
                continue

            probe_id, seg_start, seg_end, chrom = parse_gx_seq_id(fields[0])
            try:
                seg_len = int(fields[1])
                cvg_by_all = int(fields[3])
            except (ValueError, IndexError):
                bad_lines += 1
                continue

            if seg_len <= 0:
                bad_lines += 1
                continue

            n_lines += 1

            if debug and lineno <= debug:
                print(f"  DEBUG line {lineno}: probe={probe_id} "
                      f"seg={seg_start}..{seg_end} chrom={chrom} "
                      f"len={seg_len} cvg_all={cvg_by_all}", file=sys.stderr)

            for name, taxid, div, cvd, cvt, score in iter_hit_blocks(fields):
                records.append(GXSegmentHit(
                    probe_id=probe_id, seg_start=seg_start, seg_end=seg_end,
                    chrom=chrom, taxid=taxid, tax_name=name, div=div,
                    cvg_by_div=cvd, cvg_by_tax=cvt, score=score,
                    cvg_by_all=cvg_by_all, seg_len=seg_len,
                ))
                if debug and lineno <= debug:
                    print(f"      block: {name!r} taxid={taxid} div={div!r} "
                          f"cvg_div={cvd} cvg_tax={cvt} score={score}",
                          file=sys.stderr)

    n_geo = sum(1 for r in records if r.has_coords)
    if stats is not None:
        stats.report_lines += n_lines
        stats.report_lines_bad += bad_lines
        stats.report_blocks = len(records)

    print(f"  {n_lines:,} report lines, {len(records):,} segment-hit blocks "
          f"({n_geo:,} with coordinates), {bad_lines:,} unparsable lines "
          f"in {time.time() - start:.1f}s", file=sys.stderr)

    if bad_lines:
        print("  WARNING: some report lines were unparsable. Re-run with "
              "--report-debug 20 to inspect the layout.", file=sys.stderr)
    if records and n_geo == 0:
        print("  WARNING: no seq-id carried a '~~start..end' range, so report "
              "coordinates cannot be lifted. Fall back to --method hits.",
              file=sys.stderr)

    return records



class GXReportIndex:
    """Per-probe segment lookup, so a hit only inherits the score of the
    segment that actually covers it."""

    def __init__(self, records: List[GXSegmentHit]):
        self.by_probe: Dict[str, List[GXSegmentHit]] = defaultdict(list)
        for rec in records:
            self.by_probe[rec.probe_id].append(rec)
        for v in self.by_probe.values():
            v.sort(key=lambda r: (r.seg_start or 0))

    def __bool__(self) -> bool:
        return bool(self.by_probe)

    def __len__(self) -> int:
        return len(self.by_probe)

    def lookup(self, probe_id: str, pos1: int, taxid: int
               ) -> Tuple[Optional[int], Optional[str], Optional[int], Optional[int]]:
        """(score, div, cvg_by_div, cvg_by_tax) for the segment covering pos1.

        Restricting to the covering segment is the whole point: v2.1 attached
        the score of an arbitrary segment to every hit of the probe. Returns
        (None, None, None, None) when no segment covers the position or none
        of them agrees on the taxid.
        """
        best: Optional[GXSegmentHit] = None
        for rec in self.by_probe.get(probe_id, ()):
            if rec.taxid != taxid or not rec.has_coords:
                continue
            if rec.seg_start <= pos1 <= rec.seg_end:
                if best is None or (rec.score or 0) > (best.score or 0):
                    best = rec
        if best is None:
            return None, None, None, None
        return best.score, best.div, best.cvg_by_div, best.cvg_by_tax

# ----------------------------------------------------------------------------
# Evidence collection: both sources produce SupportSegment
# ----------------------------------------------------------------------------

def calculate_overlap_length(cluster: HitCluster, meta: ProbeMetadata) -> int:
    if meta.alt_spans:
        total = 0
        for a, b in meta.alt_spans:
            s = max(cluster.start, a)
            e = min(cluster.end, b)
            if e >= s:
                total += e - s + 1
        return total
    overlap_start = max(cluster.start, meta.variant_region_start)
    overlap_end = min(cluster.end, meta.variant_region_end)
    return max(0, overlap_end - overlap_start + 1)


def classify_evidence(cluster: HitCluster, rank: TaxonomicRank,
                      threshold: ThresholdSet, meta: ProbeMetadata) -> EvidenceLevel:
    """Score an identity-based cluster and map it onto HIGH/MEDIUM/LOW."""
    overlap_len = calculate_overlap_length(cluster, meta)
    variant_region_len = meta.variant_region_end - meta.variant_region_start + 1
    variant_coverage = overlap_len / variant_region_len if variant_region_len > 0 else 0.0
    if meta.alt_spans:
        # Denominator is the inserted allele itself, not the whole variant block.
        best = 0.0
        for a, b in meta.alt_spans:
            alen = b - a + 1
            s = max(cluster.start, a)
            e = min(cluster.end, b)
            if alen > 0 and e >= s:
                best = max(best, (e - s + 1) / alen)
        variant_coverage = min(1.0, best)

    # Cross-domain (bacteria / virus): high identity on a decent length is
    # already conclusive; conservation artifacts are essentially impossible.
    if rank == TaxonomicRank.CROSS_DOMAIN:
        if cluster.avg_identity >= 0.95 and cluster.max_hit_length >= 200 \
                and variant_coverage >= 0.3:
            return EvidenceLevel.HIGH
        if cluster.avg_identity >= 0.90 and cluster.max_hit_length >= 100:
            return EvidenceLevel.MEDIUM
        return EvidenceLevel.LOW

    score = 0

    if cluster.max_hit_length >= threshold.min_length * 2:
        score += 2
    elif cluster.max_hit_length >= threshold.min_length:
        score += 1

    if cluster.avg_identity >= 0.98:
        score += 2
    elif cluster.avg_identity >= threshold.min_identity:
        score += 1

    dedup = cluster.deduplicated_hit_count
    if dedup >= threshold.min_cluster_size * 2:
        score += 2
    elif dedup >= threshold.min_cluster_size:
        score += 1

    if cluster.query_coverage >= 0.5:
        score += 2
    elif cluster.query_coverage >= threshold.min_coverage:
        score += 1

    if variant_coverage >= 0.5:
        score += 2
    elif variant_coverage >= 0.3:
        score += 1
    elif variant_coverage < 0.1:
        score -= 2  # flank-only hit: likely conserved sequence, not contamination

    if cluster.scaled_fcs_score is not None:
        if cluster.scaled_fcs_score >= 2.0:
            score += 2
        elif cluster.scaled_fcs_score >= 1.0:
            score += 1

    return _score_to_evidence(score, rank)


def classify_segment_evidence(seg: SupportSegment, meta: ProbeMetadata,
                              rank: TaxonomicRank, threshold: ThresholdSet) -> EvidenceLevel:
    """Same ladder as classify_evidence, but for report-derived segments where
    identity is not available and cvg-by-tax / FCS score take its place."""
    variant_coverage = seg.variant_coverage(meta)

    if rank == TaxonomicRank.CROSS_DOMAIN:
        if seg.span >= 200 and variant_coverage >= 0.3:
            return EvidenceLevel.HIGH
        if seg.span >= 100:
            return EvidenceLevel.MEDIUM
        return EvidenceLevel.LOW

    score = 0

    if seg.span >= threshold.min_length * 3:
        score += 2
    elif seg.span >= threshold.min_length:
        score += 1

    tax_cov = seg.tax_coverage
    if tax_cov is not None:
        if tax_cov >= 0.5:
            score += 2
        elif tax_cov >= threshold.min_coverage:
            score += 1

    if seg.covered >= threshold.min_length * 2:
        score += 1

    if seg.support >= threshold.min_cluster_size * 2:
        score += 1

    if variant_coverage >= 0.5:
        score += 2
    elif variant_coverage >= 0.3:
        score += 1
    elif variant_coverage < 0.1:
        score -= 2

    scaled = seg.scaled_fcs_score
    if scaled is not None:
        if scaled >= 2.0:
            score += 2
        elif scaled >= 1.0:
            score += 1

    return _score_to_evidence(score, rank)


def _score_to_evidence(score: int, rank: TaxonomicRank) -> EvidenceLevel:
    # Distant taxa need less evidence, close taxa need more.
    if rank in (TaxonomicRank.CROSS_KINGDOM, TaxonomicRank.CROSS_PHYLUM):
        high, medium = 6, 4
    elif rank == TaxonomicRank.CROSS_CLASS:
        high, medium = 7, 5
    else:  # CROSS_ORDER
        high, medium = 8, 6

    if score >= high:
        return EvidenceLevel.HIGH
    if score >= medium:
        return EvidenceLevel.MEDIUM
    return EvidenceLevel.LOW


def filter_hits_by_rank(
        hits: List[Hit],
        target_taxid: int,
        taxonomy: NCBITaxonomy,
        thresholds: Dict[TaxonomicRank, ThresholdSet],
        stats: FilterStats,
        min_severity: int,
        metadata: Dict[str, ProbeMetadata],
) -> Dict[TaxonomicRank, List[Hit]]:
    """Per-hit gates: min-rank, length, identity, coverage, variant overlap."""
    hits_by_rank: Dict[TaxonomicRank, List[Hit]] = defaultdict(list)

    for hit in hits:
        if not taxonomy.is_known(hit.s_taxid):
            stats.filtered_unknown_taxonomy += 1
            if len(stats.unknown_taxid_examples) < 10:
                stats.unknown_taxid_examples.add(hit.s_taxid)
            continue

        rank = taxonomy.calculate_distance(target_taxid, hit.s_taxid)

        if rank == TaxonomicRank.SAME_SPECIES:
            continue

        if RANK_SEVERITY.get(rank, 99) > min_severity:
            stats.filtered_by_min_rank[rank] += 1
            continue

        threshold = thresholds.get(rank) or thresholds[TaxonomicRank.CROSS_PHYLUM]

        if hit.length < threshold.min_length:
            stats.filtered_short[rank] += 1
            continue

        if threshold.min_score and (hit.fcs_score or 0) < threshold.min_score:
            stats.filtered_low_score[rank] += 1
            continue

        if hit.identity < threshold.min_identity:
            stats.filtered_low_identity[rank] += 1
            continue

        if hit.coverage < threshold.min_coverage:
            stats.filtered_low_coverage[rank] += 1
            continue

        meta = metadata.get(hit.probe_id)
        if meta is not None and (threshold.min_variant_overlap > 0 or threshold.min_variant_overlap_bp > 0):
            variant_len = meta.variant_region_end - meta.variant_region_start + 1
            if meta.alt_spans:
                # Count only bases inside the carried ALT alleles.
                variant_len = sum(b - a + 1 for a, b in meta.alt_spans)
            if variant_len > 0:
                if meta.alt_spans:
                    overlap = sum(
                        max(0, min(hit.q_pos_end, b) - max(hit.q_pos1, a) + 1)
                        for a, b in meta.alt_spans)
                else:
                    ov_start = max(hit.q_pos1, meta.variant_region_start)
                    ov_end = min(hit.q_pos_end, meta.variant_region_end)
                    overlap = max(0, ov_end - ov_start + 1)
                if (threshold.min_variant_overlap_bp > 0 and overlap < threshold.min_variant_overlap_bp) \
                        or (threshold.min_variant_overlap > 0 and overlap / variant_len < threshold.min_variant_overlap):
                    stats.filtered_low_variant_overlap[rank] += 1
                    continue

        hits_by_rank[rank].append(hit)
        stats.passed_hits_by_rank[rank] += 1

    return hits_by_rank


def cluster_hits(hits: List[Hit], max_gap: int) -> List[HitCluster]:
    """Group hits by taxid, then by proximity along the probe."""
    if not hits:
        return []

    by_taxid: Dict[int, List[Hit]] = defaultdict(list)
    for hit in hits:
        by_taxid[hit.s_taxid].append(hit)

    clusters: List[HitCluster] = []

    for taxid, group in by_taxid.items():
        group.sort(key=lambda h: h.q_pos1)
        current = HitCluster(probe_id=group[0].probe_id, taxid=taxid, hits=[group[0]])

        for hit in group[1:]:
            if hit.q_pos1 - current.end <= max_gap:
                current.hits.append(hit)
            else:
                clusters.append(current)
                current = HitCluster(probe_id=hit.probe_id, taxid=taxid, hits=[hit])

        clusters.append(current)

    return clusters


def filter_clusters_by_rank(
        clusters: List[HitCluster],
        rank: TaxonomicRank,
        threshold: ThresholdSet,
        stats: FilterStats,
        metadata: Dict[str, ProbeMetadata],
) -> List[HitCluster]:
    kept: List[HitCluster] = []

    for cluster in clusters:
        if cluster.deduplicated_hit_count < threshold.min_cluster_size:
            stats.filtered_isolated[rank] += len(cluster.hits)
            continue

        meta = metadata.get(cluster.probe_id)
        if meta is None:
            continue

        cluster.taxonomic_rank = rank
        cluster.evidence_level = classify_evidence(cluster, rank, threshold, meta)

        kept.append(cluster)
        stats.passed_clusters_by_rank[rank] += 1
        stats.clusters_by_evidence[cluster.evidence_level] += 1

    return kept


def detect_repetitive_probes(
        hits_by_probe: Dict[str, List[Hit]],
        taxonomy: NCBITaxonomy,
        target_taxid: int,
        max_taxa: int,
        min_severity: int,
) -> Set[str]:
    """Probes hitting many distinct distant taxa are low-complexity/repeat."""
    repetitive: Set[str] = set()

    for probe_id, hits in hits_by_probe.items():
        taxa: Set[int] = set()
        for hit in hits:
            if hit.length < 100 or hit.identity < 0.85:
                continue
            if not taxonomy.is_known(hit.s_taxid):
                continue
            rank = taxonomy.calculate_distance(target_taxid, hit.s_taxid)
            if RANK_SEVERITY.get(rank, 99) <= min_severity:
                taxa.add(hit.s_taxid)
                if len(taxa) > max_taxa:
                    break

        if len(taxa) > max_taxa:
            repetitive.add(probe_id)

    return repetitive


def coalesce_segments(segments: List[SupportSegment],
                      merge_gap: int) -> List[SupportSegment]:
    """Merge overlapping/adjacent segments of the same (probe, taxid).

    Needed when both sources are used, and when a probe carries several
    consecutive report blocks with the same taxon.
    """
    by_key: Dict[Tuple[str, int], List[SupportSegment]] = defaultdict(list)
    for seg in segments:
        by_key[(seg.probe_id, seg.taxid)].append(seg)

    merged_all: List[SupportSegment] = []

    for (_probe_id, _taxid), group in by_key.items():
        group.sort(key=lambda s: (s.start_in_probe, s.end_in_probe))
        cur = group[0]
        for nxt in group[1:]:
            if nxt.start_in_probe <= cur.end_in_probe + merge_gap:
                cur = SupportSegment(
                    probe_id=cur.probe_id,
                    taxid=cur.taxid,
                    start_in_probe=cur.start_in_probe,
                    end_in_probe=max(cur.end_in_probe, nxt.end_in_probe),
                    rank=min((cur.rank, nxt.rank),
                             key=lambda r: RANK_SEVERITY.get(r, 99)),
                    source="both" if cur.source != nxt.source else cur.source,
                    query_length=cur.query_length or nxt.query_length,
                    avg_identity=_wavg(cur.avg_identity, cur.covered,
                                       nxt.avg_identity, nxt.covered),
                    unique_bases=cur.covered + nxt.covered,
                    support=cur.support + nxt.support,
                    max_hit_length=max(cur.max_hit_length, nxt.max_hit_length),
                    fcs_score=max(s for s in (cur.fcs_score, nxt.fcs_score)
                                  if s is not None) if any(
                                      s is not None for s in (cur.fcs_score, nxt.fcs_score)
                                  ) else None,
                    fcs_div=cur.fcs_div or nxt.fcs_div,
                    cvg_by_div=max(s for s in (cur.cvg_by_div, nxt.cvg_by_div)
                                   if s is not None) if any(
                                       s is not None for s in (cur.cvg_by_div, nxt.cvg_by_div)
                                   ) else None,
                    cvg_by_tax=max(s for s in (cur.cvg_by_tax, nxt.cvg_by_tax)
                                   if s is not None) if any(
                                       s is not None for s in (cur.cvg_by_tax, nxt.cvg_by_tax)
                                   ) else None,
                    seg_len=cur.seg_len or nxt.seg_len,
                    evidence=_worse(cur.evidence, nxt.evidence),
                )
            else:
                merged_all.append(cur)
                cur = nxt
        merged_all.append(cur)

    return merged_all


def _wavg(v1: Optional[float], w1: int, v2: Optional[float], w2: int) -> Optional[float]:
    pairs = [(v, w) for v, w in ((v1, w1), (v2, w2)) if v is not None and w > 0]
    if not pairs:
        return v1 if v1 is not None else v2
    total = sum(w for _, w in pairs)
    return sum(v * w for v, w in pairs) / total if total else None


def _worse(a: Optional[EvidenceLevel],
           b: Optional[EvidenceLevel]) -> Optional[EvidenceLevel]:
    if a is None:
        return b
    if b is None:
        return a
    return a if EVIDENCE_PRIORITY[a] <= EVIDENCE_PRIORITY[b] else b


# ----------------------------------------------------------------------------
# Report -> SupportSegment
# ----------------------------------------------------------------------------

def segments_from_report(
        records: List[GXSegmentHit],
        metadata: Dict[str, ProbeMetadata],
        taxonomy: NCBITaxonomy,
        args: argparse.Namespace,
        stats: FilterStats,
        min_severity: int,
) -> List[Tuple[SupportSegment, ProbeMetadata]]:
    """Lift every usable report block to a genome-anchored SupportSegment."""
    out: List[Tuple[SupportSegment, ProbeMetadata]] = []
    stats.report_blocks = len(records)

    for rec in records:
        if rec.taxid == args.target_taxid:
            stats.report_target_blocks += 1
            continue

        if not taxonomy.is_known(rec.taxid):
            stats.filtered_unknown_taxonomy += 1
            if len(stats.unknown_taxid_examples) < 10:
                stats.unknown_taxid_examples.add(rec.taxid)
            continue

        meta = metadata.get(rec.probe_id)
        if meta is None:
            stats.metadata_missing += 1
            if len(stats.metadata_missing_ids) < 10:
                stats.metadata_missing_ids.add(rec.probe_id)
            continue

        if not rec.has_coords:
            stats.report_blocks_no_coords += 1
            continue

        rank = taxonomy.calculate_distance(args.target_taxid, rec.taxid)
        if rank == TaxonomicRank.SAME_SPECIES:
            continue
        if RANK_SEVERITY.get(rank, 99) > min_severity:
            stats.filtered_by_min_rank[rank] += 1
            continue

        threshold = THRESHOLDS.get(rank) or THRESHOLDS[TaxonomicRank.CROSS_PHYLUM]

        span = rec.seg_end - rec.seg_start + 1
        if span < threshold.min_length:
            stats.filtered_short[rank] += 1
            continue

        tax_cov = (rec.cvg_by_tax / rec.seg_len
                   if rec.cvg_by_tax is not None and rec.seg_len else None)
        # Report segments carry no identity, so cvg_by_tax/seg_len is the
        # only confidence signal and must be strong (>= report_min_coverage).
        cov_gate = (threshold.report_coverage if threshold.report_coverage is not None
                    else args.report_min_coverage)
        if tax_cov is None or tax_cov < cov_gate:
            stats.filtered_low_coverage[rank] += 1
            continue
        if threshold.min_score and (rec.score or 0) < threshold.min_score:
            stats.filtered_low_score[rank] += 1
            continue

        seg = SupportSegment(
            probe_id=rec.probe_id,
            taxid=rec.taxid,
            start_in_probe=rec.seg_start,
            end_in_probe=rec.seg_end,
            rank=rank,
            source="report",
            query_length=meta.sequence_length,
            avg_identity=None,
            unique_bases=tax_cov * span if tax_cov is not None else span,
            support=1,
            max_hit_length=span,
            fcs_score=rec.score,
            fcs_div=rec.div or None,
            cvg_by_div=rec.cvg_by_div,
            cvg_by_tax=rec.cvg_by_tax,
            seg_len=rec.seg_len,
        )

        if threshold.min_variant_overlap_bp > 0 and seg.overlap_with(meta) < threshold.min_variant_overlap_bp:
            stats.filtered_low_variant_overlap[rank] += 1
            continue
        if threshold.min_variant_overlap > 0:
            if seg.variant_coverage(meta) < threshold.min_variant_overlap:
                stats.filtered_low_variant_overlap[rank] += 1
                continue

        seg.evidence = classify_segment_evidence(seg, meta, rank, threshold)
        stats.passed_hits_by_rank[rank] += 1
        stats.clusters_by_evidence[seg.evidence] += 1
        stats.report_segments_kept += 1

        out.append((seg, meta))

    print(f"  {stats.report_segments_kept:,} report segments kept "
          f"({stats.report_blocks_no_coords:,} without coordinates, "
          f"{stats.report_target_blocks:,} target-taxon)", file=sys.stderr)
    return out


# ----------------------------------------------------------------------------
# Hits -> SupportSegment
# ----------------------------------------------------------------------------

def segments_from_hits(
        hits_by_probe: Dict[str, List[Hit]],
        metadata: Dict[str, ProbeMetadata],
        taxonomy: NCBITaxonomy,
        args: argparse.Namespace,
        stats: FilterStats,
        min_severity: int,
        review: bool = False,
) -> List[Tuple[SupportSegment, ProbeMetadata]]:
    """Cluster raw hits and convert the surviving clusters.

    fcs_score / fcs_div must already be attached per hit by load_hits();
    this function does not consult the report again.
    """

    print("\nDetecting repetitive probes...", file=sys.stderr)
    repetitive = detect_repetitive_probes(
        hits_by_probe, taxonomy, args.target_taxid,
        args.max_repeat_taxa, min_severity,
    )
    stats.filtered_repetitive = sum(len(hits_by_probe[p]) for p in repetitive)
    print(f"Found {len(repetitive):,} repetitive probes "
          f"({stats.filtered_repetitive:,} hits)", file=sys.stderr)

    print("Scanning hits for contamination clusters...", file=sys.stderr)


    out: List[Tuple[SupportSegment, ProbeMetadata]] = []
    total = len(hits_by_probe)

    for n, (probe_id, hits) in enumerate(hits_by_probe.items(), 1):
        if n % 5000 == 0:
            print(f"  {n:,}/{total:,} probes...", file=sys.stderr)

        if probe_id in repetitive:
            continue
        meta = metadata.get(probe_id)
        if meta is None:
            continue

        hits_by_rank = filter_hits_by_rank(
            hits, args.target_taxid, taxonomy, THRESHOLDS, stats, min_severity, metadata
        )
        if not hits_by_rank:
            continue

        for rank, rank_hits in hits_by_rank.items():
            threshold = THRESHOLDS[rank]
            if review and rank in (TaxonomicRank.CROSS_DOMAIN, TaxonomicRank.CROSS_KINGDOM,
                                    TaxonomicRank.CROSS_PHYLUM):
                threshold = replace(threshold, min_cluster_size=1)
            clusters = cluster_hits(rank_hits, threshold.max_cluster_gap)
            clusters = filter_clusters_by_rank(clusters, rank, threshold, stats, metadata)
            for cluster in clusters:
                out.append((cluster.to_segment(rank), meta))

    return out


# ----------------------------------------------------------------------------
# SupportSegment -> genome intervals
# ----------------------------------------------------------------------------

def merge_intervals(intervals: List[Tuple[int, int]], merge_gap: int) -> List[Tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals, key=lambda x: x[0])
    merged = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= merged[-1][1] + merge_gap:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]

def build_intervals_from_segments(
        segments: List[Tuple[SupportSegment, ProbeMetadata]],
        merge_gap: int,
        taxonomy: NCBITaxonomy,
) -> List[ContaminationInterval]:
    """Lift probe coordinates to genome coordinates, then merge per (chrom, taxid).

    probe-internal 1-based inclusive -> genome coordinate via probed_to_genome().
    """
    # (chrom, taxid) -> (genome_start, genome_end, segment, meta)
    grouped: Dict[Tuple[str, int], List[Tuple[int, int, SupportSegment, ProbeMetadata]]] = \
        defaultdict(list)

    for seg, meta in segments:
        lifted = lift_to_genome_span(meta, seg.start_in_probe, seg.end_in_probe)
        if lifted is None:
            continue
        g_start, g_end = lifted
        if g_end < g_start:
            g_start, g_end = g_end, g_start
        grouped[(meta.chrom, seg.taxid)].append((g_start, g_end, seg, meta))

    intervals: List[ContaminationInterval] = []

    for (chrom, taxid), entries in grouped.items():
        merged = merge_intervals([(s, e) for s, e, _, _ in entries], merge_gap)

        for m_start, m_end in merged:
            contributing = [t for t in entries if t[0] <= m_end and t[1] >= m_start]
            if not contributing:
                continue

            total_weight = sum(seg.covered for _, _, seg, _ in contributing)
            if total_weight <= 0:
                continue

            identity_pairs = [(seg.avg_identity, seg.covered)
                              for _, _, seg, _ in contributing
                              if seg.avg_identity is not None]
            id_weight = sum(w for _, w in identity_pairs)
            weighted_identity = (sum(v * w for v, w in identity_pairs) / id_weight
                                 if id_weight > 0 else 0.0)

            samples: Set[str] = set()
            variants: Set[str] = set()
            evidences: List[EvidenceLevel] = []
            ranks: List[TaxonomicRank] = []
            fcs_scores: List[int] = []
            fcs_divs: List[str] = []
            covered = 0
            sources: Set[str] = set()

            # Distinct probes, not distinct segments: a report and a hit cluster
            # for the same probe are one piece of evidence, not two.
            probe_ids: Set[str] = set()

            for _, _, seg, meta in contributing:
                probe_ids.add(seg.probe_id)
                sources.add(seg.source)

                for s in meta.sample.split(","):
                    s = s.strip()
                    if s and s != ".":
                        samples.add(s)
                for v in meta.variant_list.split(";"):
                    v = v.strip()
                    if v and v != ".":
                        variants.add(v)

                if seg.evidence is not None:
                    evidences.append(seg.evidence)
                ranks.append(seg.rank)
                if seg.fcs_score is not None:
                    fcs_scores.append(seg.fcs_score)
                if seg.fcs_div:
                    fcs_divs.append(seg.fcs_div)
                covered += seg.covered

            intervals.append(ContaminationInterval(
                chrom=chrom,
                start=m_start,
                end=m_end,
                taxid=taxid,
                taxon_name=taxonomy.get_name(taxid),
                rank=min(ranks, key=lambda r: RANK_SEVERITY.get(r, 99)),
                evidence=(min(evidences, key=lambda e: EVIDENCE_PRIORITY[e])
                          if evidences else EvidenceLevel.LOW),
                probe_count=len(probe_ids),
                cluster_count=len(contributing),
                span_length=m_end - m_start + 1,
                covered_bases=covered,
                avg_identity=weighted_identity,
                max_fcs_score=max(fcs_scores) if fcs_scores else None,
                fcs_div=Counter(fcs_divs).most_common(1)[0][0] if fcs_divs else None,
                samples=samples,
                variant_ids=variants,
            ))

    return intervals


# ----------------------------------------------------------------------------
# Orchestration
# ----------------------------------------------------------------------------

def analyze_contamination(
        hits_by_probe: Dict[str, List[Hit]],
        metadata: Dict[str, ProbeMetadata],
        taxonomy: NCBITaxonomy,
        args: argparse.Namespace,
        stats: FilterStats,
        report_records: Optional[List[GXSegmentHit]] = None,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    min_severity = RANK_SEVERITY[MIN_RANK_MAP[args.min_rank]]

    report_index = GXReportIndex(report_records) if report_records else None
    if report_index:
        print(f"Indexed report segments for {len(report_index):,} probes", file=sys.stderr)

    segments: List[Tuple[SupportSegment, ProbeMetadata]] = []

    use_hits = args.method in ("hits", "both")
    use_report = args.method in ("report", "both") and bool(report_records)

    if args.method == "report" and not report_records:
        print("ERROR: --method report requires --preanalysis.", file=sys.stderr)
        sys.exit(1)

    if use_report:
        print("\nExtracting segments from FCS-GX report...", file=sys.stderr)
        segments.extend(segments_from_report(
            report_records, metadata, taxonomy, args, stats, min_severity))

    if use_hits:
        if not hits_by_probe:
            print("WARNING: --method includes hits but no hits were loaded.",
                  file=sys.stderr)
        segments.extend(segments_from_hits(
            hits_by_probe, metadata, taxonomy, args, stats, min_severity))

    # Same (probe, taxid) coming from both sources: one segment, not two.
    if args.method == "both" and segments:
        before = len(segments)
        meta_by_probe: Dict[str, ProbeMetadata] = {}
        flat: List[SupportSegment] = []
        for seg, meta in segments:
            flat.append(seg)
            meta_by_probe[seg.probe_id] = meta
        flat = coalesce_segments(flat, merge_gap_after_probe_dedup(args))
        segments = [(s, meta_by_probe[s.probe_id]) for s in flat
                    if s.probe_id in meta_by_probe]
        print(f"Coalesced {before:,} -> {len(segments):,} segments "
              f"(same probe+taxid from both sources)", file=sys.stderr)

    print(f"\nTotal support segments: {len(segments):,}", file=sys.stderr)
    if segments:
        by_src = Counter(s.source for s, _ in segments)
        print("  by source: " + ", ".join(f"{k}={v:,}" for k, v in sorted(by_src.items())),
              file=sys.stderr)

    # ---- per-cluster rows -------------------------------------------------
    cluster_rows: List[Dict[str, Any]] = []
    sample_hits: Dict[str, Dict[str, Dict[int, List[Tuple[int, int]]]]] = \
        defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    contam_taxa: Counter = Counter()
    contam_by_rank: Dict[TaxonomicRank, Counter] = defaultdict(Counter)
    contam_by_evidence: Dict[EvidenceLevel, Counter] = defaultdict(Counter)
    flagged_probes: Set[str] = set()
    variant_probes: Set[str] = set()

    for seg, meta in segments:
        lifted = lift_to_genome_span(meta, seg.start_in_probe, seg.end_in_probe)
        if lifted is None:
            continue  # hit lies only in flank / reference sequence
        contam_taxa[seg.taxid] += 1
        contam_by_rank[seg.rank][seg.taxid] += 1
        if seg.evidence is not None:
            contam_by_evidence[seg.evidence][seg.taxid] += 1

        overlap = seg.overlap_with(meta)
        if overlap > 0:
            variant_probes.add(seg.probe_id)
        if seg.evidence is not None and seg.evidence != EvidenceLevel.LOW:
            flagged_probes.add(seg.probe_id)

        genome_start, genome_end = lifted

        if meta.sample and meta.sample != ".":
            for s in meta.sample.split(","):
                s = s.strip()
                if s:
                    sample_hits[s][meta.chrom][seg.taxid].append(
                        (genome_start, genome_end))

        cluster_rows.append({
            "probe_id": seg.probe_id,
            "chrom": meta.chrom,
            "probe_start": meta.probe_start,
            "probe_end": meta.probe_end,
            "probe_type": meta.probe_type,
            "sample": meta.sample,
            "haplotype": meta.haplotype,
            "variant_count": meta.variant_count,
            "variant_list": meta.variant_list,
            "source": seg.source,
            "segment_in_probe": f"{seg.start_in_probe}..{seg.end_in_probe}",
            "cluster_start_in_probe": seg.start_in_probe,
            "cluster_end_in_probe": seg.end_in_probe,
            "genome_start": genome_start,
            "genome_end": genome_end,
            "cluster_span": seg.span,
            "unique_bases": seg.unique_bases,
            "cluster_size": seg.support,
            "raw_hit_count": seg.support,
            "avg_identity": (round(seg.avg_identity, 4)
                             if seg.avg_identity is not None else ""),
            "max_hit_length": seg.max_hit_length,
            "query_coverage": round(seg.coverage, 4),
            "variant_overlap": overlap,
            "variant_coverage": round(seg.variant_coverage(meta), 4),
            "cvg_by_div": seg.cvg_by_div if seg.cvg_by_div is not None else "",
            "cvg_by_tax": seg.cvg_by_tax if seg.cvg_by_tax is not None else "",
            "seg_len": seg.seg_len if seg.seg_len is not None else "",
            "s_taxid": seg.taxid,
            "s_name": taxonomy.get_name(seg.taxid),
            "rank": seg.rank.value,
            "evidence": seg.evidence.value if seg.evidence else "",
            "fcs_score": seg.fcs_score if seg.fcs_score is not None else "",
            "fcs_score_scaled": (round(seg.scaled_fcs_score, 3)
                                 if seg.scaled_fcs_score is not None else ""),
            "fcs_div": seg.fcs_div or "",
        })

    cluster_rows.sort(key=lambda r: (r["chrom"], r["genome_start"], r["s_taxid"]))
    print(f"Segments: {len(cluster_rows):,} covering {len(flagged_probes):,} flagged probes",
          file=sys.stderr)

    # ---- merged intervals -------------------------------------------------
    print("\nBuilding merged genome intervals...", file=sys.stderr)
    intervals = build_intervals_from_segments(segments, args.merge_gap, taxonomy)

    interval_rows = []
    for iv in intervals:
        interval_rows.append({
            "chrom": iv.chrom,
            "start": iv.start,
            "end": iv.end,
            "span_length": iv.span_length,
            "covered_bases": int(round(iv.covered_bases)),
            "coverage_fraction": round(min(1.0, iv.covered_bases / iv.span_length), 4)
                                 if iv.span_length else 0.0,
            "s_taxid": iv.taxid,
            "s_name": iv.taxon_name,
            "rank": iv.rank.value,
            "evidence": iv.evidence.value,
            "probe_count": iv.probe_count,
            "segment_count": iv.cluster_count,
            "avg_identity": round(iv.avg_identity, 4),
            "max_fcs_score": iv.max_fcs_score if iv.max_fcs_score is not None else "",
            "fcs_div": iv.fcs_div or "",
            "samples": ",".join(sorted(iv.samples)),
            "sample_count": len(iv.samples),
            "variant_count": len(iv.variant_ids),
            "variant_ids": ",".join(sorted(iv.variant_ids)[:20]),
        })

    interval_rows.sort(key=lambda r: (
        EVIDENCE_PRIORITY[EvidenceLevel(r["evidence"])],
        RANK_SEVERITY[TaxonomicRank(r["rank"])],
        r["chrom"], r["start"],
    ))
    print(f"Merged into {len(interval_rows):,} genome intervals", file=sys.stderr)

    # ---- sample-level intervals -------------------------------------------
    sample_rows = []
    for sample, chrom_map in sample_hits.items():
        for chrom, taxid_map in chrom_map.items():
            for taxid, coords in taxid_map.items():
                for m_start, m_end in merge_intervals(coords, args.merge_gap):
                    sample_rows.append({
                        "sample": sample,
                        "chrom": chrom,
                        "start": m_start,
                        "end": m_end,
                        "span_length": m_end - m_start + 1,
                        "s_taxid": taxid,
                        "s_name": taxonomy.get_name(taxid),
                        "supporting_intervals": sum(
                            1 for s, e in coords if s <= m_end and e >= m_start),
                    })

    sample_rows.sort(key=lambda r: (r["sample"], r["chrom"], r["start"]))

    summary = {
        "method": args.method,
        "report_records": len(report_records or []),
        "total_probes_with_hits": len(hits_by_probe),
        "probes_with_contamination": len(flagged_probes),
        "probes_with_variant_contamination": len(variant_probes),
        "total_clusters": len(cluster_rows),
        "total_intervals": len(interval_rows),
        "total_samples": len(sample_hits),
        "top_taxa": contam_taxa.most_common(20),
        "by_rank": {r.value: dict(c) for r, c in contam_by_rank.items()},
        "by_evidence": {e.value: dict(c) for e, c in contam_by_evidence.items()},
    }

    # per-sample aggregation (sample -> intervals/span/taxa) for the summary
    per_sample = {}
    for r in sample_rows:
        s = r["sample"]
        if s not in per_sample:
            per_sample[s] = {"intervals": 0, "span": 0, "taxa": Counter()}
        per_sample[s]["intervals"] += 1
        per_sample[s]["span"] += r["span_length"]
        per_sample[s]["taxa"][(r["s_taxid"], r["s_name"])] += 1
    summary["per_sample"] = per_sample

    return cluster_rows, interval_rows, sample_rows, summary


def merge_gap_after_probe_dedup(args: argparse.Namespace) -> int:
    """Gap used when coalescing segments of the same probe from both sources.

    Within a probe we want anything that touches or nearly touches to become
    one segment; the genome-level --merge-gap is a different scale entirely.
    """
    return getattr(args, "probe_coalesce_gap", 50)


# ----------------------------------------------------------------------------
# Writers
# ----------------------------------------------------------------------------

CLUSTER_COLUMNS = [
    "probe_id", "chrom", "probe_start", "probe_end", "probe_type",
    "sample", "haplotype", "variant_count", "variant_list", "source",
    "segment_in_probe", "cluster_start_in_probe", "cluster_end_in_probe",
    "genome_start", "genome_end", "cluster_span", "unique_bases",
    "cluster_size", "raw_hit_count", "avg_identity", "max_hit_length",
    "query_coverage", "variant_overlap", "variant_coverage",
    "cvg_by_div", "cvg_by_tax", "seg_len",
    "s_taxid", "s_name", "rank", "evidence",
    "fcs_score", "fcs_score_scaled", "fcs_div",
]

INTERVAL_COLUMNS = [
    "chrom", "start", "end", "span_length", "covered_bases", "coverage_fraction",
    "s_taxid", "s_name", "rank", "evidence", "probe_count", "segment_count",
    "avg_identity", "max_fcs_score", "fcs_div",
    "samples", "sample_count", "variant_count", "variant_ids",
]

SAMPLE_COLUMNS = [
    "sample", "chrom", "start", "end", "span_length",
    "s_taxid", "s_name", "supporting_intervals",
]


def write_tsv(rows: List[Dict[str, Any]], columns: List[str], path: str):
    with open_text_output(path) as fh:
        fh.write("\t".join(columns) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")
    print(f"Wrote {len(rows):,} rows -> {path}", file=sys.stderr)


def write_summary(summary: Dict[str, Any], interval_rows: List[Dict[str, Any]],
                  stats: FilterStats, args: argparse.Namespace,
                  taxonomy: NCBITaxonomy, path: str, elapsed: float):
    with open_text_output(path) as fh:
        def w(line=""):
            fh.write(line + "\n")

        w("=" * 80)
        w("FCS-GX Contamination Analysis Summary (v2.2)")
        w("=" * 80)
        w(f"Target taxid:        {args.target_taxid} "
          f"({taxonomy.get_name(args.target_taxid)})")
        w(f"Method:              {summary['method']}")
        w(f"Min rank reported:   {args.min_rank}")
        w(f"Merge gap:           {args.merge_gap:,} bp")
        w(f"Runtime:             {elapsed:.1f}s")
        w()

        w("-" * 80)
        w("Inputs")
        w("-" * 80)
        w(f"Report records loaded:               {summary['report_records']:,}")
        w(f"  report lines:                      {stats.report_lines:,}")
        w(f"  segment-hit blocks:                {stats.report_blocks:,}")
        w(f"  blocks without '~~start..end':     {stats.report_blocks_no_coords:,}")
        w(f"  target-taxon blocks:               {stats.report_target_blocks:,}")
        w(f"  segments kept:                     {stats.report_segments_kept:,}")
        w(f"Unparsable report lines:             {stats.report_lines_bad:,}")
        w()

        w("-" * 80)
        w("Hit filtering")
        w("-" * 80)
        w(f"Total hits read:                     {stats.total_hits:,}")
        w(f"  target-taxon hits (dropped):       {stats.target_hits:,}")
        w(f"  non-target hits:                   {stats.non_target_hits:,}")
        w(f"  unknown taxid (0 / unparsable):    {stats.filtered_unknown:,}")
        w(f"  taxid absent from nodes.dmp:       {stats.filtered_unknown_taxonomy:,}")
        w(f"  hits on probes w/o metadata:       {stats.metadata_missing:,}")
        w(f"  hits on repetitive probes:         {stats.filtered_repetitive:,}")
        if stats.unknown_taxid_examples:
            w(f"  example unknown taxids:            "
              f"{', '.join(str(t) for t in sorted(stats.unknown_taxid_examples))}")
        w()

        w("Hits removed by min-rank:")
        if not stats.filtered_by_min_rank:
            w("  (none)")
        for rank, count in sorted(stats.filtered_by_min_rank.items(),
                                  key=lambda kv: RANK_SEVERITY.get(kv[0], 99)):
            w(f"  {rank.value:<16} {count:>12,}")
        w()

        w("Hits removed by per-hit thresholds:")
        all_ranks = set(stats.filtered_short) | set(stats.filtered_low_identity) | \
            set(stats.filtered_low_coverage) | set(stats.filtered_low_score) | \
            set(stats.filtered_low_variant_overlap)
        if not all_ranks:
            w("  (none)")
        for rank in sorted(all_ranks, key=lambda r: RANK_SEVERITY.get(r, 99)):
            w(f"  {rank.value:<16} short={stats.filtered_short.get(rank, 0):>9,} "
              f"low_id={stats.filtered_low_identity.get(rank, 0):>9,} "
              f"low_cov={stats.filtered_low_coverage.get(rank, 0):>9,} "
              f"low_score={stats.filtered_low_score.get(rank, 0):>8,} "
              f"low_var={stats.filtered_low_variant_overlap.get(rank, 0):>9,}")
        w()

        w("Hits surviving per rank:")
        if not stats.passed_hits_by_rank:
            w("  (none)")
        for rank, count in sorted(stats.passed_hits_by_rank.items(),
                                  key=lambda kv: RANK_SEVERITY.get(kv[0], 99)):
            w(f"  {rank.value:<16} {count:>12,} segments/hits")
        w()

        w("-" * 80)
        w("Results")
        w("-" * 80)
        w(f"Probes with any non-target hit:      {summary['total_probes_with_hits']:,}")
        w(f"Probes with contamination segments:  {summary['probes_with_contamination']:,}")
        w(f"  ...overlapping a variant region:   "
          f"{summary['probes_with_variant_contamination']:,}")
        w(f"Total support segments:              {summary['total_clusters']:,}")
        w(f"Total merged genome intervals:       {summary['total_intervals']:,}")
        w(f"Samples with contamination:          {summary['total_samples']:,}")
        w()

        w("Segments by evidence level:")
        for level in EvidenceLevel:
            count = stats.clusters_by_evidence.get(level, 0)
            w(f"  {level.value:<8} {count:>10,}")
        w()

        w("Intervals by evidence level:")
        ev_counts = Counter(r["evidence"] for r in interval_rows)
        if not ev_counts:
            w("  (none)")
        for level in EvidenceLevel:
            if level.value in ev_counts:
                w(f"  {level.value:<8} {ev_counts[level.value]:>10,}")
        w()

        w("Top contaminating taxa (by segment count):")
        if not summary["top_taxa"]:
            w("  (none)")
        for taxid, count in summary["top_taxa"]:
            w(f"  {taxid:>10}  {taxonomy.get_name(taxid)[:50]:<50} {count:>8,} segments")
        w()

        w("Per-sample contamination:")
        per_sample = summary.get("per_sample")
        if not per_sample:
            w("  (none)")
        for sample, info in sorted(per_sample.items()):
            w(f"  {sample}: {info['intervals']:,} intervals, "
              f"{info['span']:,} bp total span")
            for (taxid, name), cnt in info["taxa"].most_common():
                w(f"    {taxid:>10}  {str(name)[:50]:<50} {cnt:>8,} segments")
            w()

        w("-" * 80)
        w("Diagnostics")
        w("-" * 80)
        if summary["total_clusters"] == 0:
            w("No segments survived. Most likely causes, in order:")
            w("  1) --min-rank too strict for the taxa present "
              "(human pangenome: use cross_kingdom).")
            w("  2) Thresholds too strict: check the per-hit rejection counts above.")
            w("  3) VCF has no phased genotypes, so probe construction produced"
              " few/no variant-anchored probes.")
            w("  4) Target taxid wrong: target hits were dropped as self-matches.")
            w("  5) --method report but the seq-id has no '~~start..end' range,")
            w("     so coordinates cannot be lifted; use --method both.")
            w()

        w("Verification checklist for report-driven runs:")
        w("  * every genome_start/genome_end should satisfy")
        w("       probe_start <= genome_start <= genome_end <= probe_end")
        w("    if not, metadata probe_start is probably 0-based -> drop")
        w("    --probe-start-is-zero-based (or add it).")
        w("  * genome_end - genome_start + 1 must equal cluster_span.")
        w("  * a probe with several report lines must appear several times with")
        w("    disjoint segment_in_probe ranges.")
        w()

        w("Output files:")
        w(f"  clusters:  {args.output_clusters}")
        w(f"  intervals: {args.output_intervals}")
        w(f"  samples:   {args.output_samples}")
        w(f"  summary:   {args.summary}")
        w()
        w("Priority order: HIGH -> MEDIUM -> LOW.")
        w("Use intervals.tsv for IoU evaluation against truth intervals.")
        w("Note: span_length includes gaps; covered_bases is actual coverage.")


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Analyze FCS-GX output to find contamination in pangenome probes.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--metadata", required=True,
                   help="Probe metadata TSV(.gz) from vcf_to_fcs_gx_probes.py")
    p.add_argument("--hits", default=None,
                   help="FCS-GX hits TSV: probe_id, q_pos1, s_taxid, s_id, "
                        "s_pos1, length, ?, mismatches. Required for "
                        "--method hits/both.")
    p.add_argument("--preanalysis", default=None,
                   help="FCS-GX gx_out_report.tsv. Parsed per SEGMENT; required "
                        "for --method report/both.")
    p.add_argument("--method", default="both",
                   choices=["hits", "report", "both"],
                   help="Evidence source. 'report' uses the segment boundaries "
                        "FCS-GX itself chose (most faithful to the tool's call); "
                        "'hits' reconstructs segments from alignments; 'both' "
                        "uses both and merges per probe.")
    p.add_argument("--target-taxid", type=int, default=9606,
                   help="Taxid of the reference organism (self-hits are dropped).")
    p.add_argument("--taxonomy-dir", required=True,
                   help="Directory with nodes.dmp / names.dmp / division.dmp")
    p.add_argument("--min-rank", default="cross_kingdom",
                   choices=list(MIN_RANK_MAP),
                   help="Closest rank allowed in the report. Human pangenome: "
                        "'cross_kingdom' keeps fungi/bacteria/viruses and drops "
                        "primate/mammal conservation noise; 'cross_domain' keeps "
                        "bacteria/viruses only.")
    p.add_argument("--merge-gap", type=int, default=1000,
                   help="Max gap (bp) when merging probe segments into genome "
                        "intervals. Keep >= the --block-gap used for probe building.")
    p.add_argument("--thresholds", default="",
                   help="per-rank TSV. min_coverage sets the report fraction and also "
                        "the hit fraction unless min_hit_coverage is provided")
    p.add_argument("--min-variant-overlap-bp", type=int, default=None,
                   help="Minimum variant overlap for all ranks (per-rank TSV takes precedence)")
    p.add_argument("--report-min-coverage", type=float, default=0.5,
                   help="Minimum cvg_by_tax/seg_len for report-derived segments. "
                        "Report segments carry no identity, so this strong coverage "
                        "gate is the main false-positive filter (0.5 = 50%%).")
    p.add_argument("--probe-coalesce-gap", type=int, default=50,
                   help="Max gap (bp, within one probe) when coalescing the same "
                        "taxon coming from both --hits and --preanalysis.")
    p.add_argument("--probe-start-is-zero-based", action="store_true",
                   help="Set if metadata probe_start uses BED 0-based coordinates. "
                        "Changes coordinate lifting only.")
    p.add_argument("--max-repeat-taxa", type=int, default=50,
                   help="A probe hitting more than this many distinct distant taxa "
                        "is treated as repetitive/low-complexity.")
    p.add_argument("--max-accessions-per-probe", type=int, default=200,
                   help="Hard memory guard: probes with >4x this many raw hits are dropped.")
    p.add_argument("--report-debug", type=int, default=0,
                   help="Print the parsed structure of the first N report lines.")
    p.add_argument("--output-clusters", required=True)
    p.add_argument("--output-review", help="additional LOW probe matches for manual review")
    p.add_argument("--output-intervals", required=True)
    p.add_argument("--output-samples", required=True)
    p.add_argument("--summary", required=True)
    return p


def validate_args(args: argparse.Namespace, parser: argparse.ArgumentParser):
    if args.method in ("hits", "both") and not args.hits:
        parser.error(f"--method {args.method} requires --hits")
    if args.method in ("report", "both") and not args.preanalysis:
        parser.error(f"--method {args.method} requires --preanalysis "
                     f"(the gx_out_report.tsv with '~~start..end' seq-ids)")
    if args.merge_gap < 0:
        parser.error("--merge-gap must be >= 0")
    if args.probe_coalesce_gap < 0:
        parser.error("--probe-coalesce-gap must be >= 0")


def single_support_review(formal, hits, metadata, taxonomy, args):
    """Keep newly detected probes separate. Each probe ID has one carrier set."""
    present = {row["probe_id"] for row in formal}
    remaining = {k: v for k, v in hits.items() if k not in present}
    severity = RANK_SEVERITY[MIN_RANK_MAP[args.min_rank]]
    candidates = []
    if args.method == "report":
        return candidates
    for seg, meta in segments_from_hits(remaining, metadata, taxonomy, args,
                                        FilterStats(), severity, review=True):
        if seg.support != 1 or lift_to_genome_span(meta, seg.start_in_probe, seg.end_in_probe) is None:
            continue
        candidates.append(dict(probe_id=seg.probe_id, sample=meta.sample, evidence="LOW",
                               start_in_probe=seg.start_in_probe, end_in_probe=seg.end_in_probe,
                               s_taxid=seg.taxid, rank=seg.rank.value, support=seg.support,
                               fcs_score=seg.fcs_score if seg.fcs_score is not None else ""))
    return candidates


def main():
    parser = build_parser()
    args = parser.parse_args()
    validate_args(args, parser)
    if args.min_variant_overlap_bp is not None:
        if args.min_variant_overlap_bp < 0:
            parser.error("--min-variant-overlap-bp must be >= 0")
        for rank, base in THRESHOLDS.items():
            THRESHOLDS[rank] = replace(base, min_variant_overlap_bp=args.min_variant_overlap_bp)
    if not 0 <= args.report_min_coverage <= 1:
        parser.error("--report-min-coverage must lie in [0, 1]")
    if args.thresholds:
        try:
            load_thresholds(args.thresholds)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))

    global PROBE_COORD_OFFSET
    PROBE_COORD_OFFSET = 0 if args.probe_start_is_zero_based else -1

    start = time.time()

    print("=" * 80, file=sys.stderr)
    print("FCS-GX Contamination Analysis v2.2", file=sys.stderr)
    print(f"  method={args.method}  coordinate_offset={PROBE_COORD_OFFSET}",
          file=sys.stderr)
    print("=" * 80, file=sys.stderr)

    taxonomy = NCBITaxonomy(args.taxonomy_dir)
    metadata = load_metadata(args.metadata)

    stats = FilterStats()

    report_records: List[GXSegmentHit] = []
    if args.preanalysis:
        report_records = load_gx_report(
            args.preanalysis,
            debug=args.report_debug,
            stats=stats,
        )

    hits_by_probe: Dict[str, List[Hit]] = {}
    if args.hits:
        validate_hits_format(args.hits)
        hits_by_probe = load_hits(
            args.hits,
            args.target_taxid,
            metadata,
            stats,
            report_records=report_records,
            max_accessions_per_probe=args.max_accessions_per_probe,
        )
        if not hits_by_probe:
            print("\nWARNING: no usable hits after loading. Check --hits and "
                  "--target-taxid.", file=sys.stderr)

    if not hits_by_probe and not report_records:
        print("\nERROR: nothing to analyse (no hits and no report records).",
              file=sys.stderr)
        sys.exit(1)

    cluster_rows, interval_rows, sample_rows, summary = analyze_contamination(
        hits_by_probe, metadata, taxonomy, args, stats,
        report_records=report_records,
    )

    print("\nWriting reports...", file=sys.stderr)
    if args.output_review:
        candidates = single_support_review(cluster_rows, hits_by_probe, metadata, taxonomy, args)
        write_tsv(candidates, ["probe_id", "sample", "evidence", "start_in_probe", "end_in_probe",
                               "s_taxid", "rank", "support", "fcs_score"], args.output_review)
    write_tsv(cluster_rows, CLUSTER_COLUMNS, args.output_clusters)
    write_tsv(interval_rows, INTERVAL_COLUMNS, args.output_intervals)
    write_tsv(sample_rows, SAMPLE_COLUMNS, args.output_samples)

    elapsed = time.time() - start
    write_summary(
        summary, interval_rows, stats, args, taxonomy, args.summary, elapsed,
    )

    print(f"\nAnalysis complete in {elapsed:.1f}s", file=sys.stderr)
    print(f"  Clusters:  {args.output_clusters} ({len(cluster_rows):,})",
          file=sys.stderr)
    print(f"  Intervals: {args.output_intervals} ({len(interval_rows):,})",
          file=sys.stderr)
    print(f"  Samples:   {args.output_samples} ({len(sample_rows):,})",
          file=sys.stderr)
    print(f"  Summary:   {args.summary}", file=sys.stderr)


if __name__ == "__main__":
    main()
