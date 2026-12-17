"""Metadata schema and validation.

The metadata file is the contract between a submitter and pgqc.  Everything
that cannot be derived from the graph itself — which species, which sample names
are expected, which assemblies belong to which haplotype — has to be declared
here, because the graph only says what is *in* it, not what was *meant* to be in
it.  Catching a mismatch before any heavy step runs is the whole point of
``pgqc validate``.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional, Tuple

try:
    import yaml
except ImportError as exc:                              # pragma: no cover
    raise ImportError("pgqc needs PyYAML") from exc

from .naming import PathScheme, scheme_from_metadata

SCHEMA_VERSION = 1


class MetadataError(ValueError):
    """The metadata file is missing a required field or is malformed."""


#: ``C:`` / ``C:/`` / ``C:\`` — a Windows drive prefix.
_DRIVE = re.compile(r"^[A-Za-z]:[\\/]")


def _is_absolute_any_platform(p: str) -> bool:
    """True for a path that is absolute on *either* POSIX or Windows.

    ``os.path.isabs`` answers only for the platform it runs on, and the two
    disagree: on POSIX ``C:/abs/graph.gfa`` is relative, and since Python 3.13
    ``ntpath.isabs("/abs/graph.gfa")`` is False as well (a single leading slash is
    drive-relative, not absolute).  A metadata file written on Windows is
    routinely read on a cluster and vice versa, so either answer alone silently
    joins the path onto the metadata directory and produces a path that exists
    nowhere -- reported much later as "graph file missing" instead of as a path
    problem.

    The rule is therefore spelled out rather than delegated, so the answer does
    not depend on the host:

    * leading ``/``            POSIX absolute (and Windows drive-relative)
    * ``X:\\`` / ``X:/``        Windows drive-absolute
    * leading ``\\\\``          UNC share
    """
    if not p:
        return False
    if p[0] in "/\\":
        return True
    return bool(_DRIVE.match(p))


@dataclass
class Sample:
    name: str
    ploidy: Optional[int] = None
    haplotypes: List[str] = field(default_factory=list)
    assembly: Dict[str, str] = field(default_factory=dict)
    # ── submission metadata ───────────────────────────────────────────────
    biosample_accession: str = ""
    haplotype_bioproject: str = ""
    assembly_md5: Dict[str, str] = field(default_factory=dict)
    #: Explicit GWH ``Assembly name`` per haplotype.  Absent means pgqc derives
    #: ``<name>.hap<hap>``, which always carries a template-legal suffix.
    assembly_name: Dict[str, str] = field(default_factory=dict)
    #: GCA/GCF accession of the assembly, from the ``samples.file`` manifest.
    assembly_accession: str = ""

    @property
    def has_assembly(self) -> bool:
        return bool(self.assembly)


@dataclass
class Metadata:
    """Parsed metadata.  Paths are resolved relative to the metadata file."""

    path: str
    schema_version: int = SCHEMA_VERSION
    species_name: str = ""
    taxid: Optional[int] = None
    graph_file: str = ""
    graph_format: str = "auto"
    build_method: str = ""
    build_version: str = ""
    reference_name: Optional[str] = None
    reference_fasta: Optional[str] = None
    naming_scheme: str = "pansn"
    naming_regex: Optional[str] = None
    samples: List[Sample] = field(default_factory=list)
    organelle_contigs: List[str] = field(default_factory=list)
    sex_chromosomes: List[str] = field(default_factory=list)
    unplaced_prefixes: List[str] = field(default_factory=list)
    samples_file: Optional[str] = None

    # ── submission metadata (spec v2) ────────────────────────────────────────
    # Declared by the submitter; not needed for the QC modules themselves, but
    # required for a GWH submission and checked by ``pgqc validate``.
    graph_file_md5: str = ""
    graph_compression: str = ""
    graph_path_lines: str = ""          # P | W | None
    graph_build_parameters: str = ""
    graph_gbz_index: str = ""
    graph_clip: bool = False
    graph_toolchain: str = ""
    graph_deconstruct_vcf: str = ""
    graph_deconstruct_vcf_md5: str = ""
    reference_fasta_md5: str = ""
    #: ``None`` when the metadata has no ``submission:`` block: that is how a
    #: QC run is distinguished from an intended submission.
    submission: Optional[Any] = None

    # ── derived ──────────────────────────────────────────────────────────
    def scheme(self) -> PathScheme:
        return PathScheme(self.naming_scheme, self.naming_regex)

    @property
    def has_reference(self) -> bool:
        return bool(self.reference_name)

    @property
    def sample_names(self) -> List[str]:
        return [s.name for s in self.samples]

    @property
    def any_assembly(self) -> bool:
        return any(s.has_assembly for s in self.samples)

    def resolve(self, p: Optional[str]) -> Optional[str]:
        """Resolve ``p`` against the directory holding the metadata file.

        Absolute paths are returned unchanged, including a Windows drive path such
        as ``C:/abs/graph.gfa`` read on Linux: ``os.path.isabs`` says False there,
        so without the explicit check the path would be silently joined onto the
        metadata directory and every later existence test would look in the wrong
        place.  A UNC path (``\\\\server\\share``) is treated the same way.
        """
        if not p:
            return None
        if _is_absolute_any_platform(p):
            return p
        return os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(self.path)), p))

    def assembly_paths(self) -> Dict[str, Dict[str, str]]:
        """``{sample: {hap: resolved_path}}`` for every declared assembly."""
        out: Dict[str, Dict[str, str]] = {}
        for s in self.samples:
            if s.assembly:
                out[s.name] = {h: self.resolve(p) for h, p in s.assembly.items()}
        return out

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _as_list(v: Any) -> List[str]:
    if v is None:
        return []
    if isinstance(v, str):
        return [x.strip() for x in v.split(",") if x.strip()]
    return [str(x) for x in v]


def _parse_samples(raw: Any, base: str) -> List[Sample]:
    out: List[Sample] = []
    for item in raw or []:
        if isinstance(item, str):
            out.append(Sample(name=item))
            continue
        if not isinstance(item, dict) or not item.get("name"):
            raise MetadataError(f"sample entry needs a 'name': {item!r}")
        asm = item.get("assembly") or {}
        if isinstance(asm, str):
            asm = {"1": asm}
        out.append(Sample(
            name=str(item["name"]),
            ploidy=int(item["ploidy"]) if item.get("ploidy") is not None else None,
            haplotypes=_as_list(item.get("haplotypes")),
            assembly={str(k): str(v) for k, v in asm.items()},
            biosample_accession=str(item.get("biosample_accession") or ""),
            haplotype_bioproject=str(item.get("haplotype_bioproject") or ""),
            assembly_md5={str(k): str(v) for k, v in
                          (item.get("assembly_md5") or {}).items()},
            assembly_name={str(k): str(v) for k, v in
                           (item.get("assembly_name") or {}).items()},
        ))
    return out


def _is_submission_manifest(header: List[str]) -> bool:
    """The 3-column ``samples.file`` manifest of the v2 spec.

    Its columns are fixed: ``biosample_accession``, ``pansn_name``,
    ``assembly_accession``.  Detected by ``pansn_name``, which the older
    free-form sample table does not use.
    """
    return "pansn_name" in header


def _samples_from_manifest(path: str, header: List[str], cols: List[str],
                           out: List[Sample]) -> None:
    row = dict(zip(header, cols))
    name = (row.get("pansn_name") or "").strip()
    if not name:
        return
    out.append(Sample(
        name=name,
        biosample_accession=(row.get("biosample_accession") or "").strip(),
        assembly_accession=(row.get("assembly_accession") or "").strip(),
    ))


def _samples_from_tsv(path: str) -> List[Sample]:
    """Read a sample table: ``sample``, optional ``ploidy``/``haplotypes``/``assembly``.

    Accepts both the older free-form table and the v2 three-column manifest
    (``biosample_accession``, ``pansn_name``, ``assembly_accession``).
    """
    out: List[Sample] = []
    with open(path, "r", encoding="utf-8") as fh:
        header: Optional[List[str]] = None
        manifest = False
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if header is None:
                header = [c.strip().lower() for c in cols]
                manifest = _is_submission_manifest(header)
                if not manifest and "sample" not in header and "name" not in header:
                    # Not a header after all: treat as a plain name list.
                    header = ["sample"]
                    cols = cols[:1]
                else:
                    continue
            if manifest:
                _samples_from_manifest(path, header, cols, out)
                continue
            row = dict(zip(header, cols))
            name = row.get("sample") or row.get("name")
            if not name:
                continue
            asm_raw = row.get("assembly", "")
            asm: Dict[str, str] = {}
            if asm_raw:
                # "1=path.fa;2=path2.fa" or a single path for hap 1
                if "=" in asm_raw:
                    for part in asm_raw.split(";"):
                        if "=" in part:
                            h, p = part.split("=", 1)
                            asm[h.strip()] = p.strip()
                else:
                    asm["1"] = asm_raw.strip()
            out.append(Sample(
                name=name,
                ploidy=int(row["ploidy"]) if row.get("ploidy", "").strip().isdigit() else None,
                haplotypes=_as_list(row.get("haplotypes", "")),
                assembly=asm,
                biosample_accession=(row.get("biosample_accession") or "").strip(),
                haplotype_bioproject=(row.get("haplotype_bioproject") or "").strip(),
            ))
    return out


def load(path: str) -> Metadata:
    """Parse and structurally validate a metadata YAML file.

    Only structure is checked here; whether the declared files exist and agree
    with the graph is ``pgqc validate``'s job.
    """
    if not os.path.exists(path):
        raise MetadataError(f"metadata file not found: {path}")
    with open(path, "r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}
    if not isinstance(raw, dict):
        raise MetadataError(f"{path}: top level must be a mapping")

    ver = raw.get("schema_version", SCHEMA_VERSION)
    if int(ver) != SCHEMA_VERSION:
        raise MetadataError(
            f"unsupported schema_version {ver!r} (this pgqc reads version {SCHEMA_VERSION})")

    species = raw.get("species") or {}
    graph = raw.get("graph") or {}
    naming = raw.get("naming") or {}
    excluded = raw.get("excluded") or {}
    reference = graph.get("reference") or {}

    # v2 renamed two keys; both spellings are accepted so a file written
    # against the older spec keeps loading.
    file_format = graph.get("file_format") or graph.get("format") or "auto"
    unplaced = excluded.get("unplaced_prefixes") or excluded.get("unplaced_prefix")

    md = Metadata(
        path=path,
        schema_version=int(ver),
        species_name=str(species.get("name") or ""),
        taxid=int(species["taxid"]) if species.get("taxid") is not None else None,
        graph_file=str(graph.get("file") or ""),
        graph_format=str(file_format),
        build_method=str(graph.get("build_method") or ""),
        build_version=str(graph.get("build_version") or ""),
        reference_name=reference.get("name") or None,
        reference_fasta=reference.get("fasta") or None,
        naming_scheme=str(naming.get("scheme") or "pansn"),
        naming_regex=naming.get("regex") or None,
        organelle_contigs=_as_list(excluded.get("organelle_contigs")),
        sex_chromosomes=_as_list(excluded.get("sex_chromosomes")),
        unplaced_prefixes=_as_list(unplaced),
        graph_file_md5=str(graph.get("file_md5") or ""),
        graph_compression=str(graph.get("compression") or ""),
        graph_path_lines=str(graph.get("path_lines") or ""),
        graph_build_parameters=str(graph.get("build_parameters") or ""),
        graph_gbz_index=str(graph.get("gbz_index") or ""),
        graph_clip=bool(graph.get("clip") or False),
        graph_toolchain=str(graph.get("toolchain") or ""),
        graph_deconstruct_vcf=str(graph.get("deconstruct_vcf") or ""),
        graph_deconstruct_vcf_md5=str(graph.get("deconstruct_vcf_md5") or ""),
        reference_fasta_md5=str(reference.get("fasta_md5") or ""),
    )

    if raw.get("submission") is not None:
        from .submission import Submission

        md.submission = Submission(raw.get("submission"))

    # Fail early on a naming scheme that cannot parse anything, rather than
    # after a multi-hour prepare step.
    try:
        md.scheme()
    except ValueError as exc:
        raise MetadataError(f"naming: {exc}") from exc

    # ``samples.file`` is the v2 spelling of ``samples_file``; in v2 ``samples``
    # may itself be a mapping holding ``file:``.
    samples_raw = raw.get("samples")
    samples_file = raw.get("samples_file")
    if isinstance(samples_raw, dict):
        samples_file = samples_file or samples_raw.get("file")
    if samples_file:
        md.samples_file = str(samples_file)
        tsv = md.resolve(md.samples_file)
        if not tsv or not os.path.exists(tsv):
            raise MetadataError(f"samples_file not found: {md.samples_file}")
        md.samples = _samples_from_tsv(tsv)
    else:
        md.samples = _parse_samples(raw.get("samples"), os.path.dirname(path))

    problems = structural_problems(md)
    if problems:
        raise MetadataError("metadata is not usable:\n  - " + "\n  - ".join(problems))
    return md


def structural_problems(md: Metadata) -> List[str]:
    """Problems detectable without touching the graph or the databases."""
    out: List[str] = []
    if not md.species_name:
        out.append("species.name is required")
    if md.taxid is None:
        out.append("species.taxid is required (used for taxonomy and QC2 ranks)")
    if not md.graph_file:
        out.append("graph.file is required")
    if md.naming_scheme == "custom" and not md.naming_regex:
        out.append("naming.scheme 'custom' requires naming.regex")
    if not md.samples:
        out.append("no samples declared (samples: or samples_file:)")

    seen: Dict[str, int] = {}
    for s in md.samples:
        seen[s.name] = seen.get(s.name, 0) + 1
    dupes = sorted(n for n, c in seen.items() if c > 1)
    if dupes:
        out.append(f"duplicate sample names: {dupes[:5]}")

    for s in md.samples:
        if s.ploidy is not None and s.ploidy < 1:
            out.append(f"sample {s.name}: ploidy must be >= 1")
        if s.haplotypes and s.ploidy is not None and len(s.haplotypes) > s.ploidy:
            out.append(f"sample {s.name}: {len(s.haplotypes)} haplotypes declared "
                       f"but ploidy is {s.ploidy}")
        for hap in s.assembly:
            if s.haplotypes and hap not in s.haplotypes:
                out.append(f"sample {s.name}: assembly given for haplotype {hap!r} "
                           f"which is not in haplotypes {s.haplotypes}")

    if md.reference_fasta and not md.reference_name:
        out.append("graph.reference.fasta given without graph.reference.name")
    return out


def iter_haplotypes(md: Metadata) -> List[Tuple[Sample, str]]:
    """Every ``(sample, haplotype)`` pair the metadata declares, in order.

    ``haplotypes`` wins when given; otherwise the ploidy implies haplotypes
    ``1..ploidy``; a sample that declares neither counts as one haplotype.
    Used by the GWH export, which writes one row per haplotype assembly.
    """
    out: List[Tuple[Sample, str]] = []
    for s in md.samples:
        haps = s.haplotypes or [str(h) for h in range(1, (s.ploidy or 1) + 1)]
        for hap in sorted(str(h) for h in haps):
            out.append((s, hap))
    return out


def write_example(path: str) -> None:
    """Write a commented example metadata file."""
    example = """\
# pgqc metadata (schema_version 1)
schema_version: 1

species:
  name: Homo sapiens          # checked against the taxdump
  taxid: 9606

graph:
  file: hprc-v1.1-mc-chm13.gfa.gz
  file_md5: 20c57749b61edb0815ccd0418eb8f3b2   # submission only; 32 hex digits
  file_format: gfa            # auto | gfa | vg | gbz | odgi | rgfa
  compression: bgzip          # none | gzip | bgzip
  path_lines: W               # P | W | None (required when file_format is gfa)
  build_method: minigraph-cactus
  build_version: "2.8.1"
  reference:                  # omit or set name: null when the graph has no reference path
    name: CHM13
    fasta: chm13_v2.0.fa.gz   # optional; only used to verify the reference path length
    fasta_md5: 09de5349b61edb0815ccd0418eb8f3b2

naming:
  scheme: pansn               # pansn | custom
  # regex: '^(?P<sample>[^_]+)_(?P<hap>\\d+)_(?P<contig>.+)$'   # required for custom

samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
    biosample_accession: SAMC012208   # submission only
    assembly:                 # optional; needed for QC3
      "1": HG01106_mat.fa.gz
      "2": HG01106_pat.fa.gz
  - name: HG01071
    ploidy: 2
    haplotypes: ["1", "2"]
    biosample_accession: SAMC012209

# or, for many samples, point at a TSV with columns
#   sample <TAB> ploidy <TAB> haplotypes <TAB> assembly
# assembly as "1=mat.fa;2=pat.fa" or a single path for haplotype 1
# samples_file: samples.tsv
# (v2 spelling: samples: {file: samples.tsv} with the three fixed columns
#  biosample_accession, pansn_name, assembly_accession)

excluded:
  organelle_contigs: [chrM, MT, chrC, CP]
  sex_chromosomes: [chrX, chrY]
  unplaced_prefixes: [HLA-, chrUn_]

# submission:                 # uncomment to declare a GWH submission
#   assembly_type: pan genome
#   assembly_level: "2"
#   sequencing_technology: "PacBio; Illumina HiSeq 4000"
#   sequencing_depth: "42.0; 120"
"""
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(example)
