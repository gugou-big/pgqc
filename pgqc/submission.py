"""Submission metadata: the field catalogue behind ``pgqc validate`` and the GWH export.

A pangenome submitted to Genome Warehouse has to answer two different questions:
does the graph itself pass QC (that is QC1-QC5), and is the *submission* complete
-- every field the database asks for, in the form it asks for.  This module is
the second one: it lists every field a submission carries, what makes it
required, and how its value is checked.

Two sources, never mixed
------------------------
The 38-column GWH batch template was written for *linear* assemblies.  Using it
for a pangenome means some fields are literally the template's, and some are
proposals this project added because a graph has no equivalent.  Every field in
:data:`FIELDS` therefore carries ``source``:

* ``"template"`` -- the GWH template already says this; its level, condition and
  validation rule are copied from there.
* ``"proposal"`` -- specific to pangenome graphs; GWH has not ruled on it, so it
  must not be presented to a submitter as a database requirement.

Mixing the two would let someone prepare a submission against a rule that does
not exist, so the distinction is part of the data, not a comment.

What the user declares, and what pgqc computes
----------------------------------------------
Anything derivable from the graph is *not* asked for: node and edge counts,
total and non-reference length, path/sample/haplotype counts, per-path lengths
and the topological metrics all come from ``pgqc stats``.  The catalogue only
lists what cannot be derived -- what the graph says it is, not what it was
meant to be.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Optional, Sequence

#: The 38 column names of the GWH batch-submission template, in template order.
#: The ``*`` / ``#`` prefixes are part of the header: the template writes them,
#: so an export that omitted them would not paste back into it.
GWH_COLUMNS: Sequence[str] = (
    "* Biosample Accession",
    "* Assembly name",
    "* Assembly method",
    "* Program version or release date",
    "* Sequencing technology",
    "* Sequencing depth",
    "* Genome composition",
    "* Assembly level",
    "* Genome sequence file name",
    "* Genome sequence file MD5 code",
    "Genome annotation file name",
    "Genome annotation file MD5 code",
    "# Reference accession",
    "# Existing genome accession",
    "# Chromosome assignment file name",
    "# Chromosome assignment file MD5 code",
    "# Plasmid assignment file name",
    "# Plasmid assignment file MD5 code",
    "# Organella assignment file name",
    "# Organella assignment file MD5 code",
    "# Minimum number of Ns that represents a gap",
    "# Number of Ns that represents a unknown length gap",
    "# Linkage evidence",
    "# Gap type",
    "# Metagenome assembly data type",
    "# GSA experiment accession",
    "# BioSample for Metagenome Primary Assembly",
    "# Binning software",
    "# Binning parameters",
    "# Completeness software",
    "# Completeness score(%)",
    "Completeness approach",
    "# Contamination score",
    "Decontamination software",
    "# taxonomic identity marker",
    "Reference database(s)",
    "Assembly type",
    "#Haplotype BioProject",
)

#: Suffixes the template requires on the assembly name of haplotype-level data
#: haplotype submission names end with one of these suffixes (GWH convention)
HAPLOTYPE_NAME_SUFFIXES: Sequence[str] = (
    ".pri", ".alt", ".hap1", ".hap2", ".hap3", ".hap4", ".pat", ".mat",
)

#: Controlled vocabularies copied from the template.
GRAPH_FILE_FORMATS = ("gfa", "vg", "gbz", "odgi")
GRAPH_COMPRESSION = ("none", "gzip", "bgzip")
PATH_LINES = ("P", "W", "None")
BUILD_METHODS = ("minigraph-cactus", "pggb", "minigraph", "vg construct",
                 "others")
ASSEMBLY_LEVELS = ("1", "2", "3", "4")
GENOME_COMPOSITION = ("1", "2", "3", "4", "5")
ASSEMBLY_TYPES = (
    "Principal haplotype", "Alternate haplotype", "Maternal haplotype",
    "Paternal haplotype", "Haplotype 1", "Haplotype 2", "Haplotype 3",
    "Haplotype 4", "pan genome",
)

_MD5 = re.compile(r"^[0-9a-fA-F]{32}$")
_BIOSAMPLE = re.compile(r"^SAMC[A-Za-z0-9]{4,7}$")


def is_md5(value: Any) -> bool:
    """True for a 32-character hexadecimal MD5, the template's J-column rule."""
    return bool(_MD5.match(str(value or "").strip()))


def is_biosample(value: Any) -> bool:
    """True for a BioSample accession: ``SAMC`` + 4-7 characters (8-11 total)."""
    return bool(_BIOSAMPLE.match(str(value or "").strip()))


def is_haplotype_name(name: Any) -> bool:
    """True when an assembly name ends with a suffix the template accepts."""
    return str(name or "").strip().endswith(tuple(HAPLOTYPE_NAME_SUFFIXES))


# ── the field catalogue ─────────────────────────────────────────────────────

@dataclass(frozen=True)
class Field:
    """One submission field.

    ``path`` is a dotted metadata path; ``samples[].x`` means it is checked on
    every sample.  ``level`` is the template's three-level scheme.  ``source``
    says whether the GWH template already states this, or whether it is a
    pangenome-specific proposal.  ``gwh_column`` links back to the template
    column this field feeds, when there is one.
    """

    path: str
    level: str                # required | conditional | optional
    rule: str
    source: str               # template | proposal
    condition: str = ""
    gwh_column: str = ""
    note: str = ""


FIELDS: Sequence[Field] = (
    # ── required ────────────────────────────────────────────────────────────
    Field("species.name", "required", "non-empty", "template",
          note="latin name of the species"),
    Field("species.taxid", "required", "integer", "template"),
    Field("graph.file", "required", "exists and non-empty", "template"),
    Field("graph.file_md5", "required", "32 hex digits", "template",
          note="the template asks for an MD5 of the sequence file"),
    Field("graph.file_format", "required",
          "one of " + "/".join(GRAPH_FILE_FORMATS), "proposal"),
    Field("graph.compression", "required",
          "one of " + "/".join(GRAPH_COMPRESSION), "proposal"),
    Field("graph.build_method", "required",
          "one of " + "/".join(BUILD_METHODS), "template",
          note="the graph's construction method; 'others' needs a note"),
    Field("samples[].name", "required",
          "non-empty; must be the SAMPLE segment of the graph's path names",
          "template"),
    Field("samples[].ploidy", "required", "integer, usually 1 or 2", "template"),
    Field("samples[].biosample_accession", "required",
          "SAMC + 4-7 characters", "template"),

    # ── conditional ─────────────────────────────────────────────────────────
    Field("graph.path_lines", "conditional", "one of " + "/".join(PATH_LINES),
          "proposal",
          condition="graph.file_format is gfa",
          note="P = GFA1.0 P lines, W = GFA1.1 W lines, None = no path lines"),
    Field("graph.reference.name", "conditional", "non-empty", "proposal",
          condition="the graph carries a reference backbone",
          note="QC1 steps 1-2, QC2 probes and QC4/QC5 all need reference "
               "coordinates"),
    Field("graph.reference.fasta", "conditional", "exists", "proposal",
          condition="graph.reference.name is declared",
          note="used to verify the reference path length"),
    Field("graph.reference.fasta_md5", "conditional", "32 hex digits",
          "proposal", condition="graph.reference.name is declared"),
    Field("samples[].assembly", "conditional", "exists", "proposal",
          condition="the sample provides a linear assembly",
          note="the input to QC3"),
    Field("samples[].assembly_md5", "conditional", "32 hex digits", "proposal",
          condition="the sample provides a linear assembly"),
    Field("samples[].haplotype_bioproject", "conditional", "non-empty",
          "template",
          condition="the submission name ends with a haplotype suffix "
                    "(.pri/.alt/.hap1-4/.pat/.mat)"),
    Field("excluded.organelle_contigs", "conditional", "list", "proposal",
          condition="the graph contains organelle sequences"),
    Field("excluded.unplaced_prefixes", "conditional", "list", "proposal",
          condition="the graph contains unplaced sequences"),

    # ── optional ────────────────────────────────────────────────────────────
    Field("graph.build_parameters", "optional", "free text", "transfer",
          note="the full construction command line"),
    Field("graph.build_version", "optional", "free text", "template"),
    Field("graph.gbz_index", "optional", "path", "proposal",
          note="Giraffe index"),
    Field("graph.clip", "optional", "boolean", "proposal",
          note="hiding the graph makes linear and graph sequence disagree"),
    Field("graph.toolchain", "optional", "free text", "proposal"),
    Field("graph.deconstruct_vcf", "optional", "path", "proposal",
          note="QC2 probe input; built by prepare when absent"),
    Field("graph.deconstruct_vcf_md5", "optional", "32 hex digits", "proposal"),
)

#: Fields that pgqc computes and a submitter therefore never writes.  Listed so
#: the set is explicit: adding one here is a decision, not an omission.
DERIVED_FIELDS: Sequence[str] = (
    "node_count", "edge_count", "graph_total_bp", "non_reference_bp",
    "path_count", "sample_count", "haplotype_count", "path_lengths",
    "isolated_nodes", "loop_fraction", "hub_degree",
)

_LEVEL_MAP = {"required": "required", "conditional": "conditional",
              "optional": "optional"}


def fields_for(level: Optional[str] = None) -> List[Field]:
    """Catalogue entries, optionally filtered by level."""
    if level is None:
        return list(FIELDS)
    return [f for f in FIELDS if f.level == _LEVEL_MAP.get(level, level)]


def field(path: str) -> Optional[Field]:
    """The catalogue entry for ``path`` (or ``None``)."""
    for f in FIELDS:
        if f.path == path:
            return f
    return None


# ── the submission block ────────────────────────────────────────────────────

#: Template columns a pangenome cannot derive but a submitter does not have to
#: write either: they are the same for every row.  Key = metadata field name.
_SUBMISSION_SCALARS = (
    ("assembly_type", "pan genome"),
    ("assembly_level", ""),
    ("sequencing_technology", ""),
    ("sequencing_depth", ""),
    ("genome_composition", "1"),
    ("reference_accession", ""),
    ("existing_genome_accession", ""),
    ("chromosome_assignment", ""),
    ("chromosome_assignment_md5", ""),
    ("plasmid_assignment", ""),
    ("plasmid_assignment_md5", ""),
    ("organella_assignment", ""),
    ("organella_assignment_md5", ""),
    ("min_gap_ns", ""),
    ("unknown_length_gap_ns", ""),
    ("linkage_evidence", ""),
    ("gap_type", ""),
    ("annotation_file", ""),
    ("annotation_file_md5", ""),
    ("completeness_approach", ""),
    ("decontamination_software", ""),
    ("contamination_score", ""),
    ("taxonomic_marker", ""),
    ("reference_databases", ""),
)


class Submission:
    """The ``submission:`` block, as declared in the metadata.

    Presence of the block *is* the declaration of intent: a metadata file
    without it is a QC run, not a submission, and ``validate`` says
    ``NA_SUBMISSION_NOT_REQUESTED`` rather than reporting missing fields.
    """

    def __init__(self, raw: Optional[Dict[str, Any]] = None):
        raw = raw if isinstance(raw, dict) else {}
        self.declared = True
        for name, default in _SUBMISSION_SCALARS:
            self.__dict__[name] = str(raw.get(name) if raw.get(name) is not None
                                      else default)
        self.assembly_type = self.assembly_type or "pan genome"
        # Anything the submitter wants to carry through untouched.  Kept so a
        # column this catalogue does not know about is not silently dropped.
        self.extra: Dict[str, str] = dict(raw.get("extra") or {})

    def get(self, name: str, default: str = "") -> str:
        return str(self.__dict__.get(name, default) or "")

    def to_dict(self) -> Dict[str, Any]:
        out = {name: self.__dict__.get(name, "") for name, _ in _SUBMISSION_SCALARS}
        if self.extra:
            out["extra"] = dict(self.extra)
        return out


# ── submission names ────────────────────────────────────────────────────────

def submission_name(sample_name: str, hap: str,
                    explicit: Optional[Dict[str, str]] = None) -> str:
    """The GWH ``Assembly name`` for one haplotype.

    ``explicit`` (``samples[].assembly_name``) wins when given -- a submitter
    who already used a name in the database must not have it renamed.  The
    fallback ``<sample>.hap<hap>`` is always a template-legal suffix, so a
    generated name never fails the suffix rule; only a declared one can.
    """
    if explicit and str(explicit.get(hap) or explicit.get(str(hap)) or ""):
        return str(explicit.get(hap) or explicit.get(str(hap)))
    return f"{sample_name}.hap{hap}"


def is_haplotype_submission(sample_name: str, hap: str,
                            explicit: Optional[Dict[str, str]] = None) -> bool:
    """True when the submission name marks the row as haplotype-level data.

    That is what makes ``haplotype_bioproject`` mandatory: the template's
    condition is on the *name's* suffix, not on ploidy.
    """
    return is_haplotype_name(submission_name(sample_name, hap, explicit))


# ── the 38-column export row ────────────────────────────────────────────────

def gwh_row(md: Any, sample: Any, hap: str,
            submission: Optional[Submission] = None
            ) -> Dict[str, str]:
    """One ``{column: value}`` row for the GWH batch-submission table.

    One row per haplotype assembly, as the template expects: a pangenome's
    graph is not a row, its haplotypes are.  Columns this catalogue cannot fill
    are present and empty, so the export always has all 38.

    ``md`` and ``sample`` are duck-typed: anything with the same attributes as
    :class:`pgqc.metadata.Metadata` / ``Sample`` works.
    """
    sub = submission or Submission()
    sample_name = str(getattr(sample, "name", "") or "")
    asm = dict(getattr(sample, "assembly", {}) or {})
    asm_md5 = dict(getattr(sample, "assembly_md5", {}) or {})
    explicit_names = dict(getattr(sample, "assembly_name", {}) or {})

    name = submission_name(sample_name, hap, explicit_names)
    asm_path = asm.get(hap) or asm.get(str(hap)) or ""
    asm_file = asm_path.replace("\\", "/").rsplit("/", 1)[-1] if asm_path else ""

    row = {col: "" for col in GWH_COLUMNS}
    row["* Biosample Accession"] = str(
        getattr(sample, "biosample_accession", "") or "")
    row["* Assembly name"] = name
    row["* Assembly method"] = str(getattr(md, "build_method", "") or "")
    row["* Program version or release date"] = str(
        getattr(md, "build_version", "") or "")
    row["* Sequencing technology"] = sub.get("sequencing_technology")
    row["* Sequencing depth"] = sub.get("sequencing_depth")
    row["* Genome composition"] = sub.get("genome_composition")
    row["* Assembly level"] = sub.get("assembly_level")
    row["* Genome sequence file name"] = asm_file
    row["* Genome sequence file MD5 code"] = str(
        asm_md5.get(hap) or asm_md5.get(str(hap)) or "")
    row["Genome annotation file name"] = sub.get("annotation_file")
    row["Genome annotation file MD5 code"] = sub.get("annotation_file_md5")
    row["# Reference accession"] = sub.get("reference_accession")
    row["# Existing genome accession"] = sub.get("existing_genome_accession")
    row["# Chromosome assignment file name"] = sub.get("chromosome_assignment")
    row["# Chromosome assignment file MD5 code"] = sub.get(
        "chromosome_assignment_md5")
    row["# Plasmid assignment file name"] = sub.get("plasmid_assignment")
    row["# Plasmid assignment file MD5 code"] = sub.get("plasmid_assignment_md5")
    row["# Organella assignment file name"] = sub.get("organella_assignment")
    row["# Organella assignment file MD5 code"] = sub.get(
        "organella_assignment_md5")
    row["# Minimum number of Ns that represents a gap"] = sub.get("min_gap_ns")
    row["# Number of Ns that represents a unknown length gap"] = sub.get(
        "unknown_length_gap_ns")
    row["# Linkage evidence"] = sub.get("linkage_evidence")
    row["# Gap type"] = sub.get("gap_type")
    row["# Completeness score(%)"] = ""          # metagenome / MAG only
    row["Completeness approach"] = sub.get("completeness_approach")
    row["# Contamination score"] = sub.get("contamination_score")
    row["Decontamination software"] = sub.get("decontamination_software")
    row["# taxonomic identity marker"] = sub.get("taxonomic_marker")
    row["Reference database(s)"] = sub.get("reference_databases")
    row["Assembly type"] = sub.get("assembly_type")
    row["#Haplotype BioProject"] = str(
        getattr(sample, "haplotype_bioproject", "") or "")
    return row


def gwh_tsv(md: Any, submission: Optional[Submission] = None) -> str:
    """The whole 38-column table, header first, tab separated."""
    from .metadata import iter_haplotypes

    lines = ["\t".join(GWH_COLUMNS)]
    for sample, hap in iter_haplotypes(md):
        row = gwh_row(md, sample, hap, submission)
        lines.append("\t".join(row.get(c, "") for c in GWH_COLUMNS))
    return "\n".join(lines) + "\n"
