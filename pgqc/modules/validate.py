"""``pgqc validate``: pre-flight checks before any heavy computation.

Everything here runs in seconds and answers one question: *would the pipeline
produce a meaningful result on this input?*  A problem found now costs a minute;
the same problem found after a three-hour FCS-GX run costs the whole run.

The checks are ordered so that the cheap structural ones run first; a FAIL does
not stop the remaining checks, because a user fixing one problem at a time and
re-running is worse than seeing all of them at once.

Which databases are required depends on what the run will actually do: a graph
with no reference path skips QC2 entirely, so the 464 GiB FCS-GX database is not
required and reporting it as missing would push the user to fix a problem they
do not have.
"""

from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Tuple

from .. import db as db_mod
from ..graphfmt import GBZ, GFA10, GFA11, ODGI, RGFA, UNKNOWN, Backbone, detect, \
    reconstruct_backbone
from ..i18n import render
from ..metadata import Metadata
from ..naming import PathScheme, match_sample
from ..paths import PathIndex, enumerate_paths, path_lengths, reference_candidates
from ..status import Finding, ModuleResult, Status
from ..taxonomy import Taxonomy
from .. import fasta as fasta_mod


def _f(check_id: str, status: Status, code: str, lang: str = "en",
       **fields: Any) -> Finding:
    """Build a finding whose message comes from the i18n catalogue."""
    text = render(code, lang, **fields) if code else {}
    return Finding(
        check_id=check_id,
        status=status,
        reason_code=code,
        message=text.get("detail", ""),
        action=text.get("action", ""),
        observed=fields.get("observed"),
        threshold=fields.get("threshold"),
        scope={k: v for k, v in fields.items()
               if k in ("sample", "hap", "contig")},
    )


def _file_size(path: Optional[str]) -> int:
    try:
        return os.path.getsize(path) if path else 0
    except OSError:
        return 0


# ── individual checks ───────────────────────────────────────────────────────

def check_species(md: Metadata, tax: Optional[Taxonomy], lang: str) -> List[Finding]:
    out: List[Finding] = []
    if tax is None:
        out.append(_f("VALIDATE.SPECIES.TAXDUMP", Status.FAIL, "E_TAXDUMP_MISSING",
                      lang, observed=md.taxid, detail="taxdump is not configured "
                      "or nodes.dmp / names.dmp are missing"))
        return out
    name = tax.name(md.taxid)
    if name is None:
        out.append(_f("VALIDATE.SPECIES.TAXID", Status.FAIL, "E_TAXID_MISMATCH", lang,
                      observed=md.taxid,
                      detail=f"taxid {md.taxid} is not present in nodes.dmp"))
        return out
    if name.lower() != md.species_name.strip().lower():
        out.append(_f("VALIDATE.SPECIES.TAXID", Status.FAIL, "E_TAXID_MISMATCH", lang,
                      observed=md.taxid, detail=name))
    else:
        out.append(Finding(
            check_id="VALIDATE.SPECIES.TAXID", status=Status.PASS, reason_code="",
            observed=md.taxid,
            message=f"taxid {md.taxid} resolves to '{name}'"))
    return out


def check_graph(md: Metadata, lang: str) -> Tuple[List[Finding], Any]:
    out: List[Finding] = []
    path = md.resolve(md.graph_file)
    if not path or not os.path.exists(path) or _file_size(path) == 0:
        out.append(_f("VALIDATE.GRAPH.FILE", Status.FAIL, "E_GRAPH_MISSING", lang,
                      observed=path or md.graph_file))
        return out, None
    info = detect(path)
    if md.graph_format != "auto" and md.graph_format != info.format:
        # An explicit declaration that disagrees with the file is worth a warning:
        # the file is what gets read, not the declaration.
        out.append(Finding(
            check_id="VALIDATE.GRAPH.FORMAT_DECLARED", status=Status.WARN,
            reason_code="", observed=md.graph_format, threshold=info.format,
            message=f"graph.format is declared as {md.graph_format!r} but the file "
                    f"looks like {info.format!r}; the detected format is used",
            action="Correct graph.format or set it to 'auto'"))
    if info.format == UNKNOWN:
        out.append(_f("VALIDATE.GRAPH.FORMAT", Status.FAIL, "E_FORMAT_UNKNOWN", lang,
                      observed=info.format, detail=info.error))
        return out, info
    out.append(Finding(
        check_id="VALIDATE.GRAPH.FORMAT", status=Status.PASS, reason_code="",
        observed=info.format,
        message=f"{info.format}: {info.s_lines:,} segments, {info.l_lines:,} links, "
                f"{info.p_lines:,} P lines, {info.w_lines:,} W lines"))
    return out, info


def check_paths(md: Metadata, info: Any, scheme: PathScheme, lang: str,
                vg: str = "vg", logdir: Optional[str] = None
                ) -> Tuple[List[Finding], Optional[PathIndex], Optional[Backbone]]:
    out: List[Finding] = []
    graph_file = md.resolve(md.graph_file)
    backbone: Optional[Backbone] = None

    if info.format == RGFA:
        backbone = reconstruct_backbone(graph_file)
        if backbone.ok:
            out.append(Finding(
                check_id="VALIDATE.RGFA.BACKBONE", status=Status.PASS, reason_code="",
                observed=len(backbone.paths),
                message=f"rank-0 backbone reconstructable: "
                        f"{len(backbone.paths)} stable sequence(s), "
                        f"{backbone.n_segments:,} segments"))
            # An rGFA carries no sample paths.  The backbone is the only reference
            # this graph has, so the run continues with the probe branch and the
            # reference-only caveat -- that is not the same as "no paths at all".
            out.append(_f("VALIDATE.GRAPH.PATHS", Status.WARN,
                          "W_RGFA_PROBE_REFERENCE_ONLY", lang,
                          observed=len(backbone.paths)))
            return out, None, backbone
        out.append(_f("VALIDATE.RGFA.BACKBONE", Status.FAIL,
                      "E_RGFA_BACKBONE_BROKEN", lang,
                      observed=len(backbone.breaks), detail=backbone.reason))
        return out, None, backbone

    if not info.has_paths and info.format not in (GBZ, ODGI):
        # No P/W lines at all in a text graph: for an rGFA this is expected and
        # the backbone branch above normally catches it first.  Binary formats
        # are excluded: their path list is not in the file's line census, so
        # "no P or W lines" says nothing about them.
        out.append(_f("VALIDATE.GRAPH.PATHS", Status.WARN, "W_NO_PATHS_RGFA", lang,
                      detail=f"format {info.format!r} has no P or W lines"))
        return out, None, None

    idx = enumerate_paths(graph_file, info.format, scheme, vg=vg, logdir=logdir)
    if idx.error:
        # The file has path lines but they could not be read -- ODGI without
        # conversion, a missing/failing vg for GBZ, an unreadable file.  This is
        # not "the graph is an rGFA", so it gets its own code: telling an ODGI
        # user to read the rGFA section would send them somewhere useless.
        out.append(_f("VALIDATE.GRAPH.PATHS", Status.WARN, "W_PATHS_UNREADABLE", lang,
                      observed=idx.source, detail=idx.error))
        return out, idx, backbone
    if idx.n_paths == 0:
        # Path lines exist but none survived parsing: a format/naming problem,
        # reported as FAIL by the naming check below once paths are attributed.
        out.append(_f("VALIDATE.GRAPH.PATHS", Status.WARN, "W_NO_PATHS_RGFA", lang,
                      observed=0, detail="path lines were found but none could be read"))
        return out, idx, backbone

    out.append(Finding(
        check_id="VALIDATE.GRAPH.PATHS", status=Status.PASS, reason_code="",
        observed=idx.n_paths,
        message=f"{idx.n_paths:,} paths from {idx.source}; "
                f"{len(idx.samples)} sample(s)"))

    # Every path unattributed means the naming scheme matches nothing in this
    # graph, which is the E_NAMING_NO_MATCH case the design calls a FAIL: every
    # per-sample step downstream would silently lose its sample.
    if idx.unparsed() and not idx.samples:
        out.append(_f("VALIDATE.NAMING", Status.FAIL, "E_NAMING_NO_MATCH", lang,
                      observed=len(idx.unparsed()),
                      detail=f"{scheme.describe()['scheme']} parsed none of the "
                             f"{idx.n_paths} path name(s) in the graph, "
                             f"e.g. {idx.unparsed()[:3]}"))
        return out, idx, backbone

    if idx.unparsed():
        # Partially unattributed: some samples are known, so this is a warning --
        # the affected paths are excluded from per-sample checks and said so.
        out.append(_f("VALIDATE.NAMING", Status.WARN, "W_NAMING_PARTIAL", lang,
                      observed=len(idx.unparsed()),
                      detail=f"{scheme.describe()['scheme']} left "
                             f"{len(idx.unparsed())} of {idx.n_paths} path name(s) "
                             f"unattributed, e.g. {idx.unparsed()[:3]}"))
    return out, idx, backbone


def _declared_sample_set(md: Metadata, idx: PathIndex) -> List[str]:
    """Samples the metadata expects to find in the graph.

    A declared reference is a path in the graph like any other, but it is not one
    of the samples being quality-checked, so it is excluded from *both* sides of
    the comparison -- otherwise every run with a reference path would report the
    reference as an extra sample.
    """
    return [d for d in md.sample_names
            if not (md.reference_name and d.lower() == md.reference_name.lower())]


def _graph_sample_set(md: Metadata, idx: PathIndex) -> List[str]:
    """Samples in the graph that are not the declared reference path."""
    return [g for g in idx.samples
            if not (md.reference_name and g.lower() == md.reference_name.lower())]


def check_samples(md: Metadata, idx: Optional[PathIndex], scheme: PathScheme,
                  lang: str) -> List[Finding]:
    out: List[Finding] = []
    if idx is None or idx.n_paths == 0:
        return out
    declared = _declared_sample_set(md, idx)
    in_graph = _graph_sample_set(md, idx)
    graph_by_lower = {s.lower(): s for s in in_graph}

    missing = [d for d in declared if d.lower() not in graph_by_lower]
    if missing:
        out.append(_f("VALIDATE.SAMPLES.MISSING", Status.FAIL,
                      "E_SAMPLE_MISSING_IN_GRAPH", lang,
                      observed=len(missing), detail=", ".join(missing[:10])))
    declared_lower = {d.lower() for d in declared}
    extra = [g for g in in_graph if g.lower() not in declared_lower]
    if extra:
        out.append(_f("VALIDATE.SAMPLES.EXTRA", Status.FAIL,
                      "E_SAMPLE_EXTRA_IN_GRAPH", lang,
                      observed=len(extra), detail=", ".join(extra[:10])))
    if not missing and not extra:
        out.append(Finding(
            check_id="VALIDATE.SAMPLES.SET", status=Status.PASS, reason_code="",
            observed=len(declared),
            message=f"all {len(declared)} declared sample(s) match the graph"))

    # Haplotype counts, per sample that exists on both sides.
    for s in md.samples:
        if md.reference_name and s.name.lower() == md.reference_name.lower():
            continue
        graph_name = graph_by_lower.get(s.name.lower())
        if graph_name is None:
            continue
        graph_haps = idx.haplotypes(graph_name)
        # A PanSN reference path carries HAP 0 and is not a sample haplotype.
        sample_haps = [h for h in graph_haps if h != "0"]
        if s.haplotypes:
            want = {str(h) for h in s.haplotypes}
            have = set(sample_haps)
            if want != have:
                out.append(_f("VALIDATE.SAMPLES.HAPLOTYPES", Status.FAIL,
                              "E_HAPLOTYPE_COUNT_MISMATCH", lang,
                              sample=s.name, observed=sorted(have),
                              threshold=sorted(want)))
        elif s.ploidy is not None and len(sample_haps) != s.ploidy:
            # A ploidy is a declaration of intent, not an explicit list: a
            # mismatch here is worth flagging but is not the same contradiction
            # as an explicit haplotypes list that disagrees with the graph.
            out.append(_f("VALIDATE.SAMPLES.HAPLOTYPES", Status.WARN,
                          "W_HAPLOTYPE_COUNT_MISMATCH", lang,
                          sample=s.name, observed=len(sample_haps),
                          threshold=s.ploidy))
    return out


def check_reference(md: Metadata, idx: Optional[PathIndex], lang: str
                    ) -> List[Finding]:
    out: List[Finding] = []
    if idx is None or idx.n_paths == 0:
        return out
    candidates = reference_candidates(idx)
    graph_samples = {s.lower() for s in idx.samples}

    if md.reference_name:
        if md.reference_name.lower() not in graph_samples:
            out.append(Finding(
                check_id="VALIDATE.REFERENCE.IN_GRAPH", status=Status.FAIL,
                reason_code="E_SAMPLE_MISSING_IN_GRAPH",
                observed=md.reference_name,
                message=f"reference '{md.reference_name}' has no path in the graph; "
                        f"candidates: {[c[0] for c in candidates[:5]]}",
                action="Correct graph.reference.name"))
        else:
            out.append(Finding(
                check_id="VALIDATE.REFERENCE.IN_GRAPH", status=Status.PASS,
                reason_code="", observed=md.reference_name,
                message=f"reference '{md.reference_name}' is present in the graph"))
    else:
        out.append(Finding(
            check_id="VALIDATE.REFERENCE.DECLARED", status=Status.WARN, reason_code="",
            observed=None,
            message="no reference declared; path-based steps that need a reference "
                    "(compare_ref, vcf_score, probe extraction) will be skipped",
            action="Set graph.reference.name when the graph has a reference path"))
    return out


def check_reference_fasta(md: Metadata, idx: Optional[PathIndex], info: Any,
                          lang: str, backbone: Optional[Backbone] = None
                          ) -> List[Finding]:
    """Does the reference FASTA exist, and does it match the graph's reference path?

    The length comparison is the point of declaring the FASTA at all: a reference
    path that is 10% shorter than its FASTA usually means the graph was built
    against a different assembly, which silently invalidates every coordinate-based
    step downstream.
    """
    out: List[Finding] = []
    if not md.reference_fasta:
        return out
    path = md.resolve(md.reference_fasta)
    if not path or not os.path.exists(path):
        # Declared but absent: the declaration is wrong, and no other check reads
        # this file, so this is the only place the user learns about it.
        out.append(Finding(
            check_id="VALIDATE.REFERENCE.FASTA", status=Status.FAIL,
            reason_code="E_REFERENCE_FASTA_MISSING",
            observed=path or md.reference_fasta,
            message=f"graph.reference.fasta is declared but not readable: "
                    f"{path or md.reference_fasta}",
            action="Point graph.reference.fasta at the assembly the graph was built "
                   "against, or remove the field"))
        return out

    lengths, how = fasta_mod.contig_lengths(path)
    fasta_bp = sum(lengths.values())
    out.append(Finding(
        check_id="VALIDATE.REFERENCE.FASTA", status=Status.PASS, reason_code="",
        observed=path,
        message=f"reference FASTA present ({_file_size(path):,} bytes, "
                f"{len(lengths):,} contig(s), {fasta_bp:,} bp via {how})"))

    graph_bp: Optional[int] = None
    source = ""

    # An rGFA's reference IS the rank-0 backbone, and its per-stable-sequence
    # lengths are already known -- no second pass over the file needed.
    if info is not None and info.format == RGFA:
        if backbone is not None and backbone.ok and backbone.lengths:
            graph_bp = sum(backbone.lengths.values())
            source = "the rGFA rank-0 backbone"
        else:
            out.append(Finding(
                check_id="VALIDATE.REFERENCE.LENGTH", status=Status.NA,
                reason_code="NA_REFERENCE_LENGTH_UNAVAILABLE",
                observed=info.format,
                message="the rGFA backbone could not be reconstructed, so the "
                        "reference length is not checked",
                action="Fix the backbone first (see VALIDATE.RGFA.BACKBONE)"))
            return out
    elif idx is not None and idx.n_paths and md.reference_name and info is not None:
        if info.format in (GFA10, GFA11):
            ref_sample = match_sample(md.reference_name, idx.samples)
            ref_paths = (sorted(p.name for p in idx.paths if p.sample == ref_sample)
                         if ref_sample is not None else [])
            if ref_paths:
                graph_lengths, _how = path_lengths(md.resolve(md.graph_file), ref_paths)
                broken = [n for n, v in graph_lengths.items() if v < 0]
                if broken:
                    out.append(_f("VALIDATE.REFERENCE.LENGTH", Status.FAIL,
                                  "E_PATH_LENGTH_MISMATCH", lang,
                                  observed=len(broken),
                                  detail=f"{len(broken)} reference path(s) visit "
                                         f"segments that are not defined in the "
                                         f"graph, e.g. {broken[:3]}"))
                    return out
                graph_bp = sum(v for v in graph_lengths.values() if v > 0)
                source = "the graph's reference path(s)"
            # else: check_reference already reported the reference as absent
        else:
            out.append(Finding(
                check_id="VALIDATE.REFERENCE.LENGTH", status=Status.NA,
                reason_code="NA_REFERENCE_LENGTH_UNAVAILABLE",
                observed=info.format,
                message=f"reference path length is not checked for format "
                        f"{info.format!r}; the FASTA is only checked for presence",
                action="No action required; convert to GFA text to enable this check"))
            return out

    if graph_bp is None:
        return out

    # A tolerance is needed: a graph path can legitimately differ from the FASTA by
    # the sequence the builder dropped (centromeres, unplaced contigs).  1% keeps a
    # wrong-assembly mismatch visible while not firing on a normal build.
    tol = 0.01
    if fasta_bp > 0 and abs(graph_bp - fasta_bp) > tol * fasta_bp:
        out.append(_f("VALIDATE.REFERENCE.LENGTH", Status.WARN,
                      "W_REFERENCE_LENGTH_MISMATCH", lang,
                      observed=graph_bp, threshold=fasta_bp,
                      detail=f"{source} total {graph_bp:,} bp "
                             f"but {os.path.basename(path)} records {fasta_bp:,} bp "
                             f"({100.0 * abs(graph_bp - fasta_bp) / fasta_bp:.2f}% "
                             f"apart, tolerance {tol * 100:.0f}%)"))
    else:
        out.append(Finding(
            check_id="VALIDATE.REFERENCE.LENGTH", status=Status.PASS, reason_code="",
            observed=graph_bp, threshold=fasta_bp,
            message=f"{source} length {graph_bp:,} bp matches the FASTA "
                    f"({fasta_bp:,} bp) within {tol * 100:.0f}%"))
    return out


def check_assemblies(md: Metadata, idx: Optional[PathIndex], scheme: PathScheme,
                     lang: str) -> List[Finding]:
    out: List[Finding] = []
    paths = md.assembly_paths()
    if not paths:
        out.append(_f("VALIDATE.ASSEMBLY.NONE", Status.NA, "NA_NO_ASSEMBLY", lang))
        return out
    for sample, haps in sorted(paths.items()):
        graph_name = None
        if idx is not None and idx.n_paths:
            graph_name = match_sample(sample, idx.samples)
        for hap, path in sorted(haps.items()):
            if not path or not os.path.exists(path) or _file_size(path) == 0:
                out.append(_f("VALIDATE.ASSEMBLY.FILE", Status.FAIL,
                              "E_ASSEMBLY_MISSING", lang, sample=sample, hap=hap,
                              observed=path, detail=f"{path} is missing or empty"))
                continue
            if graph_name is None or idx is None:
                continue
            graph_contigs = idx.contigs(graph_name, hap)
            if not graph_contigs:
                out.append(_f("VALIDATE.ASSEMBLY.PATHS", Status.WARN,
                              "W_ASSEMBLY_PATH_UNMATCHED", lang, sample=sample, hap=hap,
                              observed=path,
                              detail=f"haplotype {hap} has no path in the graph"))
                continue
            out.append(Finding(
                check_id="VALIDATE.ASSEMBLY.PATHS", status=Status.PASS, reason_code="",
                observed=len(graph_contigs),
                scope={"sample": sample, "hap": hap},
                message=f"haplotype {hap}: {len(graph_contigs)} graph contig(s) for "
                        f"{os.path.basename(path)}"))
    return out


def required_databases(md: Metadata, idx: Optional[PathIndex],
                       backbone: Optional[Backbone] = None) -> List[str]:
    """Which databases this run will actually read.

    Reporting an unused 464 GiB database as missing would be noise: a graph with no
    reference path never reaches QC2, and a run with no assemblies never reaches
    QC3's size checks.  ``taxdump`` is always required because ``validate`` itself
    uses it to check the declared species.

    An rGFA has no declared reference name, but its rank-0 backbone *is* the
    reference and the probe branch runs on it -- so a reconstructed backbone
    requires the QC2 databases exactly as a declared reference path does.  Keying
    this on ``md.has_reference`` alone would let an rGFA run start and then fail
    hours later on a missing database.
    """
    keys = ["taxdump"]
    has_paths = bool(idx is not None and idx.n_paths)
    has_backbone = bool(backbone is not None and backbone.ok and backbone.paths)
    # QC1 identifies the species of each sample, so the sylph databases are always
    # needed once there is anything to identify.
    if has_paths or md.any_assembly:
        keys += ["sylph_gtdb", "sylph_euk"]
    # QC2 needs a reference path (probe extraction) -- or an rGFA backbone, which
    # validate rebuilds here -- plus the FCS-GX database and UniVec.
    if md.has_reference or has_backbone:
        keys += ["fcs_gx", "univec"]
    # QC4 compares a genome size against the species table.
    if md.any_assembly:
        keys += ["genome_size"]
    return keys


def check_databases(cfg: Dict[str, Any], keys: List[str], lang: str) -> List[Finding]:
    out: List[Finding] = []
    res = db_mod.check(keys, cfg)
    for entry in res["databases"]:
        key = entry["key"].upper()
        if entry["ok"]:
            out.append(Finding(
                check_id=f"VALIDATE.DB.{key}", status=Status.PASS,
                reason_code="", observed=entry["path"],
                message=f"{entry['key']}: {entry['path']}"))
        elif entry["required"]:
            out.append(_f(f"VALIDATE.DB.{key}", Status.FAIL,
                          "E_DB_MISSING", lang, observed=entry["path"],
                          detail=entry["problem"]))
        else:
            # An optional database that is absent is not a problem, but saying so
            # explains why a later module reports NA instead of a result.
            out.append(Finding(
                check_id=f"VALIDATE.DB.{key}", status=Status.NA,
                reason_code="NA_DB_NOT_CONFIGURED",
                observed=entry["path"],
                message=f"{entry['key']} is optional and not configured",
                action="No action required unless the corresponding check is wanted"))
    # Databases that exist but this run will not read: listed so the user can see
    # why a later module is skipped, never as a failure.
    unused = [k for k in db_mod.CATALOG if k not in keys]
    if unused:
        out.append(Finding(
            check_id="VALIDATE.DB.UNUSED", status=Status.NA, reason_code="",
            observed=unused,
            message=f"not needed by this run: {', '.join(unused)}",
            action="No action required"))
    return out


def estimate_resources(md: Metadata, info: Any, cfg: Dict[str, Any], lang: str,
                       branches: Optional[Dict[str, bool]] = None
                       ) -> Tuple[List[Finding], Dict[str, Any]]:
    """Rough memory / disk / wall-time estimate for the whole pipeline.

    The numbers come from the reference setup (HPRC Minigraph-Cactus, human
    chr10, a 937 GiB machine); they are order-of-magnitude guidance, not
    guarantees, and the report says so.  Steps the run will skip are excluded, so
    an estimate for a graph with no assemblies does not charge for QC3.
    """
    branches = branches or {}
    graph_bytes = _file_size(md.resolve(md.graph_file))
    n_samples = max(1, len(md.samples))
    genome_gb = 3.0                                  # assumed until QC4 knows better
    threads = int(cfg.get("resources", {}).get("threads") or 1)

    fcs_db_gb = 464.0                                # measured, see design §3.2
    mem_gb: Dict[str, float] = {}
    disk_gb: Dict[str, float] = {}
    hours: Dict[str, float] = {}

    mem_gb["prepare"] = max(4.0, graph_bytes / 1e9 * 1.5)
    disk_gb["prepare"] = max(1.0, graph_bytes / 1e9 * 3.0)
    hours["prepare"] = max(0.1, graph_bytes / 1e9 * 0.5)

    mem_gb["stats"] = max(4.0, graph_bytes / 1e9 * 3.0)
    hours["stats"] = max(0.1, graph_bytes / 1e9 * 0.3)

    mem_gb["qc1"] = 16.0
    hours["qc1"] = n_samples * 0.02

    if branches.get("qc2_probe", True):
        # The database must be resident for the whole screening step.
        mem_gb["qc2"] = fcs_db_gb + 32.0
        disk_gb["qc2"] = max(2.0, graph_bytes / 1e9 * 2.0)
        # Measured: ~2 h to load the FCS-GX database plus screening time.
        hours["qc2"] = 2.0 + n_samples * 0.05

    if branches.get("qc3", False):
        mem_gb["qc3"] = 8.0 * max(1, threads // 8)
        disk_gb["qc3"] = max(1.0, n_samples * genome_gb * 2.0)
        hours["qc3"] = n_samples * 0.3

    mem_gb["qc4"] = 2.0
    hours["qc4"] = 0.1
    mem_gb["qc5"] = 2.0
    hours["qc5"] = 0.1

    available_gb = None
    try:
        with open("/proc/meminfo", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    available_gb = int(line.split()[1]) / 1048576.0
                    break
    except (OSError, ValueError, IndexError):
        pass

    est = {
        "graph_bytes": graph_bytes,
        "n_samples": n_samples,
        "threads": threads,
        "memory_gb": {k: round(v, 1) for k, v in mem_gb.items()},
        "disk_gb": {k: round(v, 1) for k, v in disk_gb.items()},
        "hours": {k: round(v, 2) for k, v in hours.items()},
        "peak_memory_gb": round(max(mem_gb.values()), 1) if mem_gb else 0.0,
        "total_hours": round(sum(hours.values()), 2),
        "host_memory_gb": round(available_gb, 1) if available_gb else None,
        "basis": "order-of-magnitude estimate from the reference setup "
                 "(HPRC Minigraph-Cactus, human chr10, 937 GiB host); "
                 "not a guarantee",
    }

    out: List[Finding] = []
    peak = est["peak_memory_gb"]
    if available_gb is not None and peak > available_gb * 0.9:
        out.append(_f("VALIDATE.RESOURCES.MEMORY", Status.WARN,
                      "W_RESOURCE_INSUFFICIENT", lang,
                      observed=peak, threshold=round(available_gb, 1),
                      detail=f"the pipeline needs about {peak} GiB of memory "
                             f"(FCS-GX database {fcs_db_gb:.0f} GiB resident) but this "
                             f"host reports {available_gb:.0f} GiB"))
    else:
        out.append(Finding(
            check_id="VALIDATE.RESOURCES.ESTIMATE", status=Status.PASS, reason_code="",
            observed=peak,
            message=f"estimated peak memory {peak} GiB, total wall time "
                    f"{est['total_hours']} h, disk "
                    f"{sum(disk_gb.values()):.0f} GiB (order of magnitude)"))
    return out, est


# ── entry point ─────────────────────────────────────────────────────────────

def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc validate``."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="validate")
    md = load_metadata(args.metadata)
    scheme = md.scheme()
    res.params = {"validate": True}

    # 1. species / taxonomy
    taxdump = cfg.get("databases", {}).get("taxdump") or ""
    tax: Optional[Taxonomy] = None
    if taxdump:
        t = Taxonomy(taxdump)
        if not t.check_files():
            tax = t
    res.findings.extend(check_species(md, tax, lang))

    # 2. graph file and format
    graph_findings, info = check_graph(md, lang)
    res.findings.extend(graph_findings)

    # 3. paths, samples, reference
    idx: Optional[PathIndex] = None
    backbone: Optional[Backbone] = None
    if info is not None:
        path_findings, idx, backbone = check_paths(
            md, info, scheme, lang, vg=cfg.get("tools", {}).get("vg", "vg"),
            logdir=os.path.join(args.outdir, "logs"))
        res.findings.extend(path_findings)
        res.findings.extend(check_samples(md, idx, scheme, lang))
        res.findings.extend(check_reference(md, idx, lang))
        res.findings.extend(check_reference_fasta(md, idx, info, lang, backbone))
        res.findings.extend(check_assemblies(md, idx, scheme, lang))

    # 4. databases -- only the ones this run will read
    keys = required_databases(md, idx, backbone)
    res.findings.extend(check_databases(cfg, keys, lang))

    # 5. resources
    has_paths = bool(idx is not None and idx.n_paths)
    # An rGFA's reference is its rank-0 backbone, so it reaches the probe branch
    # without a declared reference name.
    has_backbone = bool(backbone is not None and backbone.ok and backbone.paths)
    branches = {
        "has_reference_path": bool(md.has_reference) or has_backbone,
        "has_graph_paths": has_paths,
        "has_assembly": md.any_assembly,
        "qc1_full": bool(md.has_reference) and has_paths,
        "qc2_probe": bool(md.has_reference) or has_backbone,
        "qc3": md.any_assembly and has_paths,
    }
    if not getattr(args, "skip_resources", False) and info is not None:
        est_findings, est = estimate_resources(md, info, cfg, lang, branches)
        res.findings.extend(est_findings)
        res.metrics["resources"] = est

    # Metrics that later stages consume: which branch each module will take.
    res.metrics["graph"] = info.to_dict() if info is not None else None
    res.metrics["paths"] = idx.to_dict() if idx is not None else None
    res.metrics["rgfa_backbone"] = backbone.to_dict() if backbone is not None else None
    res.metrics["branches"] = branches
    res.metrics["samples"] = {
        "declared": md.sample_names,
        "in_graph": idx.samples if idx is not None else [],
    }
    res.metrics["required_databases"] = keys
    res.databases = db_mod.version_record(cfg)
    return res
