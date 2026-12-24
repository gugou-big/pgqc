"""``pgqc qc2``: is there foreign sequence in this pangenome?

Two ways to ask FCS-GX, and they are not interchangeable:

``probe`` (default)
    Needs a reference path and the deconstruct VCF.  ``prepare`` writes a probe
    -- a variant allele with fixed flank on both sides -- for every variant, FCS-GX
    is run on the probes, and ``qc2_pan_fcs_report`` turns the hits into genome
    intervals.  A short insertion keeps its own probe, so it is not diluted by
    the rest of the genome.  These screening defaults have limited sensitivity
    to short insertions and close relatives.

``linear``
    Screen each haplotype in a separate run_gx invocation. This is also the
    fallback when no reference is declared. The legacy merge spelling runs
    the same per-haplotype screen. Action intervals require review.

Settings with no implementation behind them are reported, not ignored: a
``min_rank`` whose threshold was never calibrated (``cross_order``) reports NA
instead of a pass, because "nothing found at a rank with no calibrated
threshold" is not evidence of absence.

Adapter / vector screening is a separate scan of the graph against UniVec, run
when a UniVec database is configured.
"""

from __future__ import annotations

import csv
import gzip
import os
import shutil
from pathlib import Path
import subprocess
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .. import runner
from ..metadata import Metadata
from ..naming import make_stem
from ..status import Finding, ModuleResult, Status
from . import _linear
from . import _script as S

#: Exploratory ranks with limited sensitivity in the human chr10 simulations.
_UNCALIBRATED_RANKS = ("cross_order", "within_order", "within_family")

#: FCS-GX ``--div`` is a division assertion, species dependent.  Only set as a
#: default hint in the message; the config must give it.
_DIV_HINT = "e.g. qc2.gx_division: 'anml:primates' for human"


def _f(check_id: str, status: Status, code: str, lang: str = "en",
       **fields: Any) -> Finding:
    return S.finding(check_id, status, code, lang, **fields)


def _plain(check_id: str, status: Status, message: str, observed: Any = None,
           threshold: Any = None, action: str = "") -> Finding:
    return S.plain(check_id, status, message, observed, threshold, action)


#: NCBI division name (lower-cased) -> FCS-GX ``blast-div`` name.  Only the
#: divisions whose NCBI name maps without ambiguity are listed: "plants and
#: fungi" and "invertebrates" lump groups that FCS-GX keeps apart, so guessing
#: would assert the wrong division.  The authoritative source is the gx
#: database's own ``blast_div`` table, tried first.
_NCBI_DIVISION_TO_BLAST_DIV = {
    "primates": "primates",
    "rodents": "rodents",
    "mammals": "mammals",
    "vertebrates": "vertebrates",
    "bacteria": "bacteria",
    "viruses": "viruses",
}

#: blast-div -> gx-div fallback, a subset of FCS-GX's blast_names_mapping.tsv.
#: Used only when that table cannot be found next to the gx install or db.
_BLAST_DIV_TO_GX_DIV = {
    "primates": "anml:primates",
    "rodents": "anml:rodents",
    "mammals": "anml:mammals",
    "vertebrates": "anml:vertebrates",
    "insects": "anml:insects",
    "fishes": "anml:fishes",
    "birds": "anml:birds",
    "reptiles": "anml:reptiles",
    "amphibians": "anml:amphibians",
    "nematodes": "anml:nematodes",
    "molluscs": "anml:molluscs",
    "bacteria": "prok:bacteria",
    "viruses": "virs:viruses",
    "fungi": "fung:fungi",
    "plants": "plnt:plants",
}


def _blast_div_table(gx_db: str) -> Optional[str]:
    """Path of the gx database's ``<name>.blast_div.tsv.gz``, if present."""
    if not gx_db:
        return None
    cand = (gx_db[:-4] if gx_db.endswith(".gxi") else gx_db) + ".blast_div.tsv.gz"
    return cand if os.path.exists(cand) else None


def _lookup_blast_div(gx_db: str, taxid: int) -> Optional[str]:
    """``taxid -> blast-div`` from the table that ships with the gx database."""
    path = _blast_div_table(gx_db)
    if path is None:
        return None
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(f"{taxid}\t"):
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) >= 2 and parts[1]:
                        return parts[1]
    except OSError:
        return None
    return None


def _blast_map_files(cfg: Dict[str, Any], tools: Dict[str, str],
                     gx_db: str) -> List[str]:
    """Candidate paths of FCS-GX's ``blast_names_mapping.tsv``."""
    out: List[str] = []
    explicit = str(cfg.get("qc2", {}).get("gx_blast_names_map") or "")
    if explicit:
        out.append(explicit)
    exe = shutil.which(tools.get("gx", "gx")) if tools.get("gx") else None
    if exe:
        out.append(os.path.join(os.path.dirname(os.path.abspath(exe)),
                                "blast_names_mapping.tsv"))
    if gx_db:
        out.append(os.path.join(os.path.dirname(os.path.abspath(gx_db)),
                                "blast_names_mapping.tsv"))
    return out


def _map_blast_to_gx(blast_div: str, cfg: Dict[str, Any], tools: Dict[str, str],
                     gx_db: str) -> Tuple[str, str]:
    """blast-div -> gx-div, through the FCS-GX table when it is available."""
    for path in _blast_map_files(cfg, tools, gx_db):
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) >= 2 and parts[0] == blast_div:
                        return parts[1], "blast_names_mapping.tsv"
        except OSError:
            continue
    gx_div = _BLAST_DIV_TO_GX_DIV.get(blast_div)
    if gx_div:
        return gx_div, "built-in fallback table"
    return "", ""


def _resolve_gx_division(cfg: Dict[str, Any], md: Metadata,
                         tools: Optional[Dict[str, str]] = None
                         ) -> Tuple[str, str]:
    """The FCS-GX division for the declared species, and where it came from.

    ``qc2.gx_division`` wins when set.  Otherwise the division is derived the
    same way ``run_gx`` derives it from ``--tax-id``: taxid -> blast-div from
    the gx database's ``*.blast_div.tsv.gz`` (or, failing that, from the NCBI
    taxdump's ``nodes.dmp``/``division.dmp``), then blast-div -> gx-div
    through FCS-GX's ``blast_names_mapping.tsv``.

    Returns ``("", reason)`` when the division cannot be determined, so the
    caller can report SKIPPED rather than assert a wrong direction.
    """
    q2 = cfg.get("qc2", {})
    explicit = str(q2.get("gx_division") or "").strip()
    if explicit:
        return explicit, "config qc2.gx_division"
    if md.taxid is None:
        return "", "the metadata declares no species.taxid"
    taxid = int(md.taxid)
    tools = tools or _tools(cfg)
    gx_db = str(cfg.get("databases", {}).get("fcs_gx") or "")

    blast_div = _lookup_blast_div(gx_db, taxid)
    source = "gx db blast_div table"
    if not blast_div:
        taxdump = str(cfg.get("databases", {}).get("taxdump") or "")
        if taxdump:
            try:
                from ..taxonomy import Taxonomy
                name = Taxonomy(taxdump).division(taxid)
            except Exception:
                name = None
            if name:
                blast_div = _NCBI_DIVISION_TO_BLAST_DIV.get(name.strip().lower())
                source = f"taxdump division '{name}'"
    if not blast_div:
        return "", (f"taxid {taxid} has no FCS-GX division "
                    f"(set qc2.gx_division explicitly)")
    gx_div, how = _map_blast_to_gx(blast_div, cfg, tools, gx_db)
    if not gx_div:
        return "", f"blast-div '{blast_div}' has no gx-div mapping"
    return gx_div, f"{source} -> blast-div '{blast_div}' -> {how}"


def _tools(cfg: Dict[str, Any]) -> Dict[str, str]:
    tools = cfg.get("tools", {})
    return {
        "gx": tools.get("gx", "gx"),
        "run_gx": tools.get("run_gx", "run_gx"),
        "samtools": tools.get("samtools", "samtools"),
        "vg": tools.get("vg", "vg"),
    }


def _missing(tools: Dict[str, str], *roles: str) -> List[str]:
    return [r for r in roles if not runner.which(tools[r])]


# ── mode ────────────────────────────────────────────────────────────────────

def _decide_mode(md: Metadata, q2: Dict[str, Any], findings: List[Finding],
                 lang: str) -> Optional[str]:
    """Return ``probe`` / ``linear``, or ``None`` for a refused request."""
    requested = str(q2.get("mode", "probe")).strip().lower()
    has_reference = bool(md.reference_name)

    if requested == "merge":
        findings.append(_plain(
            "QC2.MODE", Status.WARN,
            "qc2.mode 'merge' is deprecated; use 'linear' instead",
            observed="merge", threshold="linear"))
        requested = "linear"

    if requested not in {"probe", "linear"}:
        findings.append(_plain(
            "QC2.MODE", Status.FAIL,
            f"unknown QC2 mode '{requested}'",
            observed=requested, threshold="probe or linear",
            action="Set qc2.mode to 'probe' or 'linear'"))
        return None

    if requested == "linear":
        return "linear"

    if not has_reference:
        findings.append(_f(
            "QC2.MODE", Status.WARN, "W_LOW_SENSITIVITY_MODE", lang,
            observed=requested, threshold="linear",
            detail="No reference path was declared. QC2 uses one GX run per haplotype."))
        return "linear"

    return "probe"


# ── probe mode ──────────────────────────────────────────────────────────────

def _flank_for(probe_length: int) -> int:
    """``--probe-length`` -> ``--flank``.

    A probe is the variant allele plus the flank on each side, so the flank is
    about half the requested length.  The allele's own length is only known per
    variant, so the nominal length is ``2 * flank``; the median actually
    produced is measured from the probe metadata and reported.
    """
    return max(1, int(probe_length) // 2)


def _median_probe_length(meta_gz: str, limit: int = 50_000, *,
                         flanks_only: bool = False) -> Optional[int]:
    """Median total length or flanking context, excluding the variable ALT."""
    if not os.path.exists(meta_gz):
        return None
    op = gzip.open if meta_gz.endswith(".gz") else open
    lengths: List[int] = []
    try:
        with op(meta_gz, "rt", encoding="utf-8", errors="replace") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            if "sequence_length" not in header:
                return None
            idx = header.index("sequence_length")
            if flanks_only:
                if not {"variant_region_start", "variant_region_end"} <= set(header):
                    return None
                left = header.index("variant_region_start")
                right = header.index("variant_region_end")
            for i, line in enumerate(fh):
                if i >= limit:
                    break
                parts = line.rstrip("\n").split("\t")
                if idx < len(parts):
                    try:
                        n = int(parts[idx])
                        if flanks_only:
                            a, b = int(parts[left]), int(parts[right])
                            if not 0 <= a <= b <= n:
                                continue
                            n -= b - a
                        lengths.append(n)
                    except (ValueError, IndexError):
                        continue
    except (OSError, EOFError):
        return None
    if not lengths:
        return None
    lengths.sort()
    return lengths[len(lengths) // 2]


def _step_probes(md: Metadata, cfg: Dict[str, Any], outdir_root: str,
                 outdir: str, logdir: str, tools: Dict[str, str],
                 findings: List[Finding], lang: str, threads: int
                 ) -> Optional[Tuple[str, str]]:
    """Variant alleles plus flank -> probe FASTA + probe metadata."""
    q2 = cfg.get("qc2", {})
    check = "QC2.PROBES"

    ref_fa = md.resolve(md.reference_fasta) if md.reference_fasta else None
    if not ref_fa or not os.path.exists(ref_fa):
        findings.append(_f(check, Status.FAIL, "E_REFERENCE_FASTA_MISSING", lang,
                           observed=ref_fa or md.reference_fasta))
        return None

    vcf = S.product_path(outdir_root, "graph.deconstruct.vcf.gz")
    if vcf is None:
        findings.append(_plain(
            check, Status.SKIPPED,
            "probe extraction needs the deconstruct VCF, which prepare did not "
            "produce",
            action="Run 'pgqc prepare' (it deconstructs the graph against the "
                   "reference path)"))
        return None

    if not os.path.exists(ref_fa + ".fai"):
        if _missing(tools, "samtools"):
            findings.append(_plain(
                check, Status.SKIPPED,
                f"{os.path.basename(ref_fa)} has no .fai index and samtools is "
                f"not on PATH", action=f"Run: samtools faidx {ref_fa}"))
            return None
        try:
            runner.run([tools["samtools"], "faidx", ref_fa], logdir=logdir,
                       label="samtools_faidx_qc2", inputs=[ref_fa],
                       outputs=[ref_fa + ".fai"])
        except runner.ToolError as exc:
            findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                               observed="samtools faidx", detail=str(exc)))
            return None

    probe_length = int(q2.get("probe_length", 5000))
    flank = _flank_for(probe_length)
    probes_fa = os.path.join(outdir, "probes.fa.gz")
    probes_meta = os.path.join(outdir, "probes.meta.tsv.gz")

    args = [ref_fa, vcf,
            "--mode", str(q2.get("probe_mode", "allele")),
            "--flank", str(flank),
            "--block-gap", str(int(q2.get("block_gap", 10000))),
            "--max-block-span", str(int(q2.get("max_block_span", 100000))),
            "--threads", str(threads),
            "--output-fasta", probes_fa,
            "--metadata", probes_meta]
    if q2.get("skip_snps", True):
        args.append("--skip-snps")
    if q2.get("require_phased", True):
        args.append("--require-phased")

    try:
        res = S.run_script("qc2_vcf_to_fcs_gx_probes", args, logdir, "qc2_probes",
                           inputs=[ref_fa, vcf], outputs=[probes_fa, probes_meta],
                           check=False)
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_vcf_to_fcs_gx_probes", detail=str(exc)))
        return None

    dep = S.missing_dependency(res)
    if dep:
        findings.append(_plain(
            check, Status.SKIPPED,
            f"probes were not built: the extraction script needs the Python "
            f"package '{dep}'",
            action=f"Install it (pip install {dep} / conda install {dep})"))
        return None
    if res.returncode != 0 or not all(os.path.isfile(p) for p in (probes_fa, probes_meta)):
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_vcf_to_fcs_gx_probes",
                           detail=f"exit {res.returncode}: {res.tail(4)}"))
        return None

    measured = _median_probe_length(probes_meta)
    if measured is None:
        findings.append(_plain(
            check, Status.NA,
            "No usable variant probes were produced. GX has no sequence to screen.",
            action="Check the VCF, phasing and variant filters in the probe log."))
        return None
    context = _median_probe_length(probes_meta, flanks_only=True)
    if context is not None and abs(context - 2 * flank) > 0.2 * (2 * flank):
        findings.append(_plain(
            check, Status.WARN,
            f"Median flanking context is {context} bp across both sides of the variant.",
            observed=context, threshold=2 * flank,
            action="Check contig boundaries and the available flanking sequence."))
    findings.append(_plain(
        check, Status.PASS,
        f"probes built: median {measured or '?'} bp "
        f"(probe_length {probe_length} -> flank {flank})",
        observed=measured))
    return probes_fa, probes_meta


def _run_gx_pipeline(cmd_a: Sequence[str], cmd_b: Sequence[str], infile: str,
                     outfile: str, logdir: str, label: str, threads: Optional[int] = None
                     ) -> Tuple[int, str]:
    """``gx split-fasta | gx align`` with the probe FASTA on stdin.

    A shell pipeline would be simpler but would not exist on every host the
    package runs on, and its exit status is the last command's only.  Two
    subprocesses with a pipe keeps the failure of either visible.
    """
    os.makedirs(logdir, exist_ok=True)
    log_path = os.path.join(logdir, f"{label}.cmd.log")
    op = gzip.open if infile.endswith(".gz") else open
    env = dict(os.environ, GX_NUM_CORES=str(threads)) if threads else None
    # Popen(stdin=gzip.open(...)) passes the compressed file descriptor.
    # Pump decoded FASTA into the first process with bounded memory instead.
    with open(log_path, "w", encoding="utf-8") as log:
        try:
            with op(infile, "rb") as src, open(outfile, "wb") as dst, \
                    subprocess.Popen(list(cmd_a), stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, stderr=log) as p1:
                try:
                    p2 = subprocess.Popen(list(cmd_b), stdin=p1.stdout,
                                          stdout=dst, stderr=log, env=env)
                finally:
                    p1.stdout.close()
                with p2:
                    try:
                        with p1.stdin:
                            shutil.copyfileobj(src, p1.stdin, 1024 * 1024)
                    except BrokenPipeError:
                        return p2.wait() or p1.wait() or 1, log_path
                return p2.returncode or p1.wait(), log_path
        except (OSError, EOFError) as exc:
            print(f"GX pipeline failed for {infile}: {exc}", file=log)
            return 1, log_path


def _step_gx(md: Metadata, cfg: Dict[str, Any], probes_fa: str, outdir: str,
             logdir: str, tools: Dict[str, str], findings: List[Finding],
             lang: str) -> Optional[Tuple[str, str]]:
    """``gx align`` on the probes, then ``gx taxify`` for the taxon."""
    q2 = cfg.get("qc2", {})
    check = "QC2.GX"

    missing = _missing(tools, "gx")
    if missing:
        findings.append(_plain(
            check, Status.SKIPPED,
            f"FCS-GX was not run: {', '.join(missing)} not found on PATH",
            observed=sorted(missing),
            action="Install FCS-GX (gx, run_gx) and set databases.fcs_gx"))
        return None

    gx_db = str(cfg.get("databases", {}).get("fcs_gx") or "")
    if not gx_db or not os.path.exists(gx_db):
        findings.append(_f(check, Status.SKIPPED, "E_DB_MISSING", lang,
                           observed=gx_db or "(not configured)",
                           detail="the FCS-GX database (databases.fcs_gx) is "
                                  "not configured or does not exist"))
        return None

    division, div_source = _resolve_gx_division(cfg, md, tools)
    if not division:
        findings.append(_plain(
            check, Status.SKIPPED,
            "the FCS-GX division could not be derived for this species: "
            + div_source,
            observed=div_source,
            action=f"Set {_DIV_HINT}"))
        return None

    hits = os.path.join(outdir, "gx_hits.tsv")
    report = os.path.join(outdir, "gx_out_report.tsv")
    rc, log_path = _run_gx_pipeline(
        [tools["gx"], "split-fasta"],
        [tools["gx"], "align", f"--gx-db={gx_db}"],
        probes_fa, hits, logdir, "gx_align", int(cfg.get("resources", {}).get("threads") or 1))
    if rc != 0 or not os.path.exists(hits) or os.path.getsize(hits) == 0:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="gx align",
                           detail=f"exit {rc}; log {os.path.basename(log_path)}"))
        return None

    try:
        runner.run([tools["gx"], "taxify", "-i", hits, "-o", report,
                    "--asserted-div", division, "--gx-db", gx_db],
                   logdir=logdir, label="gx_taxify", inputs=[hits],
                   outputs=[report])
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="gx taxify", detail=str(exc)))
        return None
    return hits, report


def _step_report(md: Metadata, cfg: Dict[str, Any], probes_meta: str,
                 hits: str, report: str, outdir: str, logdir: str,
                 findings: List[Finding], lang: str, thresholds: str = ""
                 ) -> Optional[Dict[str, str]]:
    """``qc2_pan_fcs_report``: hits + taxify report -> genome intervals."""
    q2 = cfg.get("qc2", {})
    check = "QC2.REPORT"

    taxdump = str(cfg.get("databases", {}).get("taxdump") or "")
    if not taxdump or not os.path.isdir(taxdump):
        findings.append(_plain(
            check, Status.SKIPPED,
            "contamination intervals need the NCBI taxonomy dump directory "
            "(nodes.dmp / names.dmp / division.dmp)",
            observed=taxdump or "(not configured)",
            action="Set databases.taxdump to the unpacked taxdump directory"))
        return None

    outs = {
        "clusters": os.path.join(outdir, "clusters.tsv"),
        "intervals": os.path.join(outdir, "intervals.tsv"),
        "samples": os.path.join(outdir, "samples.tsv"),
        "summary": os.path.join(outdir, "summary.txt"),
    }
    min_rank = str(q2.get("min_rank", "cross_phylum"))
    args = ["--metadata", probes_meta, "--hits", hits, "--preanalysis", report,
            "--taxonomy-dir", taxdump,
            "--target-taxid", str(md.taxid),
            "--min-rank", min_rank,
            "--merge-gap", str(int(q2.get("merge_gap", 1000))),
            "--report-min-coverage", str(float(q2.get("report_min_coverage", 0.5))),
            "--min-variant-overlap-bp", str(int(q2.get("min_variant_overlap_bp", 1000))),
            "--output-clusters", outs["clusters"],
            "--output-intervals", outs["intervals"],
            "--output-samples", outs["samples"],
            "--summary", outs["summary"]]
    if thresholds:
        args += ["--thresholds", thresholds]
    if q2.get("probe_review"):
        outs["probe_review"] = os.path.join(outdir, "probe_review.tsv")
        args += ["--output-review", outs["probe_review"]]

    try:
        run = S.run_script("qc2_pan_fcs_report", args, logdir, "qc2_pan_fcs_report",
                           inputs=[probes_meta, hits, report],
                           outputs=list(outs.values()), check=False)
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_pan_fcs_report", detail=str(exc)))
        return None

    if (run.returncode != 0 or not os.path.exists(outs["samples"])
            or ("probe_review" in outs and not os.path.isfile(outs["probe_review"]))):
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_pan_fcs_report",
                           detail=f"exit {run.returncode}: {run.tail(4)}"))
        return None
    return outs


def _valid_interval(row: Dict[str, str], sample_key: str, *, probe: bool) -> bool:
    try:
        if not row.get(sample_key) or not 0 < int(row["start"]) <= int(row["end"]):
            return False
        if probe:
            return (bool(row.get("chrom") and row.get("s_name"))
                    and int(row["span_length"]) > 0 and int(row["s_taxid"]) > 0)
        return True
    except (KeyError, TypeError, ValueError):
        return False


def _collect_intervals(samples_tsv: str, min_rank: str, findings: List[Finding],
                       lang: str, linear_mode: bool = False) -> int:
    """Turn the per-sample interval table into findings.

    Returns the number of contaminated rows found.
    """
    header, rows = S.read_tsv(samples_tsv)
    required = {"sample", "chrom", "start", "end", "span_length", "s_taxid", "s_name"}
    if not required.issubset(header) or any(
            not _valid_interval(r, "sample", probe=True) for r in rows):
        findings.append(_f("QC2.REPORT", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_pan_fcs_report",
                           detail="invalid or incomplete samples.tsv"))
        return 0
    if not rows:
        if min_rank in _UNCALIBRATED_RANKS:
            findings.append(_f(
                "QC2.CONTAM", Status.NA, "NA_RANK_NOT_CALIBRATED", lang,
                observed=min_rank,
                detail=f"no contamination was reported at '{min_rank}', but "
                       f"the screen has limited sensitivity at this rank and "
                       f"cannot establish absence"))
        else:
            findings.append(_plain(
                "QC2.CONTAM", Status.PASS,
                f"no foreign sequence at or beyond '{min_rank}'",
                observed=0))
        return 0

    status = Status.WARN if linear_mode else Status.FAIL
    for row in rows:
        findings.append(_f(
            "QC2.CONTAM", status,
            ("W_LINEAR_INTERVAL" if linear_mode else
             "CONTAM_CROSS_PHYLUM" if min_rank == "cross_phylum" else
             "CONTAM_BY_RANK"), lang,
            sample=row.get("sample", ""),
            observed=row.get("span_length", ""),
            threshold=min_rank,
            detail=f"{row.get('chrom', '?')}:{row.get('start', '?')}-"
                   f"{row.get('end', '?')} · {row.get('s_name', '?')} "
                   f"(taxid {row.get('s_taxid', '?')})"))
    return len(rows)


# ── linear mode ─────────────────────────────────────────────────────────────

def _run_linear(md: Metadata, cfg: Dict[str, Any], outdir_root: str,
                outdir: str, logdir: str, tools: Dict[str, str],
                findings: List[Finding], lang: str, *, resume: bool = True) -> Dict[str, int]:
    """Keep per-haplotype results separate until coordinates have been restored."""
    check = "QC2.LINEAR"
    base = Path(outdir)
    base.mkdir(parents=True, exist_ok=True)
    stats = dict(haplotypes=0, completed=0, failed=0, intervals=0, reused=0)
    if _missing(tools, "run_gx"):
        findings.append(_plain(check, Status.SKIPPED, "run_gx is unavailable",
                               action="Install FCS-GX and set tools.run_gx"))
        return stats
    gx_db = str(cfg.get("databases", {}).get("fcs_gx") or "")
    division, _ = _resolve_gx_division(cfg, md, tools)
    if not gx_db or not os.path.exists(gx_db) or not division:
        findings.append(_plain(check, Status.SKIPPED,
                               "linear mode needs databases.fcs_gx and a GX division",
                               action=f"Set databases.fcs_gx and {_DIV_HINT}"))
        return stats
    resources = cfg.get("resources", {})
    paths = S.paths_by_stem(outdir_root)
    haplotypes = list(_linear.haplotypes(md))
    if not haplotypes:
        findings.append(_plain(check, Status.SKIPPED, "no haplotypes to screen"))
        return stats
    stats["haplotypes"] = len(haplotypes)
    interval_rows, mapping, outcomes = [], [], []
    for index, (stem, sample, hap) in enumerate(haplotypes, 1):
        try:
            ids, rows, reused = _linear.screen_one(
                stem=stem, index=index, root=outdir_root, base=base, paths=paths,
                tools=tools, logdir=logdir, taxid=md.taxid, division=division,
                gx_db=gx_db, threads=int(resources.get("threads") or 1),
                resume=resume, keep=bool(resources.get("keep_intermediate")))
        except (OSError, EOFError, ValueError, runner.ToolError, csv.Error) as exc:
            stats["failed"] += 1
            findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                               sample=sample, hap=hap, observed=stem, detail=str(exc)))
            outcomes.append([stem, "failed", ""])
            continue
        outcomes.append([stem, "reused" if reused else "completed", len(rows)])
        stats["completed"] += 1
        stats["reused"] += int(reused)
        interval_rows.extend(rows)
        mapping.extend((key, *v) for key, v in ids.items())

    stats["intervals"] = len(interval_rows)
    for name, header, data in (
        (_linear.SEQUENCES, _linear.MAP, mapping),
        (_linear.INTERVALS, _linear.COLUMNS,
         ([r[k] for k in _linear.COLUMNS] for r in interval_rows)),
        ("linear_status.tsv", ("haplotype", "status", "intervals"), outcomes),
    ):
        partial = base / (name + ".part")
        _linear.write_table(partial, header, data)
        partial.replace(base / name)
    failed, completed = stats["failed"], stats["completed"]
    if failed:
        findings.append(_plain(
            check, Status.WARN,
            "linear screening was incomplete, so a negative result cannot be interpreted",
            observed={"completed": completed, "failed": failed,
                      "haplotypes": len(haplotypes)},
            action="Resolve the failed haplotype runs and rerun QC2."))
        if not interval_rows:
            return stats
    if not interval_rows:
        findings.append(_f("QC2.CONTAM", Status.WARN, "W_LOW_SENSITIVITY_MODE",
                           lang, observed="linear", threshold="probe",
                           detail="GX returned no EXCLUDE, TRIM or FIX action. Review short insertions separately."))
        return stats

    for row in interval_rows:
        start = S.as_int(row.get("start"), 0) or 0
        end = S.as_int(row.get("end"), 0) or 0
        findings.append(_f(
            "QC2.CONTAM", Status.WARN, "W_LINEAR_INTERVAL", lang,
            sample=row.get("sample_id", ""), observed=max(0, end - start + 1),
            threshold="linear",
            detail=f"{row.get('contig', '?')}:{start}-{end}"))
    return stats


# ── adapter / vector scan ───────────────────────────────────────────────────

def _run_adapter(md: Metadata, cfg: Dict[str, Any], outdir_root: str,
                 outdir: str, logdir: str, findings: List[Finding],
                 lang: str, threads: int, metrics: Optional[Dict[str, Any]] = None) -> None:
    """Scan the graph against UniVec for vector / adapter sequence.

    Optional: only when a UniVec database is configured.  ``tiered`` is the
    default because an exact scan only finds an adapter copied without a single
    substitution; ``exact`` remains available for the stricter claim.
    """
    q2 = cfg.get("qc2", {})
    check = "QC2.ADAPTER"
    univec = str(cfg.get("databases", {}).get("univec") or "")
    if not univec:
        findings.append(_plain(
            check, Status.NA,
            "no UniVec database is configured, so adapter/vector screening did "
            "not run", action="Set databases.univec to enable it"))
        return
    if not os.path.exists(univec):
        findings.append(_f(check, Status.FAIL, "E_DB_MISSING", lang,
                           observed=univec, detail="databases.univec does not exist"))
        return

    gfa = S.product_path(outdir_root, "graph.p.gfa")
    if gfa is None:
        findings.append(_plain(
            check, Status.SKIPPED,
            "adapter screening needs graph.p.gfa from prepare",
            action="Run 'pgqc prepare' first"))
        return

    db = os.path.join(outdir, "univec.npz")
    mode = q2.get("adapter_match_mode", "tiered")
    floor = q2.get("adapter_short_min", 28)
    review = False
    if mode == "tiered":
        from ..scripts.vector_tiered import DEFAULT_TIERS, parse_tiers
        tiers = q2.get("adapter_tiers", DEFAULT_TIERS)
        review = q2.get("adapter_short_review", True) and parse_tiers(tiers)[0][0] == 50
        if review:
            tiers = f"{floor}:1.00," + tiers
    build_args = ["build", "--ref", univec, "-o", db]
    # A user-supplied FASTA containing only 20-24 bp adapters has no
    # 25-mers. The actual tiered search builds its own seed index.
    if review and floor < 25:
        build_args += ["-k", str(floor)]
    # An executed QC2 step may have a new UniVec input. Only the whole-step
    # checkpoint can safely decide to reuse the previous scan.
    try:
        S.run_script("vector_scan", build_args,
                     logdir, "vector_build", inputs=[univec], outputs=[db])
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="vector_scan build", detail=str(exc)))
        return

    hits = os.path.join(outdir, "adapter_hits.tsv")
    candidates = Path(outdir) / "adapter_short_candidates.tsv"
    junctions = Path(outdir) / "adapter_junction_candidates.tsv"
    scan_output = hits + ".part" if review else hits
    args = ["scan", "--db", db, "--gfa", gfa, "--out", scan_output,
            "--min-hits", str(int(q2.get("vector_min_hits", 5))),
            "--min-run", str(int(q2.get("vector_min_run", 0))),
            "--threads", str(threads),
            "--match-mode", mode]
    if mode == "tiered":
        args += ["--vector-fasta", univec, "--tiers", tiers]
    junction_review = review and q2.get("adapter_junction_review", False)
    outputs = [scan_output]
    if junction_review:
        pending = str(junctions) + ".part"
        args += ["--junction-out", pending]
        outputs.append(pending)
    try:
        res = S.run_script("vector_scan", args, logdir, "vector_scan",
                           inputs=[db, gfa, univec], outputs=outputs, check=False)
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="vector_scan scan", detail=str(exc)))
        return
    dep = S.missing_dependency(res)
    if dep:
        findings.append(_plain(
            check, Status.SKIPPED,
            f"adapter screening needs the Python package '{dep}'",
            action=f"Install {dep}"))
        return
    if res.returncode != 0:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="vector_scan scan",
                           detail=f"exit {res.returncode}: {res.tail(4)}"))
        return

    header, rows = S.read_tsv(scan_output) if os.path.exists(scan_output) else ([], [])
    if not {"seq", "run_len", "sources"}.issubset(header):
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="vector_scan scan",
                           detail="adapter output is missing or has an invalid header"))
        return
    if review:
        try:
            short = [r for r in rows if int(r["run_len"]) < 50]
            rows = [r for r in rows if int(r["run_len"]) >= 50]
            if any(int(r["run_len"]) < floor or float(r.get("identity", 0)) != 1 for r in short):
                raise ValueError("invalid short UniVec candidate")
        except (TypeError, ValueError) as exc:
            findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                               observed="vector_scan scan", detail=str(exc)))
            return
        for target, records in ((candidates, short), (Path(hits), rows)):
            temp = target.with_suffix(".tmp")
            _linear.write_table(temp, header, ([r[key] for key in header] for r in records))
            temp.replace(target)
        Path(scan_output).unlink()
        if metrics is not None:
            metrics["adapter_short_candidates"] = str(candidates)
            metrics["adapter_short_count"] = len(short)
            metrics["adapter_short_min"] = floor
        if short:
            findings.append(_f("QC2.ADAPTER.SHORT", Status.NA, "NA_SHORT_VECTOR_REVIEW",
                               lang, observed=len(short), threshold=floor))
    elif candidates.exists():
        # The previous run might have used a different tier policy.
        candidates.unlink()
    if junction_review:
        from ..scripts.vector_junction import FIELDS
        try:
            with open(pending, encoding="utf-8", newline="") as h:
                reader = csv.DictReader(h, delimiter="\t")
                if tuple(reader.fieldnames or ()) != FIELDS:
                    raise ValueError("invalid junction table")
                count = 0
                for row in reader:
                    if float(row["identity"]) != 1 or not floor <= int(row["run_len"]) < 50:
                        raise ValueError("invalid junction match")
                    count += 1
            Path(pending).replace(junctions)
        except (OSError, ValueError, TypeError) as exc:
            findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                               observed="vector junction scan", detail=str(exc)))
            return
        if metrics is not None:
            metrics["adapter_junction_candidates"] = str(junctions)
            metrics["adapter_junction_count"] = count
        if count:
            findings.append(_f("QC2.ADAPTER.JUNCTION", Status.NA, "NA_VECTOR_JUNCTION_REVIEW",
                               lang, observed=count, threshold=floor))
    elif junctions.exists():
        junctions.unlink()
    if not rows:
        findings.append(_plain(
            check, Status.PASS, "no vector/adapter hit met the reporting criteria",
            observed=0))
        return
    for row in rows[:50]:
        findings.append(_f(
            check, Status.WARN, "W_UNIVEC_MATCH", lang,
            contig=row["seq"], observed=row["run_len"], detail=row["sources"]))
    if len(rows) > 50:
        findings.append(_plain(
            check, Status.WARN,
            f"{len(rows)} adapter/vector hits in total (first 50 shown)",
            observed=len(rows)))


# ── entry point ─────────────────────────────────────────────────────────────

def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc qc2``."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="qc2")
    md = load_metadata(args.metadata)
    tools = _tools(cfg)
    threads = int(cfg.get("resources", {}).get("threads") or 1)

    outdir = os.path.join(args.outdir, "qc2")
    logdir = os.path.join(args.outdir, "logs")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)

    q2 = {k: v for k, v in cfg.get("qc2", {}).items() if k != "provenance"}
    # Never attribute an earlier optional screen to a new run.
    (Path(outdir) / "probe_review.tsv").unlink(missing_ok=True)
    res.params = {"qc2": q2}
    thresholds = str(getattr(args, "thresholds", None) or q2.get("thresholds") or "")

    findings: List[Finding] = []
    mode = _decide_mode(md, q2, findings, lang)
    res.metrics["mode"] = mode or "refused"
    div, div_source = _resolve_gx_division(cfg, md, tools)
    res.metrics["gx_division"] = {"value": div, "source": div_source}

    if mode is None:
        res.findings.extend(findings)
        return res

    if S.prepare_manifest(args.outdir) is None:
        findings.append(_plain(
            "QC2.PREPARE", Status.SKIPPED,
            "no prepare output was found, so the graph products this module "
            "reads are missing",
            action="Run 'pgqc prepare' first"))
        res.findings.extend(findings)
        return res

    if mode == "probe":
        built = _step_probes(md, cfg, args.outdir, outdir, logdir, tools,
                             findings, lang, threads)
        if built is not None:
            probes_fa, probes_meta = built
            res.metrics["probes"] = {
                "fasta": probes_fa, "metadata": probes_meta,
                "median_length": _median_probe_length(probes_meta),
            }
            gx = _step_gx(md, cfg, probes_fa, outdir, logdir, tools, findings, lang)
            if gx is not None:
                hits, report = gx
                outs = _step_report(md, cfg, probes_meta, hits, report, outdir,
                                    logdir, findings, lang, thresholds)
                if outs is not None:
                    res.metrics["report_outputs"] = outs
                    _collect_intervals(outs["samples"], str(q2.get("min_rank",
                                                                   "cross_phylum")),
                                       findings, lang)
    else:
        res.metrics["linear"] = _run_linear(
            md, cfg, args.outdir, outdir, logdir, tools, findings, lang,
            resume=getattr(args, "resume", True))
        if res.metrics["linear"]["completed"]:
            products = [os.path.join(outdir, p) for p in
                        (_linear.SEQUENCES, _linear.INTERVALS, "linear_status.tsv")]
            for stem, _, _ in _linear.haplotypes(md):
                products.extend(os.path.join(outdir, "gx_linear", stem, p) for p in
                                (_linear.ACTION, _linear.SEQUENCES, _linear.INTERVALS, _linear.RECEIPT))
            res.metrics["linear_outputs"] = products

    _run_adapter(md, cfg, args.outdir, outdir, logdir, findings, lang, threads, res.metrics)

    res.findings.extend(findings)
    res.metrics["outdir"] = outdir
    res.metrics["provenance"] = cfg.get("qc2", {}).get("provenance", {})
    res.databases = [
        {"key": "fcs_gx", "path": cfg.get("databases", {}).get("fcs_gx", "")},
        {"key": "univec", "path": cfg.get("databases", {}).get("univec", "")},
    ]
    return res
