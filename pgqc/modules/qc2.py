"""``pgqc qc2``: is there foreign sequence in this pangenome?

Two ways to ask FCS-GX, and they are not interchangeable:

``probe`` (default)
    Needs a reference path and the deconstruct VCF.  ``prepare`` writes a probe
    -- a variant allele with fixed flank on both sides -- for every variant, FCS-GX
    is run on the probes, and ``qc2_pan_fcs_report`` turns the hits into genome
    intervals.  A short insertion keeps its own probe, so it is not diluted by
    the rest of the genome.  This is the path the thresholds were calibrated on.

``merge`` (fallback only)
    No reference path: every haplotype is handed to ``run_gx`` as one sequence.
    A short insert is then a small fraction of a whole-genome sequence and its
    coverage does not reach the threshold, so sensitivity is structurally lower.
    Design D6 makes it a fallback rather than a fast mode: the tool knows there
    is no reference path and says so (``W_LOW_SENSITIVITY_MODE``), and the
    strongest status a merge run can reach is WARN.

Asking for ``merge`` while a reference path exists is refused
(``E_MERGE_MODE_REQUIRES_NO_REFERENCE``) rather than silently honoured.

Settings with no implementation behind them are reported, not ignored: a
``min_rank`` whose threshold was never calibrated (``cross_order``) reports NA
instead of a pass, because "nothing found at a rank with no calibrated
threshold" is not evidence of absence.

Adapter / vector screening is a separate scan of the graph against UniVec, run
when a UniVec database is configured.
"""

from __future__ import annotations

import gzip
import os
import shutil
import subprocess
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .. import runner
from ..metadata import Metadata
from ..naming import make_stem
from ..status import Finding, ModuleResult, Status
from . import _script as S

#: ranks whose threshold was never calibrated -- the calibration set had no
#: positive samples, so recall is 0 and a clean result proves nothing.
_UNCALIBRATED_RANKS = ("cross_order",)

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
    """``"probe"`` / ``"merge"``, or ``None`` when the request is refused."""
    requested = str(q2.get("mode", "probe"))
    has_reference = bool(md.reference_name)

    if requested == "merge":
        if has_reference:
            findings.append(_f(
                "QC2.MODE", Status.FAIL, "E_MERGE_MODE_REQUIRES_NO_REFERENCE",
                lang, observed=md.reference_name,
                detail="the graph declares reference path "
                       f"'{md.reference_name}', so probe mode must be used; "
                       "merge-mode sensitivity is too low to be a choice"))
            return None
        return "merge"

    if not has_reference:
        findings.append(_f(
            "QC2.MODE", Status.WARN, "W_LOW_SENSITIVITY_MODE", lang,
            observed=requested, threshold="merge",
            detail="no reference path is declared, so QC2 fell back to merge "
                   "mode; short insertions (under about 5 kb) are diluted by "
                   "the whole-genome sequence and are much less likely to be "
                   "detected"))
        return "merge"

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


def _median_probe_length(meta_gz: str, limit: int = 50_000) -> Optional[int]:
    """Median ``sequence_length`` over the first ``limit`` rows of the metadata."""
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
            for i, line in enumerate(fh):
                if i >= limit:
                    break
                parts = line.rstrip("\n").split("\t")
                if idx < len(parts):
                    try:
                        lengths.append(int(parts[idx]))
                    except ValueError:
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
    if res.returncode != 0 or not os.path.exists(probes_fa):
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_vcf_to_fcs_gx_probes",
                           detail=f"exit {res.returncode}: {res.tail(4)}"))
        return None

    measured = _median_probe_length(probes_meta)
    if measured and abs(measured - probe_length) > 0.2 * probe_length:
        findings.append(_plain(
            check, Status.WARN,
            f"probes have a median length of {measured} bp, not the requested "
            f"{probe_length} bp (flank {flank} bp per side plus the allele)",
            observed=measured, threshold=probe_length,
            action="Adjust qc2.probe_length so the measured median is the "
                   "length you want"))
    findings.append(_plain(
        check, Status.PASS,
        f"probes built: median {measured or '?'} bp "
        f"(probe_length {probe_length} -> flank {flank})",
        observed=measured))
    return probes_fa, probes_meta


def _run_gx_pipeline(cmd_a: Sequence[str], cmd_b: Sequence[str], infile: str,
                     outfile: str, logdir: str, label: str
                     ) -> Tuple[int, str]:
    """``gx split-fasta | gx align`` with the probe FASTA on stdin.

    A shell pipeline would be simpler but would not exist on every host the
    package runs on, and its exit status is the last command's only.  Two
    subprocesses with a pipe keeps the failure of either visible.
    """
    os.makedirs(logdir, exist_ok=True)
    log_path = os.path.join(logdir, f"{label}.cmd.log")
    op = gzip.open if infile.endswith(".gz") else open
    with op(infile, "rb") as src, open(outfile, "wb") as dst, \
            open(log_path, "w", encoding="utf-8") as log:
        p1 = subprocess.Popen(list(cmd_a), stdin=src, stdout=subprocess.PIPE,
                              stderr=log)
        p2 = subprocess.Popen(list(cmd_b), stdin=p1.stdout, stdout=dst,
                              stderr=log)
        p1.stdout.close()
        rc2 = p2.wait()
        rc1 = p1.wait()
    return (rc2 if rc2 != 0 else rc1), log_path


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
        probes_fa, hits, logdir, "gx_align")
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
            "--output-clusters", outs["clusters"],
            "--output-intervals", outs["intervals"],
            "--output-samples", outs["samples"],
            "--summary", outs["summary"]]
    if thresholds:
        args += ["--thresholds", thresholds]

    try:
        run = S.run_script("qc2_pan_fcs_report", args, logdir, "qc2_pan_fcs_report",
                           inputs=[probes_meta, hits, report],
                           outputs=list(outs.values()), check=False)
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_pan_fcs_report", detail=str(exc)))
        return None

    if run.returncode != 0 or not os.path.exists(outs["samples"]):
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc2_pan_fcs_report",
                           detail=f"exit {run.returncode}: {run.tail(4)}"))
        return None
    return outs


def _collect_intervals(samples_tsv: str, min_rank: str, findings: List[Finding],
                       lang: str, merge_mode: bool = False) -> int:
    """Turn the per-sample interval table into findings.

    Returns the number of contaminated rows found.
    """
    _header, rows = S.read_tsv(samples_tsv)
    if not rows:
        if min_rank in _UNCALIBRATED_RANKS:
            findings.append(_f(
                "QC2.CONTAM", Status.NA, "NA_RANK_NOT_CALIBRATED", lang,
                observed=min_rank,
                detail=f"no contamination was reported at '{min_rank}', but "
                       f"this rank was never calibrated (the calibration set "
                       f"had no positive samples), so this is not evidence of "
                       f"absence"))
        else:
            findings.append(_plain(
                "QC2.CONTAM", Status.PASS,
                f"no foreign sequence at or beyond '{min_rank}'",
                observed=0))
        return 0

    status = Status.WARN if merge_mode else Status.FAIL
    for row in rows:
        findings.append(_f(
            "QC2.CONTAM", status, "CONTAM_CROSS_PHYLUM", lang,
            sample=row.get("sample", ""),
            observed=row.get("span_length", ""),
            threshold=min_rank,
            detail=f"{row.get('span_length', '?')} bp at "
                   f"{row.get('chrom', '?')}:{row.get('start', '?')}-"
                   f"{row.get('end', '?')} from {row.get('s_name', '?')} "
                   f"(taxid {row.get('s_taxid', '?')})"
                   + (" [merge mode: severity capped at WARN]" if merge_mode
                      else "")))
    return len(rows)


# ── merge mode ──────────────────────────────────────────────────────────────

def _merge_haplotypes(md: Metadata, outdir_root: str, outdir: str,
                      logdir: str, tools: Dict[str, str],
                      findings: List[Finding], lang: str) -> Optional[str]:
    """One FASTA holding every haplotype the metadata declares."""
    check = "QC2.MERGE"
    out_fa = os.path.join(outdir, "all_haplotypes.fa")
    if os.path.exists(out_fa):
        return out_fa

    parts: List[str] = []
    gbz = S.product_path(outdir_root, "graph.gbz")
    by_stem = S.paths_by_stem(outdir_root)
    for s in md.samples:
        for hap in (s.haplotypes or [str(h) for h in range(1, (s.ploidy or 1) + 1)]):
            stem = make_stem(s.name, hap)
            fa = S.product_path(outdir_root, f"haplotypes/{stem}.fa")
            if fa is None:
                names, bp, known = by_stem.get(stem, ([], 0, False))
                if gbz is None or not names:
                    findings.append(_plain(
                        check, Status.SKIPPED,
                        f"{stem}: no haplotype FASTA and it cannot be "
                        f"re-extracted",
                        action="Run 'pgqc prepare --keep-fa' so the sequences "
                               "are kept"))
                    return None
                fa = S.extract_haplotype(gbz, stem, names,
                                         os.path.join(outdir, f"{stem}.fa"),
                                         bp, known, logdir, tools["vg"])
                if fa is None:
                    findings.append(_f(
                        check, Status.FAIL, "E_HAPLOTYPE_LENGTH_MISMATCH", lang,
                        sample=s.name, hap=hap, observed=stem,
                        detail=f"{stem}: the re-extracted FASTA disagrees with "
                               f"the path table"))
                    return None
                parts.append(fa)
                continue
            parts.append(fa)

    if not parts:
        findings.append(_plain(check, Status.SKIPPED,
                               "no haplotype FASTA is available to merge"))
        return None

    with open(out_fa, "wb") as out:
        for fa in parts:
            op = gzip.open if fa.endswith(".gz") else open
            with op(fa, "rb") as fh:
                shutil.copyfileobj(fh, out)
    return out_fa


def _run_merge(md: Metadata, cfg: Dict[str, Any], outdir_root: str,
               outdir: str, logdir: str, tools: Dict[str, str],
               findings: List[Finding], lang: str) -> None:
    """No reference path: whole-haplotype FASTA -> run_gx -> intervals."""
    q2 = cfg.get("qc2", {})
    check = "QC2.MERGE"

    all_fa = _merge_haplotypes(md, outdir_root, outdir, logdir, tools,
                               findings, lang)
    if all_fa is None:
        return

    missing = _missing(tools, "run_gx")
    if missing:
        findings.append(_plain(
            check, Status.SKIPPED,
            f"merge mode was not run: {', '.join(missing)} not found on PATH",
            observed=sorted(missing),
            action="Install FCS-GX (run_gx) and set databases.fcs_gx"))
        return

    gx_db = str(cfg.get("databases", {}).get("fcs_gx") or "")
    division = str(q2.get("gx_division") or "")
    if not gx_db or not os.path.exists(gx_db) or not division:
        findings.append(_plain(
            check, Status.SKIPPED,
            "merge mode needs databases.fcs_gx and qc2.gx_division",
            observed={"fcs_gx": gx_db, "gx_division": division},
            action=f"Set databases.fcs_gx and {_DIV_HINT}"))
        return

    fx_out = os.path.join(outdir, "gx_linear")
    os.makedirs(fx_out, exist_ok=True)
    try:
        runner.run([tools["run_gx"], "--fasta", all_fa,
                    "--tax-id", str(md.taxid), "--gx-db", gx_db,
                    "--div", division, "--out-dir", fx_out,
                    "--out-basename", "all", "--action-report", "true"],
                   logdir=logdir, label="run_gx", inputs=[all_fa],
                   outputs=[os.path.join(fx_out, "all.fcs_gx_report.txt")])
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="run_gx", detail=str(exc)))
        return

    gx_report = os.path.join(fx_out, "all.fcs_gx_report.txt")
    intervals = os.path.join(outdir, "linear_intervals.tsv")
    try:
        S.run_script("extract_from_action_report",
                     ["--report", gx_report, "--contig", "",
                      "--output", intervals],
                     logdir, "extract_action_report",
                     inputs=[gx_report], outputs=[intervals], check=False)
    except runner.ToolError as exc:
        findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="extract_from_action_report", detail=str(exc)))
        return

    _header, rows = S.read_tsv(intervals) if os.path.exists(intervals) else ([], [])
    if not rows:
        findings.append(_f("QC2.CONTAM", Status.WARN, "W_LOW_SENSITIVITY_MODE",
                           lang, observed="merge", threshold="probe",
                           detail="merge mode found no foreign sequence; "
                                  "sensitivity in this mode is lower, so this "
                                  "is not a pass"))
        return

    for row in rows:
        start = S.as_int(row.get("start"), 0) or 0
        end = S.as_int(row.get("end"), 0) or 0
        findings.append(_f(
            "QC2.CONTAM", Status.WARN, "CONTAM_CROSS_PHYLUM", lang,
            sample=row.get("sample_id", ""), observed=max(0, end - start),
            threshold="merge",
            detail=f"{max(0, end - start)} bp at "
                   f"{start}-{end} [merge mode: severity capped at WARN]"))


# ── adapter / vector scan ───────────────────────────────────────────────────

def _run_adapter(md: Metadata, cfg: Dict[str, Any], outdir_root: str,
                 outdir: str, logdir: str, findings: List[Finding],
                 lang: str, threads: int) -> None:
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
    if not os.path.exists(db):
        try:
            S.run_script("vector_scan", ["build", "--ref", univec, "-o", db],
                         logdir, "vector_build", inputs=[univec], outputs=[db])
        except runner.ToolError as exc:
            findings.append(_f(check, Status.FAIL, "E_TOOL_FAILED", lang,
                               observed="vector_scan build", detail=str(exc)))
            return

    hits = os.path.join(outdir, "adapter_hits.tsv")
    args = ["scan", "--db", db, "--gfa", gfa, "--out", hits,
            "--min-hits", str(int(q2.get("vector_min_hits", 5))),
            "--min-run", str(int(q2.get("vector_min_run", 0))),
            "--threads", str(threads),
            "--match-mode", str(q2.get("adapter_match_mode", "exact"))]
    if q2.get("adapter_match_mode") == "tiered":
        args += ["--vector-fasta", univec,
                 "--tiers", str(q2.get("adapter_tiers", "50:0.98,100:0.94,200:0.90"))]
    try:
        res = S.run_script("vector_scan", args, logdir, "vector_scan",
                           inputs=[db, gfa], outputs=[hits], check=False)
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

    _header, rows = S.read_tsv(hits) if os.path.exists(hits) else ([], [])
    if not rows:
        findings.append(_plain(
            check, Status.PASS, "no vector/adapter sequence found",
            observed=0))
        return
    for row in rows[:50]:
        findings.append(_plain(
            check, Status.WARN,
            f"{row.get('name', row.get('seq_id', '?'))}: "
            f"{row.get('length', '?')} bp match to {row.get('label', '?')}",
            observed=row.get("length")))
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
        _run_merge(md, cfg, args.outdir, outdir, logdir, tools, findings, lang)

    _run_adapter(md, cfg, args.outdir, outdir, logdir, findings, lang, threads)

    res.findings.extend(findings)
    res.metrics["outdir"] = outdir
    res.metrics["provenance"] = cfg.get("qc2", {}).get("provenance", {})
    res.databases = [
        {"key": "fcs_gx", "path": cfg.get("databases", {}).get("fcs_gx", "")},
        {"key": "univec", "path": cfg.get("databases", {}).get("univec", "")},
    ]
    return res
