"""``pgqc qc3``: does the graph agree with the linear assembly it was built from?

The comparison is **haplotype to haplotype**, not sample to sample: the graph
side is every path of one ``SAMPLE#HAP``, the assembly side is the user's linear
assembly *of that same haplotype*.  A diploid assembly still scores high because
the two haplotypes are nearly identical, which is why the length ratio is checked
first -- it is the only cheap signal that both sides sit at the same ploidy.

Per sample/haplotype, in the order ``qc3_v2.sh`` ran them:

1. **Length ratio.**  Outside ``[length_ratio_min, length_ratio_max]`` the two
   sides are not comparable and the sequence comparison is skipped (design
   §5.5).  ``qc3_v2.sh`` only *reported* the ratio; the design makes it a gate,
   and a gate is the point: KMC on a 2x pair is the case that blew up to 2.5e9
   difference k-mers.
2. **Score.**  FracMinHash containment of the assembly sketch in the graph
   sketch, reusing the sketch ``prepare`` already built for the graph side.
3. **Localise.**  Only for a score below the pass threshold: exact KMC
   difference sets, then ``qc3_locate_mismatch`` for the intervals.

Engines (``--score-engine``):

===============  ==============================================================
``hybrid``       score first; a sample at or above the pass threshold stops
                 there, the rest fall through to KMC.  The default.
``kmc``          always localise, no global score.
``sourmash``     score only.  A sketch is a sample of k-mers, so it cannot
                 localise; the summary says so instead of reporting zeros that
                 look like "no mismatch".
===============  ==============================================================

A score below ``fail_threshold`` is **not** a localisation problem: two inputs
sharing almost nothing are a different haplotype, a different sample, or a
different assembly release.  KMC on such a pair is meaningless, so it is
reported as an input mismatch and localisation is skipped.

One deviation from ``qc3_v2.sh``, deliberate: that script hardcodes
``--asm-fa asm_subset.fa`` for the localisation step, but ``asm_subset.fa`` is
only produced in ``paired`` mode -- which is not the default.  The default
``independent`` path therefore had no file to pass.  Here the file actually
prepared for the run is passed.

``qc3.within_graph`` (design §5.5) has no implementation in the validated
pipeline, which compares a graph haplotype against an assembly and has a single
pass threshold.  It is reported as not implemented rather than silently unused.
"""

from __future__ import annotations

import os
import shutil
from typing import Any, Dict, List, Optional, Tuple

from .. import fasta as fasta_mod
from .. import runner
from ..metadata import Metadata
from ..naming import make_stem
from ..status import Finding, ModuleResult, Status
from . import _script as S

#: Exit codes of ``qc3_build_asm_subset``: both mean "these two cannot be
#: paired", which is a result about the inputs rather than a tool crash.
_PAIR_NO_OVERLAP = 2
_PAIR_TOO_FEW = 3


def _f(check_id: str, status: Status, code: str, lang: str = "en",
       **fields: Any) -> Finding:
    return S.finding(check_id, status, code, lang, **fields)


def _plain(check_id: str, status: Status, message: str, observed: Any = None,
           threshold: Any = None, action: str = "") -> Finding:
    return S.plain(check_id, status, message, observed, threshold, action)


def _tools(cfg: Dict[str, Any]) -> Dict[str, str]:
    tools = cfg.get("tools", {})
    return {
        "vg": tools.get("vg", "vg"),
        "sourmash": tools.get("sourmash", "sourmash"),
        "samtools": tools.get("samtools", "samtools"),
        "kmc": tools.get("kmc", "kmc"),
        "kmc_tools": tools.get("kmc_tools", "kmc_tools"),
    }


def _missing(tools: Dict[str, str], *roles: str) -> List[str]:
    return [r for r in roles if not runner.which(tools[r])]


def _scope(sample: str, hap: str) -> Dict[str, str]:
    return {"sample": sample, "hap": hap}


# ── graph side ──────────────────────────────────────────────────────────────

def _graph_fasta(md: Metadata, outdir_root: str, workdir: str, logdir: str,
                 tools: Dict[str, str], sample: str, hap: str, stem: str,
                 findings: List[Finding], lang: str) -> Optional[str]:
    """The graph haplotype as one multi-FASTA, one record per path.

    ``prepare`` may have deleted it after sketching, in which case it is
    re-extracted and verified against the path table.
    """
    kept = S.product_path(outdir_root, f"haplotypes/{stem}.fa")
    if kept is not None:
        return kept

    names, bp, known = S.paths_by_stem(outdir_root).get(stem, ([], 0, False))
    if not names:
        # The metadata declares an assembly for this sample/haplotype, so the
        # graph having no path for it is a contradiction, not an absence.
        findings.append(_f("QC3.GRAPH.PATHS", Status.FAIL,
                           "E_SAMPLE_MISSING_IN_GRAPH", lang, sample=sample,
                           hap=hap, observed=stem,
                           detail=f"the metadata declares an assembly for "
                                  f"{sample}#{hap}, but the path table has no "
                                  f"path for {stem}"))
        return None

    gbz = S.product_path(outdir_root, "graph.gbz")
    missing = _missing(tools, "vg")
    if gbz is None or missing:
        findings.append(_plain(
            "QC3.GRAPH.FASTA", Status.SKIPPED,
            f"{stem}: the graph haplotype was not kept by prepare and cannot "
            f"be re-extracted"
            + (" (no GBZ graph)" if gbz is None
               else f" ({', '.join(missing)} not found on PATH)"),
            observed=stem,
            action="Re-run 'pgqc prepare --keep-fa', or install vg"))
        return None

    out_fa = os.path.join(workdir, f"{stem}.graph_linear.fa")
    fa = S.extract_haplotype(gbz, stem, names, out_fa, bp, known, logdir,
                             tools["vg"])
    if fa is None:
        findings.append(_f(
            "QC3.GRAPH.FASTA", Status.FAIL, "E_HAPLOTYPE_LENGTH_MISMATCH", lang,
            sample=sample, hap=hap, observed=stem,
            detail=f"{stem}: the re-extracted graph haplotype disagrees with the "
                   f"path table ({bp:,} bp expected), so it was not compared"))
        return None
    return fa


# ── assembly side ───────────────────────────────────────────────────────────

def _assembly_fasta(md: Metadata, sample: str, hap: str, logdir: str,
                    tools: Dict[str, str], findings: List[Finding], lang: str
                    ) -> Optional[str]:
    path = (md.assembly_paths().get(sample) or {}).get(hap)
    if not path:
        return None
    if not os.path.exists(path):
        findings.append(_f("QC3.ASM.FILE", Status.FAIL, "E_ASSEMBLY_MISSING",
                           lang, sample=sample, hap=hap, observed=path))
        return None
    if not os.path.exists(fasta_mod.index_path(path)):
        if _missing(tools, "samtools"):
            findings.append(_plain(
                "QC3.ASM.INDEX", Status.SKIPPED,
                f"{os.path.basename(path)} has no .fai index and samtools is "
                f"not on PATH",
                observed=path,
                action=f"Run: samtools faidx {path}"))
            return None
        try:
            runner.run([tools["samtools"], "faidx", path], logdir=logdir,
                       label=f"samtools_faidx_{make_stem(sample, hap)}",
                       inputs=[path],
                       outputs=[fasta_mod.index_path(path)])
        except runner.ToolError as exc:
            findings.append(_f("QC3.ASM.INDEX", Status.FAIL, "E_TOOL_FAILED",
                               lang, sample=sample, hap=hap,
                               observed="samtools faidx", detail=str(exc)))
            return None
    return path


def _check_assembly_identity(asm_fa: str, sample: str, hap: str, stem: str,
                             findings: List[Finding], lang: str) -> None:
    """Does the assembly file look like the haplotype it is declared to be?

    ``qc3_v2.sh`` stops the run when the file name is not ``<SAMPLE>_h<HAP>.fa``,
    because comparing two different haplotypes fills the difference sets with
    heterozygous variants.  Here the metadata already declares which assembly
    belongs to which haplotype, so this is a cross-check of that declaration
    rather than the only thing holding it up -- hence WARN, not a hard stop.
    """
    base = os.path.basename(asm_fa)
    for suffix in (".gz", ".fasta", ".fna", ".fa"):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
    expected = make_stem(sample, hap)
    if base == expected:
        return

    # Path-style headers carry the haplotype explicitly; that is stronger
    # evidence than the file name.
    seen = set()
    for contig, _length in fasta_mod.iter_headers(asm_fa):
        parts = contig.split("#")
        if len(parts) >= 3:
            seen.add(parts[1])
        if len(seen) > 8:
            break
    if hap in seen or f"h{hap}" in seen:
        return

    findings.append(_f(
        "QC3.ASM.IDENTITY", Status.WARN, "W_HAPLOTYPE_NAME_MISMATCH", lang,
        sample=sample, hap=hap, observed=os.path.basename(asm_fa),
        threshold=expected,
        detail=f"{os.path.basename(asm_fa)} is declared as {sample}#{hap}, but "
               f"its name is not {expected}.fa and its headers carry no "
               f"{sample}#{hap}# prefix"
               + (f" (haplotypes seen: {sorted(seen)})" if seen else "")
               + "; if this is a different haplotype the differences will be "
                 "dominated by heterozygous variants"))


# ── step 1: length ratio ────────────────────────────────────────────────────

def _step_length_ratio(graph_fa: str, asm_fa: str, cfg: Dict[str, Any],
                       sample: str, hap: str, findings: List[Finding], lang: str
                       ) -> Tuple[bool, Dict[str, Any]]:
    """Gate on ``asm_bp / graph_bp`` before anything expensive runs.

    The interval is closed, as design §5.5 states ("outside [0.5, 2.0]"), so a
    ratio of exactly 2.0 passes the gate.  That boundary is precisely where a
    merged diploid sits, which is why ``qc3_v2.sh`` warns from 1.5 upwards: a
    pair at 1.5-2.0 is inside the gate but still suspicious, and dropping that
    signal would make a merged assembly look clean.  It is reported as a WARN
    rather than folded into the gate, so the gate keeps the documented meaning.
    """
    q3 = cfg.get("qc3", {})
    lo = float(q3.get("length_ratio_min", 0.5))
    hi = float(q3.get("length_ratio_max", 2.0))
    suspect = float(q3.get("diploid_suspect_ratio", 1.5))

    graph_bp = fasta_mod.total_length(graph_fa, prefer_index=False)
    asm_bp = fasta_mod.total_length(asm_fa, prefer_index=True)
    ratio = (asm_bp / graph_bp) if graph_bp else 0.0

    info = {"graph_bp": graph_bp, "asm_bp": asm_bp, "ratio": round(ratio, 6),
            "ratio_min": lo, "ratio_max": hi,
            "diploid_suspect_ratio": suspect}

    if graph_bp == 0:
        findings.append(_f(
            "QC3.LENGTH", Status.FAIL, "E_LENGTH_RATIO", lang, sample=sample,
            hap=hap, observed=0, threshold=asm_bp,
            detail=f"{sample}#{hap}: the graph haplotype is empty (0 bp), so "
                   f"there is nothing to compare against the assembly's "
                   f"{asm_bp:,} bp"))
        return False, info

    if ratio < lo or ratio > hi:
        note = ("the assembly looks diploid or merged" if ratio > hi
                else "the assembly looks truncated, or it is another haplotype")
        findings.append(_f(
            "QC3.LENGTH", Status.FAIL, "E_LENGTH_RATIO", lang, sample=sample,
            hap=hap, observed=graph_bp, threshold=asm_bp,
            detail=f"{sample}#{hap}: graph {graph_bp:,} bp vs assembly "
                   f"{asm_bp:,} bp is a ratio of {ratio:.3f}, outside "
                   f"[{lo}, {hi}] -- {note}; the sequence comparison was "
                   f"skipped"))
        return False, info

    if ratio > suspect:
        # Inside the gate, but the shell's 1.5 line is crossed.
        findings.append(_f(
            "QC3.LENGTH", Status.WARN, "W_LENGTH_RATIO_DIPLOID_SUSPECT", lang,
            sample=sample, hap=hap, observed=round(ratio, 6), threshold=suspect,
            detail=f"{sample}#{hap}: the assembly is {ratio:.3f}x the graph "
                   f"haplotype, over the {suspect} line at which a merged "
                   f"diploid becomes plausible; the comparison ran, but read "
                   f"the intervals with that in mind"))

    findings.append(_plain(
        "QC3.LENGTH", Status.PASS,
        f"{sample}#{hap}: graph {graph_bp:,} bp, assembly {asm_bp:,} bp, "
        f"ratio {ratio:.3f} (allowed {lo}..{hi})",
        observed=round(ratio, 6), threshold=f"{lo}..{hi}"))
    return True, info


# ── step 2: sourmash score ──────────────────────────────────────────────────

def _ensure_sig(sourmash: str, fasta: str, sig: str, label: str, k: int,
                scaled: int, logdir: str, tag: str) -> Optional[str]:
    """A single merged, renamed sketch of ``fasta``; ``None`` on failure.

    Merging matters: a 291-contig assembly would otherwise give 291 signatures
    and a 291x291 compare matrix.
    """
    if os.path.exists(sig) and os.path.getsize(sig) > 0:
        return sig
    raw = sig + ".raw.part"
    merged = raw + ".m"
    try:
        runner.run([sourmash, "sketch", "dna", "-p", f"k={k},scaled={scaled}",
                    fasta, "-o", raw],
                   logdir=logdir, label=f"sourmash_sketch_{tag}", inputs=[fasta],
                   outputs=[raw])
        runner.run([sourmash, "signature", "merge", raw, "-o", merged],
                   logdir=logdir, label=f"sourmash_merge_{tag}", inputs=[raw],
                   outputs=[merged])
        runner.run([sourmash, "signature", "rename", merged, label,
                    "-o", sig + ".part"],
                   logdir=logdir, label=f"sourmash_rename_{tag}",
                   inputs=[merged], outputs=[sig + ".part"])
        os.replace(sig + ".part", sig)
    except runner.ToolError:
        for tmp in (raw, merged, sig + ".part"):
            if os.path.exists(tmp):
                os.remove(tmp)
        return None
    for tmp in (raw, merged):
        if os.path.exists(tmp):
            os.remove(tmp)
    return sig


def _step_score(graph_fa: str, asm_fa: str, outdir_root: str, workdir: str,
                logdir: str, tools: Dict[str, str], cfg: Dict[str, Any],
                sample: str, hap: str, stem: str, findings: List[Finding],
                lang: str) -> Optional[Dict[str, Any]]:
    """Containment of the assembly sketch in the graph sketch.

    Direction matters: containment is asymmetric, and picking the wrong cell
    turns a 0.90 sample into a 0.99 one.  The script locates the cell by label.
    """
    q3 = cfg.get("qc3", {})
    k = int(q3.get("k", 31))
    scaled = int(cfg.get("prepare", {}).get("sketch_scaled", 30000))
    threshold = float(q3.get("graph_vs_assembly", 0.90))

    sig_dir = os.path.join(workdir, "sigs")
    os.makedirs(sig_dir, exist_ok=True)

    # prepare's own sketch of the graph haplotype, when it kept one: same FASTA,
    # same (k, scaled), no rescan.
    graph_sig = S.product_path(outdir_root, f"sigs/{stem}.sig")
    if graph_sig is None:
        graph_sig = _ensure_sig(tools["sourmash"], graph_fa,
                                os.path.join(sig_dir, f"{stem}.graph.sig"),
                                f"{stem}.graph", k, scaled, logdir,
                                f"{stem}_graph")
    if graph_sig is None:
        findings.append(_f("QC3.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap, observed="sourmash sketch",
                           detail=f"{stem}: the graph haplotype could not be "
                                  f"sketched"))
        return None

    asm_label = f"{stem}.asm"
    asm_sig = _ensure_sig(tools["sourmash"], asm_fa,
                          os.path.join(sig_dir, f"{stem}.asm.sig"), asm_label,
                          k, scaled, logdir, f"{stem}_asm")
    if asm_sig is None:
        findings.append(_f("QC3.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap, observed="sourmash sketch",
                           detail=f"{stem}: the assembly could not be sketched"))
        return None

    cmp_csv = os.path.join(workdir, f"{stem}.cmp_containment.csv")
    try:
        runner.run([tools["sourmash"], "compare", "--containment", "-k", str(k),
                    "--csv", cmp_csv, graph_sig, asm_sig],
                   logdir=logdir, label=f"sourmash_compare_{stem}",
                   inputs=[graph_sig, asm_sig], outputs=[cmp_csv])
    except runner.ToolError as exc:
        findings.append(_f("QC3.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap, observed="sourmash compare",
                           detail=str(exc)))
        return None

    out_tsv = os.path.join(workdir, f"{stem}.qc3_score.tsv")
    graph_label = os.path.splitext(os.path.basename(graph_sig))[0]
    try:
        S.run_script("qc3_sourmash_score",
                     ["--csv", cmp_csv, "--graph-label", graph_label,
                      "--asm-label", asm_label, "--pass-threshold",
                      str(threshold), "--out", out_tsv],
                     logdir, f"qc3_sourmash_score_{stem}",
                     inputs=[cmp_csv], outputs=[out_tsv])
    except runner.ToolError as exc:
        findings.append(_f("QC3.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap,
                           observed="qc3_sourmash_score", detail=str(exc)))
        return None

    _header, rows = S.read_tsv(out_tsv)
    if not rows:
        findings.append(_f("QC3.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap,
                           observed="qc3_sourmash_score",
                           detail=f"{os.path.basename(out_tsv)} has no row"))
        return None
    row = rows[0]
    return {
        "asm_in_graph": S.as_float(row.get("asm_in_graph")),
        "graph_in_asm": S.as_float(row.get("graph_in_asm")),
        "unique_miss": S.as_float(row.get("unique_miss")),
        "status": row.get("status", ""),
        "threshold": threshold,
        "file": out_tsv,
    }


def _score_finding(score: Dict[str, Any], cfg: Dict[str, Any], sample: str,
                   hap: str, findings: List[Finding], lang: str) -> Status:
    """Map the measured containment onto the pgqc status set.

    The script's own column only distinguishes PASS from CHECK; the WARN band
    between ``warn_threshold`` and the pass threshold comes from the design.
    """
    q3 = cfg.get("qc3", {})
    value = score.get("asm_in_graph")
    pass_t = float(q3.get("graph_vs_assembly", 0.90))
    warn_t = float(q3.get("warn_threshold", 0.80))

    if value is None:
        findings.append(_f("QC3.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap, observed="asm_in_graph",
                           detail=f"{sample}#{hap}: the score table has no "
                                  f"usable asm_in_graph value"))
        return Status.FAIL

    if value >= pass_t:
        findings.append(_plain(
            "QC3.SCORE", Status.PASS,
            f"{sample}#{hap}: containment of the assembly in the graph is "
            f"{value:.4f} (threshold {pass_t})", observed=value,
            threshold=pass_t))
        return Status.PASS
    if value >= warn_t:
        findings.append(_f("QC3.SCORE", Status.WARN, "W_GRAPH_ASM_BORDERLINE",
                           lang, sample=sample, hap=hap, observed=value,
                           threshold=pass_t))
        return Status.WARN
    findings.append(_f("QC3.SCORE", Status.FAIL, "GRAPH_ASM_DIVERGENT", lang,
                       sample=sample, hap=hap, observed=value, threshold=warn_t))
    return Status.FAIL


# ── step 3: exact k-mers and localisation ───────────────────────────────────

def _kmc_record_bytes(k: int) -> int:
    """Bytes per k-mer record in a ``.kmc_suf`` file: 2 bits per base plus a
    4-byte counter.  ``qc3_v2.sh`` hardcodes 12, which is this for k=31."""
    return (k + 3) // 4 + 4


def _approx_kmers(db_prefix: str, k: int) -> int:
    suf = db_prefix + ".kmc_suf"
    try:
        return os.path.getsize(suf) // _kmc_record_bytes(k)
    except OSError:
        return 0


def _step_localise(graph_fa: str, asm_fa: str, name_map: Optional[str],
                   workdir: str, logdir: str, tools: Dict[str, str],
                   cfg: Dict[str, Any], sample: str, hap: str, stem: str,
                   findings: List[Finding], lang: str, threads: int,
                   metrics: Dict[str, Any]) -> bool:
    """KMC difference sets, then ``qc3_locate_mismatch`` for the intervals."""
    q3 = cfg.get("qc3", {})
    k = int(q3.get("k", 31))
    window = int(q3.get("window", 1000))
    min_density = int(q3.get("min_density", 5))
    max_diff = int(q3.get("max_diff_kmers", 100_000_000))
    kmc_mem = int(q3.get("kmc_mem_gb", 64))
    mode = str(q3.get("pair_mode", "independent"))
    tmp_root = cfg.get("resources", {}).get("tmpdir") or workdir

    missing = _missing(tools, "kmc", "kmc_tools")
    if missing:
        findings.append(_plain(
            "QC3.LOCALISE", Status.SKIPPED,
            f"{stem}: mismatch intervals were not computed: "
            f"{', '.join(missing)} not found on PATH",
            action=f"Install {', '.join(tools[r] for r in missing)}, or use "
                   f"--score-engine sourmash for a score without intervals"))
        return False

    graph_db = os.path.join(workdir, f"{stem}.graph_db")
    asm_db = os.path.join(workdir, f"{stem}.asm_db")
    tmp_graph = os.path.join(tmp_root, f"{stem}_kmc_tmp_graph")
    tmp_asm = os.path.join(tmp_root, f"{stem}_kmc_tmp_asm")

    try:
        for fasta, db, tmp, tag in ((graph_fa, graph_db, tmp_graph, "graph"),
                                    (asm_fa, asm_db, tmp_asm, "asm")):
            shutil.rmtree(tmp, ignore_errors=True)
            runner.run([tools["kmc"], f"-k{k}", "-ci1", "-fm",
                        f"-t{threads}", f"-m{kmc_mem}", fasta, db, tmp],
                       logdir=logdir, label=f"kmc_{tag}_{stem}", inputs=[fasta],
                       outputs=[db + ".kmc_pre", db + ".kmc_suf"])
            if not os.path.exists(db + ".kmc_pre"):
                findings.append(_f(
                    "QC3.LOCALISE", Status.FAIL, "E_TOOL_FAILED", lang,
                    sample=sample, hap=hap, observed=f"kmc ({tag})",
                    detail=f"{stem}: KMC produced no database for the {tag} "
                           f"side"))
                return False

        graph_only_db = os.path.join(workdir, f"{stem}.graph_only_db")
        asm_only_db = os.path.join(workdir, f"{stem}.asm_only_db")
        runner.run([tools["kmc_tools"], "simple", graph_db, asm_db,
                    "kmers_subtract", graph_only_db],
                   logdir=logdir, label=f"kmc_subtract_graph_{stem}",
                   inputs=[graph_db + ".kmc_pre", asm_db + ".kmc_pre"],
                   outputs=[graph_only_db + ".kmc_pre"])
        runner.run([tools["kmc_tools"], "simple", asm_db, graph_db,
                    "kmers_subtract", asm_only_db],
                   logdir=logdir, label=f"kmc_subtract_asm_{stem}",
                   inputs=[asm_db + ".kmc_pre", graph_db + ".kmc_pre"],
                   outputs=[asm_only_db + ".kmc_pre"])

        # Guard BEFORE dumping: dumping billions of k-mers writes ~100 GB and
        # then runs the localiser out of memory.  A properly paired comparison
        # has a few million difference k-mers.
        for db, side in ((graph_only_db, "graph"), (asm_only_db, "assembly")):
            approx = _approx_kmers(db, k)
            if approx > max_diff:
                findings.append(_f(
                    "QC3.LOCALISE", Status.FAIL, "E_DIFF_KMERS_TOO_MANY", lang,
                    sample=sample, hap=hap, observed=approx,
                    threshold=max_diff,
                    detail=f"{stem}: the {side}-only difference set holds about "
                           f"{approx:,} k-mers, over the {max_diff:,} limit; the "
                           f"graph and the assembly are almost certainly not "
                           f"the same sequence set, so nothing was dumped"))
                return False

        graph_only = os.path.join(workdir, f"{stem}.graph_only_kmers.txt")
        asm_only = os.path.join(workdir, f"{stem}.asm_only_kmers.txt")
        runner.run([tools["kmc_tools"], "transform", graph_only_db, "dump",
                    graph_only], logdir=logdir,
                   label=f"kmc_dump_graph_{stem}",
                   inputs=[graph_only_db + ".kmc_pre"], outputs=[graph_only])
        runner.run([tools["kmc_tools"], "transform", asm_only_db, "dump",
                    asm_only], logdir=logdir, label=f"kmc_dump_asm_{stem}",
                   inputs=[asm_only_db + ".kmc_pre"], outputs=[asm_only])

        shared = 0
        if q3.get("report_shared", True):
            shared_db = os.path.join(workdir, f"{stem}.shared_db")
            try:
                runner.run([tools["kmc_tools"], "simple", graph_db, asm_db,
                            "intersect", shared_db],
                           logdir=logdir, label=f"kmc_intersect_{stem}",
                           inputs=[graph_db + ".kmc_pre", asm_db + ".kmc_pre"],
                           outputs=[shared_db + ".kmc_pre"], check=False)
                shared = _approx_kmers(shared_db, k)
            except runner.ToolError:
                shared = 0
    except runner.ToolError as exc:
        findings.append(_f("QC3.LOCALISE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap, observed="kmc",
                           detail=str(exc)))
        return False
    finally:
        for tmp in (tmp_graph, tmp_asm):
            shutil.rmtree(tmp, ignore_errors=True)

    out_graph = os.path.join(workdir, f"{stem}.graph_only_regions.bed")
    out_asm = os.path.join(workdir, f"{stem}.asm_only_regions.bed")
    out_summary = os.path.join(workdir, f"{stem}.mismatch_summary.tsv")
    out_per_contig = os.path.join(workdir, f"{stem}.per_contig.tsv")

    args = ["--graph-fa", graph_fa,
            # The file actually prepared for this run.  qc3_v2.sh hardcodes
            # asm_subset.fa here, which its default mode never creates.
            "--asm-fa", asm_fa,
            "--graph-only", graph_only, "--asm-only", asm_only,
            "--k", str(k), "--window", str(window),
            "--min-density", str(min_density), "--threads", str(threads),
            "--mode", mode, "--shared-kmers", str(shared),
            "--max-diff-kmers", str(max_diff),
            "--out-graph", out_graph, "--out-asm", out_asm,
            "--out-summary", out_summary, "--out-per-contig", out_per_contig]
    if mode == "paired" and name_map:
        args += ["--name-map", name_map]

    try:
        S.run_script("qc3_locate_mismatch", args, logdir,
                     f"qc3_locate_mismatch_{stem}",
                     inputs=[graph_fa, asm_fa, graph_only, asm_only],
                     outputs=[out_graph, out_asm, out_summary], check=False)
    except runner.ToolError as exc:
        findings.append(_f("QC3.LOCALISE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap,
                           observed="qc3_locate_mismatch", detail=str(exc)))
        return False

    _header, rows = S.read_tsv(out_summary)
    if not rows:
        findings.append(_f("QC3.LOCALISE", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap,
                           observed="qc3_locate_mismatch",
                           detail=f"{os.path.basename(out_summary)} has no rows"))
        return False

    summary = {r.get("metric", ""): r.get("value", "") for r in rows}
    metrics.setdefault("localisation", {})[stem] = summary

    g_regions = S.as_int(summary.get("graph_mismatch_regions"), 0) or 0
    a_regions = S.as_int(summary.get("asm_mismatch_regions"), 0) or 0
    g_bp = S.as_int(summary.get("graph_mismatch_bp"), 0) or 0
    a_bp = S.as_int(summary.get("asm_mismatch_bp"), 0) or 0

    findings.append(_plain(
        "QC3.LOCALISE", Status.PASS,
        f"{sample}#{hap}: {g_regions} graph-only region(s) ({g_bp:,} bp) and "
        f"{a_regions} assembly-only region(s) ({a_bp:,} bp)",
        observed=g_bp + a_bp))
    return True


def _write_score_only_summary(path: str, status: str, score: Optional[float]
                              ) -> None:
    """The summary downstream aggregators read, for a run that did not localise.

    The zeros are honest: no localisation was attempted, and ``status`` says so.
    """
    rows = [
        ("engine", "sourmash"), ("status", status),
        ("score", "" if score is None else f"{score:.4f}"),
        ("contigs_paired", "0"), ("contigs_missing_in_asm", "0"),
        ("graph_total_bp", "0"), ("asm_total_bp", "0"),
        ("graph_only_kmers", "0"), ("asm_only_kmers", "0"),
        ("graph_only_kmer_hits", "0"), ("asm_only_kmer_hits", "0"),
        ("graph_mismatch_regions", "0"), ("asm_mismatch_regions", "0"),
        ("graph_mismatch_bp", "0"), ("asm_mismatch_bp", "0"),
    ]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("metric\tvalue\n")
        for key, value in rows:
            fh.write(f"{key}\t{value}\n")


# ── per sample / haplotype ──────────────────────────────────────────────────

def _run_one(md: Metadata, cfg: Dict[str, Any], outdir_root: str, workdir: str,
             logdir: str, tools: Dict[str, str], sample: str, hap: str,
             findings: List[Finding], lang: str, metrics: Dict[str, Any],
             threads: int) -> None:
    q3 = cfg.get("qc3", {})
    stem = make_stem(sample, hap)
    scope = _scope(sample, hap)

    asm_fa = _assembly_fasta(md, sample, hap, logdir, tools, findings, lang)
    if asm_fa is None:
        return

    graph_fa = _graph_fasta(md, outdir_root, workdir, logdir, tools, sample,
                            hap, stem, findings, lang)
    if graph_fa is None:
        return

    _check_assembly_identity(asm_fa, sample, hap, stem, findings, lang)

    ok, length_info = _step_length_ratio(graph_fa, asm_fa, cfg, sample, hap,
                                         findings, lang)
    entry: Dict[str, Any] = {"length": length_info}
    metrics.setdefault("samples", {})[stem] = entry
    if not ok:
        return

    engine = str(q3.get("score_engine", "hybrid"))
    requested = engine
    if engine != "kmc" and _missing(tools, "sourmash"):
        if q3.get("strict_sourmash"):
            findings.append(_f(
                "QC3.ENGINE", Status.FAIL, "E_TOOL_FAILED", lang,
                sample=sample, hap=hap, observed="sourmash",
                detail=f"{stem}: score engine '{requested}' needs sourmash, "
                       f"which is not on PATH, and qc3.strict_sourmash is set"))
            return
        findings.append(_f(
            "QC3.ENGINE", Status.WARN, "W_SOURMASH_MISSING_FALLBACK", lang,
            sample=sample, hap=hap, observed=requested, threshold="kmc",
            detail=f"{stem}: sourmash is not on PATH, so the engine fell back "
                   f"from '{requested}' to 'kmc'; there is no global score and "
                   f"every sample is localised"))
        engine = "kmc"

    score: Optional[Dict[str, Any]] = None
    if engine != "kmc":
        score = _step_score(graph_fa, asm_fa, outdir_root, workdir, logdir,
                            tools, cfg, sample, hap, stem, findings, lang)
        if score is None:
            return
        entry["score"] = {k: v for k, v in score.items() if k != "file"}
        score_status = _score_finding(score, cfg, sample, hap, findings, lang)

        if engine == "sourmash":
            _write_score_only_summary(
                os.path.join(workdir, f"{stem}.mismatch_summary.tsv"),
                "SCORE_ONLY", score["asm_in_graph"])
            findings.append(_f(
                "QC3.LOCALISE", Status.NA, "NA_NO_LOCALIZATION", lang,
                sample=sample, hap=hap, observed="sourmash",
                detail=f"{stem}: the sourmash engine reports a score only; a "
                       f"sketch is a sample of k-mers, so mismatch intervals "
                       f"cannot be derived from it"))
            return

        if score_status is Status.PASS:
            _write_score_only_summary(
                os.path.join(workdir, f"{stem}.mismatch_summary.tsv"),
                "PASS_BY_SCORE", score["asm_in_graph"])
            findings.append(_plain(
                "QC3.LOCALISE", Status.NA,
                f"{stem}: the score is at or above the threshold, so the exact "
                f"k-mer comparison was skipped", observed=score["asm_in_graph"]))
            return

        # A very low score is not a localisation problem.
        fail_t = float(q3.get("fail_threshold", 0.50))
        value = score["asm_in_graph"]
        if value is not None and value < fail_t and not q3.get(
                "localize_on_low_score"):
            _write_score_only_summary(
                os.path.join(workdir, f"{stem}.mismatch_summary.tsv"),
                "INPUT_MISMATCH", value)
            findings.append(_f(
                "QC3.INPUT", Status.FAIL, "E_INPUT_MISMATCH", lang,
                sample=sample, hap=hap, observed=value, threshold=fail_t,
                detail=f"{stem}: containment {value:.4f} is below "
                       f"{fail_t}, so the two inputs share almost nothing -- a "
                       f"different haplotype, a different sample, or a "
                       f"different assembly release. Localisation would be "
                       f"meaningless and was skipped"))
            return

    # paired mode needs the graph paths sliced out of the assembly contigs
    name_map = None
    localise_asm = asm_fa
    if str(q3.get("pair_mode", "independent")) == "paired":
        paired = _step_pair(md, asm_fa, outdir_root, workdir, logdir, tools,
                            cfg, sample, hap, stem, findings, lang)
        if paired is None:
            return
        localise_asm, name_map = paired

    _step_localise(graph_fa, localise_asm, name_map, workdir, logdir, tools,
                   cfg, sample, hap, stem, findings, lang, threads, metrics)


def _step_pair(md: Metadata, asm_fa: str, outdir_root: str, workdir: str,
               logdir: str, tools: Dict[str, str], cfg: Dict[str, Any],
               sample: str, hap: str, stem: str, findings: List[Finding],
               lang: str) -> Optional[Tuple[str, str]]:
    """Slice each graph path out of its assembly contig (``paired`` mode).

    Both sides then cover the same stretch, so every mismatch is attributable.
    """
    q3 = cfg.get("qc3", {})
    paths_tsv = S.product_path(outdir_root, "paths.tsv")
    if paths_tsv is None:
        findings.append(_plain(
            "QC3.PAIR", Status.SKIPPED,
            f"{stem}: paired mode needs prepare's path table, which is missing",
            action="Run 'pgqc prepare' first, or use qc3.pair_mode independent"))
        return None

    missing = _missing(tools, "samtools")
    if missing:
        findings.append(_plain(
            "QC3.PAIR", Status.SKIPPED,
            f"{stem}: paired mode needs {', '.join(missing)}",
            action=f"Install {', '.join(tools[r] for r in missing)}"))
        return None

    # qc3_build_asm_subset wants path_name<TAB>length; prepare's table carries
    # sample/hap/contig/length/path.
    _header, rows = S.read_tsv(paths_tsv)
    wanted = []
    for row in rows:
        if row.get("sample") != sample or row.get("hap") != hap:
            continue
        name = row.get("path", "")
        length = S.as_int(row.get("length"))
        if not name or length is None or length < 0:
            continue
        wanted.append((name, length))
    if not wanted:
        findings.append(_f("QC3.PAIR", Status.FAIL, "E_SAMPLE_MISSING_IN_GRAPH",
                           lang, sample=sample, hap=hap, observed=stem,
                           detail=f"{stem}: the path table has no usable path "
                                  f"(with a known length) for this "
                                  f"sample/haplotype"))
        return None

    two_col = os.path.join(workdir, f"{stem}.paths.tsv")
    with open(two_col, "w", encoding="utf-8", newline="\n") as fh:
        for name, length in wanted:
            fh.write(f"{name}\t{length}\n")

    out_fa = os.path.join(workdir, f"{stem}.asm_subset.fa")
    out_map = os.path.join(workdir, f"{stem}.name_map.tsv")
    args = ["--paths", two_col, "--asm", asm_fa, "--sample", sample,
            "--hap", hap, "--samtools", tools["samtools"],
            "--min-pair-frac", str(float(q3.get("min_pair_frac", 0.5))),
            "--out-fa", out_fa, "--out-map", out_map]
    alias = q3.get("alias_map") or ""
    if alias:
        args += ["--alias-map", alias]
    if not q3.get("match_by_length", True):
        args.append("--no-match-by-length")

    try:
        res = S.run_script("qc3_build_asm_subset", args, logdir,
                           f"qc3_build_asm_subset_{stem}",
                           inputs=[two_col, asm_fa], outputs=[out_fa, out_map],
                           check=False)
    except runner.ToolError as exc:
        findings.append(_f("QC3.PAIR", Status.FAIL, "E_TOOL_FAILED", lang,
                           sample=sample, hap=hap,
                           observed="qc3_build_asm_subset", detail=str(exc)))
        return None

    if res.returncode in (_PAIR_NO_OVERLAP, _PAIR_TOO_FEW):
        findings.append(_f(
            "QC3.PAIR", Status.FAIL, "E_CONTIG_PAIRING_FAILED", lang,
            sample=sample, hap=hap, observed=res.returncode,
            detail=f"{stem}: the graph and the assembly could not be paired "
                   f"(exit {res.returncode}): {res.tail(6)}"))
        return None
    if res.returncode != 0:
        findings.append(_f(
            "QC3.PAIR", Status.FAIL, "E_TOOL_FAILED", lang, sample=sample,
            hap=hap, observed="qc3_build_asm_subset",
            detail=f"{stem}: exit {res.returncode}: {res.tail(5)}"))
        return None
    return out_fa, out_map


# ── entry point ─────────────────────────────────────────────────────────────

def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc qc3``."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="qc3")
    md = load_metadata(args.metadata)
    tools = _tools(cfg)
    threads = int(cfg.get("resources", {}).get("threads") or 1)

    outdir = os.path.join(args.outdir, "qc3")
    logdir = os.path.join(args.outdir, "logs")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)

    q3 = {k: v for k, v in cfg.get("qc3", {}).items() if k != "provenance"}
    res.params = {"qc3": q3}

    if q3.get("within_graph") is not None:
        res.add(_plain(
            "QC3.PARAMS", Status.NA,
            "qc3.within_graph has no implementation: the validated pipeline "
            "compares a graph haplotype against an assembly and has a single "
            "pass threshold, so this setting is not used",
            observed=q3.get("within_graph"),
            action="Drop qc3.within_graph; the scored threshold is "
                   "qc3.graph_vs_assembly"))

    assemblies = md.assembly_paths()
    if not assemblies:
        res.add(_f("QC3.ASM", Status.NA, "NA_NO_ASSEMBLY", lang))
        res.metrics["outdir"] = outdir
        return res

    if S.prepare_manifest(args.outdir) is None:
        res.add(_plain(
            "QC3.PREPARE", Status.SKIPPED,
            "no prepare output was found, so the path table and graph products "
            "this module reads are missing",
            action="Run 'pgqc prepare' first"))
        res.metrics["outdir"] = outdir
        return res

    findings: List[Finding] = []
    # Sequential by design: design §12 defers QC3 sample-level parallelism (P2),
    # so the whole thread budget goes to KMC and the localiser instead of being
    # split across samples.
    for sample in sorted(assemblies):
        for hap in sorted(assemblies[sample]):
            _run_one(md, cfg, args.outdir, outdir, logdir, tools, sample, hap,
                     findings, lang, res.metrics, threads)

    res.findings.extend(findings)
    res.metrics["outdir"] = outdir
    res.metrics["provenance"] = cfg.get("qc3", {}).get("provenance", {})
    return res
