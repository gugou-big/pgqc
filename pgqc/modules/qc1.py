"""``pgqc qc1``: is every sample the species the submitter declared?

Four signals, in the order the research pipeline ran them::

    reference path declared -> [1] compare_ref  [2] vcf_score  [3] containment  [4] sylph
    no reference path       ->                                    [3] containment  [4] sylph

Steps 1-2 answer "was the graph built from the reference it claims" and "is the
sample's divergence from that reference plausible".  Steps 3-4 answer "is the
sample actually the declared species".

Two things this module deliberately does **not** do:

* **It does not reimplement any of it.**  Each step is one script in
  :mod:`pgqc.scripts`, run as a subprocess with the arguments it declares.  The
  thresholds were calibrated on real data and the scripts are the record of how.
* **It does not use the graph as the containment reference.**  Containment of a
  sample's k-mers in the pangenome that contains that sample is circular and
  always ~1.0, so it cannot detect anything.  ``qc1.reference_fasta`` must point
  at an *external* assembly of the declared species; without it step 3 reports
  NA rather than a meaningless number.

What "verdict" means here
-------------------------
Containment decides PASS / WARN / FAIL, exactly as the script's own thresholds
say.  sylph runs only on the samples containment flagged, and answers a
different question: *what is the foreign sequence?*  Its top genus is therefore
reported as an identification, not compared against the declared genus --
``qc1_sylph_assign`` removes the target's own hits before ranking, so the top
call of a flagged sample is the contaminant by construction.  (Design §5.3
words the sylph row as "top-1 genus == declared genus"; that is a sample-identity
check the validated pipeline never performed.  See the note in the report.)

Steps that cannot run -- no vg, no pysam, no sylph database, no prepare output --
are reported as SKIPPED or NA with the reason.  None of them is reported as a
pass.
"""

from __future__ import annotations

import json
import os
import random
from typing import Any, Dict, List, Optional, Tuple

from .. import db as db_mod
from .. import fasta as fasta_mod
from .. import runner
from ..metadata import Metadata
from ..status import Finding, ModuleResult, Status
from . import _script as S

#: Which sylph database is queried under which tag.  The tag becomes part of
#: every output filename (``<stem>.<tag>.sylph.tsv``) and of the per-database
#: columns, so it must stay stable.
SYLPH_DBS: Tuple[Tuple[str, str, str], ...] = (
    ("gtdb", "databases.sylph_gtdb", "qc1.taxonomy_gtdb"),
    ("euk", "databases.sylph_euk", "qc1.taxonomy_euk"),
    ("viral", "databases.sylph_viral", "qc1.taxonomy_viral"),
)

#: Statuses ``qc1_vcf_score`` writes in its QC_Status column.
_VCF_STATUSES = ("PASS", "WARNING", "N/A")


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
        "sylph": tools.get("sylph", "sylph"),
        "samtools": tools.get("samtools", "samtools"),
    }


def _missing(tools: Dict[str, str], *roles: str) -> List[str]:
    return [r for r in roles if not runner.which(tools[r])]


# ── step 1: reference path vs the linear reference FASTA ────────────────────

def _step_compare_ref(md: Metadata, cfg: Dict[str, Any], outdir: str,
                      logdir: str, tools: Dict[str, str], gbz: Optional[str],
                      findings: List[Finding], lang: str) -> Optional[str]:
    """QC1 indicator 1: the graph's reference path against the reference FASTA.

    ``compare_ref`` exits 1 when a path differs -- that is its verdict, not a
    crash -- so the exit code is read as a result and the step keeps going.
    """
    if not md.reference_name or not md.reference_fasta:
        findings.append(_plain(
            "QC1.REF.CHECK", Status.NA,
            "no reference path and FASTA are declared, so the graph's reference "
            "cannot be compared",
            action="Set graph.reference.name and graph.reference.fasta"))
        return None

    ref_fa = md.resolve(md.reference_fasta)
    if not ref_fa or not os.path.exists(ref_fa):
        findings.append(_f("QC1.REF.CHECK", Status.FAIL,
                           "E_REFERENCE_FASTA_MISSING", lang,
                           observed=ref_fa or md.reference_fasta))
        return None

    if gbz is None:
        findings.append(_plain(
            "QC1.REF.CHECK", Status.SKIPPED,
            "the reference-path check needs a GBZ graph, which prepare did not "
            "produce",
            action="Install vg and re-run 'pgqc prepare --force'"))
        return None

    missing = _missing(tools, "vg")
    if missing:
        findings.append(_plain(
            "QC1.REF.CHECK", Status.SKIPPED,
            f"the reference-path check was not run: {', '.join(missing)} not "
            f"found on PATH",
            action=f"Install {', '.join(tools[r] for r in missing)}"))
        return None

    # Chromosomes that take no part in the comparison: the metadata's excluded
    # lists.  compare_ref matches names exactly, so the unplaced *prefixes* have
    # to be expanded against the FASTA's own contig names first.
    ignore = set(md.organelle_contigs) | set(md.sex_chromosomes)
    if md.unplaced_prefixes:
        try:
            for contig in fasta_mod.contig_names(ref_fa, prefer_index=True):
                if any(contig.startswith(p) for p in md.unplaced_prefixes):
                    ignore.add(contig)
        except OSError as exc:
            findings.append(_plain(
                "QC1.REF.CHECK", Status.WARN,
                f"the reference FASTA could not be read to expand "
                f"excluded.unplaced_prefix ({exc}); only exact names are ignored",
                observed=ref_fa))
    ignore.discard("")

    q1 = cfg.get("qc1", {})
    args = ["-x", gbz, "-r", ref_fa, "-S", md.reference_name, "--vg", tools["vg"]]
    if ignore:
        args += ["--ignore-paths", ",".join(sorted(ignore))]
    tolerance = float(q1.get("ref_check_tolerance_percent", 0.0) or 0.0)
    if tolerance:
        args += ["--tolerance-percent", str(tolerance)]

    out = os.path.join(outdir, "qc1_ref_check.txt")
    try:
        res = S.run_script("qc1_compare_ref", args, logdir, "qc1_compare_ref",
                           inputs=[gbz, ref_fa], outputs=[out], check=False)
    except runner.ToolError as exc:
        findings.append(_f("QC1.REF.CHECK", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_compare_ref", detail=str(exc)))
        return None

    if res.returncode == 2:
        findings.append(_f(
            "QC1.REF.CHECK", Status.FAIL, "E_TOOL_FAILED", lang,
            observed="qc1_compare_ref",
            detail=f"the comparison could not be completed (exit 2): "
                   f"{res.tail(5)}"))
        return None

    # The verdict is in the machine-readable lines the script printed.
    rows = []
    for line in res.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 2:
            continue
        token = fields[0]
        if token in ("OK", "OK_WITH_TOLERANCE", "LENGTH_MISMATCH",
                     "SEQUENCE_MISMATCH", "EXTRA_GRAPH_PATH",
                     "MISSING_GRAPH_PATH", "DUPLICATE_NORMALIZED_PATH"):
            rows.append((token, fields[1], dict(
                (kv.split("=", 1) + [""])[:2] for kv in fields[2:] if "=" in kv)))

    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(res.stdout)

    bad = [r for r in rows if r[0] not in ("OK", "OK_WITH_TOLERANCE")]
    if not rows:
        findings.append(_f(
            "QC1.REF.CHECK", Status.FAIL, "E_TOOL_FAILED", lang,
            observed="qc1_compare_ref",
            detail="the script reported no comparison at all; see "
                   f"{os.path.basename(out)}"))
    elif bad:
        examples = [f"{r[0]} {r[1]}" for r in bad[:5]]
        examples += sorted({r[0] for r in bad} - {r[0] for r in bad[:5]})
        findings.append(_f(
            "QC1.REF.CHECK", Status.FAIL, "E_REFERENCE_PATH_MISMATCH", lang,
            observed=len(bad), threshold=0,
            detail=f"{os.path.basename(ref_fa)} · {', '.join(examples)}"))
    else:
        n_tol = sum(1 for r in rows if r[0] == "OK_WITH_TOLERANCE")
        findings.append(_plain(
            "QC1.REF.CHECK", Status.PASS,
            f"the graph's {md.reference_name} path(s) match "
            f"{os.path.basename(ref_fa)}: {len(rows)} path(s) compared"
            + (f", {n_tol} within the {tolerance}% length tolerance" if n_tol
               else ""),
            observed=len(rows), threshold=0))
    return out


# ── step 2: variant divergence score ────────────────────────────────────────

def _step_vcf_score(md: Metadata, cfg: Dict[str, Any], outdir: str,
                    logdir: str, tools: Dict[str, str], vcf: Optional[str],
                    findings: List[Finding], lang: str,
                    metrics: Dict[str, Any]) -> Optional[str]:
    """QC1 indicator 2: per-sample divergence from the reference, normalised.

    The script needs a FASTA it can open with pysam, which means an index; a
    missing index is built with samtools rather than reported as a failure.
    """
    if vcf is None:
        findings.append(_plain(
            "QC1.VCF.SCORE", Status.NA,
            "no deconstruct VCF is available, so the variant score cannot be "
            "computed",
            action="Declare a reference path and re-run 'pgqc prepare'"))
        return None

    ref_fa = md.resolve(md.reference_fasta) if md.reference_fasta else None
    if not ref_fa or not os.path.exists(ref_fa):
        findings.append(_plain(
            "QC1.VCF.SCORE", Status.SKIPPED,
            "the variant score is normalised by chromosome length, which needs "
            "graph.reference.fasta",
            action="Set graph.reference.fasta to the indexed reference assembly"))
        return None

    if not os.path.exists(fasta_mod.index_path(ref_fa)):
        if _missing(tools, "samtools"):
            findings.append(_plain(
                "QC1.VCF.SCORE", Status.SKIPPED,
                f"{os.path.basename(ref_fa)} has no .fai index and samtools is "
                f"not on PATH",
                action=f"Run: samtools faidx {ref_fa}"))
            return None
        try:
            runner.run([tools["samtools"], "faidx", ref_fa], logdir=logdir,
                       label="samtools_faidx", inputs=[ref_fa],
                       outputs=[fasta_mod.index_path(ref_fa)])
        except runner.ToolError as exc:
            findings.append(_f("QC1.VCF.SCORE", Status.FAIL, "E_TOOL_FAILED",
                               lang, observed="samtools faidx", detail=str(exc)))
            return None

    q1 = cfg.get("qc1", {})
    threshold = float(q1.get("vcf_score_warning_threshold", 0.05))
    out = os.path.join(outdir, "qc1_vcf_score.txt")
    args = [vcf, ref_fa, "-o", out, "--warning-threshold", str(threshold),
            "--stats"]
    try:
        res = S.run_script("qc1_vcf_score", args, logdir, "qc1_vcf_score",
                           inputs=[vcf, ref_fa], outputs=[out], check=False)
    except runner.ToolError as exc:
        findings.append(_f("QC1.VCF.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_vcf_score", detail=str(exc)))
        return None

    dep = S.missing_dependency(res)
    if dep:
        findings.append(_plain(
            "QC1.VCF.SCORE", Status.SKIPPED,
            f"the variant score was not computed: the script needs the Python "
            f"package '{dep}'",
            action=f"Install it (pip install {dep} / conda install {dep})"))
        return None
    if res.returncode != 0:
        findings.append(_f("QC1.VCF.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_vcf_score",
                           detail=f"exit {res.returncode}: {res.tail(5)}"))
        return None

    rows = S.read_whitespace_table(out)
    parsed: List[Dict[str, Any]] = []
    for fields in rows:
        status = next((f for f in fields if f in _VCF_STATUSES), None)
        if status is None or len(fields) < 3:
            continue
        # normalised: Sample Raw Normalized Sites Status [<<<]
        # raw only  : Sample Raw Status [<<<]
        numeric = [f for f in fields[1:] if f not in _VCF_STATUSES and f != "<<<"]
        parsed.append({
            "sample": fields[0],
            "raw": S.as_int(numeric[0]) if numeric else None,
            "normalized": S.as_float(numeric[1]) if len(numeric) > 1 else None,
            "status": status,
        })

    if not parsed:
        findings.append(_f("QC1.VCF.SCORE", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_vcf_score",
                           detail=f"no row could be read from "
                                  f"{os.path.basename(out)}"))
        return out

    metrics["vcf_score"] = parsed
    warned = [p for p in parsed if p["status"] == "WARNING"]
    for p in warned:
        findings.append(_f("QC1.VCF.SCORE", Status.WARN, "W_VARIANT_SCORE_HIGH",
                           lang, sample=p["sample"],
                           observed=p["normalized"], threshold=threshold))
    na = [p for p in parsed if p["status"] == "N/A"]
    if na:
        findings.append(_plain(
            "QC1.VCF.SCORE", Status.NA,
            f"{len(na)} sample(s) have no normalisable score (no chromosome "
            f"length could be matched); no threshold applies to them",
            observed=len(na)))
    if not warned:
        findings.append(_plain(
            "QC1.VCF.SCORE", Status.PASS,
            f"{len(parsed)} sample(s) are below the divergence threshold "
            f"{threshold}", observed=len(parsed), threshold=threshold))
    return out


# ── step 3: containment against an external reference ───────────────────────

def _external_reference(cfg: Dict[str, Any], md: Metadata) -> List[str]:
    """The declared species' own assembly(s), from ``qc1.reference_fasta``.

    Never the graph: containment of a sample in the pangenome that contains it
    is circular.  The value may list several assemblies (space separated), whose
    hashes are merged into one reference set.
    """
    raw = cfg.get("qc1", {}).get("reference_fasta") or ""
    if isinstance(raw, (list, tuple)):
        return [str(x) for x in raw if str(x).strip()]
    if raw and os.path.isfile(raw):
        return [str(raw)]
    return [x for x in str(raw).split() if x.strip()]


def _reference_stamp(refs: List[str], scaled: int) -> Dict[str, Any]:
    """Cheap freshness check for large external assemblies and sketch parameters."""
    inputs = []
    for path in refs:
        st = os.stat(path)
        inputs.append([os.path.realpath(path), st.st_size, st.st_mtime_ns])
    return {"inputs": inputs, "ksize": 31, "scaled": scaled}


def _reference_cache_state(sig: str, expected: Dict[str, Any]) -> str:
    if not os.path.isfile(sig) or os.path.getsize(sig) == 0:
        return "missing"
    try:
        with open(sig + ".inputs.json", encoding="utf-8") as fh:
            saved = json.load(fh)
    except FileNotFoundError:
        return "unverified"
    except (OSError, ValueError):
        return "stale"
    return "current" if saved == expected else "stale"


def _step_containment(md: Metadata, cfg: Dict[str, Any], outdir: str,
                      logdir: str, tools: Dict[str, str],
                      sample_sigs: List[Tuple[str, str]],
                      findings: List[Finding], lang: str,
                      metrics: Dict[str, Any]) -> Optional[str]:
    """Sample k-mers against an external reference sketch.

    ``C = |K_sample & K_ref| / |K_sample|``; the foreign fraction is ``1 - C``.
    The script writes its own verdict from ``--pass-threshold`` /
    ``--warn-threshold``; this only maps it onto the pgqc status set.
    """
    q1 = cfg.get("qc1", {})
    refs = _external_reference(cfg, md)
    if not refs:
        findings.append(Finding(
            check_id="QC1.CONTAINMENT", status=Status.NA,
            reason_code="NA_NO_EXTERNAL_REFERENCE",
            observed=None,
            message="containment needs an external assembly of the declared "
                    "species; qc1.reference_fasta is not set",
            action="Point qc1.reference_fasta at a linear assembly of the "
                   "declared species (not the graph itself: containment against "
                   "the pangenome that contains the sample is circular)"))
        return None

    absent = [r for r in refs if not os.path.exists(r)]
    if absent:
        findings.append(_f("QC1.CONTAINMENT", Status.FAIL, "E_DB_MISSING", lang,
                           observed=absent[0],
                           detail=f"qc1.reference_fasta points at {absent[0]}, "
                                  f"which does not exist"))
        return None

    if not sample_sigs:
        findings.append(_plain(
            "QC1.CONTAINMENT", Status.SKIPPED,
            "no sample sketch is available, so containment cannot be computed",
            action="Run 'pgqc prepare' first (it builds one sketch per "
                   "sample/haplotype)"))
        return None

    # The reference sketch is cached: it only depends on the reference and the
    # sketch parameters, so a re-run with more samples does not redo it.
    # sourmash is needed only to BUILD it -- the scoring script reads sourmash's
    # JSON directly, so a cached sketch lets containment run without sourmash.
    scaled = int(q1.get("scaled", 30000))
    prep_scaled = int(cfg.get("prepare", {}).get("sketch_scaled", scaled))
    if prep_scaled != scaled:
        # The sample sketches were built by prepare at its own scaled; the
        # comparison is cut to the coarser of the two, which silently discards
        # resolution.  Say so rather than let the number look as precise as the
        # config implies.
        findings.append(_plain(
            "QC1.CONTAINMENT", Status.WARN,
            f"qc1.scaled ({scaled}) differs from prepare.sketch_scaled "
            f"({prep_scaled}); the sample sketches were built at {prep_scaled} "
            f"and are compared on the coarser of the two",
            observed=scaled, threshold=prep_scaled))

    ref_sig = os.path.join(outdir, "qc1_ref.sig")
    stamp = _reference_stamp(refs, scaled)
    state = _reference_cache_state(ref_sig, stamp)
    # Only pre-built or legacy sketches lack a stamp. Do not silently
    # attribute these to a new reference when an old run log exists.
    if state == "unverified":
        if os.path.isfile(os.path.join(logdir, "sourmash_sketch_ref.cmd.log")):
            state = "stale"
        else:
            findings.append(_plain(
                "QC1.REF.CACHE", Status.WARN,
                "The supplied reference sketch has no record of its input files.",
                observed=ref_sig, action="Verify its reference and sketch parameters."))
    metrics["reference_sketch"] = {"cache": state, **stamp}
    if state in ("missing", "stale"):
        missing = _missing(tools, "sourmash")
        if missing:
            findings.append(_plain(
                "QC1.CONTAINMENT", Status.SKIPPED,
                f"containment was not computed: the reference sketch is "
                f"{state} and {', '.join(missing)} is not on PATH",
                action=f"Install {', '.join(tools[r] for r in missing)}, or "
                       f"place a pre-built sketch at {ref_sig}"))
            return None
        part = ref_sig + ".part"
        try:
            runner.run([tools["sourmash"], "sketch", "dna",
                        "-p", f"k=31,scaled={scaled}", *refs, "-o", part],
                       logdir=logdir, label="sourmash_sketch_ref",
                       inputs=refs, outputs=[part])
        except runner.ToolError as exc:
            findings.append(_f("QC1.CONTAINMENT", Status.FAIL, "E_TOOL_FAILED",
                               lang, observed="sourmash sketch",
                               detail=str(exc)))
            return None
        if stamp != _reference_stamp(refs, scaled):
            findings.append(_f("QC1.CONTAINMENT", Status.FAIL, "E_TOOL_FAILED",
                               lang, observed="sourmash sketch",
                               detail="The external reference changed during sketching."))
            return None
        stamp_path = ref_sig + ".inputs.json"
        with open(stamp_path + ".part", "w", encoding="utf-8") as fh:
            json.dump(stamp, fh)
        os.replace(part, ref_sig)
        os.replace(stamp_path + ".part", stamp_path)

    pass_t = float(q1.get("pass_threshold", 0.95))
    warn_t = float(q1.get("warn_threshold", 0.80))
    min_hashes = int(q1.get("min_sketch_size", 2000))
    out = os.path.join(outdir, "qc1_containment.tsv")
    args = ["--sample-sig"] + [p for _, p in sample_sigs] + [
        "--ref-sig", ref_sig, "--k", "31",
        "--pass-threshold", str(pass_t), "--warn-threshold", str(warn_t),
        "--min-hashes", str(min_hashes), "--out", out]
    try:
        S.run_script("qc1_containment", args, logdir, "qc1_containment",
                     inputs=[ref_sig] + [p for _, p in sample_sigs],
                     outputs=[out], check=True)
    except runner.ToolError as exc:
        findings.append(_f("QC1.CONTAINMENT", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_containment", detail=str(exc)))
        return None

    header, rows = S.read_tsv(out)
    if not rows:
        findings.append(_f("QC1.CONTAINMENT", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_containment",
                           detail=f"{os.path.basename(out)} has no rows; no "
                                  f"sample signature contained k=31 hashes"))
        return out

    parsed: List[Dict[str, Any]] = []
    for row in rows:
        parsed.append({
            "sample": row.get("sample", ""),
            "containment": S.as_float(row.get("containment")),
            "foreign_fraction": S.as_float(row.get("foreign_fraction")),
            "verdict": row.get("verdict", ""),
            "n_sample_hashes": S.as_int(row.get("n_sample_hashes")),
            "n_shared": S.as_int(row.get("n_shared")),
            "n_ref_hashes": S.as_int(row.get("n_ref_hashes")),
        })
    metrics["containment"] = parsed

    for p in parsed:
        stem = p["sample"]
        if p["verdict"] == "PASS":
            findings.append(_plain(
                "QC1.CONTAINMENT", Status.PASS,
                f"{stem}: containment {p['containment']:.4f} "
                f"(threshold {pass_t})", observed=p["containment"],
                threshold=pass_t))
        elif p["verdict"] == "WARNING":
            findings.append(_f("QC1.CONTAINMENT", Status.WARN,
                               "W_CONTAINMENT_BORDERLINE", lang, sample=stem,
                               observed=p["containment"], threshold=warn_t))
        else:
            findings.append(_f("QC1.CONTAINMENT", Status.FAIL, "CONTAINMENT_LOW",
                               lang, sample=stem, observed=p["containment"],
                               threshold=warn_t))
        # A verdict from a handful of hashes is not a verdict.  This is a
        # separate finding so it stays visible even when the sample passed.
        n = p["n_sample_hashes"]
        if n is not None and n < min_hashes:
            findings.append(_f("QC1.CONTAINMENT", Status.WARN, "W_SMALL_SKETCH",
                               lang, sample=stem, observed=n,
                               threshold=min_hashes))
    return out


# ── step 4: what is the foreign sequence? ───────────────────────────────────


def _profile_command(sylph: str, db: str, tag: str, threads: int,
                     query: str, output: str, minimum: int) -> List[str]:
    """Use identical correction settings for the database check and real data."""
    cmd = [sylph, "profile", db, "-t", str(threads)]
    if tag == "euk":
        cmd.extend(["--min-count-correct", str(minimum)])
    return cmd + ["-o", output, "-r", query]


def _sylph_smoke(sylph: str, db: str, tag: str, outdir: str, logdir: str,
                 threads: int, minimum: int = 1) -> Optional[str]:
    """Prove sylph can use this database before profiling every sample.

    Without it a wrong option, an unreadable database or a sylph/database version
    mismatch surfaces as the same warning once per sample, minutes apart, with
    each sample re-extracted first.  Returns an error message, or ``None``.
    """
    smoke_fa = os.path.join(outdir, ".smoke.fa")
    rng = random.Random(1)
    with open(smoke_fa, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(">smoke\n" + "".join(rng.choice("ACGT")
                                      for _ in range(50_000)) + "\n")
    out_tsv = os.path.join(outdir, f".smoke.{tag}.tsv")
    try:
        res = runner.run(_profile_command(sylph, db, tag, threads, smoke_fa,
                                          out_tsv, minimum),
                         logdir=logdir, label=f"sylph_smoke_{tag}",
                         inputs=[db, smoke_fa], outputs=[out_tsv], check=False)
    except runner.ToolError as exc:
        return str(exc)
    finally:
        for tmp in (smoke_fa, out_tsv):
            if os.path.exists(tmp):
                os.remove(tmp)
    if res.returncode != 0:
        return res.tail(8)
    return None


def _step_sylph(md: Metadata, cfg: Dict[str, Any], outdir: str, outdir_root: str,
                logdir: str, tools: Dict[str, str], gbz: Optional[str],
                containment_tsv: Optional[str], findings: List[Finding],
                lang: str, metrics: Dict[str, Any], threads: int) -> None:
    """Profile the flagged samples and name the foreign taxon.

    Only samples containment did not pass are profiled: sylph on a clean sample
    costs a re-extraction and a database scan to learn what the metadata already
    says.
    """
    q1 = cfg.get("qc1", {})
    if containment_tsv is None:
        findings.append(_plain(
            "QC1.SPECIES", Status.SKIPPED,
            "species assignment was not run: containment produced no table",
            action="Fix the containment step first"))
        return

    header, rows = S.read_tsv(containment_tsv)
    flagged = [r.get("sample", "") for r in rows
               if r.get("verdict") != "PASS" and r.get("sample")]
    if not flagged:
        findings.append(_plain(
            "QC1.SPECIES", Status.NA,
            f"every sample passed containment, so there is no foreign sequence "
            f"to identify", observed=0))
        return

    dbs: List[Tuple[str, str, str]] = []
    for tag, db_key, tax_key in SYLPH_DBS:
        path = db_mod.config_mod.get(cfg, db_key, "") or ""
        if path and os.path.exists(path):
            tax = db_mod.config_mod.get(cfg, tax_key, "") or ""
            dbs.append((tag, path, tax if tax and os.path.exists(tax) else ""))

    if not dbs:
        findings.append(_plain(
            "QC1.SPECIES", Status.SKIPPED,
            f"{len(flagged)} sample(s) were flagged by containment, but no "
            f"sylph database is configured, so the foreign sequence cannot be "
            f"identified",
            observed=len(flagged),
            action="Set databases.sylph_gtdb / databases.sylph_euk "
                   "(run 'pgqc db check' to see what is missing)"))
        metrics["flagged_samples"] = flagged
        return

    missing = _missing(tools, "sylph")
    if missing:
        findings.append(_plain(
            "QC1.SPECIES", Status.SKIPPED,
            f"species assignment was not run: {', '.join(missing)} not found "
            f"on PATH", observed=len(flagged),
            action=f"Install {', '.join(tools[r] for r in missing)}"))
        metrics["flagged_samples"] = flagged
        return

    # One smoke test per database, before any sample is re-extracted.
    minimum = q1.get("sylph_min_count_correct", 1)
    if type(minimum) is not int or minimum < 1:
        raise ValueError("qc1.sylph_min_count_correct must be a positive integer")
    usable: List[Tuple[str, str, str]] = []
    for tag, db, tax in dbs:
        err = _sylph_smoke(tools["sylph"], db, tag, outdir, logdir, threads, minimum)
        if err:
            findings.append(_f(
                "QC1.SPECIES.DB", Status.FAIL, "E_DB_MISSING", lang,
                observed=db,
                detail=f"sylph cannot use the {tag} database: {err}"))
        else:
            usable.append((tag, db, tax))
    if not usable:
        metrics["flagged_samples"] = flagged
        return

    gather = os.path.join(outdir, "gather")
    reextract = os.path.join(outdir, "reextract")
    os.makedirs(gather, exist_ok=True)
    os.makedirs(reextract, exist_ok=True)

    by_stem = S.paths_by_stem(outdir_root)
    ref_lower = md.reference_name.lower() if md.reference_name else ""
    keep_fa = bool(cfg.get("resources", {}).get("keep_intermediate", False))
    profiled: List[str] = []
    profiles: List[str] = []
    created: List[str] = []

    for stem in flagged:
        fa = S.product_path(outdir_root, f"haplotypes/{stem}.fa")
        if fa is None:
            names, bp, known = by_stem.get(stem, ([], 0, False))
            if gbz is None or not names or _missing(tools, "vg"):
                findings.append(_plain(
                    "QC1.SPECIES.SAMPLE", Status.SKIPPED,
                    f"{stem}: no FASTA and it cannot be re-extracted "
                    f"(needs a GBZ graph, vg, and a path table entry)",
                    action="Re-run 'pgqc prepare --keep-fa' so the sequence is "
                           "kept"))
                continue
            if ref_lower and stem.split("_h")[0].lower() == ref_lower:
                continue
            fa = S.extract_haplotype(gbz, stem, names,
                                     os.path.join(reextract, f"{stem}.fa"),
                                     bp, known, logdir, tools["vg"])
            if fa is None:
                findings.append(_f(
                    "QC1.SPECIES.SAMPLE", Status.FAIL, "E_HAPLOTYPE_LENGTH_MISMATCH",
                    lang, sample=stem, observed=stem,
                    detail=f"{stem}: the re-extracted FASTA disagrees with the "
                           f"path table ({bp:,} bp expected), so it was not "
                           f"profiled"))
                continue
            created.append(fa)

        ok_any = False
        for tag, db, _tax in usable:
            out_tsv = os.path.join(gather, f"{stem}.{tag}.sylph.tsv")
            try:
                res = runner.run(
                    _profile_command(tools["sylph"], db, tag, threads, fa, out_tsv, minimum),
                    logdir=logdir, label=f"sylph_profile_{stem}_{tag}",
                    inputs=[db, fa], outputs=[out_tsv], check=False)
            except runner.ToolError as exc:
                findings.append(_f("QC1.SPECIES.SAMPLE", Status.WARN,
                                   "W_SYLPH_FAILED", lang, sample=stem,
                                   observed=tag, detail=str(exc)))
                continue
            if res.returncode != 0:
                findings.append(_f(
                    "QC1.SPECIES.SAMPLE", Status.WARN, "W_SYLPH_FAILED", lang,
                    sample=stem, observed=tag,
                    detail=f"sylph profile failed for {stem} against {tag} "
                           f"(exit {res.returncode}): {res.tail(3)}"))
            elif not os.path.exists(out_tsv) or os.path.getsize(out_tsv) == 0:
                findings.append(_f(
                    "QC1.SPECIES.SAMPLE", Status.WARN, "W_SYLPH_FAILED", lang,
                    sample=stem, observed=tag,
                    detail=f"sylph wrote no output for {stem} against {tag}"))
            else:
                ok_any = True
                profiles.append(out_tsv)
        if ok_any:
            profiled.append(stem)

    if not keep_fa:
        for fa in created:
            if os.path.exists(fa):
                os.remove(fa)

    metrics["flagged_samples"] = flagged
    metrics["profiled_samples"] = profiled
    metrics["sylph_correction"] = {tag: minimum if tag == "euk" else "tool default"
                                   for tag, _, _ in usable}
    if not profiled:
        return

    samples_file = os.path.join(outdir, "flagged_samples.txt")
    with open(samples_file, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(profiled) + "\n")

    out = os.path.join(outdir, "qc1_species.tsv")
    # Restrict ranking to successful calls in this run. Old results for a
    # disabled or failed database may still be present in gather/.
    manifest = os.path.join(outdir, "current_profiles.txt")
    with open(manifest, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(os.path.basename(p) + "\n" for p in profiles)
    args = ["--profile-dir", gather, "--profile-list", manifest, "--samples", samples_file,
            "--min-ani", str(float(q1.get("min_ani", 90.0))),
            "--ani-tiebreak", str(float(q1.get("ani_tiebreak_pp", 1.0))),
            "--exclude-domain", str(q1.get("exclude_domain", "Archaea")),
            "--top-k", str(int(q1.get("top_k", 5)))]
    # Placeholder genera are dropped by default and always counted in
    # n_placeholder; keeping them is the script's --keep-uncultured switch.
    if q1.get("keep_uncultured"):
        args.append("--keep-uncultured")
    for _tag, _db, tax in usable:
        if tax:
            args += ["--taxonomy", tax]
    if md.species_name:
        args += ["--target-species", md.species_name]
    refs = _external_reference(cfg, md)
    if refs:
        args += ["--target-taxa-from-ref", refs[0]]
    if not any(tax for _t, _d, tax in usable):
        findings.append(_f(
            "QC1.SPECIES", Status.NA, "NA_NO_TAXONOMY", lang,
            observed=len(profiled),
            detail=f"{len(profiled)} sample(s) were profiled, but no taxonomy "
                   f"file is configured, so no genus can be reported"))
        return
    args += ["--out", out]

    try:
        S.run_script("qc1_sylph_assign", args, logdir, "qc1_sylph_assign",
                     inputs=[samples_file, manifest, *profiles,
                             *(t for _, _, t in usable if t)], outputs=[out], check=True)
    except runner.ToolError as exc:
        findings.append(_f("QC1.SPECIES", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_sylph_assign", detail=str(exc)))
        return

    header, rows = S.read_tsv(out)
    if not rows:
        findings.append(_f("QC1.SPECIES", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="qc1_sylph_assign",
                           detail=f"{os.path.basename(out)} has no rows"))
        return

    assigned: List[Dict[str, Any]] = []
    for row in rows:
        entry = {k: row.get(k, "") for k in (
            "sample", "top_genus", "genus_abund", "top_species",
            "species_abund", "second_species", "margin", "source", "n_hits",
            "note", "non_target", "n_placeholder", "raw_top_genus",
            "raw_top_species", "top_genus_ani", "top_species_ani",
            "second_species_ani")}
        assigned.append(entry)
    metrics["species"] = assigned

    n_placeholder = sum(S.as_int(a["n_placeholder"], 0) or 0 for a in assigned)
    for a in assigned:
        stem = a["sample"]
        if not a["top_genus"] or a["source"] in ("none", "unassigned"):
            findings.append(_f("QC1.SPECIES", Status.NA, "NA_GENUS_NOT_IN_DB",
                               lang, sample=stem, observed=a["source"],
                               detail=a["note"] or None))
            continue
        findings.append(_plain(
            "QC1.SPECIES", Status.PASS,
            f"{stem}: foreign sequence identified as genus "
            f"{a['top_genus']} (within-database abundance {a['genus_abund']}%, "
            f"species {a['top_species'] or 'n/a'} for reference)",
            observed=a["top_genus"], threshold=md.species_name or None))

    if n_placeholder:
        findings.append(_plain(
            "QC1.SPECIES.PLACEHOLDER", Status.WARN,
            f"{n_placeholder} GTDB placeholder genus hit(s) were dropped from "
            f"the ranking; the original calls are kept in raw_top_genus / "
            f"raw_top_species", observed=n_placeholder,
            action="Use --keep-uncultured semantics (qc1.keep_uncultured) to "
                   "rank them"))
    findings.append(_f(
        "QC1.SPECIES.NOTE", Status.NA, "NA_FOREIGN_RANKING", lang,
        observed=md.species_name or None))


# ── entry point ─────────────────────────────────────────────────────────────

def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc qc1``."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="qc1")
    md = load_metadata(args.metadata)
    tools = _tools(cfg)
    threads = int(cfg.get("resources", {}).get("threads") or 1)

    outdir = os.path.join(args.outdir, "qc1")
    logdir = os.path.join(args.outdir, "logs")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)

    q1 = {k: v for k, v in cfg.get("qc1", {}).items() if k != "provenance"}
    res.params = {"qc1": q1}

    # The rank level is scored at the genus; species is reported for reference.
    # "family" is accepted by the CLI but the script does not roll up to it.
    rank_level = str(q1.get("rank_level", "genus"))
    if rank_level == "family":
        res.add(_plain(
            "QC1.PARAMS", Status.NA,
            "rank_level 'family' is not available: the assignment script rolls "
            "up to genus and species only", observed=rank_level,
            action="Use genus (the default) or species"))
    elif rank_level == "species":
        res.add(_plain(
            "QC1.PARAMS", Status.NA,
            "rank_level 'species' is reported for reference only; the verdict "
            "stays at genus level, as designed", observed=rank_level))

    if q1.get("skip_taxids"):
        res.add(_plain(
            "QC1.PARAMS", Status.NA,
            f"--skip-taxid was given ({q1['skip_taxids']}), but no step of the "
            f"validated QC1 pipeline filters by TaxID, so nothing was skipped",
            observed=q1["skip_taxids"],
            action="Drop --skip-taxid; to exclude samples, remove them from the "
                   "metadata"))

    gbz = S.product_path(args.outdir, "graph.gbz")
    vcf = S.product_path(args.outdir, "graph.deconstruct.vcf.gz")
    if S.prepare_manifest(args.outdir) is None:
        res.add(_plain(
            "QC1.PREPARE", Status.SKIPPED,
            "no prepare output was found, so the graph products and sample "
            "sketches this module reads are missing",
            action="Run 'pgqc prepare' first"))
        res.metrics["outdir"] = outdir
        return res

    findings: List[Finding] = []

    _step_compare_ref(md, cfg, outdir, logdir, tools, gbz, findings, lang)
    _step_vcf_score(md, cfg, outdir, logdir, tools, vcf, findings, lang,
                    res.metrics)
    containment_tsv = _step_containment(
        md, cfg, outdir, logdir, tools,
        S.usable_products(args.outdir, "sigs/"), findings, lang, res.metrics)
    _step_sylph(md, cfg, outdir, args.outdir, logdir, tools, gbz,
                containment_tsv, findings, lang, res.metrics, threads)

    res.findings.extend(findings)
    res.metrics["outdir"] = outdir
    res.metrics["provenance"] = cfg.get("qc1", {}).get("provenance", {})
    res.databases = [
        {"key": key, "path": db_mod.config_mod.get(cfg, key, "")}
        for key in ("databases.sylph_gtdb", "databases.sylph_euk",
                    "databases.sylph_viral")
    ]
    return res
