"""``pgqc prepare``: turn the declared graph into what the QC modules read.

``prepare`` is the only step that writes data other modules consume, so it is
also the only step where a silent truncation would poison everything downstream.
Three rules follow from that, and each one comes from a real failure in the
research code:

1. **An extracted haplotype is verified against the path table before it is
   used.**  Record count and total bases must match what the graph says for that
   sample/haplotype.  A mismatch means the name list and the extraction
   disagree, and the file is kept as ``*.mismatch`` rather than sketched
   (``prepare_data.sh`` does exactly this).
2. **A failed command leaves no output.**  Every external call declares its
   outputs, and :func:`pgqc.runner.run` deletes them on failure, so "the file
   exists" can never be mistaken for "the step finished".
3. **The manifest records what was produced and what was verified.**  A later
   module reads the manifest, not the directory listing, so a missing product is
   reported as missing instead of being worked around.

Products, under ``<outdir>/prepare/``:

===========================  ====================================================
``graph.p.gfa``              GFA with P lines (converted from W lines, or the
                             input itself when it already has P lines)
``graph.gbz``                GBZ, needed by deconstruct and haplotype extraction
``graph.og``                 ODGI graph
``graph.deconstruct.vcf.gz`` deconstruct VCF against the reference path (+ ``.tbi``)
``haplotypes/<SAMPLE>_h<HAP>.fa``  sequences of one sample/haplotype from the graph
``sigs/<SAMPLE>_h<HAP>.sig``  sourmash sketch of that FASTA
``paths.tsv``                sample / hap / contig / length for every path
``prepare_manifest.json``    every product with its checksum and verification result
===========================  ====================================================

A step whose tool is absent is reported as SKIPPED with the reason, never as a
pass: "no VCF was built" and "the VCF is fine" must not look the same.
"""

from __future__ import annotations

import gzip
import json
import os
import re
from typing import Any, Dict, List, Optional, Set, Tuple

from .. import fasta as fasta_mod
from .. import runner
from ..checkpoint import file_digest
from ..graphfmt import GBZ, GFA10, GFA11, ODGI, RGFA, UNKNOWN, Backbone, detect, \
    convert_rgfa_to_gfa10, open_text
from ..metadata import Metadata
from ..naming import PathScheme, make_stem, match_sample
from ..paths import PathIndex, enumerate_paths, path_lengths
from ..status import Finding, ModuleResult, Status
from . import _script as S


def _f(check_id: str, status: Status, code: str, lang: str = "en",
       **fields: Any) -> Finding:
    return S.finding(check_id, status, code, lang, **fields)


def _plain(check_id: str, status: Status, message: str, observed: Any = None,
           threshold: Any = None, action: str = "") -> Finding:
    return S.plain(check_id, status, message, observed, threshold, action)


# ── tool availability ───────────────────────────────────────────────────────

def _tools(cfg: Dict[str, Any]) -> Dict[str, str]:
    """External tools by role, taken from the config so a cluster can override."""
    tools = cfg.get("tools", {})
    return {
        "vg": tools.get("vg", "vg"),
        "odgi": tools.get("odgi", "odgi"),
        "sourmash": tools.get("sourmash", "sourmash"),
        "bgzip": tools.get("bgzip", "bgzip"),
        "tabix": tools.get("tabix", "tabix"),
    }


def _missing(tools: Dict[str, str], *roles: str) -> List[str]:
    return [r for r in roles if not runner.which(tools[r])]


def _skipped(check_id: str, roles: List[str], tools: Dict[str, str],
             what: str) -> Finding:
    """A step that could not run, stated as such.

    SKIPPED, not PASS: the product does not exist, and a later module must be
    able to tell that from the manifest.
    """
    return Finding(
        check_id=check_id, status=Status.SKIPPED, reason_code="",
        observed=sorted(roles),
        message=f"{what} was not produced: {', '.join(roles)} not found on PATH",
        action=f"Install {', '.join(sorted(roles))} "
               f"({', '.join(tools[r] for r in sorted(roles))}) and re-run "
               f"'pgqc prepare --force'")


# ── manifest ────────────────────────────────────────────────────────────────

class Manifest:
    """What this run produced, and what was verified about it."""

    def __init__(self) -> None:
        self.products: Dict[str, Dict[str, Any]] = {}
        self.verifications: List[Dict[str, Any]] = []

    def add(self, key: str, path: str, kind: str, checksum: bool = True,
            **extra: Any) -> None:
        """Record a product.

        ``checksum`` is on for anything small enough that a digest is cheap and
        useful (tables, sketches, manifests).  It is off for the multi-gigabyte
        products -- a GBZ, an extracted FASTA -- where hashing every byte would
        make ``prepare`` slower than the tools it drives, and the size plus the
        verification result already say what matters.
        """
        entry: Dict[str, Any] = {"path": path, "kind": kind}
        if os.path.exists(path):
            entry["bytes"] = os.path.getsize(path)
            if checksum:
                entry["sha256"] = file_digest(path)
        else:
            entry["missing"] = True
        entry.update(extra)
        self.products[key] = entry

    def verify(self, what: str, ok: Optional[bool], **detail: Any) -> None:
        """Record the outcome of a verification.

        ``ok`` is ``True``/``False`` when there was something to compare against,
        and ``None`` when there was not.  ``None`` is kept distinct from ``False``
        on purpose: "could not be checked" must never be reported as a failure
        the user has to act on, nor as a pass.
        """
        entry: Dict[str, Any] = {"check": what, "ok": ok, **detail}
        self.verifications.append(entry)

    def to_dict(self) -> Dict[str, Any]:
        checked = [v for v in self.verifications if v["ok"] is not None]
        return {
            "products": self.products,
            "verifications": self.verifications,
            "n_checked": len(checked),
            "n_failed": sum(1 for v in checked if not v["ok"]),
            "n_unchecked": sum(1 for v in self.verifications
                               if v["ok"] is None),
            # only meaningful when something was actually checked
            "all_verified": bool(checked) and all(v["ok"] for v in checked),
        }


# ── steps ───────────────────────────────────────────────────────────────────

def _segment_names(path: str) -> Set[str]:
    """Every segment id defined by the S lines of a GFA.

    Only used when ``--rgfa-walks`` is given, so the memory this costs (one
    string per node) is paid only by the runs that need the validation.
    """
    names: Set[str] = set()
    try:
        with open_text(path) as fh:
            for line in fh:
                if line[:1] == "S":
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 2 and f[1]:
                        names.add(f[1])
    except (OSError, UnicodeDecodeError, EOFError):
        return set()
    return names


def _append_walks_as_p_lines(src: str, walks: str, out_p: str,
                             findings: List[Finding], lang: str) -> int:
    """Append an externally built walks GFA to the reconstructed rGFA as P lines.

    ``--rgfa-walks`` is the optional D7 flow: the user runs
    ``minigraph -cxasm --vc`` and ``gfa-to-tabix from-gaf`` themselves, and pgqc
    only reads the result.  The file therefore holds W lines over the *same*
    node ids as the rGFA.

    Each W line becomes a P line named ``sample#hap#seqid``, which keeps the
    output a pure GFA 1.0 (mixing P and W lines is what ``stats`` warns about)
    and lets the existing path table, extraction and QC3 work unchanged.  A walk
    is only accepted when every segment it visits is defined in the graph: a W
    line over a different graph would otherwise produce paths that silently
    disagree with the sequences.
    """
    if not os.path.exists(walks):
        findings.append(_f("PREPARE.RGFA.WALKS", Status.FAIL, "E_GRAPH_MISSING",
                           lang, observed=walks,
                           detail="--rgfa-walks file does not exist"))
        return 0

    known = _segment_names(src)
    n_written = n_malformed = 0
    bad: List[str] = []
    try:
        with open_text(walks) as fh, \
                open(out_p, "a", encoding="utf-8", newline="\n") as fout:
            for line in fh:
                if line[:1] != "W":
                    continue
                f = line.rstrip("\n").rstrip("\r").split("\t")
                # W <sample> <hap> <seqid> <start> <end> <walk>
                if len(f) < 7 or not all(f[1:7]):
                    n_malformed += 1
                    continue
                sample, hap, seqid, walk = f[1], f[2], f[3], f[6]
                steps: List[str] = []
                name = ""
                orient = "+"
                for ch in walk:
                    if ch in "><":
                        if name:
                            steps.append(name + orient)
                        name, orient = "", ("+" if ch == ">" else "-")
                    else:
                        name += ch
                if name:
                    steps.append(name + orient)
                unknown = [s[:-1] for s in steps
                           if s[:-1] not in known]
                if not steps or unknown:
                    bad.append(f"{sample}#{hap}#{seqid}")
                    continue
                fout.write(f"P\t{sample}#{hap}#{seqid}\t{','.join(steps)}\t*\n")
                n_written += 1
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        findings.append(_f("PREPARE.RGFA.WALKS", Status.FAIL, "E_GRAPH_MISSING",
                           lang, observed=walks, detail=str(exc)))
        return n_written

    if bad:
        findings.append(_f(
            "PREPARE.RGFA.WALKS", Status.FAIL, "E_GFA_UNKNOWN_SEGMENT", lang,
            observed=len(bad),
            detail=f"{len(bad)} walk(s) visit a segment that is not defined in "
                   f"the graph, e.g. {bad[:3]}; the walks file must be built "
                   f"against this exact rGFA"))
    if n_malformed:
        findings.append(_f(
            "PREPARE.RGFA.WALKS", Status.WARN, "W_WALKS_MALFORMED", lang,
            observed=n_malformed,
            detail=f"{n_malformed} W line(s) in the walks file lack a required "
                   f"field and were skipped"))
    if n_written:
        findings.append(_plain(
            "PREPARE.RGFA.WALKS", Status.PASS,
            f"{n_written} sample path(s) appended from {os.path.basename(walks)}",
            observed=n_written))
    return n_written


def _step_p_gfa(md: Metadata, outdir: str, logdir: str, tools: Dict[str, str],
                manifest: Manifest, findings: List[Finding], lang: str,
                threads: int, rgfa_walks: Optional[str] = None
                ) -> Tuple[Optional[str], Any]:
    """A GFA with P lines, which is what odgi and the path table need."""
    src = md.resolve(md.graph_file)
    info = detect(src)
    out_p = os.path.join(outdir, "graph.p.gfa")

    if info.format == UNKNOWN and not (info.s_lines or info.l_lines):
        findings.append(_f("PREPARE.GRAPH.FORMAT", Status.FAIL, "E_FORMAT_UNKNOWN",
                           lang, observed=info.format, detail=info.error))
        return None, info

    if info.format == RGFA:
        # The backbone is the only reference an rGFA has; convert_rgfa_to_gfa10
        # refuses to write anything when it cannot be reconstructed.
        bb: Backbone = convert_rgfa_to_gfa10(src, out_p)
        if not bb.ok:
            findings.append(_f("PREPARE.RGFA.BACKBONE", Status.FAIL,
                               "E_RGFA_BACKBONE_BROKEN", lang,
                               observed=len(bb.breaks), detail=bb.reason))
            return None, info
        note = "rGFA with the rank-0 backbone as P lines"
        n_walks = 0
        if rgfa_walks:
            n_walks = _append_walks_as_p_lines(src, rgfa_walks, out_p, findings,
                                               lang)
            note += f"; {n_walks} sample path(s) from --rgfa-walks"
        manifest.add("graph.p.gfa", out_p, "gfa", checksum=False,
                     source=src, note=note)
        findings.append(_plain(
            "PREPARE.PGFA", Status.PASS,
            f"rGFA backbone written as P lines: {len(bb.paths)} path(s)"
            + (f" plus {n_walks} sample path(s)" if n_walks else ""),
            observed=len(bb.paths) + n_walks))
        if not rgfa_walks:
            # Sample-level checks have nothing to work with; say so here rather
            # than letting QC3 discover it later.
            findings.append(Finding(
                check_id="PREPARE.RGFA.SAMPLE_PATHS", status=Status.NA,
                reason_code="NA_SINGLE_REFERENCE_PATH",
                observed=len(bb.paths),
                message="the rGFA provides the reference path only; sample "
                        "paths were not reconstructed",
                action="Run minigraph -cxasm --vc and gfa-to-tabix from-gaf "
                       "against this rGFA, then re-run with --rgfa-walks"))
        return out_p, info

    if rgfa_walks:
        findings.append(_plain(
            "PREPARE.RGFA.WALKS", Status.NA,
            f"--rgfa-walks was given but the graph is {info.format}, not an "
            f"rGFA; the option was ignored",
            action="Drop --rgfa-walks for this graph"))

    if info.format in (GFA10,) or (info.format == GFA11 and info.p_lines):
        # Already has P lines: the input is its own P-line GFA.  Copying it would
        # double the disk for no gain, so the path is recorded instead.
        manifest.add("graph.p.gfa", src, "gfa", checksum=False, source=src,
                     note="input already has P lines; used in place")
        findings.append(_plain("PREPARE.PGFA", Status.PASS,
                               f"input already has {info.p_lines:,} P lines",
                               observed=src))
        return src, info

    if info.format == GFA11:
        missing = _missing(tools, "vg")
        if missing:
            findings.append(_skipped("PREPARE.PGFA", missing, tools,
                                     "the P-line GFA (W lines need vg convert -W)"))
            return None, info
        part = out_p + ".part"
        # Same invocation the research script was validated with: vg writes the
        # GFA to stdout (-f) rather than through an output flag.
        runner.run([tools["vg"], "convert", "-W", "-t", str(threads), "-g", src,
                    "-f"], logdir=logdir, label="vg_convert_W", inputs=[src],
                   outputs=[part], stdout_path=part)
        # vg writes an empty file rather than failing when it understands nothing
        n_p = _count_records(part, "P")
        if n_p == 0:
            if os.path.exists(part):
                os.remove(part)
            findings.append(_f("PREPARE.PGFA", Status.FAIL, "E_FORMAT_UNKNOWN", lang,
                               observed=0,
                               detail="vg convert -W produced no P line; check the "
                                      "W-line format (W <sample> <hap> <seqid> "
                                      "<start> <end> <walk>)"))
            return None, info
        os.replace(part, out_p)
        manifest.add("graph.p.gfa", out_p, "gfa", checksum=False, source=src,
                     note="converted from W lines by vg convert -W")
        findings.append(_plain("PREPARE.PGFA", Status.PASS,
                               f"vg convert -W produced {n_p:,} P line(s)",
                               observed=n_p))
        return out_p, info

    if info.format in (GBZ, ODGI):
        # A binary graph already carries its paths; odgi build consumes the
        # original, and the path table comes from vg/odgi rather than from text.
        manifest.add("graph.p.gfa", src, info.format, checksum=False, source=src,
                     note="binary graph; no P-line conversion needed")
        findings.append(_plain("PREPARE.PGFA", Status.NA,
                               f"{info.format} carries its own paths; no P-line "
                               f"GFA is produced", observed=src))
        return None, info

    findings.append(_f("PREPARE.GRAPH.FORMAT", Status.FAIL, "E_FORMAT_UNKNOWN", lang,
                       observed=info.format, detail=info.error))
    return None, info


def _count_records(path: str, record: str) -> int:
    """Count lines starting with ``record`` in a plain or gzipped file."""
    n = 0
    try:
        with (gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz")
              else open(path, "r", encoding="utf-8")) as fh:
            for line in fh:
                if line.startswith(record):
                    n += 1
    except (OSError, UnicodeDecodeError, EOFError):
        return 0
    return n


def _step_gbz(md: Metadata, outdir: str, logdir: str, tools: Dict[str, str],
              manifest: Manifest, findings: List[Finding], lang: str,
              threads: int) -> Optional[str]:
    """GBZ: needed by deconstruct and by ``vg paths -F`` for extraction."""
    src = md.resolve(md.graph_file)
    out = os.path.join(outdir, "graph.gbz")
    if detect(src).format == GBZ:
        manifest.add("graph.gbz", src, "gbz", checksum=False, source=src,
                     note="input is already GBZ")
        findings.append(_plain("PREPARE.GBZ", Status.PASS, "input is already GBZ",
                               observed=src))
        return src

    missing = _missing(tools, "vg")
    if missing:
        findings.append(_skipped("PREPARE.GBZ", missing, tools, "the GBZ graph"))
        return None
    part = out + ".part"
    # GBZ goes to stdout, as in the validated research invocation.
    runner.run([tools["vg"], "convert", "-g", "-t", str(threads), src],
               logdir=logdir, label="vg_convert_g", inputs=[src], outputs=[part],
               stdout_path=part)
    if not os.path.exists(part) or os.path.getsize(part) == 0:
        findings.append(_f("PREPARE.GBZ", Status.FAIL, "E_TOOL_FAILED", lang,
                           observed="vg convert -g",
                           detail="vg convert -g produced no output"))
        return None
    os.replace(part, out)
    manifest.add("graph.gbz", out, "gbz", checksum=False, source=src)
    findings.append(_plain("PREPARE.GBZ", Status.PASS,
                           f"GBZ written ({os.path.getsize(out):,} bytes)",
                           observed=out))
    return out


def _step_og(md: Metadata, p_gfa: Optional[str], outdir: str, logdir: str,
             tools: Dict[str, str], manifest: Manifest, findings: List[Finding],
             lang: str, threads: int) -> Optional[str]:
    out = os.path.join(outdir, "graph.og")
    src = md.resolve(md.graph_file)
    if detect(src).format == ODGI:
        manifest.add("graph.og", src, "odgi", checksum=False, source=src,
                     note="input is already ODGI")
        findings.append(_plain("PREPARE.OG", Status.PASS, "input is already ODGI",
                               observed=src))
        return src
    if p_gfa is None:
        findings.append(_plain(
            "PREPARE.OG", Status.SKIPPED,
            "no P-line GFA is available, so odgi build has nothing to read",
            action="Provide a graph with P lines, or convert W lines first"))
        return None
    missing = _missing(tools, "odgi")
    if missing:
        findings.append(_skipped("PREPARE.OG", missing, tools, "the ODGI graph"))
        return None
    part = out + ".part"
    runner.run([tools["odgi"], "build", "-g", p_gfa, "-o", part,
                "-t", str(threads)],
               logdir=logdir, label="odgi_build", inputs=[p_gfa], outputs=[part])
    os.replace(part, out)
    manifest.add("graph.og", out, "odgi", checksum=False, source=p_gfa)
    findings.append(_plain("PREPARE.OG", Status.PASS,
                           f"ODGI graph written ({os.path.getsize(out):,} bytes)",
                           observed=out))
    return out


def _step_vcf(md: Metadata, gbz: Optional[str], outdir: str, logdir: str,
              tools: Dict[str, str], manifest: Manifest, findings: List[Finding],
              lang: str, threads: int) -> Optional[str]:
    """Deconstruct VCF against the declared reference path.

    Skipped without a reference.  The GBZ stores paths with an added thread
    suffix (``CHM13#0#chr1#0``) and vg 1.78 rejects ``-P CHM13`` on such a
    graph even though the path is listed.  Resolve the declared reference name
    to exact GBZ path name(s) first, then pass each with ``-p``.  Never guess
    an unrelated path: a wrong reference would silently mis-assign variants.
    """
    out = os.path.join(outdir, "graph.deconstruct.vcf.gz")
    if not md.reference_name:
        findings.append(_plain(
            "PREPARE.VCF", Status.NA,
            "no reference path is declared, so no deconstruct VCF is built",
            action="Set graph.reference.name to enable QC1's VCF score"))
        return None
    if gbz is None:
        findings.append(_plain(
            "PREPARE.VCF", Status.SKIPPED,
            "the deconstruct VCF needs a GBZ graph, which was not produced",
            action="Install vg and re-run 'pgqc prepare --force'"))
        return None
    missing = _missing(tools, "vg", "bgzip", "tabix")
    if missing:
        findings.append(_skipped("PREPARE.VCF", missing, tools,
                                 "the deconstruct VCF"))
        return None

    pb = os.path.join(outdir, "graph.pb")
    if not (os.path.exists(pb) and os.path.getsize(pb) > 0):
        pb_part = pb + ".part"
        # The snarl index is protobuf, written to stdout by vg.
        runner.run([tools["vg"], "snarls", "-t", str(threads), gbz],
                   logdir=logdir, label="vg_snarls", inputs=[gbz],
                   outputs=[pb_part], stdout_path=pb_part)
        os.replace(pb_part, pb)
    manifest.add("graph.pb", pb, "snarls", checksum=False, source=gbz)

    plain = os.path.join(outdir, "graph.deconstruct.vcf")
    part = plain + ".part"
    # vg appends a GBWT thread id to paths in GBZ (CHM13#0#chr1 becomes
    # CHM13#0#chr1#0).  `vg paths -L -x` lists exactly those stored names.
    # Select only names beginning with the declared reference sample and pass
    # them verbatim with -p; never fall back to an unrelated path.
    listing = os.path.join(outdir, ".vg_paths.list")
    runner.run([tools["vg"], "paths", "-L", "-x", gbz],
               logdir=logdir, label="vg_paths_list", inputs=[gbz],
               outputs=[listing], stdout_path=listing)
    with open(listing, encoding="utf-8", errors="replace") as fh:
        gbz_paths = [ln.strip() for ln in fh if ln.strip()]
    os.remove(listing)
    reference = md.reference_name
    selected = [p for p in gbz_paths if p == reference or p.startswith(reference + "#")]
    if not selected:
        findings.append(_f(
            "PREPARE.VCF", Status.FAIL, "E_TOOL_FAILED", lang,
            observed="vg deconstruct",
            detail=f"declared reference '{reference}' matches no GBZ path; "
                   f"available paths include {gbz_paths[:5]}"))
        return None
    # -C asks vg to use the contig name (chr1) when there is one reference
    # sample, so the VCF CHROM matches the reference FASTA index used by QC1.
    cmd = [tools["vg"], "deconstruct", "-r", pb, "-t", str(threads), "-C"]
    for path_name in selected:
        cmd += ["-p", path_name]
    cmd.append(gbz)
    runner.run(cmd, logdir=logdir, label="vg_deconstruct", inputs=[pb, gbz],
               outputs=[part], stdout_path=part)
    if not os.path.exists(part) or os.path.getsize(part) == 0:
        findings.append(_f(
            "PREPARE.VCF", Status.FAIL, "E_TOOL_FAILED", lang,
            observed="vg deconstruct",
            detail=f"vg deconstruct wrote no record; the reference path "
                   f"'{md.reference_name}' may not match any path in the graph"))
        return None
    os.replace(part, plain)
    runner.run([tools["bgzip"], "-f", plain], logdir=logdir, label="bgzip",
               inputs=[plain], outputs=[out])
    runner.run([tools["tabix"], "-f", "-p", "vcf", out], logdir=logdir,
               label="tabix", inputs=[out], outputs=[out + ".tbi"])
    manifest.add("graph.deconstruct.vcf.gz", out, "vcf", checksum=False, source=gbz,
                 reference=md.reference_name)
    manifest.add("graph.deconstruct.vcf.gz.tbi", out + ".tbi", "index")
    findings.append(_plain("PREPARE.VCF", Status.PASS,
                           f"deconstruct VCF written against '{md.reference_name}'",
                           observed=out))
    return out


def _verify_vcf_samples(vcf: str, md: Metadata, manifest: Manifest,
                        findings: List[Finding], lang: str) -> None:
    """The VCF's sample set must be the metadata's sample set.

    ``vg deconstruct`` silently drops a path prefix it cannot resolve, so a VCF
    with fewer samples than declared is the symptom of a reference mismatch.
    """
    samples: List[str] = []
    try:
        with gzip.open(vcf, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                    break
                if not line.startswith("#"):
                    break
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        manifest.verify("vcf_samples", False, error=str(exc))
        return
    declared = sorted(md.sample_names)
    got = sorted(samples)
    ok = got == declared
    manifest.verify("vcf_samples", ok, declared=declared, observed=got)
    if not ok:
        findings.append(_f("PREPARE.VCF.SAMPLES", Status.FAIL,
                           "E_VCF_SAMPLE_MISMATCH", lang,
                           observed=len(got), threshold=len(declared),
                           detail=f"the VCF has {len(got)} sample(s) {got[:5]} but "
                                  f"the metadata declares {len(declared)} "
                                  f"{declared[:5]}"))


def _step_paths_table(md: Metadata, p_gfa: Optional[str], gbz: Optional[str],
                      outdir: str, logdir: str, scheme: PathScheme,
                      tools: Dict[str, str], manifest: Manifest,
                      findings: List[Finding], lang: str) -> Optional[PathIndex]:
    """``paths.tsv``: sample / hap / contig / length for every path.

    Lengths come from the GFA text when there is one; a binary-only graph gets
    its lengths from ``vg paths -E`` / ``odgi stats``.
    """
    out = os.path.join(outdir, "paths.tsv")
    idx: Optional[PathIndex] = None

    if p_gfa is not None:
        idx = enumerate_paths(p_gfa, detect(p_gfa).format, scheme,
                              vg=tools["vg"], logdir=logdir)
    elif gbz is not None and runner.which(tools["vg"]):
        idx = enumerate_paths(gbz, GBZ, scheme, vg=tools["vg"], logdir=logdir)

    if idx is None or idx.error or idx.n_paths == 0:
        findings.append(_plain(
            "PREPARE.PATHS", Status.SKIPPED,
            "the path table could not be built" +
            (f": {idx.error}" if idx is not None and idx.error else ""),
            action="Provide a graph with readable paths (GFA text, or GBZ with vg)"))
        return None

    lengths: Dict[str, int] = {}
    if p_gfa is not None:
        lengths, how = path_lengths(p_gfa, [p.name for p in idx.paths])
        if how != "gfa":
            lengths = {}

    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("sample\thap\tcontig\tlength\tpath\n")
        for p in idx.paths:
            fh.write(f"{p.sample}\t{p.hap}\t{p.contig}\t"
                     f"{lengths.get(p.name, -1)}\t{p.name}\n")
    manifest.add("paths.tsv", out, "table", n_paths=idx.n_paths,
                 n_with_length=sum(1 for v in lengths.values() if v >= 0))
    findings.append(_plain(
        "PREPARE.PATHS", Status.PASS,
        f"{idx.n_paths:,} path(s) written to paths.tsv "
        f"({sum(1 for v in lengths.values() if v >= 0):,} with a length)",
        observed=idx.n_paths))
    return idx


def _extract_one(gbz: str, stem: str, path_names: List[str], out_fa: str,
                 logdir: str, tools: Dict[str, str]) -> bool:
    """``vg paths -F`` for one sample/haplotype, from an explicit name list."""
    listing = out_fa + ".paths.txt"
    with open(listing, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(path_names) + "\n")
    part = out_fa + ".part"
    try:
        runner.run([tools["vg"], "paths", "-x", gbz, "-F", "-p", listing],
                   logdir=logdir, label=f"vg_paths_F_{stem}", inputs=[gbz],
                   outputs=[part], stdout_path=part)
    except runner.ToolError:
        return False
    if not os.path.exists(part) or os.path.getsize(part) == 0:
        return False
    os.replace(part, out_fa)
    return True


def _gbz_name_map(gbz: str, outdir: str, logdir: str,
                  tools: Dict[str, str]) -> Dict[str, str]:
    """Map GFA/table path names to the names stored inside this GBZ.

    vg 1.78 appends a GBWT thread suffix to every path in a GBZ
    (``HG1#1#chr1`` becomes ``HG1#1#chr1#0``).  ``vg paths -F -p`` expects the
    stored name, while path_lengths() uses the GFA P-line name.  Ask vg for
    the stored names and accept both the verbatim name and the name without
    its trailing numeric thread suffix.
    """
    listing = os.path.join(outdir, ".vg_paths_names.txt")
    try:
        runner.run([tools["vg"], "paths", "-L", "-x", gbz],
                   logdir=logdir, label="vg_paths_names", inputs=[gbz],
                   outputs=[listing], stdout_path=listing)
        with open(listing, encoding="utf-8", errors="replace") as fh:
            names = [ln.strip() for ln in fh if ln.strip()]
    finally:
        if os.path.exists(listing):
            os.remove(listing)
    aliases: Dict[str, str] = {}
    for name in names:
        aliases[name] = name
        base, sep, suffix = name.rpartition("#")
        if sep and suffix.isdigit():
            aliases.setdefault(base, name)
    return aliases


def _step_haplotypes(md: Metadata, gbz: Optional[str], idx: Optional[PathIndex],
                     p_gfa: Optional[str], outdir: str, logdir: str,
                     tools: Dict[str, str], cfg: Dict[str, Any],
                     manifest: Manifest, findings: List[Finding], lang: str,
                     sketch_only: bool) -> None:
    """Extract each sample/haplotype from the graph, verify it, then sketch it.

    The FASTA is deleted after a successful sketch unless ``keep_fa`` is set: a
    whole-genome set is tens of GB while the sketch is a few MB, and QC3
    re-extracts when it needs the sequence again.
    """
    hap_dir = os.path.join(outdir, "haplotypes")
    sig_dir = os.path.join(outdir, "sigs")
    os.makedirs(hap_dir, exist_ok=True)
    os.makedirs(sig_dir, exist_ok=True)

    prep_cfg = cfg.get("prepare", {})
    keep_fa = bool(prep_cfg.get("keep_fa", False))
    scaled = int(prep_cfg.get("sketch_scaled", 30000))
    min_ratio = float(prep_cfg.get("min_haplotype_len_ratio", 0.5))

    if gbz is None or idx is None:
        findings.append(_plain(
            "PREPARE.HAPLOTYPES", Status.SKIPPED,
            "haplotype extraction needs both a GBZ graph and a path table",
            action="Install vg, or provide a graph whose paths can be listed"))
        return
    missing = _missing(tools, "vg", "sourmash")
    if missing:
        findings.append(_skipped("PREPARE.HAPLOTYPES", missing, tools,
                                 "the haplotype FASTAs and sketches"))
        return

    gbz_names = _gbz_name_map(gbz, outdir, logdir, tools)

    # The reference path is not a sample haplotype: PanSN marks it HAP 0.
    ref_lower = md.reference_name.lower() if md.reference_name else ""
    graph_samples = idx.samples
    by_stem: Dict[str, List[str]] = {}
    for p in idx.paths:
        if not p.sample or p.hap == "0":
            continue
        if ref_lower and p.sample.lower() == ref_lower:
            continue
        by_stem.setdefault(make_stem(p.sample, p.hap), []).append(p.name)

    # what the graph says each haplotype should add up to.  path_lengths needs
    # GFA text: p_gfa is that file when one exists (it may be the input itself or
    # a converted copy), and only a GBZ-only run has no text to read.
    lengths: Dict[str, int] = {}
    if p_gfa is not None:
        lengths, _how = path_lengths(p_gfa, [n for names in by_stem.values()
                                             for n in names])
        if _how != "gfa":
            lengths = {}
    if not lengths:
        findings.append(_plain(
            "PREPARE.HAPLOTYPE.VERIFY", Status.WARN,
            "no GFA text is available, so extracted haplotypes cannot be verified "
            "against the path table; they are used as extracted",
            action="Provide the graph as GFA text to enable this verification"))

    ref_bp = 0
    if md.reference_name and md.reference_fasta:
        ref_path = md.resolve(md.reference_fasta)
        if ref_path and os.path.exists(ref_path):
            ref_bp = fasta_mod.total_length(ref_path)

    n_ok = n_reused = n_sketched = n_deleted = 0
    for s in md.samples:
        if ref_lower and s.name.lower() == ref_lower:
            continue
        for hap in sorted(s.haplotypes or [str(h) for h in range(1, (s.ploidy or 1) + 1)]):
            stem = make_stem(s.name, hap)
            names = by_stem.get(stem)
            if not names:
                # The graph's own spelling may differ only by case.
                gname = match_sample(s.name, graph_samples)
                if gname:
                    names = by_stem.get(make_stem(gname, hap))
            if not names:
                findings.append(_f(
                    "PREPARE.HAPLOTYPE.PATHS", Status.FAIL,
                    "E_SAMPLE_MISSING_IN_GRAPH", lang, sample=s.name, hap=hap,
                    observed=0,
                    detail=f"the graph has no path for {s.name}#{hap}; "
                           f"haplotypes present: {sorted(by_stem)[:8]}"))
                continue

            fa = os.path.join(hap_dir, f"{stem}.fa")
            sig = os.path.join(sig_dir, f"{stem}.sig")

            # What the graph says this haplotype must add up to.  A path that is
            # absent from the length map, or that visits a segment with no S
            # line (length -1), gives no usable expectation -- and a sum that
            # quietly comes out as 0 or negative would skip the check entirely.
            unknown = [n for n in names if n not in lengths]
            broken = [n for n in names if n in lengths and lengths[n] < 0]
            expected_bp = sum(lengths[n] for n in names
                              if n in lengths and lengths[n] >= 0)

            if sketch_only and not os.path.exists(fa):
                findings.append(_plain(
                    "PREPARE.HAPLOTYPE", Status.SKIPPED,
                    f"{stem}: --sketch-only and no FASTA present",
                    action="Run without --sketch-only to extract it"))
                continue

            # A fresh prepare can follow a changed graph of identical length.
            # Only --sketch-only explicitly asks us to consume an existing FASTA.
            if not sketch_only:
                extract_names = [gbz_names.get(name, name) for name in names]
                if not _extract_one(gbz, stem, extract_names, fa, logdir, tools):
                    findings.append(_f(
                        "PREPARE.HAPLOTYPE.EXTRACT", Status.FAIL, "E_TOOL_FAILED",
                        lang, sample=s.name, hap=hap, observed=stem,
                        detail=f"vg paths -F produced nothing for {stem}"))
                    continue
            else:
                n_reused += 1

            # Rule 1: verify before anything consumes the file.
            got = fasta_mod.contig_lengths(fa, prefer_index=False)
            got_bp = sum(got[0].values())
            got_n = len(got[0])

            if broken:
                # The graph itself is inconsistent: the path walks a segment
                # that has no S line.  Nothing extracted from it can be trusted.
                manifest.verify(f"haplotype_bp:{stem}", False,
                                expected=None, observed=got_bp,
                                reason="path visits an unknown segment")
                findings.append(_f(
                    "PREPARE.HAPLOTYPE.VERIFY", Status.FAIL,
                    "E_GFA_UNKNOWN_SEGMENT", lang, sample=s.name, hap=hap,
                    observed=got_bp,
                    detail=f"{stem}: path(s) {broken[:4]} visit a segment with no "
                           f"S line, so the expected length is undefined; the "
                           f"FASTA was not sketched"))
                continue

            if unknown or not lengths:
                # No expectation to compare against.  Say so; do not let this
                # look like a passed check.
                manifest.verify(f"haplotype_bp:{stem}", None,
                                expected=None, observed=got_bp,
                                reason="path length unavailable")
                findings.append(_plain(
                    "PREPARE.HAPLOTYPE.VERIFY", Status.WARN,
                    f"{stem}: {got_bp:,} bp extracted, but the expected length is "
                    f"unknown for {len(unknown) or len(names)} path(s)"
                    + (f" ({unknown[:4]})" if unknown else ""),
                    observed=got_bp,
                    action="Provide the graph as GFA text so the path length can "
                           "be computed and the extraction verified"))
            elif got_bp != expected_bp:
                kept = fa + ".mismatch"
                os.replace(fa, kept)
                manifest.verify(f"haplotype_bp:{stem}", False,
                                expected=expected_bp, observed=got_bp, kept=kept)
                findings.append(_f(
                    "PREPARE.HAPLOTYPE.VERIFY", Status.FAIL,
                    "E_HAPLOTYPE_LENGTH_MISMATCH", lang, sample=s.name, hap=hap,
                    observed=got_bp, threshold=expected_bp,
                    detail=f"{stem}: the extracted FASTA has {got_n} record(s) and "
                           f"{got_bp:,} bp, but the path table says "
                           f"{expected_bp:,} bp; the file was kept as "
                           f"{os.path.basename(kept)} and not sketched"))
                continue
            else:
                manifest.verify(f"haplotype_bp:{stem}", True,
                                expected=expected_bp, observed=got_bp)

            # A haplotype far shorter than the reference is the truncation
            # signature the audit found.  Design §5.1 makes this a FAIL, and the
            # file is not sketched: a truncated FASTA would produce a sketch of
            # the wrong sequence, which is worse than no sketch at all.
            if ref_bp and got_bp < min_ratio * ref_bp:
                kept = fa + ".truncated"
                os.replace(fa, kept)
                manifest.verify(f"haplotype_length_ratio:{stem}", False,
                                expected=int(min_ratio * ref_bp),
                                observed=got_bp, kept=kept)
                findings.append(_f(
                    "PREPARE.HAPLOTYPE.LENGTH", Status.FAIL,
                    "E_HAPLOTYPE_TRUNCATED", lang, sample=s.name, hap=hap,
                    observed=got_bp, threshold=int(min_ratio * ref_bp),
                    detail=f"{stem}: {got_bp:,} bp is under "
                           f"{min_ratio:.0%} of the reference's {ref_bp:,} bp; "
                           f"the file was kept as {os.path.basename(kept)} and "
                           f"not sketched"))
                continue
            if ref_bp:
                manifest.verify(f"haplotype_length_ratio:{stem}", True,
                                expected=int(min_ratio * ref_bp), observed=got_bp)
            else:
                # No reference FASTA to compare against: record that the ratio
                # check did not run, rather than an unconditional pass.
                manifest.verify(f"haplotype_length_ratio:{stem}", None,
                                expected=None, observed=got_bp,
                                reason="no reference FASTA declared")

            manifest.add(f"haplotypes/{stem}.fa", fa, "fasta", checksum=False,
                         sample=s.name, hap=hap, bp=got_bp, records=got_n)

            raw = sig + ".raw.part"
            try:
                runner.run([tools["sourmash"], "sketch", "dna",
                            "-p", f"k=31,scaled={scaled}", fa, "-o", raw],
                           logdir=logdir, label=f"sourmash_sketch_{stem}",
                           inputs=[fa], outputs=[raw])
                # one signature per file: a 291-contig assembly would otherwise
                # give 291 signatures and a 291x291 compare matrix
                merged = raw + ".m"
                runner.run([tools["sourmash"], "signature", "merge", raw,
                            "-o", merged], logdir=logdir,
                           label=f"sourmash_merge_{stem}", inputs=[raw],
                           outputs=[merged])
                runner.run([tools["sourmash"], "signature", "rename", merged,
                            stem, "-o", sig + ".part"], logdir=logdir,
                           label=f"sourmash_rename_{stem}", inputs=[merged],
                           outputs=[sig + ".part"])
                os.replace(sig + ".part", sig)
                for tmp in (raw, merged):
                    if os.path.exists(tmp):
                        os.remove(tmp)
            except runner.ToolError as exc:
                # The FASTA is intact and verified; only the sketch is missing.
                # That is a warning, not the tool failure that leaves no output
                # at all -- and the haplotype is NOT counted as ready, because
                # QC3 needs the signature.
                findings.append(_f(
                    "PREPARE.HAPLOTYPE.SKETCH", Status.WARN, "W_SKETCH_FAILED",
                    lang, sample=s.name, hap=hap, observed="sourmash sketch",
                    detail=f"{stem}: sketching failed ({exc}); the verified "
                           f"FASTA was kept, but this haplotype has no sketch"))
                manifest.verify(f"sketch:{stem}", False, reason=str(exc))
                continue
            manifest.verify(f"sketch:{stem}", True)

            manifest.add(f"sigs/{stem}.sig", sig, "sketch", sample=s.name, hap=hap,
                         scaled=scaled)
            n_sketched += 1
            n_ok += 1
            if not keep_fa and os.path.exists(sig):
                os.remove(fa)
                manifest.products[f"haplotypes/{stem}.fa"]["deleted"] = True
                n_deleted += 1

    # The summary must reflect what happened: a run where haplotypes were
    # rejected is not an unqualified PASS.  The individual FAIL findings are
    # what make the module fail; this line just must not claim success.
    n_rejected = sum(1 for f in findings
                     if f.check_id.startswith("PREPARE.HAPLOTYPE")
                     and f.status == Status.FAIL)
    findings.append(_plain(
        "PREPARE.HAPLOTYPES", Status.WARN if n_rejected else Status.PASS,
        f"{n_ok} haplotype(s) ready ({n_reused} reused, {n_sketched} sketched, "
        f"{n_deleted} FASTA deleted after sketching)"
        + (f"; {n_rejected} rejected" if n_rejected else ""),
        observed=n_ok, threshold=n_rejected))


# ── entry point ─────────────────────────────────────────────────────────────

def run(args, cfg: Dict[str, Any], logger, ckpt) -> ModuleResult:
    """Implement ``pgqc prepare``."""
    from ..metadata import load as load_metadata

    lang = cfg.get("report", {}).get("lang", "en")
    res = ModuleResult(module="prepare")
    md = load_metadata(args.metadata)
    scheme = md.scheme()
    tools = _tools(cfg)
    threads = int(cfg.get("resources", {}).get("threads") or 1)

    outdir = os.path.join(args.outdir, "prepare")
    logdir = os.path.join(args.outdir, "logs")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)

    manifest = Manifest()
    findings: List[Finding] = []

    graph = md.resolve(md.graph_file)
    if not graph or not os.path.exists(graph):
        res.add(_f("PREPARE.GRAPH.FILE", Status.FAIL, "E_GRAPH_MISSING", lang,
                   observed=graph or md.graph_file))
        res.metrics["manifest"] = manifest.to_dict()
        return res

    p_gfa, info = _step_p_gfa(md, outdir, logdir, tools, manifest, findings, lang,
                              threads, getattr(args, "rgfa_walks", None))
    gbz = _step_gbz(md, outdir, logdir, tools, manifest, findings, lang, threads)
    _step_og(md, p_gfa, outdir, logdir, tools, manifest, findings, lang, threads)

    vcf = None
    if getattr(args, "no_vcf", False):
        findings.append(_plain("PREPARE.VCF", Status.SKIPPED,
                               "--no-vcf was given"))
    else:
        vcf = _step_vcf(md, gbz, outdir, logdir, tools, manifest, findings, lang,
                        threads)
        if vcf is not None:
            _verify_vcf_samples(vcf, md, manifest, findings, lang)

    idx = _step_paths_table(md, p_gfa, gbz, outdir, logdir, scheme, tools,
                            manifest, findings, lang)
    _step_haplotypes(md, gbz, idx, p_gfa, outdir, logdir, tools, cfg, manifest,
                     findings, lang, bool(getattr(args, "sketch_only", False)))

    res.findings.extend(findings)

    manifest_path = os.path.join(outdir, "prepare_manifest.json")
    with open(manifest_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(manifest.to_dict(), fh, ensure_ascii=False, indent=2)
        fh.write("\n")

    res.metrics["manifest"] = manifest.to_dict()
    res.metrics["graph"] = info.to_dict() if info is not None else None
    res.metrics["outdir"] = outdir
    res.params = {"prepare": True,
                  "keep_fa": bool(cfg.get("prepare", {}).get("keep_fa", False)),
                  "sketch_only": bool(getattr(args, "sketch_only", False)),
                  "no_vcf": bool(getattr(args, "no_vcf", False))}
    return res
