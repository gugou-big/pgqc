"""pgqc command-line interface.

One subcommand per quality-control point, plus ``run`` for the whole pipeline.
Place shared options after the command, for example ``pgqc qc2 --threads 8``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Any, Dict, List, Optional

from . import __version__
from . import config as config_mod
from .checkpoint import Checkpoint
from .logging import RunLogger
from .status import (EXIT_ERROR, EXIT_OK, EXIT_SKIP, Finding, ModuleResult,
                     Status, exit_code)

#: Pipeline order.  ``run`` executes these in sequence and invalidates
#: everything downstream of a module whose parameters changed.  The list lives
#: in :mod:`pgqc.report.summary` so the report and the CLI agree on which
#: modules are expected; ``validate`` is a pre-flight that ``run`` does not
#: execute, and ``report`` always runs last.
from .report.summary import PIPELINE as _QC_MODULES

PIPELINE = list(_QC_MODULES) + ["report"]

#: Commands that need the metadata file.  ``report`` is deliberately absent: it
#: reads what the modules already wrote, so a report can be produced from an
#: output directory alone.
NEEDS_METADATA = {"validate", "prepare", "stats", "qc1", "qc2", "qc3", "qc4",
                  "qc5", "run"}

_EPILOG = """\
exit codes:
  0  one or more PASS, remaining checks PASS or NA
  1  at least one WARN, no FAIL
  2  at least one FAIL, including a recorded module or tool failure
  3  command could not start (invalid metadata, settings or inputs)
  4  incomplete or no applicable checks, no FAIL or WARN

environment overrides:
  PGQC_<SECTION>_<KEY>   e.g. PGQC_QC2_MIN_RANK=cross_class
"""


def _common(parser: argparse.ArgumentParser) -> None:
    g = parser.add_argument_group("common options")
    g.add_argument("--metadata", metavar="YAML", help="metadata file (see pgqc init)")
    g.add_argument("--outdir", metavar="DIR", default="pgqc_out",
                   help="output directory (default: %(default)s)")
    g.add_argument("--tmpdir", metavar="DIR", default="",
                   help="scratch directory for large intermediates")
    g.add_argument("--threads", type=int, default=None, metavar="N",
                   help="total thread budget; distributed internally so jobs never oversubscribe")
    g.add_argument("--config", metavar="YAML", help="threshold/parameter file")
    g.add_argument("--log-level", default="INFO",
                   choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    g.add_argument("--lang", default=None, choices=["zh", "en"], help="report language")
    g.add_argument("--resume", dest="resume", action="store_true", default=True,
                   help="skip modules already done with matching parameters (default)")
    g.add_argument("--force", dest="resume", action="store_false",
                   help="recompute everything, ignoring the checkpoint")
    g.add_argument("--dry-run", action="store_true",
                   help="resolve inputs and print the plan without running anything")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pgqc",
        description="Quality control for pangenome graphs and their companion assemblies.",
        epilog=_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"pgqc {__version__}")
    sub = p.add_subparsers(dest="command", metavar="COMMAND")

    # ── init ─────────────────────────────────────────────────────────────
    s = sub.add_parser("init", help="write an example metadata file and config")
    s.add_argument("--metadata-out", default="pgqc-metadata.yaml")
    s.add_argument("--config-out", default="pgqc-config.yaml")
    s.add_argument("--force", action="store_true", help="overwrite existing files")

    # ── validate ─────────────────────────────────────────────────────────
    s = sub.add_parser("validate", help="pre-flight checks on metadata, graph and databases")
    _common(s)
    s.add_argument("--skip-resources", action="store_true",
                   help="do not estimate memory/disk/time")
    s.add_argument("--emit-gwh-tsv", action="store_true",
                   help="print the 38-column GWH submission table and exit "
                        "(one row per haplotype)")
    s.add_argument("--gwh-out", metavar="TSV",
                   help="write the --emit-gwh-tsv table here instead of stdout")

    # ── prepare ──────────────────────────────────────────────────────────
    s = sub.add_parser("prepare", help="unify formats, extract graph haplotypes, build sketches")
    _common(s)
    s.add_argument("--keep-fa", action="store_true",
                   help="keep the extracted haplotype FASTAs (default: delete after sketching)")
    s.add_argument("--sketch-only", action="store_true",
                   help="only build sketches for FASTAs that already exist")
    s.add_argument("--no-vcf", action="store_true",
                   help="do not build the deconstruct VCF")
    s.add_argument("--rgfa-walks", metavar="GFA",
                   help="GFA with W lines produced externally from an rGFA "
                        "(minigraph -cxasm --vc + gfa-to-tabix from-gaf)")

    # ── stats ────────────────────────────────────────────────────────────
    s = sub.add_parser("stats", help="graph statistics and topological hard checks")
    _common(s)

    # ── qc1..qc5 ─────────────────────────────────────────────────────────
    s = sub.add_parser("qc1", help="species identity (containment + sylph)")
    _common(s)
    _qc1_sylph(s)
    s.add_argument("--skip-taxid", action="append", default=None, metavar="TAXID",
                   help="reserved compatibility option, recorded as NA without filtering")
    s.add_argument("--top-k", type=int, default=None, help="top hits per database")
    s.add_argument("--rank-level", default=None, choices=["genus", "species", "family"],
                   help="genus verdict with species for reference. Family is unavailable")

    s = sub.add_parser("qc2", help="foreign contamination (FCS-GX)")
    _common(s)
    _qc2_mode(s)
    s.add_argument("--probe-length", type=int, default=None, metavar="BP",
                   help="total flanking context in bp (default 5000, 2500 per side)")
    s.add_argument("--probe-mode", default=None, choices=["allele", "haplotype"])
    s.add_argument("--min-rank", default=None,
                   choices=["cross_domain", "cross_kingdom", "cross_phylum", "cross_class",
                            "cross_order", "within_order", "within_family"],
                   help="minimum taxonomic distance to report (default: cross_phylum)")
    s.add_argument("--thresholds", metavar="TSV", help="per-rank thresholds (tab-separated)")
    s.add_argument("--min-variant-overlap-bp", type=int, metavar="BP",
                   help="minimum overlap with the carried allele (default 1000)")
    s.add_argument("--report-min-coverage", type=float, metavar="FRACTION",
                   help="minimum taxon coverage of a GX report segment (default 0.5)")

    s = sub.add_parser("qc3", help="graph vs assembly consistency")
    _common(s)
    s.add_argument("--score-engine", default=None, choices=["hybrid", "kmc", "sourmash"])

    s = sub.add_parser("qc4", help="genome size")
    _common(s)

    s = sub.add_parser("qc5", help="abnormally short sequences")
    _common(s)
    s.add_argument("--short-threshold", type=int, default=None, metavar="BP",
                   help="path length below which a sequence is reported (default 200)")

    # ── report ───────────────────────────────────────────────────────────
    s = sub.add_parser("report", help="aggregate HTML report + summary.json")
    _common(s)
    s.add_argument("--max-table-rows", type=int, default=None, metavar="N",
                   help="rows per page in the HTML tables (default: "
                        "report.max_table_rows, 500)")

    # ── run ──────────────────────────────────────────────────────────────
    s = sub.add_parser("run", help="run the whole pipeline in order")
    _common(s)
    _qc2_mode(s)
    _qc1_sylph(s)
    s.add_argument("--until", default="report", choices=PIPELINE,
                   help="stop after this module (default: %(default)s); the "
                        "report is always written, and modules past this "
                        "point are listed as not run")
    s.add_argument("--skip", action="append", default=[], metavar="MODULE",
                   help="module to skip (repeatable)")
    s.add_argument("--stop-on-fail", action="store_true",
                   help="stop at the first QC module that FAILs instead of "
                        "running the rest.  Off by default: each QC point is "
                        "an independent verdict, so one FAIL does not make the "
                        "others meaningless, and hiding them costs a rerun "
                        "that can be hours long")

    # ── db ───────────────────────────────────────────────────────────────
    s = sub.add_parser("db", help="database management")
    s.add_argument("action", choices=["list", "info", "check", "download"])
    s.add_argument("name", nargs="?", help="database name (omit for list/check-all)")
    s.add_argument("--config", metavar="YAML")
    s.add_argument("--outdir", metavar="DIR", default=None)

    # ── util ─────────────────────────────────────────────────────────────
    s = sub.add_parser("util", help="helpers")
    s.add_argument("action", choices=["annotate-bed", "compare-samples", "clip", "formats"])
    s.add_argument("rest", nargs=argparse.REMAINDER)

    return p


def _qc2_mode(parser):
    parser.add_argument("--mode", "--qc2-mode", choices=["probe", "linear", "merge"],
                        help="QC2 screening. Choose probe (default) or one linear GX run per "
                             "haplotype. The legacy merge alias also runs separately.")
    parser.add_argument("--adapter-short-review", action=argparse.BooleanOptionalAction,
                        default=None, help="collect exact 28–49 bp UniVec matches separately "
                        "when the first tier starts at 50 bp (default on)")
    parser.add_argument("--adapter-short-min", type=int, metavar="BP",
                        help="minimum length for exact review candidates (20–49, default 28). "
                             "Shorter matches are more common in unspiked backgrounds.")
    parser.add_argument("--probe-review", action=argparse.BooleanOptionalAction,
                        default=None, help="save additional single-support probe candidates "
                        "for manual review without changing the QC verdict")
    parser.add_argument("--adapter-junction-review", action=argparse.BooleanOptionalAction,
                        default=None, help="also check exact short matches across single 0M GFA links "
                        "(extra graph pass and temporary disk space, default off)")


def _qc1_sylph(parser):
    parser.add_argument("--sylph-min-count-correct", type=int, metavar="N",
                        help="minimum count for Sylph coverage correction in eukaryote "
                             "profiles (1 for sparse data, 3 for the stricter setting)")


def _resolve_config(args: argparse.Namespace,
                    argv: Optional[List[str]] = None) -> Dict[str, Any]:
    cfg = config_mod.load(getattr(args, "config", None))
    if getattr(args, "threads", None) is not None:
        cfg["resources"]["threads"] = args.threads
    elif not cfg["resources"].get("threads"):
        cfg["resources"]["threads"] = config_mod.auto_threads()
    if getattr(args, "tmpdir", ""):
        cfg["resources"]["tmpdir"] = args.tmpdir
    if getattr(args, "lang", None):
        cfg["report"]["lang"] = args.lang
    # command-line overrides of config values
    for arg, dotted in (("rank_level", "qc1.rank_level"), ("top_k", "qc1.top_k"),
                        ("sylph_min_count_correct", "qc1.sylph_min_count_correct"),
                        ("adapter_short_review", "qc2.adapter_short_review"),
                        ("adapter_short_min", "qc2.adapter_short_min"),
                        ("adapter_junction_review", "qc2.adapter_junction_review"),
                        ("probe_review", "qc2.probe_review"),
                        ("mode", "qc2.mode"), ("probe_length", "qc2.probe_length"),
                        ("probe_mode", "qc2.probe_mode"), ("min_rank", "qc2.min_rank"),
                        ("thresholds", "qc2.thresholds"),
                        ("min_variant_overlap_bp", "qc2.min_variant_overlap_bp"),
                        ("report_min_coverage", "qc2.report_min_coverage"),
                        ("score_engine", "qc3.score_engine"),
                        ("short_threshold", "qc5.short_threshold_bp")):
        v = getattr(args, arg, None)
        if v is not None:
            section, key = dotted.split(".")
            cfg[section][key] = v
    if getattr(args, "skip_taxid", None):
        cfg["qc1"]["skip_taxids"] = [str(x) for x in args.skip_taxid]
    if getattr(args, "keep_fa", False):
        cfg["prepare"]["keep_fa"] = True
    if getattr(args, "max_table_rows", None) is not None:
        cfg["report"]["max_table_rows"] = int(args.max_table_rows)
    if args.command in ("qc1", "run"):
        minimum = cfg["qc1"]["sylph_min_count_correct"]
        if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 1:
            raise ValueError("qc1.sylph_min_count_correct must be a positive integer")
    if _uses_qc2(args):
        q2 = cfg["qc2"]
        if not isinstance(q2["adapter_short_review"], bool):
            raise ValueError("qc2.adapter_short_review must be true or false")
        floor = q2["adapter_short_min"]
        if isinstance(floor, bool) or not isinstance(floor, int) or not 20 <= floor < 50:
            raise ValueError("qc2.adapter_short_min must be an integer between 20 and 49 bp")
        if not isinstance(q2["probe_review"], bool):
            raise ValueError("qc2.probe_review must be true or false")
        if not isinstance(q2["adapter_junction_review"], bool):
            raise ValueError("qc2.adapter_junction_review must be true or false")
        if q2["adapter_match_mode"] == "tiered":
            from .scripts.vector_tiered import parse_tiers
            parse_tiers(q2["adapter_tiers"])
        can_review = (q2["adapter_match_mode"] == "tiered" and q2["adapter_short_review"]
                      and parse_tiers(q2["adapter_tiers"])[0][0] == 50)
        if q2["adapter_junction_review"] and not can_review:
            raise ValueError("adapter junction review requires short review and a 50 bp first tier")
        if getattr(args, "adapter_short_min", None) is not None and not can_review:
            raise ValueError("--adapter-short-min requires short review and a 50 bp first tier")
        if not 0 <= float(q2["report_min_coverage"]) <= 1:
            raise ValueError("qc2.report_min_coverage must be between 0 and 1")
        if int(q2["min_variant_overlap_bp"]) < 0 or int(q2["probe_length"]) < 2:
            raise ValueError("QC2 needs non-negative overlap and a probe length of at least 2")
    return cfg


def _uses_qc2(args: argparse.Namespace) -> bool:
    return args.command == "qc2" or (
        args.command == "run" and "qc2" not in (args.skip or [])
        and PIPELINE.index(args.until) >= PIPELINE.index("qc2"))


def _load_metadata(args: argparse.Namespace):
    from .metadata import MetadataError, load
    if not getattr(args, "metadata", None):
        raise MetadataError("--metadata is required for this command")
    return load(args.metadata)


def _plan(args: argparse.Namespace, cfg: Dict[str, Any], module: str) -> Dict[str, Any]:
    """What the command resolved, before doing any work."""
    plan: Dict[str, Any] = {
        "module": module,
        "pgqc_version": __version__,
        "outdir": os.path.abspath(args.outdir),
        "threads": cfg["resources"]["threads"],
        "resume": getattr(args, "resume", True),
        "params": {},
    }
    if module in NEEDS_METADATA:
        md = _load_metadata(args)
        plan["metadata"] = os.path.abspath(md.path)
        plan["species"] = {"name": md.species_name, "taxid": md.taxid}
        plan["graph_file"] = md.resolve(md.graph_file)
        plan["graph_format_declared"] = md.graph_format
        plan["n_samples"] = len(md.samples)
        plan["has_reference"] = md.has_reference
        plan["naming"] = md.scheme().describe()
        plan["params"] = _module_params(module, cfg, md, args)
    return plan


def _module_params(module: str, cfg: Dict[str, Any], md, args=None) -> Dict[str, Any]:
    """Parameters whose change must invalidate a finished module."""
    params = _module_settings(module, cfg, md)
    if module not in NEEDS_METADATA or module == "run":
        return params
    files = [md.path, md.resolve(md.graph_file)]
    if module == "prepare":
        params["no_vcf"] = bool(getattr(args, "no_vcf", False))
        params["sketch_only"] = bool(getattr(args, "sketch_only", False))
        files.append(getattr(args, "rgfa_walks", None))
    if module == "validate":
        params["skip_resources"] = bool(getattr(args, "skip_resources", False))
        params["databases"] = cfg.get("databases", {})
        params["qc1"] = cfg.get("qc1", {})
        params["qc2"] = cfg.get("qc2", {})
    if md.reference_fasta:
        files.append(md.resolve(md.reference_fasta))
    if md.samples_file:
        files.append(md.resolve(md.samples_file))
    if module in ("qc1", "qc2", "qc3", "qc4", "qc5", "stats"):
        params["prepare"] = cfg["prepare"]
    if module in ("qc1", "validate"):
        external = cfg["qc1"].get("reference_fasta")
        files.extend(external if isinstance(external, list) else [external])
        files.extend(cfg["qc1"].get("taxonomy_" + name) for name in ("gtdb", "euk", "viral"))
    if module in ("qc2", "validate"):
        files.append(cfg["qc2"].get("thresholds"))
        gx = cfg.get("databases", {}).get("fcs_gx") or ""
        if gx.endswith(".gxi"):
            files.append(gx[:-4] + ".gxs")
    if module in ("qc1", "qc2") and getattr(args, "outdir", None):
        from .modules._script import prepare_products
        files.append(os.path.join(args.outdir, "prepare", "prepare_manifest.json"))
        files.extend(record.get("path") for record in prepare_products(args.outdir).values()
                     if not (record.get("deleted") or record.get("missing")))
    if module in ("validate", "qc3"):
        for assembly in md.assembly_paths().values():
            files.extend(assembly.values())
    if module in ("validate", "qc1", "qc2", "qc4"):
        files.extend(cfg.get("databases", {}).values())
    # A changed reference, threshold TSV or metadata file can retain its name.
    # Avoid hashing multi-GB assemblies just to check a checkpoint.
    stamps = {}
    for path in files:
        if not path or not isinstance(path, str):
            continue
        path = os.path.abspath(path)
        try:
            st = os.stat(path)
        except OSError:
            stamps[path] = None
        else:
            stamps[path] = [st.st_size, st.st_mtime_ns]
    params["input_stamps"] = stamps
    params["tools"] = cfg.get("tools", {})
    params["pgqc_version"] = __version__
    return params


def _products(module: str, result: ModuleResult, outdir: str) -> List[str]:
    """Record persistent products of a successful step for checkpoint reuse."""
    metrics = result.metrics
    files = []
    if module == "prepare" and "manifest" in metrics:
        files.append(os.path.join(outdir, module, "prepare_manifest.json"))
        for product in metrics["manifest"].get("products", {}).values():
            if not (product.get("deleted") or product.get("missing")):
                files.append(product.get("path"))
    if module == "qc1":
        if metrics.get("containment"):
            files.append(os.path.join(outdir, module, "qc1_containment.tsv"))
        if metrics.get("species"):
            files.append(os.path.join(outdir, module, "qc1_species.tsv"))
    if module == "qc2":
        files.extend(metrics.get("linear_outputs", []))
        files.append(metrics.get("adapter_short_candidates"))
        files.append(metrics.get("adapter_junction_candidates"))
        files.extend(metrics.get("report_outputs", {}).values())
        for key in ("metadata", "fasta"):
            files.append(metrics.get("probes", {}).get(key))
        if metrics.get("report_outputs"):
            files.extend(os.path.join(outdir, module, f) for f in ("gx_hits.tsv", "gx_out_report.tsv"))
        if any(f.check_id == "QC2.ADAPTER" and f.status in (Status.PASS, Status.WARN)
               for f in result.findings):
            files.append(os.path.join(outdir, module, "adapter_hits.tsv"))
    return [os.path.abspath(p) for p in files if isinstance(p, str) and p]


def _module_settings(module: str, cfg: Dict[str, Any], md) -> Dict[str, Any]:
    if module == "prepare":
        return {"prepare": cfg["prepare"], "graph_file": md.resolve(md.graph_file),
                "naming": md.scheme().describe(), "n_samples": len(md.samples)}
    if module == "stats":
        return {"topology": cfg["stats"]["topology"]}
    if module == "qc1":
        return {"qc1": {k: v for k, v in cfg["qc1"].items() if k != "provenance"}}
    if module == "qc2":
        return {"qc2": {k: v for k, v in cfg["qc2"].items() if k != "provenance"},
                "has_reference": md.has_reference}
    if module == "qc3":
        return {"qc3": {k: v for k, v in cfg["qc3"].items() if k != "provenance"},
                "assemblies": sorted(md.assembly_paths())}
    if module == "qc4":
        return {"qc4": cfg["qc4"], "ploidies": {s.name: s.ploidy for s in md.samples}}
    if module == "qc5":
        return {"qc5": {k: v for k, v in cfg["qc5"].items() if k != "provenance"}}
    return {}


def _print_json(obj: Any) -> None:
    json.dump(obj, sys.stdout, ensure_ascii=False, indent=2)
    sys.stdout.write("\n")


def _cmd_init(args: argparse.Namespace) -> int:
    from .metadata import write_example
    for path, writer in ((args.metadata_out, write_example),
                         (args.config_out, lambda p: _write_default_config(p))):
        if os.path.exists(path) and not args.force:
            print(f"exists, not overwritten (use --force): {path}", file=sys.stderr)
            continue
        writer(path)
        print(f"wrote {path}")
    return EXIT_OK


def _write_default_config(path: str) -> None:
    import yaml
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        yaml.safe_dump(config_mod.DEFAULTS, fh, sort_keys=False, allow_unicode=True)


def _cmd_db(args: argparse.Namespace) -> int:
    from . import db as db_mod
    cfg = config_mod.load(args.config)
    if args.action == "list":
        _print_json(db_mod.list_databases(cfg))
        return EXIT_OK
    if args.action == "info":
        if not args.name:
            print("db info needs a database name", file=sys.stderr)
            return EXIT_ERROR
        _print_json(db_mod.describe(args.name, cfg))
        return EXIT_OK
    if args.action == "check":
        names = [args.name] if args.name else list(db_mod.CATALOG)
        res = db_mod.check(names, cfg)
        _print_json(res)
        return EXIT_OK if res["all_ok"] else EXIT_ERROR
    if args.action == "download":
        if not args.name:
            print("db download needs a database name", file=sys.stderr)
            return EXIT_ERROR
        _print_json(db_mod.download_hint(args.name, cfg))
        return EXIT_OK
    return EXIT_ERROR


def _cmd_emit_gwh(args: argparse.Namespace) -> int:
    """``pgqc validate --emit-gwh-tsv``: the 38-column GWH submission table.

    One row per haplotype assembly, header included, tab separated.  It is not
    a QC verdict -- run ``pgqc validate`` for that; this only formats what the
    metadata already declares.
    """
    from .submission import gwh_tsv

    try:
        md = _load_metadata(args)
    except Exception as exc:
        print(f"validate --emit-gwh-tsv: {exc}", file=sys.stderr)
        return EXIT_ERROR
    text = gwh_tsv(md, getattr(md, "submission", None))
    if getattr(args, "gwh_out", None):
        with open(args.gwh_out, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        print(f"wrote {args.gwh_out}", file=sys.stderr)
    else:
        sys.stdout.write(text)
    return EXIT_OK


def _cmd_util(args: argparse.Namespace) -> int:
    from . import graphfmt
    if args.action == "formats":
        if not args.rest:
            print("util formats needs a graph file", file=sys.stderr)
            return EXIT_ERROR
        _print_json(graphfmt.detect(args.rest[0]).to_dict())
        return EXIT_OK
    print(f"util {args.action}: not implemented", file=sys.stderr)
    return EXIT_SKIP


def _run_module(module: str, args: argparse.Namespace, cfg: Dict[str, Any],
                logger: RunLogger, ckpt: Checkpoint) -> ModuleResult:
    """Dispatch to a module implementation.

    A module with no implementation yields a single SKIPPED finding, so the exit
    code and the report say "this did not run" instead of an empty result that
    reads like a clean pass.
    """
    try:
        from .modules import registry
    except ImportError:
        registry = {}
    impl = registry.get(module)
    if impl is None:
        logger.warning("%s: no module registered for this command", module)
        return ModuleResult(module=module).add(Finding(
            check_id=f"{module.upper()}.NOT_IMPLEMENTED",
            status=Status.SKIPPED,
            reason_code="",
            message=f"{module}: no implementation wired yet",
        ))
    return impl(args, cfg, logger, ckpt)


def _run_and_record(module: str, args: argparse.Namespace,
                    cfg: Dict[str, Any], logger: RunLogger, ckpt: Checkpoint,
                    params: Dict[str, Any]) -> ModuleResult:
    """Run one module, write its ``summary.json`` and record it in the state file.

    Every command path goes through here, so a module's result file and its
    checkpoint entry cannot disagree: the entry is written only after the result
    file exists, and names that file as the output to verify on reuse.

    A module that raises still gets a result file, holding one FAIL finding.  A
    crash with no ``summary.json`` would be indistinguishable from "never ran"
    in the report, and the user would lose the reason.

    ``report`` is not checkpointed: it is cheap and must always reflect the
    module results currently on disk, which are not part of its parameters.
    """
    if module == "report":
        return _run_module(module, args, cfg, logger, ckpt)

    outdir = os.path.abspath(args.outdir)
    if module == "prepare":
        # A new prepare replaces the data consumed by every downstream check.
        # Never reuse a prior check just because its own flags did not change.
        for other in _QC_MODULES:
            if other != "prepare" and other in ckpt.modules:
                ckpt.invalidate(other)
    ckpt.start(module, params)
    crashed = ""
    try:
        res = _run_module(module, args, cfg, logger, ckpt)
    except Exception as exc:                           # noqa: BLE001
        crashed = f"{type(exc).__name__}: {exc}"
        logger.error("%s: %s: %s", module, type(exc).__name__, exc)
        res = ModuleResult(module=module).add(Finding(
            check_id=f"{module.upper()}.CRASH", status=Status.FAIL,
            message=f"{module} raised {type(exc).__name__}: {exc}",
            action="see the log for the traceback; re-run with --force"))

    outputs: List[str] = []
    if res.findings or res.metrics:
        os.makedirs(os.path.join(outdir, module), exist_ok=True)
        res.write_json(os.path.join(outdir, module, "summary.json"))
        outputs.append(os.path.join(module, "summary.json"))
        outputs.extend(_products(module, res, outdir))
    if crashed:
        # The result file exists so the report can explain the failure, but the
        # module is NOT done: --resume must rerun it, not skip a crash.
        ckpt.fail(module, crashed)
    elif any(f.reason_code in {"E_TOOL_FAILED", "W_SKETCH_FAILED", "W_SYLPH_FAILED"}
             or f.status is Status.SKIPPED for f in res.findings):
        ckpt.fail(module, "tool failure or incomplete step")
    elif not outputs:
        # nothing was written, so nothing can be verified on reuse
        ckpt.fail(module, "the module produced no result")
    else:
        ckpt.finish(module, outputs=outputs)
    return res


def _cached_exit(outdir: str, module: str) -> Optional[int]:
    """A resumed warning or QC failure retains the exit code of its evidence."""
    from .report.summary import UnreadableResult, read_result
    try:
        result = read_result(os.path.join(outdir, module, "summary.json"))
        if result.module != module or not result.findings:
            return None
        return exit_code(f.status for f in result.findings)
    except UnreadableResult:
        return None


def _stale_preflight(outdir: str, md, cfg: Dict[str, Any]) -> bool:
    """Identify validation results for an earlier graph or reference."""
    from .report.summary import read_record
    record = read_record(os.path.join(outdir, "logs", "validate.run.json")) or {}
    params = record.get("params")
    old = params.get("input_stamps") if isinstance(params, dict) else None
    if not isinstance(old, dict) or not old:
        return False  # Older reports may lack a record. Retain their evidence.
    new = _module_params("validate", cfg, md)["input_stamps"]
    # Limit this comparison to the actual input data. A new report setting
    # or CLI option must not make a real preflight warning disappear.
    inputs = [md.path, md.resolve(md.graph_file)]
    if md.reference_fasta:
        inputs.append(md.resolve(md.reference_fasta))
    if md.samples_file:
        inputs.append(md.resolve(md.samples_file))
    for row in md.assembly_paths().values():
        inputs.extend(row.values())
    for path in inputs:
        path = os.path.abspath(path)
        if path not in old or old[path] != new.get(path):
            return True
    return False


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not args.command:
        parser.print_help()
        return EXIT_SKIP

    if args.command == "init":
        return _cmd_init(args)
    if args.command == "db":
        return _cmd_db(args)
    if args.command == "util":
        return _cmd_util(args)
    if args.command == "validate" and getattr(args, "emit_gwh_tsv", False):
        return _cmd_emit_gwh(args)

    try:
        cfg = _resolve_config(args)
        if _uses_qc2(args) and cfg["qc2"].get("mode") == "probe" and cfg["qc2"].get("thresholds"):
            from .scripts.qc2_pan_fcs_report import read_thresholds
            read_thresholds(cfg["qc2"]["thresholds"])
    except (OSError, ValueError, TypeError, ImportError) as exc:
        print(f"pgqc {args.command}: configuration error: {exc}", file=sys.stderr)
        return EXIT_ERROR

    outdir = os.path.abspath(args.outdir)
    args.outdir = outdir  # a manifest must also work from a different cwd
    os.makedirs(outdir, exist_ok=True)
    # Record the pgqc invocation, not the interpreter's argv: when main() is
    # called in-process (tests, a Python API) sys.argv belongs to something else
    # and the run record would name the wrong command.  ``argv`` is the argument
    # list *without* the subcommand, which ``parse_args`` already consumed.
    invocation = list(argv) if argv is not None else list(sys.argv[1:])
    if invocation and invocation[0] == args.command:
        invocation = invocation[1:]
    logger = RunLogger(outdir, args.command, args.log_level,
                       argv=["pgqc", args.command] + invocation)

    try:
        plan = _plan(args, cfg, args.command)
    except Exception as exc:                       # metadata / config problems
        logger.error("%s: %s", args.command, exc)
        logger.close(EXIT_ERROR)
        return EXIT_ERROR

    logger.record_params(plan.get("params", {}))
    commands = {
        "vg": ["vg", "version"], "odgi": ["odgi", "version"],
        "bcftools": ["bcftools", "--version"], "samtools": ["samtools", "--version"],
        "sourmash": ["sourmash", "--version"], "sylph": ["sylph", "--version"],
        "kmc": ["kmc"], "gx": ["gx", "--help"],
    }
    logger.record_tools({role: [cfg["tools"].get(role) or cmd[0], *cmd[1:]]
                         for role, cmd in commands.items()})

    if getattr(args, "dry_run", False):
        logger.info("dry run: plan only")
        _print_json(plan)
        logger.close(EXIT_OK)
        return EXIT_OK

    if args.command == "run":
        skipped = set(args.skip or [])
        modules = [m for m in PIPELINE
                   if PIPELINE.index(m) <= PIPELINE.index(args.until)
                   and m not in skipped]
        # ``report`` always runs, even with --until: a run that stops early
        # still needs a summary of what it did, and the not-run modules are
        # what makes the run visibly incomplete rather than silently partial.
        if "report" not in skipped and "report" not in modules:
            modules.append("report")
        logger.info("pipeline: %s", " -> ".join(modules))
        ckpt = Checkpoint(outdir)
        try:
            md = _load_metadata(args)
        except Exception as exc:                       # metadata / config problems
            logger.error("run: %s", exc)
            logger.close(EXIT_ERROR)
            return EXIT_ERROR
        stopped_at = ""
        args._stale_preflight = _stale_preflight(outdir, md, cfg)
        if args._stale_preflight:
            logger.warning("validate: inputs have changed. Run pgqc validate again for a current preflight.")
        args._included = []
        for module in modules:
            params = _module_params(module, cfg, md, args) if module in NEEDS_METADATA \
                else {}
            if not stopped_at and module != "report":
                args._included.append(module)
            if not stopped_at and args.resume and ckpt.is_done(module, params):
                cached = _cached_exit(outdir, module)
                if cached is not None:
                    logger.info("%s: reusing previous result (exit %d)", module, cached)
                    if args.stop_on_fail and cached == exit_code([Status.FAIL]):
                        stopped_at = module
                    continue
            if stopped_at:
                # --stop-on-fail was given and an earlier module failed.
                # Running the next QC module would spend hours on results that
                # cannot change the verdict, but the report must still be
                # written: without it the user gets no summary of what did
                # run.  So the pipeline stops at the failure and jumps to the
                # report.
                if module == "report":
                    logger.info("%s: writing the report for the partial run",
                                module)
                    _run_and_record(module, args, cfg, logger, ckpt, params)
                continue
            logger.info("%s: starting", module)
            res = _run_and_record(module, args, cfg, logger, ckpt, params)
            if res.status is Status.FAIL and module != "report":
                # By default a FAIL does NOT stop the pipeline.  Each QC point
                # is an independent verdict: a seconds-long stats FAIL says
                # nothing about whether QC3's length gate or QC4's genome size
                # would pass, and hiding them costs the user a rerun that can
                # be hours long.  A module that genuinely cannot run reports
                # SKIPPED with the reason, which is not a FAIL and never stops
                # anything.
                if args.stop_on_fail:
                    stopped_at = module
                    logger.warning("%s: FAIL; --stop-on-fail given, remaining "
                                   "QC modules are not run (the report is "
                                   "still written)", module)
                else:
                    logger.warning("%s: FAIL; continuing with the remaining "
                                   "modules (use --stop-on-fail to stop here)",
                                   module)
        # The printed payload is built from what is on disk, not from the
        # results of this invocation: a module skipped by --resume did not run
        # now but its result is still part of the run, and a module that was
        # never reached must show up as not run rather than vanish.  Every
        # pipeline module is listed, including those past --until.
        from .report import summary as summary_mod
        entries, records = summary_mod.collect(
            outdir, modules=[m for m in PIPELINE if m != "report"],
            optional=["validate"], included=args._included,
            excluded_modules=["validate"] if args._stale_preflight else [])
        payload = summary_mod.build_summary(entries, records,
                                            {"outdir": outdir})
        _print_json(payload)
        logger.close(payload["exit_code"])
        return payload["exit_code"]

    ckpt = Checkpoint(outdir)
    params = plan.get("params") or {}
    if args.resume and ckpt.is_done(args.command, params):
        cached = _cached_exit(outdir, args.command)
        if cached is not None:
            logger.info("%s: reusing previous result (exit %d)", args.command, cached)
            logger.close(cached)
            return cached
    if args.resume:
        logger.debug("%s: not reused: %s", args.command,
                     ckpt.why_not_reused(args.command, params))

    res = _run_and_record(args.command, args, cfg, logger, ckpt, params)
    if args.command == "report":
        os.makedirs(os.path.join(outdir, "report"), exist_ok=True)
        res.write_json(os.path.join(outdir, "report", "summary.json"))
    code = exit_code(f.status for f in res.findings)
    logger.info("%s: %s (exit %d)", args.command, res.status.value, code)
    logger.close(code)
    return code


if __name__ == "__main__":                           # pragma: no cover
    sys.exit(main())
