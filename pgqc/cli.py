"""pgqc command-line interface.

One subcommand per quality-control point, plus ``run`` for the whole pipeline.
Shared options are attached to every subcommand rather than only to the parser
root, so ``pgqc qc2 --threads 8`` works as well as ``pgqc --threads 8 qc2``.

Stage 1 delivered the skeleton; stages 2-4 wired the modules in, so every
command parses, resolves its inputs and runs its checks.  ``report`` is still
a stub until stage 5.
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
  0  all checks PASS
  1  at least one WARN, no FAIL
  2  at least one FAIL
  3  the run itself failed (missing input, tool crash)
  4  every check was SKIPPED or NA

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
    s.add_argument("--skip-taxid", action="append", default=None, metavar="TAXID",
                   help="taxid to ignore in the sylph report (repeatable)")
    s.add_argument("--top-k", type=int, default=None, help="top hits per database")
    s.add_argument("--rank-level", default=None, choices=["genus", "species", "family"],
                   help="taxonomic level the verdict is made at (default: genus)")

    s = sub.add_parser("qc2", help="foreign contamination (FCS-GX)")
    _common(s)
    s.add_argument("--mode", default=None, choices=["probe", "merge"],
                   help="probe (default) or merge; merge is only valid without a reference path")
    s.add_argument("--probe-length", type=int, default=None, metavar="BP",
                   help="target probe length (default 5000; shorter probes detect shorter inserts "
                        "but give a less stable coverage estimate)")
    s.add_argument("--probe-mode", default=None, choices=["allele", "haplotype"])
    s.add_argument("--min-rank", default=None,
                   choices=["cross_domain", "cross_kingdom", "cross_phylum", "cross_class",
                            "cross_order", "within_order", "within_family"],
                   help="minimum taxonomic distance to report (default: cross_phylum)")
    s.add_argument("--thresholds", metavar="YAML", help="calibrated threshold file")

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
                        ("mode", "qc2.mode"), ("probe_length", "qc2.probe_length"),
                        ("probe_mode", "qc2.probe_mode"), ("min_rank", "qc2.min_rank"),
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
    return cfg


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
        plan["params"] = _module_params(module, cfg, md)
    return plan


def _module_params(module: str, cfg: Dict[str, Any], md) -> Dict[str, Any]:
    """Parameters whose change must invalidate a finished module."""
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
    if crashed:
        # The result file exists so the report can explain the failure, but the
        # module is NOT done: --resume must rerun it, not skip a crash.
        ckpt.fail(module, crashed)
    elif not outputs:
        # nothing was written, so nothing can be verified on reuse
        ckpt.fail(module, "the module produced no result")
    else:
        ckpt.finish(module, outputs=outputs)
    return res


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
    except (OSError, ValueError, ImportError) as exc:
        print(f"pgqc {args.command}: configuration error: {exc}", file=sys.stderr)
        return EXIT_ERROR

    outdir = os.path.abspath(args.outdir)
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
    logger.record_tools({
        "vg": ["vg", "version"], "odgi": ["odgi", "version"],
        "bcftools": ["bcftools", "--version"], "samtools": ["samtools", "--version"],
        "sourmash": ["sourmash", "--version"], "sylph": ["sylph", "--version"],
        "kmc": ["kmc"], "gx": ["gx", "--version"],
    })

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
        for module in modules:
            params = _module_params(module, cfg, md) if module in NEEDS_METADATA \
                else {}
            if args.resume and ckpt.is_done(module, params):
                logger.info("%s: already done with matching parameters, skipping",
                            module)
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
            optional=["validate"])
        payload = summary_mod.build_summary(entries, records,
                                            {"outdir": outdir})
        _print_json(payload)
        logger.close(payload["exit_code"])
        return payload["exit_code"]

    ckpt = Checkpoint(outdir)
    params = plan.get("params") or {}
    if args.resume and ckpt.is_done(args.command, params):
        logger.info("%s: already done with matching parameters, skipping",
                    args.command)
        logger.close(EXIT_OK)
        return EXIT_OK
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
