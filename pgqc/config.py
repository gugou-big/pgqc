"""Configuration: defaults, YAML file, environment overrides.

Precedence, lowest to highest::

    config/default.yaml  <  --config file  <  environment  <  command line

Environment variables are ``PGQC_<SECTION>_<KEY>`` in upper case, so
``PGQC_QC2_MIN_RANK=cross_class`` overrides ``qc2.min_rank``.  This is what
makes a single conda environment workable on a cluster without editing files.

Every threshold block carries a ``provenance`` field.  A threshold whose origin
is not recorded is a threshold nobody can defend, so :func:`validate_provenance`
reports any block that omits it.
"""

from __future__ import annotations

import copy
import os
import re
from typing import Any, Dict, Iterator, List, Optional, Tuple

try:
    import yaml
except ImportError as exc:                              # pragma: no cover
    raise ImportError(
        "pgqc needs PyYAML (pip install pyyaml / conda install pyyaml)") from exc


#: Shipped defaults.  ``config/default.yaml`` mirrors this and may extend it;
#: keeping a copy here means the package works before any file is found.
DEFAULTS: Dict[str, Any] = {
    "resources": {
        "threads": 0,                 # 0 = auto: min(nproc, 40)
        "tmpdir": "",
        "keep_intermediate": False,
    },
    # Executable name or absolute path of each external tool.  The modules fall
    # back to the bare name when a key is absent, so a cluster only has to list
    # the tools that are not plain executables on PATH.
    "tools": {
        "vg": "vg",
        "odgi": "odgi",
        "sourmash": "sourmash",
        "sylph": "sylph",
        "samtools": "samtools",
        "kmc": "kmc",
        "kmc_tools": "kmc_tools",
        "bgzip": "bgzip",
        "tabix": "tabix",
        "gx": "gx",
        "run_gx": "run_gx",
    },
    "databases": {
        "taxdump": "",
        "sylph_gtdb": "",
        "sylph_euk": "",
        "sylph_viral": "",            # empty = viral screen off (see design §5.3)
        "fcs_gx": "",
        "univec": "",
        "genome_size": "",
    },
    "prepare": {
        "keep_fa": False,
        "sketch_scaled": 30000,
        "min_haplotype_len_ratio": 0.5,
    },
    "stats": {
        "topology": {
            "isolated_nodes": {"level": "FAIL", "min_count": 1},
            "loop_fraction": {"level": "WARN", "max_fraction": 0.05},
            "hub_degree": {"level": "WARN", "max_degree": 32},
            "report_observed": True,
        },
    },
    "qc1": {
        "rank_level": "genus",
        "top_k": 5,
        "pass_threshold": 0.95,
        "warn_threshold": 0.80,
        "scaled": 30000,
        # 2,000 hashes at scaled=30000 is a 60 Mb sample and gives the containment estimate at
        # the 0.95 decision boundary a 95% CI half-width of 0.0096 -- below the 0.01 that keeps
        # a 5% contaminant (0.95) separable from a clean sample (1.00).  n = 1.96^2*p*(1-p)/h^2
        # with p=0.95, h=0.01.  The previous 100,000 corresponded to a 3 Gb genome and could
        # never be met by a small QC1 sample, so the warning fired on every sample and carried no
        # information.  2,000 is met by a 100 Mb sample (about 3,040 hashes) but not by a
        # 10 Mb one (about 300), which is the intended distinction.
        "min_sketch_size": 2_000,
        "skip_taxids": [],
        # External assembly(s) of the DECLARED species, used as the containment
        # reference.  Never the graph: containment of a sample in the pangenome
        # that contains it is circular and always ~1.0.  Space-separated for
        # several assemblies, whose hashes are merged into one reference set.
        # Empty means the containment check reports NA, not a pass.
        "reference_fasta": "",
        # Taxonomy files that turn sylph genomes into genus/species names.
        # Without them the identification cannot be reported at all.
        "taxonomy_gtdb": "",
        "taxonomy_euk": "",
        "taxonomy_viral": "",
        # Sparse eukaryote assembly sketches often lack enough doubletons for
        # the Sylph default (3). Keep the other databases at their native setting.
        "sylph_min_count_correct": 1,
        # sylph hit filter and roll-up.
        "min_ani": 90.0,
        # Ranking is by abundance; ANI only breaks near-ties: among taxa within
        # this many percentage points of the top abundance the higher ANI wins.
        # 0 disables the tie-break.  ANI alone is the wrong key -- it measures
        # similarity, not amount, and saturates at 100.
        "ani_tiebreak_pp": 1.0,
        "exclude_domain": "Archaea",
        # false (default) drops GTDB placeholder genera from the ranking and
        # counts them in n_placeholder; true ranks them (script's
        # --keep-uncultured).
        "keep_uncultured": False,
        # Indicator 2 (variant score) and indicator 1 (reference path) settings.
        "vcf_score_warning_threshold": 0.05,
        "ref_check_tolerance_percent": 0.0,
        "provenance": {
            "source": "design doc 02 §12.3 (QC v2 thresholds)",
            "dataset": "HPRC Minigraph-Cactus, human chr10",
            "date": "2026-11",
            "caveat": "draft thresholds; not validated on non-target populations",
        },
    },
    "qc2": {
        "mode": "probe",
        "probe_length": 5000,
        "probe_mode": "allele",
        "block_gap": 10000,
        "max_block_span": 100000,
        "min_rank": "cross_phylum",
        "merge_gap": 1000,
        "report_min_coverage": 0.5,
        "min_variant_overlap_bp": 1000,
        # FCS-GX's division assertion.  Empty means: derive it from
        # species.taxid the way run_gx derives it from --tax-id (the gx
        # database's blast_div table -> blast_names_mapping.tsv); set it here
        # to override, e.g. "anml:primates" for human.
        "gx_division": "",
        # Path of FCS-GX's blast_names_mapping.tsv when it is not next to the
        # gx binary or the gx database.
        "gx_blast_names_map": "",
        # Optional per-rank TSV. Use min_hit_coverage to distinguish hit and report fractions.
        "thresholds": "",
        # Only haplotype mode checks phasing. Allele probes use carrier membership.
        "skip_snps": True,
        "require_phased": True,
        # Adapter matching.  tiered is the default: an exact scan only finds an
        # adapter copied without a single substitution, and on the divergence
        # ladder in the adapter benchmark (one substitution every N bp) exact
        # detection falls from 100% at N=0 to 0.1% at N=20.  The exact mode
        # remains available for callers that want the stricter claim.
        "adapter_match_mode": "tiered",
        "adapter_tiers": "50:0.98,100:0.94,200:0.90",
        # Keep short exact matches in a separate file and outside the QC verdict.
        "adapter_short_review": True,
        "adapter_short_min": 28,
        # Optional second pass over explicit zero-overlap GFA links.
        "adapter_junction_review": False,
        "probe_review": False,
        "vector_min_hits": 5,
        "vector_min_run": 0,
        "provenance": {
            "source": "Built-in screening defaults (pgqc.scripts.qc2_pan_fcs_report)",
            "dataset": "Human chr10 simulations, 72-sample panel and 30-sample linprobe",
            "date": "2026-12",
            "caveat": "cross_order, within_order and within_family are not calibrated. "
                      "Sensitivity to short insertions and close relatives is limited. "
                      "Independent validation is pending.",
        },
    },
    "qc3": {
        "score_engine": "hybrid",
        "graph_vs_assembly": 0.90,
        # Design §5.5 splits the threshold into two, but the validated pipeline
        # has only one: it compares a graph haplotype against an assembly.  Kept
        # so the config matches the design; qc3 reports it as not implemented
        # rather than ignoring it silently.
        "within_graph": None,
        # WARN band between the pass threshold above and a real divergence.
        "warn_threshold": 0.80,
        # Below this the two inputs are not the same haplotype at all, so
        # localisation is meaningless and is skipped.
        "fail_threshold": 0.50,
        "localize_on_low_score": False,
        "strict_sourmash": False,
        "length_ratio_min": 0.5,
        "length_ratio_max": 2.0,
        # qc3_v2.sh warns when asm/graph > 1.5: a merged diploid sits at
        # exactly 2.0, which is INSIDE the [0.5, 2.0] gate, so without this the
        # signature would pass silently.
        "diploid_suspect_ratio": 1.5,
        "per_job_threads": 8,
        # KMC / localiser parameters, from qc3_v2.sh.
        "k": 31,
        "window": 1000,
        "min_density": 5,
        # 100M difference k-mers is far above a paired comparison (a few
        # million) and well below the 2.5e9 that a mismatched assembly produced.
        "max_diff_kmers": 100_000_000,
        "kmc_mem_gb": 64,
        "report_shared": True,
        # independent: compare k-mers and ignore contig names (robust default).
        # paired: slice each graph path out of its assembly contig, so every
        # mismatch is attributable; needs matching contig names.
        "pair_mode": "independent",
        "min_pair_frac": 0.5,
        "match_by_length": True,
        "alias_map": "",
        "provenance": {
            "source": "qc3_v2.sh PASS_THRESHOLD",
            "dataset": "HPRC HG01106 / HG01071",
            "date": "2026-11",
            "caveat": "single-sample validation",
        },
    },
    "qc4": {
        "genome_size_db": {"backend": "tsv", "tsv": "", "mysql": None},
        "provenance": {
            "source": "NCBI species_genome_size",
            "dataset": "NCBI genome size records",
            "date": "see file",
            "caveat": "ranges depend on the database version",
        },
    },
    "qc5": {
        "short_threshold_bp": 200,
        "min_depth": None,
        "provenance": {
            "source": "qc45_genome_size_check.py default",
            "dataset": "none",
            "date": "2026-11",
            "caveat": "user-defined; no calibration behind the default",
        },
    },
    "report": {
        "lang": "en",
        "max_table_rows": 500,
    },
}


def deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    """Recursively merge ``override`` into a copy of ``base``."""
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def _coerce(value: str, template: Any) -> Any:
    """Cast an environment string to the type of the default it overrides."""
    if isinstance(template, bool):
        return value.strip().lower() in ("1", "true", "yes", "on")
    if isinstance(template, int) and not isinstance(template, bool):
        try:
            return int(value)
        except ValueError:
            return value
    if isinstance(template, float):
        try:
            return float(value)
        except ValueError:
            return value
    if isinstance(template, list):
        return [x.strip() for x in value.split(",") if x.strip()]
    return value


def env_overrides(cfg: Dict[str, Any], prefix: str = "PGQC_") -> Dict[str, Any]:
    """Apply ``PGQC_<SECTION>_<KEY>`` environment variables to ``cfg``.

    The name is built from the *actual* path of each leaf, so a key that itself
    contains underscores is unambiguous: ``stats.topology.hub_degree.max_degree``
    becomes ``PGQC_STATS_TOPOLOGY_HUB_DEGREE_MAX_DEGREE``.  Only leaves that
    already exist are read, so a typo cannot create a setting nothing uses.
    """
    for path, leaf in _walk_leaves(cfg):
        if isinstance(leaf, dict):
            continue
        var = prefix + "_".join(p.upper() for p in path)
        if var in os.environ:
            target = _resolve(cfg, path[:-1])
            if isinstance(target, dict):
                target[path[-1]] = _coerce(os.environ[var], leaf)
    _warn_env_collisions(cfg, prefix)
    return cfg


def _walk_leaves(node: Any, path: Tuple[str, ...] = ()) -> Iterator[Tuple[Tuple[str, ...], Any]]:
    """Yield ``(path, leaf)`` for every non-dict value, depth first."""
    if not isinstance(node, dict):
        return
    for key, value in node.items():
        here = path + (key,)
        if isinstance(value, dict):
            yield from _walk_leaves(value, here)
        else:
            yield here, value


def _resolve(node: Dict[str, Any], path: Tuple[str, ...]) -> Any:
    cur: Any = node
    for part in path:
        cur = cur[part]
    return cur


def _warn_env_collisions(cfg: Dict[str, Any], prefix: str) -> None:
    """Warn when two different config paths map to the same variable name.

    ``a.b_c`` and ``a_b.c`` both become ``PGQC_A_B_C``; only the last one read
    would win, silently.  A warning is the least a user deserves here.
    """
    seen: Dict[str, Tuple[str, ...]] = {}
    for path, leaf in _walk_leaves(cfg):
        if isinstance(leaf, dict):
            continue
        var = prefix + "_".join(p.upper() for p in path)
        if var in seen and seen[var] != path:
            import warnings
            warnings.warn(
                f"environment variable {var} is ambiguous: it maps to both "
                f"{'.'.join(seen[var])} and {'.'.join(path)}; the last one wins",
                RuntimeWarning, stacklevel=3)
        seen[var] = path


#: Config keys whose value is a filesystem path.  A relative value is resolved
#: against the directory holding the config file (see :func:`load`), which is
#: what lets a self-contained dataset ship its own config: ``databases.taxdump:
#: taxdump`` means "next to this file", wherever the run happens to be launched
#: from.  Keys that are *not* listed are never rewritten, so a command name or
#: a URL in a string setting is left alone.
PATH_KEYS = frozenset({
    "databases.taxdump",
    "databases.sylph_gtdb",
    "databases.sylph_euk",
    "databases.sylph_viral",
    "databases.fcs_gx",
    "databases.univec",
    "databases.genome_size",
    "qc1.reference_fasta",
    "qc1.taxonomy_gtdb",
    "qc1.taxonomy_euk",
    "qc1.taxonomy_viral",
    "qc2.thresholds",
    "qc2.gx_blast_names_map",
    "qc3.alias_map",
    "qc4.genome_size_db.tsv",
})


def _is_any_absolute(path: str) -> bool:
    """True for a path that is absolute on *either* POSIX or Windows.

    ``os.path.isabs`` answers for the running platform only, and the two
    disagree: on POSIX ``C:/db/gx`` is relative, and since Python 3.13
    ``ntpath.isabs("/db/gx")`` is False as well (a single leading slash is
    drive-relative, not absolute).  A config written on one machine is routinely
    read on the other, so delegating would silently join ``/db/gx`` onto the
    config directory and produce a path that exists nowhere.

    The rule is spelled out so the answer does not depend on the host:

    * leading ``/`` or ``\\``    POSIX absolute (and Windows drive-relative)
    * ``X:\\`` / ``X:/``          Windows drive-absolute
    * leading ``\\\\``            UNC share
    """
    if path[:1] in ("/", "\\"):
        return True
    return bool(re.match(r"^[A-Za-z]:[\\/]", path))


def resolve_paths(cfg: Dict[str, Any], base: str) -> Dict[str, Any]:
    """Make every :data:`PATH_KEYS` value absolute, relative to ``base``.

    Only relative values are rewritten; an absolute path is left exactly as
    written, so a config that already names real locations is unchanged.
    """
    if not base:
        return cfg
    for dotted in PATH_KEYS:
        path = dotted.split(".")
        node: Any = cfg
        for part in path[:-1]:
            if not isinstance(node, dict) or part not in node:
                node = None
                break
            node = node[part]
        if not isinstance(node, dict):
            continue
        value = node.get(path[-1])
        if dotted == "qc1.reference_fasta" and isinstance(value, list):
            node[path[-1]] = [
                v if not v or _is_any_absolute(v) else os.path.normpath(os.path.join(base, v))
                for v in value
            ]
            continue
        if not isinstance(value, str) or not value.strip():
            continue
        if _is_any_absolute(value):
            continue
        node[path[-1]] = os.path.normpath(os.path.join(base, value))
    return cfg


def load(path: Optional[str] = None, apply_env: bool = True) -> Dict[str, Any]:
    """Load the configuration: defaults, then ``path``, then environment.

    Relative paths in ``path`` are resolved against the directory holding that
    file, before the environment is applied: an environment override is an
    explicit value from the caller's own environment and is taken as written.
    """
    cfg = copy.deepcopy(DEFAULTS)
    if path:
        with open(path, "r", encoding="utf-8") as fh:
            user = yaml.safe_load(fh) or {}
        if not isinstance(user, dict):
            raise ValueError(f"{path}: top level must be a mapping")
        cfg = deep_merge(cfg, user)
        cfg = resolve_paths(cfg, os.path.dirname(os.path.abspath(path)))
    if apply_env:
        cfg = env_overrides(cfg)
    return cfg


def get(cfg: Dict[str, Any], dotted: str, default: Any = None) -> Any:
    """``get(cfg, 'qc2.min_rank')``."""
    cur: Any = cfg
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return default
        cur = cur[part]
    return cur


def validate_provenance(cfg: Dict[str, Any]) -> List[Tuple[str, str]]:
    """Return ``(section, problem)`` for every QC block lacking provenance."""
    problems: List[Tuple[str, str]] = []
    for section in ("qc1", "qc2", "qc3", "qc4", "qc5"):
        block = cfg.get(section) or {}
        prov = block.get("provenance")
        if not isinstance(prov, dict):
            problems.append((section, "no provenance block"))
            continue
        for field in ("source", "dataset", "date", "caveat"):
            if not prov.get(field):
                problems.append((section, f"provenance.{field} is empty"))
    return problems


def thread_budget(threads: int, per_job_threads: int) -> Tuple[int, int]:
    """Split a total thread budget into ``(jobs, threads_per_job)``.

    The point is that ``jobs * threads_per_job`` never exceeds ``threads``;
    letting both layers take the full machine oversubscribes and is slower than
    either layer alone.
    """
    if threads <= 0:
        threads = auto_threads()
    per_job_threads = max(1, per_job_threads)
    jobs = max(1, threads // per_job_threads)
    return jobs, max(1, threads // jobs)


def auto_threads(cap: int = 40) -> int:
    """``min(nproc, cap)`` — the cap matches the reference setup."""
    try:
        n = os.cpu_count() or 1
    except NotImplementedError:                          # pragma: no cover
        n = 1
    return max(1, min(n, cap))
