# Commands

One subcommand per quality-control point, plus `run` for the whole pipeline.
Shared options are attached to every subcommand, so `pgqc qc2 --threads 8`
works as well as `pgqc --threads 8 qc2`.

## Common options

| option | meaning |
| :--- | :--- |
| `--metadata YAML` | the metadata file; required by every command except `report`, `db`, `util` |
| `--outdir DIR` | output directory (default `pgqc_out`) |
| `--config YAML` | thresholds, tool paths, database paths |
| `--threads N` | total thread budget, distributed internally |
| `--tmpdir DIR` | scratch directory for large intermediates |
| `--lang {zh,en}` | report language |
| `--log-level {DEBUG,INFO,WARNING,ERROR}` | default `INFO` |
| `--resume` / `--force` | reuse finished modules (default) / recompute everything |
| `--dry-run` | resolve inputs and print the plan without running anything |

## `pgqc validate`

Pre-flight. Runs in seconds and answers one question: *would the pipeline
produce a meaningful result on this input?* A problem found here costs a minute;
the same problem found after a three-hour FCS-GX run costs the whole run.

| option | meaning |
| :--- | :--- |
| `--skip-resources` | do not estimate memory, disk and time |
| `--emit-gwh-tsv` | print the 38-column GWH submission table and exit |
| `--gwh-out TSV` | write that table here instead of stdout |

Checks the species and taxid against the taxdump, the graph's format and whether
vg/odgi will accept it, the naming rule against the graph's paths, declared
samples, the reference path against the reference FASTA, declared assemblies,
and the databases this run will actually read.

`validate` is not part of `pgqc run`; run it first.

## `pgqc prepare`

Unifies formats and builds everything the QC modules read.

| option | meaning |
| :--- | :--- |
| `--keep-fa` | keep the extracted haplotype FASTAs (deleted after sketching by default) |
| `--sketch-only` | only build sketches for FASTAs that already exist |
| `--no-vcf` | do not build the deconstruct VCF |
| `--rgfa-walks GFA` | a GFA with W lines built externally from an rGFA |

Writes `graph.p.gfa`, `graph.gbz`, `graph.og`, `graph.pb`,
`graph.deconstruct.vcf.gz` (+ `.tbi`), `paths.tsv`, `haplotypes/<stem>.fa`,
`sigs/<stem>.sig`, and a manifest of every product and every verification.

Extracted haplotypes are verified against the path table before anything
consumes them. Everything after `prepare` reads its products, not the original
graph.

## `pgqc stats`

Graph statistics and topological hard checks. Needs no external tool. Reads GFA
text only; a GBZ or ODGI graph must be converted first, and `stats` says so
rather than reporting numbers for a file it never saw.

## `pgqc qc1`

Species identity.

| option | meaning |
| :--- | :--- |
| `--rank-level {genus,species,family}` | level the identification is made at (default genus) |
| `--top-k N` | hits reported per database |
| `--skip-taxid TAXID` | ignore a taxid in the sylph report (repeatable) |

Four steps: reference-path check → VCF allele score → containment against the
external assembly → sylph on the samples containment flagged.

The sylph step answers *what is the foreign sequence?*, not *is this the
declared species*: the target's own hits are removed before ranking, so the top
call of a flagged sample is the contaminant by construction. It is reported as
an identification, not compared against the declared genus.

## `pgqc qc2`

Foreign contamination.

| option | meaning |
| :--- | :--- |
| `--mode {probe,merge}` | `probe` (default) or `merge`; merge is only valid without a reference path |
| `--probe-length BP` | target probe length (default 5000) |
| `--probe-mode {allele,haplotype}` | probe construction |
| `--min-rank RANK` | minimum taxonomic distance to report (default `cross_phylum`) |
| `--thresholds YAML` | a calibrated threshold file |

`min-rank` accepts `cross_domain`, `cross_kingdom`, `cross_phylum`,
`cross_class`, `cross_order`, `within_order`, `within_family`. The last three
had no positive samples in the calibration set and are not calibrated.

Probe mode: variant probes from the deconstruct VCF → `gx split-fasta | gx
align` → `gx taxify` → interval report. Merge mode hands every whole haplotype
to `run_gx` as one sequence; it is capped at `WARN`, because short insertions
are diluted by the whole genome and are much less likely to be detected.

The UniVec adapter screen runs on `graph.p.gfa` when a database is configured.

## `pgqc qc3`

Graph vs assembly consistency.

| option | meaning |
| :--- | :--- |
| `--score-engine {hybrid,kmc,sourmash}` | `hybrid` scores first and sends only samples below the pass threshold to KMC |

Compares each declared assembly against the matching graph haplotype. The
length-ratio gate runs before any sequence comparison: outside
`[length_ratio_min, length_ratio_max]` the comparison is skipped as meaningless,
and above `diploid_suspect_ratio` a warning says a merged diploid is plausible.

The `sourmash` engine reports a score only — a sketch is a sample of k-mers, so
mismatch intervals cannot be derived from it.

## `pgqc qc4`

Per-sample haploid genome size against the species' accepted range. Needs no
external tool.

## `pgqc qc5`

Paths below a length threshold.

| option | meaning |
| :--- | :--- |
| `--short-threshold BP` | report paths shorter than this (default 200) |

## `pgqc report`

Aggregates what the modules wrote. Runs no QC and needs no metadata, so a report
can be produced from an output directory alone.

| option | meaning |
| :--- | :--- |
| `--max-table-rows N` | rows per page in the HTML tables (default 500) |

Writes `<outdir>/summary.json`, `<outdir>/report.html` and one
`<outdir>/<module>/report.html`. A module that never ran is listed as not run
rather than dropped; an unreadable result file is a `FAIL`, not an absence.

## `pgqc run`

The whole pipeline in order:

```
prepare → stats → qc4 → qc5 → qc1 → qc2 → qc3 → report
```

| option | meaning |
| :--- | :--- |
| `--until MODULE` | stop after this module (default `report`) |
| `--skip MODULE` | skip a module (repeatable) |
| `--stop-on-fail` | stop at the first QC module that `FAIL`s |

**A `FAIL` does not stop the pipeline by default.** Each QC point is an
independent verdict: a `stats` FAIL that takes seconds says nothing about
whether QC3's length gate or QC4's genome size would pass, so stopping there
would hide results the user then has to rerun for — possibly hours. Every
module runs, and the report shows each verdict as it is. Use `--skip` or
`--until` to leave a module out deliberately, and `--stop-on-fail` for the
old behaviour.

A module that genuinely cannot run reports `SKIPPED` with the reason, which is
not a `FAIL` and never stops anything.

The report is always written, even with `--until`: modules past that point are
listed as not run, which is what makes the run visibly incomplete rather than
silently partial.

`validate` is not executed by `run`.

## `pgqc db`

| command | meaning |
| :--- | :--- |
| `pgqc db list` | every database, what it is for, how large it is |
| `pgqc db info NAME` | one database in detail |
| `pgqc db check [NAME]` | which are configured and present |
| `pgqc db download NAME` | where it comes from and where to put it — **fetches nothing** |

`download` is deliberately offline-first: the FCS-GX database alone is 464 GiB
and most clusters have no outbound access. The report records the path and
version that were configured, which is enough for reproducibility.

## `pgqc util`

| command | state |
| :--- | :--- |
| `pgqc util formats GRAPH` | reports the detected format |
| `pgqc util annotate-bed` | not implemented (exit 4) |
| `pgqc util compare-samples` | not implemented (exit 4) |
| `pgqc util clip` | not implemented (exit 4) |

## Next

[Output and status](output.md) — what a run writes and what the statuses mean.
