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
| `--rank-level {genus,species,family}` | The verdict uses genus. Species is descriptive. Family is unavailable |
| `--top-k N` | hits reported per database |
| `--sylph-min-count-correct N` | Sylph correction for eukaryotes, default 1. Use 3 for the stricter setting |
| `--skip-taxid TAXID` | compatibility option, recorded as NA without filtering |

QC1 checks the reference path and VCF, then evaluates containment against the external assembly. Sylph runs only on flagged haplotypes. PGQC removes target hits, drops repeated genome records and sums distinct genomes for each taxon within a database. Each database is normalized independently. The top call across databases is a lead for review. Reported abundance measures support in a profile and cannot give the fraction of contaminant bases in the sample.

## `pgqc qc2`

Foreign contamination.

| option | meaning |
| :--- | :--- |
| `--mode {probe,linear}` | `probe` by default. Choose `linear` with or without a reference. The deprecated `merge` alias uses the same separate runs |
| `--probe-length BP` | total flanks (default 5000 bp), plus the ALT sequence |
| `--probe-mode {allele,haplotype}` | probe construction |
| `--min-rank RANK` | minimum taxonomic distance, default `cross_phylum` |
| `--thresholds TSV` | [per-rank threshold table](configuration.md) |
| `--no-adapter-short-review` | disable the separate 28–49 bp exact review tier |
| `--probe-review` | Also save new single-support probes as LOW in `qc2/probe_review.tsv`. Requires probe mode. Probe coordinates are 1-based inclusive. Multiple taxa can appear per probe. This extra hit analysis leaves the formal verdict unchanged. |
| `--adapter-short-min BP` | minimum exact candidate length, 20–49 bp (default 28). Requires review with a 50 bp first formal tier |
| `--adapter-junction-review` | also review short matches spanning a single 0M link, using temporary disk space |

`probe` uses variant alleles from the deconstruct VCF. Trace a match to its probe and carriers in the cluster table. Without a reference path QC2 automatically uses `linear`, which runs `run_gx` once per complete haplotype FASTA and restores the original coordinates before combining intervals. Completed reports can be reused. Action intervals require review. Failed or missing haplotypes make the screen incomplete.

The default scope covers cross-domain, cross-kingdom and cross-phylum signals. Evidence for closer relatives is limited. A configured UniVec FASTA enables a separate graph segment scan. Use `pgqc run --qc2-mode linear` for linear screening in the full workflow.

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
