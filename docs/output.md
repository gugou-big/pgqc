# Output and status

## The output directory

```
<outdir>/
├── summary.json            aggregate payload (written by `report` / `run`)
├── report.html             aggregate report, self-contained and bilingual
├── logs/
│   ├── <module>.log        human-readable log
│   ├── <module>.run.json   machine-readable run record
│   └── <label>.cmd.log     stdout/stderr of each external tool call
├── validate/               one directory per module that ran
│   ├── summary.json
│   └── report.html
├── prepare/
│   ├── graph.p.gfa, graph.gbz, graph.og, graph.pb
│   ├── graph.deconstruct.vcf.gz (+ .tbi)
│   ├── paths.tsv
│   ├── haplotypes/<stem>.fa
│   └── sigs/<stem>.sig
├── stats/, qc1/, qc2/, qc3/, qc4/, qc5/
└── report/summary.json     a copy of the aggregate, for anyone who collects only this
```

A tool's raw output goes to `logs/<label>.cmd.log`, not into the pipeline log —
so a failure's actual message is still there after a long run. When a tool
fails, its declared outputs are **deleted**, so a later "output exists, skip"
check cannot mistake a truncated file for a finished one.

## Interpreting QC2 locations

In probe mode, `qc2/samples.tsv` contains merged projections anchored to the reference. Large insertions can project beyond the reference or overlap a different allele. Use `qc2/clusters.tsv` to identify the actual probe, carrier and 1-based inclusive hit. In `qc2/probes.meta.tsv.gz` the within-probe variant interval is zero-based with an exclusive end. Before editing, verify the exact sequence on the original haplotype. In linear mode, `qc2/gx_sequences.tsv` maps GX identifiers back to haplotypes and contigs, while each individual GX report remains under `qc2/gx_linear/<haplotype>/`.

### Linear results and adapter candidates

`qc2/linear_status.tsv` lists each completed, reused or failed haplotype. `qc2/linear_intervals.tsv` uses original haplotype and contig identifiers and 1-based inclusive coordinates. Check the status table before interpreting an empty interval file.

`qc2/adapter_hits.tsv` contains the formal matches. Short exact matches of 28–49 bp appear in `adapter_short_candidates.tsv` by default. The optional link scan writes `adapter_junction_candidates.tsv`. All adapter coordinates are zero-based and half-open on the original forward segments. Candidates leave the verdict unchanged. Check an unspiked reference and path support. Junction review spans only a single explicit 0M link and cannot identify carriers by itself.

For a known short adapter, set `--adapter-short-min` to 25 or 20 and run a matched unspiked control against the same database. Shorter matches occur more frequently in host sequence. The formal tiers use the observed alignment length and identity, tolerate substitutions, and use ungapped extension.

## Statuses

Five, and only five:

| status | meaning |
| :--- | :--- |
| `PASS` | the check ran and the measured value is acceptable |
| `WARN` | the check ran and the value is worth attention, but is not a failure |
| `FAIL` | the check ran and the value is not acceptable |
| `SKIPPED` | the check could not run — a tool, database or input was missing |
| `NA` | the check does not apply to this input |

**A check that could not run is never reported as a pass.** That is the point of
having `SKIPPED` and `NA` as distinct statuses rather than folding them into
`PASS`.

The display order is `FAIL`, `WARN`, `SKIPPED`, `NA`, `PASS`. The verdict ignores `NA` if any applicable checks exist.

## Exit codes

| code | meaning |
| :--- | :--- |
| 0 | At least one `PASS` and all other checks `PASS` or `NA` |
| 1 | At least one `WARN` and no `FAIL` |
| 2 | At least one `FAIL`, including tool failures or crashes recorded by a module |
| 3 | Startup error such as invalid metadata or configuration |
| 4 | No `WARN` or `FAIL` and at least one `SKIPPED`, only `NA` or no results |

## A finding

Every check produces a `Finding`:

| field | meaning |
| :--- | :--- |
| `check_id` | stable identifier, e.g. `QC3.LENGTH` |
| `status` | one of the five above |
| `reason_code` | stable code looked up in the bilingual catalogue, e.g. `E_LENGTH_RATIO` |
| `observed` | what was measured |
| `threshold` | what it was compared against |
| `action` | what to do about it |
| `scope` | which sample/haplotype it applies to, when relevant |
| `detail` | the caller's own sentence |
| `message` | the rendered English text |

The reason code's prefix matches the status: `E_` = `FAIL`, `W_` = `WARN`,
`NA_` = `NA`. A few codes are specific to one check and carry no prefix rule
(for example `GRAPH_ASM_DIVERGENT`), which is why the code is looked up rather
than parsed.

The catalogue is key-for-key identical in English and Chinese, and a test
enforces that — a code cannot exist in one language only.

## `summary.json`

Per module, `<outdir>/<module>/summary.json`:

```json
{
  "module": "qc3",
  "status": "FAIL",
  "counts": {"PASS": 3, "WARN": 1, "FAIL": 1, "SKIPPED": 0, "NA": 2},
  "findings": [ ... ],
  "metrics": { ... },
  "databases": [ ... ],
  "params": { ... }
}
```

The aggregate, `<outdir>/summary.json`, adds the overall status, the exit code,
per-module summaries, `complete`, and `not_run` — the modules that were expected
but produced nothing. A module that never ran is listed, not dropped: a silently
partial run reads like a clean one.

## The run record

`<outdir>/logs/<module>.run.json` records what one invocation did:

| field | meaning |
| :--- | :--- |
| `command`, `argv` | the invocation |
| `params` | the parameters whose change invalidates the checkpoint |
| `tool_versions` | first line of each tool's version output, or `null` |
| `started`, `finished`, `elapsed_s` | timing |
| `peak_rss_mb` | peak memory of the pgqc process |
| `child_peak_rss_mb` | high-water mark of the largest child process |
| `exit_code` | the process exit code |

`child_peak_rss_mb` is the one that matters for sizing a machine: pgqc itself is
small, and the memory goes to `vg`, `gx` and `kmc`. It is cumulative over all
children the process reaped, so it is a session-level figure rather than a
per-step one. Both memory fields are `null` where the OS does not expose them,
rather than a fabricated zero.

## The HTML report

`<outdir>/report.html` is **self-contained**: inline CSS and JavaScript, no CDN,
no network access at view time. It works on a cluster with no outbound
connection.

* Bilingual — the language toggle switches the whole page, and the choice is
  remembered. `--lang` sets the initial language.
* Large tables are paginated in the browser, so a result with thousands of rows
  stays openable.
* `FAIL` rows are bold red.
* Each module also gets its own `<outdir>/<module>/report.html`.

## Resuming

`--resume` checks module status, settings, the summary and required outputs.
Input stamps use paths, sizes and modification times. Use `--force` if replacing
a file while preserving its size and timestamp or upgrading a tool at the same
path. Running prepare again invalidates downstream checks. Crashed and incomplete
steps are retried on resume.

After `--skip`, `--until` or `--stop-on-fail`, regenerating the report keeps
excluded results from older runs out of the summary. Regenerate the relevant
module to include it again. Rerun `pgqc validate` after changing the graph or
metadata. The command excludes a preflight it can identify as stale.

`--force` recomputes everything, ignoring the checkpoint.
