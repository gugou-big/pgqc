# pgqc — PanGenome Quality Control

Quality control for **pangenome graphs and their companion haplotype assemblies**.

`pgqc` checks assembly-level and graph-level integrity and consistency of a *built*
pangenome graph before it enters a database. It does **not** do read-level QC, gene
annotation, BUSCO, or any sequence-content analysis.

## Scope

| Aspect | Coverage |
| :--- | :--- |
| Organisms | animals, plants, prokaryotes |
| Graph formats | GFA 1.0 (P lines), GFA 1.1 (W lines), GBZ, ODGI, rGFA |
| Build methods | any — the pipeline branches on *whether a usable reference path exists*, never on the builder's name |
| Level | assembly + graph only |

## Quality control points

| ID | Check | What it detects |
| :--- | :--- | :--- |
| `stats` | Graph statistics and topology | malformed segments/links/paths, isolated nodes, loops, hubs, path-length mismatches |
| `qc1` | Species identity | mislabelled samples, foreign sequence at genus level and above |
| `qc2` | Foreign contamination | cross-species sequence via FCS-GX (probe or merge mode), vector/adapter carry-over |
| `qc3` | Graph–assembly consistency | regions present in the graph but absent from the assembly, and vice versa |
| `qc4` | Genome size | per-sample haploid size outside the species' accepted range |
| `qc5` | Abnormally short sequences | paths below a user-defined length threshold |

Every check emits a uniform status — `PASS` / `WARN` / `FAIL` / `SKIPPED` / `NA` —
with a reason code, the observed value, the threshold that was applied, and a suggested
action. Results are written both as a self-contained HTML report (bilingual zh/en) and as
machine-readable `summary.json` for database ingestion.

## Commands

```
pgqc validate   metadata and input pre-flight (no heavy computation)
pgqc prepare    format unification, graph haplotype extraction, deconstruct VCF, sketches
pgqc stats      graph statistics and topological hard checks
pgqc qc1        species identity
pgqc qc2        foreign contamination
pgqc qc3        graph–assembly consistency
pgqc qc4        genome size
pgqc qc5        abnormally short sequences
pgqc report     aggregate report (HTML + summary.json)
pgqc run        run the whole pipeline in order
pgqc db         database management (list / download / check / info)
pgqc util       helpers (formats / annotate-bed / compare-samples / clip)
```

All commands share `--metadata`, `--outdir`, `--tmpdir`, `--threads` (a single total
thread budget, distributed internally so jobs never oversubscribe), `--config`,
`--log-level`, `--resume` / `--force`, and `--lang`.

## Status

**Stages 1–5 are implemented: the skeleton, `validate`, `prepare`, `stats`, the
five QC modules `qc1`–`qc5`, and `report`.** Stage 6 added the example dataset,
stage 7 the bilingual documentation site, and stage 8 the licence audit and
performance baselines. What exists today:

| Component | State |
| :--- | :--- |
| `pgqc status` | status model (`PASS`/`WARN`/`FAIL`/`SKIPPED`/`NA`), reason codes, exit-code mapping |
| `pgqc naming` | PanSN and custom-regex path naming — the single source of truth for every name rule |
| `pgqc graphfmt` | format detection by file content; rGFA rank-0 backbone reconstruction with adjacency verification |
| `pgqc config` | defaults + YAML + `PGQC_<SECTION>_<KEY>` environment overrides; thread-budget splitting; provenance checks |
| `pgqc checkpoint` | resume only when status, parameter hash and outputs all still agree |
| `pgqc logging` | per-command log file plus a machine-readable run record (command line, tool versions, parameters, timing, peak RSS) |
| `pgqc runner` | subprocess wrapper that deletes declared outputs on failure, so a truncated file can never be reused |
| `pgqc metadata` | metadata schema, structural validation, worked example |
| `pgqc db` | database registry with `list` / `info` / `check` / `download` |
| `pgqc i18n` | bilingual (en/zh) reason-code catalogue, key-for-key identical in both languages |
| `pgqc paths` | graph path enumeration for GFA text and GBZ; reference-path candidates; path lengths in bp |
| `pgqc taxonomy` | NCBI taxdump loading, lineage and taxonomic distance between two taxids |
| `pgqc fasta` | contig names and lengths from a `.fai` index or by streaming headers |
| `pgqc gfastats` | one streaming pass over GFA text for structure and topology |
| `pgqc validate` | species/taxid, graph format, path and naming rules, sample and haplotype agreement, reference path length against the reference FASTA, assemblies, the databases this run will actually read, and a resource estimate |
| `pgqc stats` | GFA well-formedness (malformed records, links to unknown segments, unknown sequence lengths, mixed `P`/`W`, duplicate segments, duplicate path names, star sequences), the topological hard checks (isolated nodes, self-loop fraction, hub degree, no variation) — thresholds configurable — and path coverage (`sample × hap × contig` completeness and duplicates) |
| `pgqc prepare` | P-line GFA, GBZ, ODGI, snarls + deconstruct VCF with an explicit reference prefix, the path table, and per-haplotype extraction that is **verified against the path table before anything consumes it**, then sketched. Writes a manifest of every product and every verification. `--rgfa-walks` appends externally built sample walks to a reconstructed rGFA |
| `pgqc qc1` | species identity: reference containment, VCF allele scoring, contamination containment and sylph assignment — per-database top-k, genus-level identification ranked by abundance (ANI only as a tie-breaker) |
| `pgqc qc2` | foreign contamination: FCS-GX probe pipeline (variant probes → align → taxify → interval report), merge fallback for reference-free graphs (capped at WARN), optional UniVec adapter/vector scan |
| `pgqc qc3` | graph–assembly consistency: haplotype-vs-haplotype comparison, length-ratio gate, sourmash/KMC scoring, mismatch localisation |
| `pgqc qc4` | genome size: per-sample haploid size against the taxon's accepted range from a genome-size table |
| `pgqc qc5` | abnormally short sequences: paths below `qc5.short_threshold_bp` |
| `pgqc submission` | GWH submission field catalogue, submission checks in `validate`, and `pgqc validate --emit-gwh-tsv` (38 columns) |
| `pgqc report` | reads every `<outdir>/<module>/summary.json` and run record, then writes the aggregate `summary.json`, a self-contained bilingual `report.html` (inline CSS/JS, no CDN, paginated tables, FAIL in bold red, in-page zh/en toggle) and one `report.html` per module. A module that never ran is listed as not run rather than dropped; an unreadable result file is a FAIL, not an absence. Works from an output directory alone — no metadata needed |
| `pgqc cli` | every command parses, resolves its inputs and reports a plan (`--dry-run`); `--resume` reuses a module only when its status, parameter hash and result file all still agree, and is wired to every command path |

618 unit tests pass.

**What has and has not been run.** `validate` and `stats` are pure Python over
GFA text and were exercised end to end, including on malformed graphs. `prepare`
drives `vg`, `odgi`, `bgzip`, `tabix` and `sourmash`: its tool-free parts were
run, and where a tool is absent the step reports `SKIPPED` with the reason
instead of failing quietly. The tool invocations themselves follow the research
script that was validated on real data, but **the GBZ path (no `vg` on the build
machine), ODGI detection, and behaviour on a real HPRC graph have not been
executed yet** — that needs a machine with the tools and a real graph.

`qc1`–`qc5` each drive algorithm scripts that were validated on real data; the
algorithms themselves are unchanged (a thin wrapper maps parameters, checks the
products and maps results to statuses). They were exercised where they can be
exercised without the external tools: `qc3`'s length-ratio gate and identity
checks, `qc4`/`qc5` end to end on a synthetic graph, `qc1`'s containment path on
a synthetic signature, and every module's skip/NA/FAIL reason when a database or
tool is missing. **Not yet run here**: `vg`/`odgi`/`sourmash`/`KMC` steps,
FCS-GX (`gx`, `run_gx`), `pysam`-dependent probe extraction, and anything against
a real HPRC graph — those need the server.

`report` was run end to end on a synthetic output directory containing FAIL,
WARN, PASS, NA and not-run modules, plus a corrupt result file, in both
languages. Its HTML was checked structurally (well-formed, no external
reference, no unfilled placeholder) and its JavaScript was reviewed statically;
**the toggle and the pager have not been exercised in a browser on this
machine**, so they are the first thing to click after installing.

Stages 6–8 are done: the example dataset and its walk-through, the bilingual
documentation site, the licence audit and the performance baselines. A smoke
test wired into CI still depends on knowing how the planted defects are actually
reported, which needs a run with the real tools.

## Documentation

The user documentation is a bilingual (English / 中文) mkdocs site:

```bash
python -m pip install -e ".[docs]"     # mkdocs, mkdocs-material, mkdocs-static-i18n
python -m mkdocs serve                 # or: python -m mkdocs build
```

The site is built to be self-contained — no web font, no CDN, nothing fetched at
view time — so it can be built and read on a machine with no outbound access.
The Chinese design documents in [`docs/design/`](docs/design/) are working
documents and are not part of the site.

- [`docs/DEPLOY.md`](docs/DEPLOY.md) — server deployment and testing runbook (Chinese).
- [`docs/LICENSES.md`](docs/LICENSES.md) — dependency licence audit.
- [`docs/PERFORMANCE.md`](docs/PERFORMANCE.md) — measured baselines, and what
  still needs a server.
- [`data/example/README.md`](data/example/README.md) — the example dataset, with
  every command's inputs, parameters and outputs.

The audit of the existing research code and the packaging design are in
[`docs/design/`](docs/design/):

- [`01-audit.md`](docs/design/01-audit.md) — audit of the existing implementation: what
  works, what diverged, what blocks a submitter, what a pangenome expert would question,
  and a prioritised task list.
- [`02-design.md`](docs/design/02-design.md) — command surface, metadata schema, format
  detection matrix, per-module design, status model, checkpointing, repository layout,
  and the stage-0 decisions (D1–D6).
- [`03-submission-metadata.md`](docs/design/03-submission-metadata.md) — the GWH
  batch-submission metadata spec (v2): field catalogue, required/conditional levels,
  the 38-column export, and the submission reason codes.

These design documents are written in Chinese; they are working design documents and
are not part of the documentation site.

## Install (development)

```bash
python -m pip install -e ".[dev]"
pgqc --version
pgqc init                 # writes pgqc-metadata.yaml and pgqc-config.yaml
python -m pytest tests/ -q
```

Python dependencies: `PyYAML` and `numpy` always, plus `pysam` for QC1's variant
score and QC2's probe extraction (`pip install -e ".[all]"`). The HTML report is
self-contained and needs no plotting library.

External tools are only needed by `prepare` and `qc1`–`qc3`; a missing tool is
reported as SKIPPED with its name instead of crashing. `stats`, `qc4`, `qc5` and
`report` need no external tool at all. Which module needs which:

| module | external tools |
| :--- | :--- |
| `prepare` | `vg`, `odgi`, `bgzip`, `tabix`, `sourmash` |
| `stats` | none |
| `qc1` | `vg`, `samtools`, `sourmash`, `sylph` |
| `qc2` | `vg`, `samtools`, `gx`, `run_gx` |
| `qc3` | `vg`, `samtools`, `sourmash`, `kmc`, `kmc_tools` |
| `qc4`, `qc5`, `report` | none |

`pgqc db list` shows what each database is for and how large it is.

## Data requirements

| Database | Used by | Size | Update |
| :--- | :--- | :--- | :--- |
| Sylph GTDB r232 | QC1 (prokaryotes) | ~19 GB | manual download + path |
| Sylph eukaryotic | QC1 (eukaryotes) | TBD | manual download + path |
| Sylph viral (off by default) | QC1 (viruses) | 170 MB | manual download + path |
| NCBI taxdump | validate + QC2 taxonomy | ~500 MB | manual download + path |
| FCS-GX database | QC2 contamination | **464 GiB** | official distribution |
| UniVec | QC2 vector/adapter | small | manual download + path |
| Species genome sizes | QC4 | small | manual download + path |

All databases support offline use (manual download + explicit path in the config). The
version and date of every database actually used are recorded in the report, so a result
can be reproduced.

## Resource notes

FCS-GX is the hard requirement. Measured on the reference setup: loading the database
takes about 2 h, a full screening run about 3 h 20 min, and the process needs the 464 GiB
database resident in memory. `pgqc validate` estimates memory, disk and wall time before
any heavy step runs, and warns when the machine is too small.

After a run, `child_peak_rss_mb` in `<outdir>/logs/<module>.run.json` records the
high-water mark of the largest tool process — the number that matters for sizing a
machine, since pgqc itself is small. See [`docs/PERFORMANCE.md`](docs/PERFORMANCE.md).

## Citation

To be added once the accompanying manuscript is published.

## License

**Not yet chosen.** [`docs/LICENSES.md`](docs/LICENSES.md) audits every dependency
from its own licence file and recommends BSD-3-Clause; the decision is the project
owner's (design decision D2).
