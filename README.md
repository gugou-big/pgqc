# PGQC — PANGENOME QUALITY CONTROL

Quality control for **pangenome graphs and their companion haplotype assemblies**.

`pgqc` checks assembly-level and graph-level integrity and consistency of a *built*
pangenome graph before it enters a database. It focuses on assembly and graph QC. Read-level QC, gene annotation and BUSCO are outside its scope.

## Try the real-tool example

Install from a [release](https://github.com/gugou-big/pgqc/releases) or run
`python -m pip install ".[all]"` in the project directory. Both source
fragments ship with the wheel.

```bash
pgqc-example --bundled --variant clean     --outdir example_clean
pgqc-example --bundled --variant defective --outdir example_defective
```

Configure external tools and databases before running QC. The
[quick start](docs/quickstart.md) and [中文指南](docs/quickstart.zh.md)
include the expected exit codes and independent checks for both examples.

## What's new in 0.2.0

- QC1 aggregates distinct reference genomes within each profile. For sparse
  eukaryote profiles, Sylph's minimum correction count defaults to 1.
  Use `--sylph-min-count-correct 3` to restore the stricter setting.
- QC2 uses variant probes by default. Use `pgqc run --qc2-mode linear`
  or `pgqc qc2 --mode linear` to screen each haplotype on its own. The
  deprecated `merge` alias now performs the same per-haplotype runs.
- UniVec hits of 50, 100 and 200 bp require at least 98%, 94% and 90%
  identity, respectively. Short exact 28–49 bp matches go to a separate
  review file. Use `--adapter-short-min 25` to include 25–27 bp matches
  or `--adapter-junction-review` for single 0M graph links.
- The offline report has a bilingual overview, step tabs, status filters
  and search. See the [example walkthrough](data/example/README.md).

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
| `qc2` | Foreign contamination | cross-species sequence via FCS-GX (probe or per-haplotype linear mode), vector/adapter carry-over |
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
pgqc util       format information (formats)
```

All commands share `--metadata`, `--outdir`, `--tmpdir`, `--threads` (a single total
thread budget, distributed internally so jobs never oversubscribe), `--config`,
`--log-level`, `--resume` / `--force`, and `--lang`.

## Status

The package includes these components.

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
| `pgqc qc2` | foreign contamination: FCS-GX probe pipeline (variant probes → align → taxify → interval report), per-haplotype linear fallback for reference-free graphs (capped at WARN), optional UniVec adapter/vector scan |
| `pgqc qc3` | graph–assembly consistency: haplotype-vs-haplotype comparison, length-ratio gate, sourmash/KMC scoring, mismatch localisation |
| `pgqc qc4` | genome size: per-sample haploid size against the taxon's accepted range from a genome-size table |
| `pgqc qc5` | abnormally short sequences: paths below `qc5.short_threshold_bp` |
| `pgqc submission` | GWH submission field catalogue, submission checks in `validate`, and `pgqc validate --emit-gwh-tsv` (38 columns) |
| `pgqc report` | reads every `<outdir>/<module>/summary.json` and run record, then writes the aggregate `summary.json`, a self-contained bilingual `report.html` (inline CSS/JS, no CDN, paginated tables, FAIL in bold red, in-page zh/en toggle) and one `report.html` per module. A module that never ran is listed as not run rather than dropped; an unreadable result file is a FAIL, not an absence. Works from an output directory alone — no metadata needed |
| `pgqc cli` | every command parses, resolves its inputs and reports a plan (`--dry-run`); `--resume` reuses a module only when its status, parameter hash and result file all still agree, and is wired to every command path |

## Verification

Run `python -m pytest tests/ -q` for the regression suite. Verify an installation
on Linux with both the [clean control and the defective example](data/example/README.md).
The checker compares the resulting calls with the planted events and requires
the actual probe, GX and adapter outputs. The clean control should return 0.
For the defective example, expect preflight 1, run 2 and checker 0.

Small examples verify the integration of the tools. Sensitivity, false alarms,
resource use and performance on a full HPRC graph require separate benchmarks.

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
report shows available provenance. Save the database releases and checksums with each benchmark.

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
