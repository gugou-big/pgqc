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
pgqc util       helpers (annotate-bed / compare-samples / clip)
```

All commands share `--metadata`, `--outdir`, `--tmpdir`, `--threads` (a single total
thread budget, distributed internally so jobs never oversubscribe), `--config`,
`--log-level`, `--resume` / `--force`, and `--lang`.

## Status

**Stage 1 (skeleton) and stage 2 (`validate`) are implemented and tested.** What
exists today:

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
| `pgqc validate` | **the first implemented QC command**: species/taxid, graph format, path and naming rules, sample and haplotype agreement, reference path length against the reference FASTA, assemblies, the databases this run will actually read, and a resource estimate |
| `pgqc cli` | every command parses, resolves its inputs and reports a plan (`--dry-run`); modules other than `validate` are not wired yet |

302 unit tests pass. The remaining QC modules (stages 3–5: `prepare`, `stats`,
`qc1`–`qc5`, `report`) are **not implemented yet** — a module without an
implementation returns exit code 4 (`SKIPPED`) and says so in the log.

The audit of the existing research code and the packaging design are in
[`docs/design/`](docs/design/):

- [`01-audit.md`](docs/design/01-audit.md) — audit of the existing implementation: what
  works, what diverged, what blocks a submitter, what a pangenome expert would question,
  and a prioritised task list.
- [`02-design.md`](docs/design/02-design.md) — command surface, metadata schema, format
  detection matrix, per-module design, status model, checkpointing, repository layout,
  and the stage-0 decisions (D1–D6).

These two documents are written in Chinese; they are working design documents and have
not been translated yet. The user-facing documentation will be bilingual (zh/en) as
specified in the design.

## Install (development)

```bash
python -m pip install -e ".[dev]"
pgqc --version
pgqc init                 # writes pgqc-metadata.yaml and pgqc-config.yaml
python -m pytest tests/ -q
```

External tools (vg, odgi, bcftools, samtools, sourmash, sylph, kmc, FCS-GX) are only
needed by the QC modules, which are not wired yet. `pgqc db list` shows what each
database is for and how large it is.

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

## Citation

To be added once the accompanying manuscript is published.

## License

To be decided — see decision D2 in the design document.
