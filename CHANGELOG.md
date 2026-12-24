# Changelog

All notable changes to pgqc are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
follows [semantic versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.2] — 2026-12-24

- Larger report titles, navigation, findings and tables, with a compact grid of tabs on narrow screens.

## [0.2.1] — 2026-12-24

- The defective example now includes an independent UniVec marker.
  Regenerate older example inputs before using the updated checker.
- Added an interactive report from the example run.
- Optional `--probe-review` exports single-support candidates for manual review.

## [0.2.0] — 2026-12-23

### Migration

- Choose `pgqc qc2 --mode linear` or `pgqc run --qc2-mode linear` to screen
  one FASTA per haplotype, with or without a reference path. Existing
  `merge` configurations switch to the same procedure and emit a warning.
  Use a fresh output directory when comparing with a pooled run.
- QC1 now uses `--min-count-correct 1` for eukaryotic Sylph profiles.
  Use `--sylph-min-count-correct 3` to reproduce the stricter count gate.
  GTDB and viral profiles keep their native settings.
- QC1 sums distinct reference genomes within each database, deduplicates
  repeated rows and excludes target hits before ranking. Recognized names
  can resolve GTDB placeholders. The original top taxon remains available.
  Only profiles completed in the current run enter the ranking.

### Added

- `pgqc-example --bundled` generates clean and defective inputs without a
  reference download. Full QC still needs external programs and databases.
- Exact 28–49 bp UniVec candidates are separated from the three formal
  length and identity tiers. `--adapter-short-min` adjusts the candidate
  floor between 20 and 49 bp. Optional `--adapter-junction-review` checks
  matches spanning one explicit 0M GFA link. Neither changes the verdict.
- Installed commands `pgqc-example` and `pgqc-check-example` to generate
  and verify real-tool runs. The example uses matched sketch scales and
  separates the topology defect from the inserted allele.
- Bilingual HTML report with step navigation, search, status filters,
  print support and bundled offline styles and scripts.
- Optional `min_hit_coverage` column for separate hit and report coverage
  fractions. Threshold tables are checked before starting the GX workflow.

### Fixed

- Replace the QC2 whole-haplotype merge fallback with `linear` screening,
  running FCS-GX once per haplotype FASTA and preserving per-contig coordinates.
  Keep `merge` temporarily as a deprecated alias. A partial linear run no longer
  appears as a negative result.
- Correct QC2 empty-report handling and add regression checks for independent
  per-haplotype runs and their sequence-to-contig map.
- Decompress probe input before streaming it to FCS-GX and propagate
  pipeline errors. Use the requested thread count and true variant bounds.
- Respect modified input files and threshold tables on resume. Preserve
  previous verdicts and retry incomplete tool runs.
- Keep haplotypes and contigs separate when extracting GX action intervals.
  Label projected locations and retain the probe coordinates in `clusters.tsv`.
- Exclude earlier module results from partial runs and invalidate cached
  checks after a new prepare. Validate required GX table headers.
- Preserve each probe origin even when identical sequences occur at different
  loci. Reject duplicated metadata IDs and retain scaffold names with underscores.
  Regenerate old probe and GX files if they contain repeated IDs.
- Resolve a single taxon in preflight without repeated lineage scans. Read the
  build revision from the FCS-GX help banner.
- Keep prior exclusions on report regeneration, ignore preflights for different
  input files and recheck incomplete or malformed summaries on resume.
- Keep all NA findings visible and return zero for otherwise passing runs.
  An empty, entirely inapplicable or skipped run still returns four.

### Components

**Pipeline**

- `pgqc validate` — pre-flight over metadata, graph, declared assemblies, the
  databases the run will actually read, and a resource estimate.
- `pgqc prepare` — P-line GFA, GBZ, ODGI, snarls + deconstruct VCF with an
  explicit reference prefix, the path table, and per-haplotype extraction that
  is verified against the path table before anything consumes it. `--rgfa-walks`
  appends externally built sample walks to a reconstructed rGFA.
- `pgqc stats` — GFA well-formedness, topological hard checks (isolated nodes,
  self-loop fraction, hub degree, no variation) with configurable thresholds,
  and path coverage.
- `pgqc qc1` — species identity: reference check, VCF allele score, containment
  against an **external** assembly, and sylph identification of flagged samples.
- `pgqc qc2` — foreign contamination: FCS-GX probe pipeline, per-haplotype
  linear fallback for reference-free graphs, and an optional UniVec adapter/vector scan.
- `pgqc qc3` — graph vs assembly consistency: length-ratio gate, sourmash/KMC
  scoring, mismatch localisation.
- `pgqc qc4` — per-sample haploid genome size against a species table.
- `pgqc qc5` — paths below a configurable length threshold.
- `pgqc report` — aggregate `summary.json` plus a self-contained bilingual
  `report.html` (inline CSS/JS, no CDN, paginated tables, in-page zh/en toggle),
  and one report per module. Reads an output directory alone.
- `pgqc run` — the whole pipeline in order, with `--until` and `--skip`.
- `pgqc db` — database registry with `list` / `info` / `check` / `download`.
  `download` prints provenance and placement instructions; it fetches nothing.
- `pgqc util formats` — graph format detection.

**Foundations**

- Uniform status model (`PASS` / `WARN` / `FAIL` / `SKIPPED` / `NA`), reason
  codes with a bilingual catalogue, and stable exit codes (0/1/2/3/4).
- Metadata schema with PanSN and custom-regex path naming.
- Checkpointing: `--resume` reuses a module only when its status, parameter
  hash and result file still agree; changing a parameter invalidates it.
- Per-command log file plus a machine-readable run record (command line, tool
  versions, parameters, timing, peak RSS of pgqc and of its child processes).
- Configuration from defaults, a YAML file and `PGQC_<SECTION>_<KEY>`
  environment overrides; relative paths resolve against the config file's
  directory.
- GWH submission metadata (v2): field catalogue, `validate` checks, and
  `pgqc validate --emit-gwh-tsv` (38 columns).

**Documentation**

- `docs/DEPLOY.md` — server deployment and testing, including the tool and
  database wiring (Chinese).
- `data/example/` — an example dataset generator and a step-by-step walk-through
  of every command's inputs, parameters and outputs.
- `docs/LICENSES.md` — dependency licence audit.
- `docs/PERFORMANCE.md` — measured baselines and what still needs a server.
- A bilingual (English / 中文) mkdocs site: `mkdocs.yml` plus ten pages per
  language. It is built to be self-contained — no web font, no CDN, nothing
  fetched at view time — so it can be built and read without outbound access.
- `docs/design/` — the audit of the research code and the packaging design.

### Fixed

Problems found while packaging the research code, or by the tests written for
it. Each would have produced a wrong or absent result on a real run.

- **`detect()` misclassified every graph over 200,000 lines.** The line-type
  census stopped at `max_lines=200_000`, and a minigraph-cactus GFA writes its
  path lines last — so a large graph came back `unknown` ("S/L lines without P
  or W lines") and its segment count was truncated. HPRC chr10 is far larger
  than the bound, so this would have failed exactly the graphs pgqc exists for
  while every small test graph passed. `detect()` now reads to the end, and
  results are cached per `(path, size, mtime)`.
- **A GFA that vg and odgi reject passed `validate`.** pgqc's own parsers accept
  a P-line walk without orientations and non-numeric segment names; `vg` and
  `odgi` do not, so `prepare` died hours into a run on a graph the pre-flight
  had approved. `validate` now checks both rules
  (`E_GFA_WALK_NO_ORIENTATION`, `E_GFA_SEGMENT_NOT_NUMERIC`).
- **`--resume` never took effect.** `Checkpoint.start`/`finish` existed but no
  command path called them, so a resumed run silently recomputed everything.
- **The declared reference was counted as a sample** in QC4's genome size and
  QC5's short-sequence list.
- **A failing tool's partial output was reused.** `runner.run` now deletes the
  declared outputs on failure, so a later "output exists, skip" check cannot
  mistake a truncated file for a finished one — the failure mode behind the
  261214 linear run scoring 1.23 Mb consensuses.
- **`detail` was dropped from findings**, so a report could not be re-rendered
  in the other language and left a literal `{detail}` placeholder in the HTML.
- **`NA_GENOME_SIZE_DB` was defined but never emitted** — the script disabled
  the genome check when the taxid was absent, so the branch never ran.
- **A POSIX absolute path in a config read on Windows was treated as relative**
  (`os.path.isabs('/db/gx')` is `False` since Python 3.13).
- **Two dead reason codes** (`SPECIES_MISMATCH`, `NA_NO_GRAPH_PATHS`) were
  removed; neither was reachable.
- **`tools:` had no defaults**, although six modules read it — a config written
  by `pgqc init` did not show the section.

### Changed

- QC1 ranks sylph hits by **abundance**, with ANI only breaking near-ties
  (`qc1.ani_tiebreak_pp`, default 1.0 percentage point). ANI as a primary key
  measures similarity rather than amount and saturates at 100.
- The FCS-GX division is derived from `species.taxid` when `qc2.gx_division`
  is not set (gx `blast_div` table → taxdump division → built-in fallback), and
  the source is recorded in the metrics.
- `qc1.min_sketch_size` default 100,000 → 2,000. The old value corresponds to
  a 3 Gb sample and could never be met by a QC1 sample, so the warning fired on
  every sample and carried no information.

### Known limitations

- `pgqc util annotate-bed`, `compare-samples` and `clip` are not implemented
  (exit code 4).
- An rGFA needs external preprocessing (`minigraph -cxasm --vc` plus
  `gfa-to-tabix from-gaf`) before `pgqc prepare --rgfa-walks`.
- QC2 has no remote-screening branch: it calls `gx` locally, so a machine that
  cannot keep the ~470 GiB database resident will be very slow.
- The licence is **not yet chosen**. `docs/LICENSES.md` audits the dependencies
  and recommends BSD-3-Clause; the decision is the project owner's.

[0.1.0]: https://github.com/gugou-big/pgqc
