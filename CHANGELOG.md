# Changelog

All notable changes to pgqc are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
follows [semantic versioning](https://semver.org/spec/v2.0.0.html).

**No release has been cut yet.** Everything below is unreleased and sits on
`main`; the version in `pyproject.toml` is still `0.1.0`. The `0.1.0` section
describes what the first release will contain.

## [0.1.0] — unreleased

The first release: a command-line package that runs the pangenome QC pipeline
end to end and writes a report.

### Added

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
- `pgqc qc2` — foreign contamination: FCS-GX probe pipeline, merge fallback for
  reference-free graphs, and an optional UniVec adapter/vector scan.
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
