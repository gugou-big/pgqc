# pgqc

Quality control for **pangenome graphs and their companion haplotype
assemblies**.

`pgqc` checks assembly-level and graph-level integrity and consistency of a
*built* pangenome graph before it enters a database. It does **not** do
read-level QC, gene annotation, BUSCO, or any sequence-content analysis.

## What it covers

| Aspect | Coverage |
| :--- | :--- |
| Organisms | animals, plants, prokaryotes |
| Graph formats | GFA 1.0 (P lines), GFA 1.1 (W lines), GBZ, ODGI, rGFA |
| Build methods | any — the pipeline branches on *whether a usable reference path exists*, never on the builder's name |
| Level | assembly + graph only |

## The checks

| ID | Check | What it detects |
| :--- | :--- | :--- |
| `stats` | Graph statistics and topology | malformed segments/links/paths, isolated nodes, loops, hubs, path-length mismatches |
| `qc1` | Species identity | mislabelled samples, foreign sequence at genus level and above |
| `qc2` | Foreign contamination | cross-species sequence via FCS-GX (probe or merge mode), vector/adapter carry-over |
| `qc3` | Graph–assembly consistency | regions present in the graph but absent from the assembly, and vice versa |
| `qc4` | Genome size | per-sample haploid size outside the species' accepted range |
| `qc5` | Abnormally short sequences | paths below a user-defined length threshold |

Every check emits one of five statuses — `PASS`, `WARN`, `FAIL`, `SKIPPED`,
`NA` — with a reason code, the observed value, the threshold that was applied
and a suggested action. A check that could not run is never reported as a pass.

Results are written as a self-contained HTML report (bilingual, no CDN) and as
machine-readable `summary.json` for database ingestion.

## Where to go next

<div class="grid cards" markdown>

- **New here?** [Install](install.md), then [Quick start](quickstart.md).

- **Preparing a run?** [Metadata](metadata.md) and
  [Configuration](configuration.md).

- **Looking up a flag?** [Commands](commands.md).

- **Reading a result?** [Output and status](output.md).

- **Deploying on a cluster?** [Deployment](deployment.md).

</div>

## Status of this project

The package is complete and its unit tests pass, but it has **not yet been run
end to end against a real pangenome graph with the full toolchain**. The
algorithms come from a research pipeline that was validated on real data; the
packaging around them is new. See [Deployment](deployment.md) for what a first
real run should check.

## Documentation language

This site is available in English and 中文 — use the language switch in the
header. The working design documents in `docs/design/` are Chinese only and are
not part of this site.
