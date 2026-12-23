---
hide:
  - toc
---

<div class="pg-cover" markdown="1">
<p class="pg-kicker">PANGENOME QUALITY CONTROL</p>

# PGQC

Check graph integrity, foreign sequence and agreement with haplotype assemblies before submitting a pangenome. Trace a finding from the overview to the affected sample in one offline report.

[Quick start](quickstart.md) [Install PGQC](install.md)

</div>

## Choose a check

| Step | Check | What to look for |
| :-- | :-- | :-- |
| `STATS` | Graph structure | Isolated nodes, loops, abnormal links and path lengths |
| `QC1` | Species identity | Agreement with an external reference and taxonomic clues for flagged samples |
| `QC2` | Contamination | Foreign sequence in variant probes or independently screened haplotypes, vectors and adapters |
| `QC3` | Graph and assembly | Differences between haplotype paths and their assemblies |
| `QC4` | Genome size | Haploid lengths outside the expected range for the species |
| `QC5` | Short sequences | Paths shorter than the specified length |

## Prepare a run

<div class="pg-guide" markdown="1">

- [Describe your data](metadata.md) Identify the species, reference paths, samples and haplotypes.
- [Configure PGQC](configuration.md) Set tool paths, databases and thresholds.
- [Run checks](commands.md) Start the pipeline or repeat an individual step.
- [Read the report](output.md) Review findings by step and use the structured output.

</div>

## Inputs and outputs

PGQC accepts GFA 1.0 P lines, GFA 1.1 W lines, GBZ, ODGI and rGFA. Available checks depend on reference paths, companion files and installed tools. See [deployment](deployment.md) for cluster setup.

The bilingual HTML report includes issue filters and per-step results. Use `summary.json` for batch processing. Review **PASS**, **WARN**, **FAIL**, **SKIPPED** and **NA** separately. Neither **SKIPPED** nor **NA** provides evidence that a check passed.
