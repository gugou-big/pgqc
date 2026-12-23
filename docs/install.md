# Install

## Requirements

* Python ≥ 3.10 (tested on 3.10, 3.12 and 3.13)
* External tools, per module — see [the table below](#which-module-needs-which-tool)

## Python package

Download the wheel from [GitHub Releases](https://github.com/gugou-big/pgqc/releases) and run this command in the download folder.

```bash
python -m pip install "./pgqc-0.2.0-py3-none-any.whl[all]"
```

For development, install from the source checkout.

```bash
python -m pip install -e ".[all]"
```

This installs `PyYAML`, `numpy` and `pysam`.

| Extra | Installs | Needed for |
| :--- | :--- | :--- |
| *(none)* | `PyYAML`, `numpy` | `validate`, `stats`, `qc4`, `qc5`, `report` |
| `vcf` | `pysam` | QC1's variant score and QC2's probe extraction |
| `all` | everything above | a real run |
| `dev` | `pytest` | running the test suite |

**`pysam` matters.** Two migrated scripts import it at module level. Without it
those two steps report `SKIPPED` rather than failing — but that means QC1's
variant score and QC2's probe extraction did not run at all.

Install into the interpreter that has the tools. `pgqc` runs its own scripts as
subprocesses with `sys.executable`, so the scripts use whichever interpreter
pgqc was installed under.

Check the install:

```bash
python -m pgqc --version
pgqc --version          # the console script works too
pgqc --help
```

## External tools

`pgqc` does not bundle any external tool. It runs them as subprocesses, so they
must be on `PATH` or named in the config's `tools:` section. A missing tool is
reported as `SKIPPED` with its name, never as a crash and never as a pass.

### Which module needs which tool

| module | external tools |
| :--- | :--- |
| `prepare` | `vg`, `odgi`, `bgzip`, `tabix`, `sourmash` |
| `stats` | none |
| `qc1` | `vg`, `samtools`, `sourmash`, `sylph` (+ `pysam`) |
| `qc2` | `vg`, `samtools`, `gx`, `run_gx` (+ `pysam`) |
| `qc3` | `vg`, `samtools`, `sourmash`, `kmc`, `kmc_tools` |
| `qc4`, `qc5`, `report` | none |

`bgzip` and `tabix` ship with `htslib`, so installing `samtools` usually
provides them. `gx` and `run_gx` come from the FCS-GX distribution.

### Pointing at a tool by path

```yaml
tools:
  vg: /opt/vg-1.78/vg
  gx: /opt/fcs-gx/dist/gx
  run_gx: /opt/fcs-gx/dist/run_gx
```

A value may be a command name or an absolute path. Anything not listed uses the
command of the same name from `PATH`.

## Databases

None is downloaded by `pgqc` — the FCS-GX database alone is 464 GiB, and most
clusters have no outbound access. Each is configured by path, and the version
actually used is recorded in every report.

```bash
pgqc db list      # what each database is for, and how large it is
pgqc db check     # which are configured and present
pgqc db download <name>   # prints provenance and placement; fetches nothing
```

| Database | Used by | Size |
| :--- | :--- | :--- |
| Sylph GTDB r232 | `qc1` (prokaryotes) | ~19 GB |
| Sylph eukaryotic | `qc1` (eukaryotes) | — |
| Sylph viral (off by default) | `qc1` (viruses) | 170 MB |
| NCBI taxdump | `validate`, `qc1`, `qc2` | ~500 MB |
| FCS-GX database | `qc2` | **464 GiB** |
| UniVec | `qc2` | small |
| Species genome sizes | `qc4` | small |

Two details that bite:

* **`databases.univec` takes the FASTA**, not a pre-built index — `pgqc` builds
  the index itself on first use.
* **The genome-size table must be plain text.** NCBI ships
  `species_genome_size.txt.gz`; decompress it first.

## Not needed

The report is self-contained HTML with inline CSS and JS: no plotting library,
no CDN, no network access at view time.

## Next

[Quick start](quickstart.md) — build a small dataset and run the pipeline
against it.
