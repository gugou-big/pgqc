# Quick start

## Run the examples

Install PGQC with the optional dependencies and configure the [external tools and databases](deployment.md). The examples use real programs, including FCS-GX. The database and memory requirements still apply to a small input.

In Bash, set the paths for your machine. The installed package includes the two source fragments. Set the data directory to the external databases described in the deployment guide. The code directory contains the versioned `vg` executable. The FCS-GX distribution contains `gx` and `run_gx`.

```bash
DATA=/path/to/data
CODE=/path/to/code
GX_DIST=/path/to/fcs-gx/dist
example_args=(--bundled --data-dir "$DATA" --code-dir "$CODE" --gx-dist "$GX_DIST")
EX="$PWD/example_clean"
pgqc-example "${example_args[@]}" --variant clean --outdir "$EX"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4)
pgqc validate "${common[@]}"
pgqc run "${common[@]}"
pgqc-check-example --variant clean --require-preflight --outdir "$EX/out"
```

Each command should return 0 on the clean control. Open `$EX/out/report.html` to review the run. The generator counts positions from 1 and excludes the end, so the 100 kb example corresponds to `samtools faidx REF chr1:1000000-1099999`.

### Verify the defective variant

Use a fresh directory. The shortened reference gives a preflight warning (1). The full run reports planted failures (2). The final checker should return 0 and write a JSON audit to standard output.

```bash
EX="$PWD/example_defective"
pgqc-example "${example_args[@]}" --variant defective --outdir "$EX"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4)
v=0
pgqc validate "${common[@]}" || v=$?
test "$v" = 1 || exit 1
r=0
pgqc run "${common[@]}" || r=$?
test "$r" = 2 || exit 1
pgqc-check-example --variant defective --require-preflight --outdir "$EX/out"
```

Compare `PLANTED.tsv` with the results. The defective example combines six local defects with a 35 kb foreign insertion and a 58 bp UniVec marker. Check for a formal match on segment 11 in `qc2/adapter_hits.tsv`. The 35 kb insertion tests containment and QC2. Sylph may leave the genus unassigned at that length.

To test genus assignment, provide the full reference and donor panel, replace `--bundled` with `--reference "$DATA/chm13_v2.0.fa" --region chr1:1000000-4000000 --foreign "$DATA/contam_multi_species_chroms.fa" --foreign-length 1000000`, use a new output directory and add `--require-genus Escherichia` to the checker.

The examples use an unedited slice as the containment control. Use an independent target-species reference for a real evaluation.

## With your own graph

### 1. Describe the run

```bash
pgqc init --force      # writes pgqc-metadata.yaml and pgqc-config.yaml
```

Edit the metadata to name your graph, reference and samples — see
[Metadata](metadata.md). At minimum:

```yaml
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: my-graph.gfa
  file_format: gfa
  path_lines: P              # P | W | None
  reference:
    name: CHM13              # omit when the graph has no reference path
naming:
  scheme: pansn              # SAMPLE#HAP#CONTIG
samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
```

### 2. Point at the databases

In the config:

```yaml
databases:
  taxdump: /data/ncbi_taxonomy
  sylph_gtdb: /data/gtdb-r232-c200-dbv2.syl2db
  sylph_euk: /data/euk_db.syldb
  fcs_gx: /data/all.gxi
  univec: /data/univec_db/UniVec.fa
  genome_size: /data/species_genome_size.txt
```

Relative paths resolve against the directory holding the config file, so a
config can be moved with its data.

### 3. Validate, then run

```bash
pgqc validate --metadata pgqc-metadata.yaml --config pgqc-config.yaml --outdir out
pgqc run      --metadata pgqc-metadata.yaml --config pgqc-config.yaml --outdir out
```

To stop before the expensive steps:

```bash
pgqc run --metadata pgqc-metadata.yaml --config pgqc-config.yaml --outdir out --until qc5
```

The pipeline order is `prepare → stats → qc4 → qc5 → qc1 → qc2 → qc3`, so
`--until qc5` already leaves out the two steps that need the large databases
(`qc1` and `qc2`). The report is still written, and the modules past that point
are listed as not run rather than silently dropped.

### 4. Re-running

`--resume` reuses completed results when the recorded parameters, input file sizes, modification times and required outputs still agree. A new prepare invalidates downstream checks. Use `--force` if a database, tool or input was replaced without a detectable change. A partial `run` excludes results from earlier runs of omitted steps. Standalone `report` reads the module files present in the directory.

## Exit codes

| code | meaning |
| :--- | :--- |
| 0 | At least one `PASS` and all other checks `PASS` or `NA` |
| 1 | At least one `WARN` and no `FAIL` |
| 2 | At least one `FAIL`, including tool failures or crashes recorded by a module |
| 3 | Startup error such as invalid metadata or configuration |
| 4 | No `WARN` or `FAIL` and at least one `SKIPPED`, only `NA` or no results |

Independent QC modules continue after a QC `FAIL` by default. Use `--stop-on-fail` to stop at the first QC failure. Check `logs/` for execution errors.
