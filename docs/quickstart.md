# Quick start

Two ways in: a tiny generated dataset that shows every step, or your own graph.

## With the example dataset

The example is built from a **real reference region** and is meant to run with
the real tools and databases configured — a run where everything is skipped
teaches nothing. Set the tools and databases up first ([Deployment](deployment.md)).

```bash
python3 data/example/make_example.py \
    --outdir    /tmp/pgqc_example \
    --reference /path/to/chm13_v2.0.fa \
    --region    chr1:1000000-1100000 \
    --data-dir  /path/to/data \
    --variant   clean
```

`--region` is 1-based with an **exclusive** end, exactly like
`samtools faidx chr1:1000000-1100000`. The generator writes a small variation
graph (two bubbles: one SNP, one 30 bp insertion), the reference and sample
FASTAs, a metadata file, a config pointing at the real databases, and a real
NCBI lineage subset for *Homo sapiens*.

Then:

```bash
META=/tmp/pgqc_example/metadata.yaml
CFG=/tmp/pgqc_example/config.yaml
OUT=/tmp/pgqc_example/out

pgqc validate --metadata $META --config $CFG --outdir $OUT
pgqc run      --metadata $META --config $CFG --outdir $OUT
```

`validate` takes seconds and should pass before anything else runs.

Open `$OUT/report.html` when it finishes.

### Seeing what a problem looks like

```bash
python3 data/example/make_example.py \
    --outdir /tmp/pgqc_example_defective \
    --reference /path/to/chm13_v2.0.fa \
    --region chr1:1000000-1100000 \
    --variant defective
```

This plants six defects, each in exactly one place, and records them in
`PLANTED.tsv`. Check the report against that file rather than against
expectations: it states what the generator did, not what pgqc says about it.

`data/example/README.md` walks through every command's inputs, parameters and
outputs on this dataset.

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

`--resume` is on by default: a module already finished with unchanged
parameters is skipped. Changing a parameter invalidates it and everything
downstream. `--force` recomputes everything.

## Exit codes

| code | meaning |
| :--- | :--- |
| 0 | everything `PASS` (or `NA`) |
| 1 | at least one `WARN`, no `FAIL` |
| 2 | at least one `FAIL` |
| 3 | the run itself broke (missing input, tool crash) |
| 4 | every check `SKIPPED` / `NA` |

A `FAIL` in one QC module stops the modules after it, but the report is still
written — an incomplete run should look incomplete.
