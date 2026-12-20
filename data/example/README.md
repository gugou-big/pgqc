# pgqc example dataset

A small dataset built from a **real reference region**, meant to be run with the
real tools and the real databases configured. The point is to show, with data
small enough to read by eye, what each pgqc command takes as input, which
parameters it exposes and what it writes.

A run in which everything is SKIPPED teaches nothing about the steps, so this
example deliberately does **not** try to avoid the external tools. Set them up
first: see [`docs/DEPLOY.md`](../../docs/DEPLOY.md).

## Generate

```bash
cd /disk/gulin/guoxin/code/pgqc

python3 data/example/make_example.py \
    --outdir    /disk/gulin/guoxin/result/example \
    --reference /disk/gulin/guoxin/data/chm13_v2.0.fa \
    --region    chr1:1000000-1100000 \
    --data-dir  /disk/gulin/guoxin/data \
    --code-dir  /disk/gulin/guoxin/code \
    --gx-dist   /home1/gulin/code/fcs-gx/dist \
    --variant   clean
```

| option | meaning |
| :--- | :--- |
| `--outdir` | where to write the dataset |
| `--reference` | reference FASTA to slice (plain or `.gz`) |
| `--region` | `contig:start-end`, 1-based, **end exclusive** — identical to `samtools faidx` |
| `--contig` / `--length` | alternative to `--region`: the first N bp of a contig |
| `--data-dir` | server data directory; written into `config.yaml` as absolute paths |
| `--code-dir` | directory holding the versioned `vg` binary → `config.yaml` `tools.vg` |
| `--gx-dist` | FCS-GX `dist` directory holding `gx` and `run_gx` → `config.yaml` `tools.gx` / `tools.run_gx` |
| `--foreign` | contaminant panel FASTA, used to plant the QC1/QC2 defect (defective variant only) |
| `--foreign-species` | which record to draw the insert from (default `Escherichia_coli`) |
| `--foreign-length` | bp of foreign sequence to plant (default 20000) |
| `--variant` | `clean` or `defective` |
| `--seed` | seed for the planted variants (default `20261218`) |

**`--code-dir` and `--gx-dist` matter.** Neither `vg` nor `gx` is on `PATH` on
the reference server — `vg` is a versioned binary under `code/` and the FCS-GX
binaries live in `dist/`. Without them `prepare` reports `vg not found on PATH`
and skips the GBZ graph, the deconstruct VCF and the haplotype extraction, so
QC1's variant score, QC2's probe mode and all of QC3 never run. `validate`
records the resolved tool versions in `logs/<module>.run.json`; check that
`vg` and `gx` are not `null` there before trusting a run.

Standard library only, and deterministic: the same reference, region and seed
give byte-identical files.

## What it builds

A 100 kb slice of CHM13 chr1 as a variation graph with two bubbles: one SNP and
one 30 bp insertion. Segment ids are integers and every walk step carries an
orientation, because `odgi` parses segment names with `stol` and `vg` requires
the `+`/`-` terminator — a file missing either is rejected by `prepare`.
`pgqc validate` now checks both rules, so that failure is reported in seconds
rather than hours into a run.

| segment | content | length |
| :--- | :--- | ---: |
| `1` | shared | ~44.9 kb |
| `2` / `3` | SNP reference / alternate allele | 100 |
| `4` | shared | ~29.9 kb |
| `5` / `6` | reference / insertion allele | 100 / 130 |
| `7` | shared | ~24.9 kb |

Paths are PanSN (`SAMPLE#HAP#CONTIG`, reference carries HAP 0):

| path | walk | note |
| :--- | :--- | :--- |
| `CHM13#0#chr1` | `1+,2+,4+,5+,7+` | reference |
| `HG1#1#chr1` | `1+,3+,4+,6+,7+` | SNP alt + insertion |
| `HG1#2#chr1` | `1+,2+,4+,5+,7+` | reference-like |
| `HG2#1#chr1` | `1+,2+,4+,5+,7+` | reference-like |
| `HG2#2#chr1` | `1+,3+,4+,5+,7+` | SNP alt only |

Files written:

| file | what it is |
| :--- | :--- |
| `graph.gfa` | the graph, GFA 1.0 with P lines |
| `reference.fa` (+ `.fai`) | the reference path, i.e. the sliced region |
| `HG1_h1.fa`, `HG1_h2.fa` (+ `.fai`) | HG1's two haplotypes |
| `metadata.yaml` | species, graph, naming scheme, samples |
| `config.yaml` | the real databases and tools, plus two example-only values |
| `taxdump/` | real NCBI lineage of *Homo sapiens*, cut to the 32 nodes a run touches |
| `genome_size.tsv` | **example-sized** range (see below) |
| `PLANTED.tsv` | what was planted, and which step should notice |

### Two values are example-only

Both are marked in the generated `config.yaml`:

* **`databases.genome_size`** — the NCBI table puts *Homo sapiens* at
  2.7–3.4 Gb, which a 100 kb slice can never reach, so every sample would FAIL
  and the step would teach nothing. The example ships a range sized for the
  slice. Point it at
  `/disk/gulin/guoxin/data/species_genome_size.txt` to see the honest result for
  a slice instead.
* **`qc1.scaled`** — the default `scaled=30000` needs a 60 Mb sample to reach
  2,000 hashes; a 100 kb sample would be flagged for a sketch that is too small.
  The example lowers it so the sketch means something. A real run uses the
  default.

Everything else — sylph databases, FCS-GX, UniVec, taxdump, the external
containment reference — is the production path, so the run exercises the same
code a real submission would.

## Run it, step by step

`--outdir` is the same for every command; each module writes
`<outdir>/<module>/` and its logs to `<outdir>/logs/`.

```bash
META=/disk/gulin/guoxin/result/example/metadata.yaml
CFG=/disk/gulin/guoxin/result/example/config.yaml
OUT=/disk/gulin/guoxin/result/example/out
```

### 1. `pgqc validate` — pre-flight, seconds

```bash
pgqc validate --metadata $META --config $CFG --outdir $OUT
```

* **Reads** `metadata.yaml`, the graph, the declared reference and assemblies,
  the taxdump, and every database the run will need.
* **Options** `--skip-resources` (skip the memory/disk/time estimate),
  `--emit-gwh-tsv` / `--gwh-out` (print or write the 38-column GWH table).
* **Writes** `<outdir>/validate/summary.json`, `validate/report.html`.
* **Reports** `VALIDATE.GRAPH.CONFORMANCE` (is the GFA readable by vg/odgi),
  `VALIDATE.REFERENCE.LENGTH`, `VALIDATE.SAMPLES.SET`, `VALIDATE.DB.*`.

Stop here if it FAILs: everything downstream assumes this passed.

### 2. `pgqc prepare` — unify formats, extract haplotypes, build sketches

```bash
pgqc prepare --metadata $META --config $CFG --outdir $OUT
```

* **Reads** the graph, the reference FASTA.
* **Needs** `vg`, `odgi`, `bgzip`, `tabix`, `sourmash`.
* **Options** `--keep-fa` (keep the extracted haplotype FASTAs), `--no-vcf`
  (skip the deconstruct VCF), `--sketch-only`, `--rgfa-walks`.
* **Writes** `graph.p.gfa`, `graph.gbz`, `graph.og`, `graph.pb`,
  `graph.deconstruct.vcf.gz` (+ `.tbi`), `paths.tsv`, `haplotypes/<stem>.fa`,
  `sigs/<stem>.sig`.

Everything after this reads `prepare`'s products, not the original graph.

### 3. `pgqc stats` — graph statistics, topological hard checks

```bash
pgqc stats --metadata $META --config $CFG --outdir $OUT
```

* **Needs** no external tool.
* **Checks** total length, N50, isolated nodes, self-loop fraction, max degree,
  `*` sequences without `LN:i:`.
* **Thresholds** `stats.topology.*` in the config.

### 4. `pgqc qc4` / `pgqc qc5` — genome size, abnormally short sequences

```bash
pgqc qc4 --metadata $META --config $CFG --outdir $OUT
pgqc qc5 --metadata $META --config $CFG --outdir $OUT --short-threshold 200
```

* **Need** no external tool; `qc4` reads the genome-size table.
* **`qc5` option** `--short-threshold` (default 200 bp).
* **`qc4` writes** `report_ploidy<ploidy>.txt`.

### 5. `pgqc qc1` — is every sample the declared species?

```bash
pgqc qc1 --metadata $META --config $CFG --outdir $OUT --rank-level genus
```

* **Needs** `vg`, `samtools`, `sourmash`, `sylph`, and `pysam`.
* **Reads** `qc1.reference_fasta` — an **external** assembly of the declared
  species. Never the graph's own reference: containment of a sample in the
  pangenome that contains it is circular and always ~1.0.
* **Options** `--rank-level {genus,species,family}` (default genus), `--top-k`,
  `--skip-taxid TAXID` (repeatable).
* **Steps** reference-path check → VCF variant score → containment → sylph on
  the flagged samples only.
* **Writes** `qc1_ref_check.txt`, `qc1_vcf_score.txt`, `qc1_containment.tsv`,
  `flagged_samples.txt`, `qc1_species.tsv`.

Ranking is by abundance; ANI only breaks near-ties (`qc1.ani_tiebreak_pp`,
default 1.0 percentage point). ANI as a primary key is wrong — it saturates at
100 and says nothing about amount.

### 6. `pgqc qc2` — foreign contamination

```bash
pgqc qc2 --metadata $META --config $CFG --outdir $OUT --mode probe --probe-length 5000
```

* **Needs** `vg`, `samtools`, `gx`, `run_gx`, `pysam`.
* **Options** `--mode {probe,merge}`, `--probe-length BP` (default 5000),
  `--probe-mode {allele,haplotype}`, `--min-rank` (default `cross_phylum`),
  `--thresholds YAML`.
* **Steps** probes from the deconstruct VCF → `gx split-fasta | gx align` →
  `gx taxify` → intervals; plus the UniVec adapter screen on `graph.p.gfa`.
* **Writes** `probes.fa.gz`, `probes.meta.tsv.gz`, `gx_hits.tsv`,
  `gx_out_report.tsv`, `clusters.tsv`, `intervals.tsv`, `samples.tsv`,
  `summary.txt`, `adapter_hits.tsv`.
* **Note** FCS-GX is only fast when the whole ~470 GiB database is resident in
  memory. `docs/DEPLOY.md` §5.3 explains what to check before starting.

### 7. `pgqc qc3` — graph vs assembly consistency

```bash
pgqc qc3 --metadata $META --config $CFG --outdir $OUT --score-engine hybrid
```

* **Needs** `vg`, `samtools`, `sourmash`, `kmc`, `kmc_tools`.
* **Reads** the assemblies named in `metadata.yaml` (`<SAMPLE>_h<HAP>.fa` by
  convention) and `prepare`'s haplotype FASTAs.
* **Option** `--score-engine {hybrid,kmc,sourmash}`; `hybrid` scores first and
  only sends samples below the pass threshold to KMC.
* **Gate** the length ratio must fall in `[0.5, 2.0]` before any sequence
  comparison runs; above 1.5 warns that a merged diploid is plausible.
* **Writes** per `<stem>`: `*.qc3_score.tsv`, `*.graph_only_kmers.txt`,
  `*.asm_only_kmers.txt`, `*.graph_only_regions.bed`, `*.asm_only_regions.bed`,
  `*.mismatch_summary.tsv`, `*.per_contig.tsv`.

### 8. `pgqc report` — aggregate

```bash
pgqc report --outdir $OUT --max-table-rows 500
```

* **Reads only** what the modules wrote; runs no QC, needs no metadata.
* **Writes** `<outdir>/summary.json`, `<outdir>/report.html` (self-contained,
  bilingual, no CDN), and `<outdir>/<module>/report.html`.

Or run everything in order:

```bash
pgqc run --metadata $META --config $CFG --outdir $OUT
```

`--until MODULE` stops early; the report is still written and the modules past
that point are listed as not run. `--skip MODULE` leaves a module out.
**A `FAIL` does not stop the run**: every QC point is an independent verdict,
so the pipeline continues and reports each one as it is. `--stop-on-fail`
restores the old behaviour. `--resume` is on by default: a module already
finished with unchanged parameters is skipped, and changing a parameter
invalidates it.

## The `defective` variant

```bash
python3 data/example/make_example.py \
    --outdir    /disk/gulin/guoxin/result/example_defective \
    --reference /disk/gulin/guoxin/data/chm13_v2.0.fa \
    --foreign   /disk/gulin/guoxin/data/contam_multi_species_chroms.fa \
    --region    chr1:1000000-1100000 \
    --data-dir  /disk/gulin/guoxin/data \
    --code-dir  /disk/gulin/guoxin/code \
    --gx-dist   /home1/gulin/code/fcs-gx/dist \
    --variant   defective
```

Eight defects, one per QC point, each planted in exactly one place so a
reported problem is attributable. `PLANTED.tsv` records them:

| planted | where | meant to exercise |
| :--- | :--- | :--- |
| segment `8` in no link and no path | `graph.gfa` | `stats` isolated nodes |
| self-loop on segment `7` | `graph.gfa` | `stats` self-loop fraction |
| reference FASTA 10% shorter | `reference.fa` | `validate` reference length |
| `HG3#1#chr1` is 150 bp | `graph.gfa` | `qc5` short sequence |
| HG3 haploid size is 150 bp | `metadata.yaml` | `qc4` genome size |
| `HG1_h1.fa` holds both HG1 alleles | `HG1_h1.fa` | `qc3` length ratio |
| 20 kb of *E. coli* as segment `10` on `HG2#2` | `graph.gfa` | `qc1` containment, `qc2` foreign sequence |

The foreign insert is a real *E. coli* window, not synthetic sequence, and the
generator picks the candidate window with the highest k-mer complexity
(distinct 31-mers per position), refusing anything under 0.85. That matters: a
tandem repeat or a low-complexity tract would be invisible to both the
containment sketch and FCS-GX, so planting one would make QC1 and QC2 look
broken for a reason that has nothing to do with the QC. The chosen window and
its complexity are written into `PLANTED.tsv`.

It is spliced into the graph as segment `10`, linked `4 → 10 → 5` and walked by
`HG2#2`, so it is part of the submitted assembly rather than something appended
to a FASTA afterwards. `HG2_h2.fa` is written to match that path, because QC3
compares the two.

Without `--foreign` the other six defects are still planted and `PLANTED.tsv`
says explicitly that the QC1/QC2 one was not — a dataset whose manifest claims
a defect it does not contain is worse than no defect.

**Check the report against `PLANTED.tsv`**, rather than against expectations:
it states what the generator did, not what pgqc says about it. A step that
does not report its planted defect is worth investigating — either the
threshold does not catch it, or the step did not run.

## Exit codes

| code | meaning |
| :--- | :--- |
| 0 | everything PASS (or NA) |
| 1 | at least one WARN, no FAIL |
| 2 | at least one FAIL |
| 3 | the run itself broke (missing input, tool crash) |
| 4 | every check SKIPPED / NA |

Statuses are only ever PASS / WARN / FAIL / SKIPPED / NA. A check that could
not run is never reported as a pass.
