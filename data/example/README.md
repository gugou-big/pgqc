# PGQC example dataset

A small dataset built from a **real reference region**, meant to be run with the
real tools and the real databases configured. The point is to show, with data
small enough to read by eye, what each pgqc command takes as input, which
parameters it exposes and what it writes.

A run in which everything is SKIPPED teaches nothing about the steps, so this
example deliberately does **not** try to avoid the external tools. Set them up
first: see [`docs/DEPLOY.md`](../../docs/DEPLOY.md).

[Open a real QC report](https://gugou-big.github.io/pgqc/examples/report.html) · [Download the offline report](https://github.com/gugou-big/pgqc/releases/download/v0.2.2/pgqc-report.html)

## Vector screening

The defective graph carries a 58 bp noncoding marker from the UniVec_Core
record NGB00072.2:12-193 (zero-based offsets 8 to 66, end excluded).
It follows segment 10 on HG2 haplotype 2. Use a UniVec FASTA that includes
this record. The checker requires a formal hit spanning all of segment 11.
Incidental hits within the bacterial insert do not satisfy this check.

## Generate from the bundled fragments

The Python wheel and source distribution include two public reference
fragments. The 100,000 bp human sequence is from
[T2T-CHM13v2.0 chromosome 1, NC_060925.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_060925.1),
bases 1,000,000 through 1,099,999. The 35,000 bp donor is from
[*E. coli* K-12 MG1655, NC_000913.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3),
bases 1 through 35,000. These are 1-based inclusive reference coordinates.

```bash
pgqc-example --bundled --outdir example --variant clean --data-dir /srv/pgqc/data
pgqc-example --bundled --outdir example_defective --variant defective --data-dir /srv/pgqc/data
```

If the binaries are outside `PATH`, also set `--code-dir` and `--gx-dist`.
Use a separate output directory for each example. Configure the databases
before running the checks. The bundled fragments are sufficient to generate
the files offline.

## Generate from your own references

```bash
pgqc-example \
    --outdir    "$PWD/example" \
    --reference /srv/pgqc/data/chm13_v2.0.fa \
    --region    chr1:1000000-1100000 \
    --data-dir  /srv/pgqc/data \
    --code-dir  /srv/pgqc/code \
    --gx-dist   /opt/fcs-gx/dist \
    --variant   clean
```

| option | meaning |
| :--- | :--- |
| `--outdir` | where to write the dataset |
| `--reference` | reference FASTA to slice (plain or `.gz`) |
| `--region` | `contig:start-end`, 1-based, **end exclusive** (the example matches `samtools faidx REF chr1:1000000-1099999`) |
| `--contig` / `--length` | alternative to `--region`: the first N bp of a contig |
| `--data-dir` | server data directory; written into `config.yaml` as absolute paths |
| `--code-dir` | directory holding the versioned `vg` binary → `config.yaml` `tools.vg` |
| `--gx-dist` | FCS-GX `dist` directory holding `gx` and `run_gx` → `config.yaml` `tools.gx` / `tools.run_gx` |
| `--foreign` | contaminant panel FASTA, used to plant the QC1/QC2 defect (defective variant only) |
| `--foreign-species` | which record to draw the insert from (default `Escherichia_coli`) |
| `--foreign-length` | bp of foreign sequence to plant (default 35000) |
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
| `HG1_h1.fa`, `HG1_h2.fa`, `HG2_h2.fa` (+ `.fai`) | assemblies for QC3 |
| `external.fa` | original unedited linear slice, used for QC1 containment |
| `metadata.yaml` | species, graph, naming scheme, samples |
| `config.yaml` | the real databases and tools, and slice-specific settings |
| `taxdump/` | real NCBI lineage of *Homo sapiens*, for inspection. Full QC uses the configured taxdump |
| `genome_size.tsv` | **example-sized** range (see below) |
| `PLANTED.tsv` | what was planted, and which step should notice |

### Settings specific to the small example

Check the generated `config.yaml` before running.

* **`databases.genome_size`** — the NCBI table puts *Homo sapiens* at
  2.7–3.4 Gb, which a 100 kb slice can never reach, so every sample would FAIL
  and the step would teach nothing. The example ships a range sized for the
  slice. Point it at
  `/srv/pgqc/data/species_genome_size.txt` to see the honest result for
  a slice instead.
* **`prepare.sketch_scaled` and `qc1.scaled`** — the default `scaled=30000` needs a 60 Mb sample to reach
  2,000 hashes; a 100 kb sample would be flagged for a sketch that is too small.
  The example sets both scales to 25 for the 100 kb slice. Keep these two settings in sync.

**`qc1.reference_fasta`** points to `external.fa`, the slice before edits. This positive control has the same source as the graph. It can show that the pipeline finds a planted change. Use an independent assembly for a real evaluation. The Sylph, FCS-GX, UniVec and taxonomy databases use the configured production paths.

## Run it, step by step

`--outdir` is the same for every command; each module writes
`<outdir>/<module>/` and its logs to `<outdir>/logs/`.

```bash
META="$PWD/example"/metadata.yaml
CFG="$PWD/example"/config.yaml
OUT="$PWD/example"/out
```

### 1. `pgqc validate` — pre-flight, seconds

```bash
pgqc validate --metadata "$META" --config "$CFG" --outdir "$OUT"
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
pgqc prepare --metadata "$META" --config "$CFG" --outdir "$OUT"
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
pgqc stats --metadata "$META" --config "$CFG" --outdir "$OUT"
```

* **Needs** no external tool.
* **Checks** total length, N50, isolated nodes, self-loop fraction, max degree,
  `*` sequences without `LN:i:`.
* **Thresholds** `stats.topology.*` in the config.

### 4. `pgqc qc4` / `pgqc qc5` — genome size, abnormally short sequences

```bash
pgqc qc4 --metadata "$META" --config "$CFG" --outdir "$OUT"
pgqc qc5 --metadata "$META" --config "$CFG" --outdir "$OUT" --short-threshold 200
```

* **Need** no external tool; `qc4` reads the genome-size table.
* **`qc5` option** `--short-threshold` (default 200 bp).
* **`qc4` writes** `report_ploidy<ploidy>.txt`.

### 5. `pgqc qc1` — is every sample the declared species?

```bash
pgqc qc1 --metadata "$META" --config "$CFG" --outdir "$OUT" --rank-level genus
```

* **Needs** `vg`, `samtools`, `sourmash`, `sylph`, and `pysam`.
* **Reads** `qc1.reference_fasta` — an **external** assembly of the declared
  species. Never the graph's own reference: containment of a sample in the
  pangenome that contains it is circular and always ~1.0.
* **Options** `--top-k` and `--sylph-min-count-correct` (default 1 for
  eukaryotic profiles). QC1 uses a genus-level verdict.
* **Steps** reference-path check → VCF variant score → containment → sylph on
  the flagged samples only.
* **Writes** `qc1_ref_check.txt`, `qc1_vcf_score.txt`, `qc1_containment.tsv`,
  `flagged_samples.txt`, `qc1_species.tsv`.

Ranking uses within-database abundance with ANI as a tie-breaker
(`qc1.ani_tiebreak_pp`, default 1.0 percentage point). A profile percentage
cannot quantify the fraction of inserted bases in the assembly.

### 6. `pgqc qc2` — foreign contamination

```bash
pgqc qc2 --metadata "$META" --config "$CFG" --outdir "$OUT" --mode probe --probe-length 5000
```

* **Needs** `vg`, `samtools`, `gx`, `run_gx`, `pysam`.
* **Options** `--mode {probe,linear}` (`merge` remains a deprecated alias), `--probe-length BP` (default 5000),
  `--probe-mode {allele,haplotype}`, `--min-rank` (default `cross_phylum`),
  `--thresholds TSV`.
* **Steps** probes from the deconstruct VCF → `gx split-fasta | gx align` →
  `gx taxify` → intervals; plus the UniVec adapter screen on `graph.p.gfa`.
* **Writes** `probes.fa.gz`, `probes.meta.tsv.gz`, `gx_hits.tsv`,
  `gx_out_report.tsv`, `clusters.tsv`, `intervals.tsv`, `samples.tsv`,
  `summary.txt`, `adapter_hits.tsv`.
* **Short candidates** go to `adapter_short_candidates.tsv`. Optional
  `--adapter-junction-review` writes `adapter_junction_candidates.tsv`.
* **Linear mode** runs GX independently for each haplotype. See
  `linear_status.tsv`, `linear_intervals.tsv` and `gx_linear/` under `qc2/`.
* **Note** FCS-GX is only fast when the whole ~470 GiB database is resident in
  memory. `docs/DEPLOY.md` §5.3 explains what to check before starting.

### 7. `pgqc qc3` — graph vs assembly consistency

```bash
pgqc qc3 --metadata "$META" --config "$CFG" --outdir "$OUT" --score-engine hybrid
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
pgqc report --outdir "$OUT" --max-table-rows 500
```

* **Reads only** what the modules wrote; runs no QC, needs no metadata.
* **Writes** `<outdir>/summary.json`, `<outdir>/report.html` (self-contained,
  bilingual, no CDN), and `<outdir>/<module>/report.html`.

Or run everything in order:

```bash
pgqc run --metadata "$META" --config "$CFG" --outdir "$OUT"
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
pgqc-example \
    --outdir    "$PWD/example_defective" \
    --reference /srv/pgqc/data/chm13_v2.0.fa \
    --foreign   /srv/pgqc/data/contam_multi_species_chroms.fa \
    --region    chr1:1000000-1100000 \
    --data-dir  /srv/pgqc/data \
    --code-dir  /srv/pgqc/code \
    --gx-dist   /opt/fcs-gx/dist \
    --variant   defective
```

The generator records six local defects and an optional foreign insert with a vector marker in `PLANTED.tsv`.

| planted | where | meant to exercise |
| :--- | :--- | :--- |
| segment `8` in no link and no path | `graph.gfa` | `stats` isolated nodes |
| self-loop on segment `9` | `graph.gfa` | `stats` self-loop fraction |
| reference FASTA 10% shorter | `reference.fa` | `validate` reference length |
| `HG3#1#short` is 150 bp | `graph.gfa` | `qc5` short sequence |
| HG3 total is about 75% of the expected length | `graph.gfa` | `qc4` genome size |
| `HG1_h1.fa` holds both HG1 alleles | `HG1_h1.fa` | `qc3` length ratio |
| 58 bp UniVec marker on segment 11 | `graph.gfa` | `qc2` vector screen |
| 35 kb of *E. coli* as segment `10` on `HG2#2` | `graph.gfa` | `qc1` containment, `qc2` foreign sequence |

The generator selects an unambiguous, high-complexity window from the supplied FASTA. The 35 kb insert takes up 25.9% of the edited 135 kb haplotype. It is spliced into the graph as segment `10`, linked `4 → 10 → 11 → 5` and walked by
`HG2#2`, so it is part of the submitted assembly rather than something appended
to a FASTA afterwards. `HG2_h2.fa` is written to match that path, because QC3
compares the two.

### Check a run against the planted events

Use separate output directories for each variant. The following commands assume Bash and the defective dataset generated above. Run the clean control with `EX="$PWD/example"`, expect both commands to exit 0, and use `--variant clean` for the checker.

```bash
EX="$PWD/example_defective"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4)
validation=0
pgqc validate "${common[@]}" || validation=$?
test "$validation" = 1 || exit 1
result=0
pgqc run "${common[@]}" || result=$?
test "$result" = 2 || exit 1
pgqc-check-example --variant defective --require-preflight --outdir "$EX/out"
```

The checker requires a complete run, real GX products, and the full set of expected findings. It returns 0 on success and writes a JSON audit. In custom reference mode, if `--foreign` is omitted the generator looks for `contam_multi_species_chroms.fa` under `--data-dir`. A missing custom panel or `--no-foreign` produces a partial example, which cannot pass the full check.

QC1 containment and identification are separate outcomes. A 35 kb insert can lower containment enough to fail while Sylph supplies no reliable genus. To test naming as well, generate a fresh dataset using `--region chr1:1000000-4000000 --foreign-length 1000000` with the same source panel. Add `--require-genus Escherichia` to the checker. The result depends on the selected sequence and database version.

## Exit codes

| code | meaning |
| :--- | :--- |
| 0 | one or more PASS, all remaining checks PASS or NA |
| 1 | at least one WARN, no FAIL |
| 2 | at least one FAIL, including a recorded tool failure |
| 3 | startup error such as invalid metadata or configuration |
| 4 | incomplete or no applicable results, with no WARN or FAIL |

Statuses are only ever PASS / WARN / FAIL / SKIPPED / NA. A check that could
not run is never reported as a pass.
