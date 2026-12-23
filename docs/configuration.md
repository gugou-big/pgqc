# Configuration

The config file holds thresholds, tool paths and database paths. It is optional:
every setting has a default, and a run with no `--config` uses them all.

```bash
pgqc init --force     # writes pgqc-config.yaml: the complete set of defaults
```

Only the keys you want to change need to appear in your own file — a partial
file is merged over the defaults, section by section.

## Precedence

1. built-in defaults
2. the YAML file (`--config`)
3. environment variables
4. command-line flags

## Environment overrides

Any leaf can be set from the environment as
`PGQC_<SECTION>_<KEY>` in upper case, built from the *actual* path of the leaf:

```bash
export PGQC_QC2_MIN_RANK=cross_class
export PGQC_STATS_TOPOLOGY_HUB_DEGREE_MAX_DEGREE=64
export PGQC_DATABASES_TAXDUMP=/data/ncbi_taxonomy
```

Only leaves that already exist are read, so a typo cannot invent a setting
nothing uses. Two different paths that map to the same variable name (for
example `a.b_c` and `a_b.c`) produce a warning rather than a silent win.

Environment overrides are taken as written — they are **not** resolved against
the config file's directory.

## Paths

Relative paths in these keys resolve against the directory holding the config
file, so a self-contained dataset can be moved anywhere:

`databases.*`, `qc1.reference_fasta`, `qc1.taxonomy_gtdb`,
`qc1.taxonomy_euk`, `qc1.taxonomy_viral`, `qc2.thresholds`,
`qc2.gx_blast_names_map`, `qc3.alias_map`, `qc4.genome_size_db.tsv`.

Absolute paths are used as written, including a Windows drive path read on
Linux and vice versa.

## Sections

### `resources`

| key | default | meaning |
| :--- | :--- | :--- |
| `threads` | `0` | total thread budget; `0` = `min(nproc, 40)`. Distributed internally so jobs never oversubscribe |
| `tmpdir` | `""` | scratch directory for large intermediates |
| `keep_intermediate` | `false` | keep intermediates after a successful step |

`--threads` and `--tmpdir` on the command line override these.

### `tools`

Each value is a command name or an absolute path. Defaults are the command of
the same name from `PATH`.

| key | default |
| :--- | :--- |
| `vg`, `odgi`, `sourmash`, `sylph`, `samtools` | the command name |
| `kmc`, `kmc_tools`, `bgzip`, `tabix` | the command name |
| `gx`, `run_gx` | the command name |

### `databases`

| key | used by |
| :--- | :--- |
| `taxdump` | `validate`, `qc1`, `qc2` |
| `sylph_gtdb`, `sylph_euk` | `qc1` |
| `sylph_viral` | `qc1` — **empty by default**: viral abundances are normalised inside the viral query, so a virus the target itself carries can outrank the real species |
| `fcs_gx` | `qc2` |
| `univec` | `qc2` — the **FASTA**, not a pre-built index |
| `genome_size` | `qc4` — plain text, not `.gz` |

`validate` only requires the databases a run will actually read: a graph with no
reference path never reaches QC2, so the 464 GiB FCS-GX database is not demanded
for it.

### `prepare`

| key | default | meaning |
| :--- | :--- | :--- |
| `keep_fa` | `false` | keep the extracted haplotype FASTAs |
| `sketch_scaled` | `30000` | sourmash sketch resolution |
| `min_haplotype_len_ratio` | `0.5` | a haplotype shorter than this fraction of the reference is refused |

### `stats.topology`

Each check has a `level` (`FAIL` or `WARN`) and its threshold.

| key | default | meaning |
| :--- | :--- | :--- |
| `isolated_nodes` | `level: FAIL`, `min_count: 1` | nodes in no link and no path |
| `loop_fraction` | `level: WARN`, `max_fraction: 0.05` | self-loop edges as a share of all edges |
| `hub_degree` | `level: WARN`, `max_degree: 32` | undirected degree above this |
| `report_observed` | `true` | include the measured values in the report |

### `qc1`

| key | default | meaning |
| :--- | :--- | :--- |
| `reference_fasta` | `""` | **external** assembly of the declared species, space-separated for several. Empty → containment reports `NA`, never a pass |
| `scaled` | `30000` | sketch resolution |
| `min_sketch_size` | `2000` | hashes below this make the estimate unreliable |
| `pass_threshold` / `warn_threshold` | `0.95` / `0.80` | containment decision |
| `rank_level` | `genus` | level the identification is made at |
| `top_k` | `5` | hits reported per database |
| `ani_tiebreak_pp` | `1.0` | abundance is the primary key; among taxa within this many percentage points the higher ANI wins. `0` disables it |
| `min_ani` | `90.0` | sylph hit filter |
| `exclude_domain` | `Archaea` | dropped from the ranking |
| `keep_uncultured` | `false` | whether GTDB placeholder genera are ranked |
| `taxonomy_gtdb`, `taxonomy_euk`, `taxonomy_viral` | `""` | lineage tables; without them only genome-level hits can be reported |
| `skip_taxids` | `[]` | reserved for compatibility, no filtering |
| `sylph_min_count_correct` | `1` | positive integer for eukaryotes. GTDB and viral screens retain Sylph defaults |
| `vcf_score_warning_threshold` | `0.05` | variant-score warning |
| `ref_check_tolerance_percent` | `0.0` | reference length tolerance |

**The containment reference must not be the graph's own reference.**
Containment of a sample in the pangenome that contains it is circular and
always ≈1.0, so it detects nothing.

`min_sketch_size` was `100000` in the research code, which corresponds to a
3 Gb sample and could never be met by a QC1 sample — the warning fired on every
sample and carried no information. `2000` is a 60 Mb sample and gives the
estimate at the 0.95 boundary a 95% CI half-width of 0.0096, below the 0.01
needed to keep a 5% contaminant separable from a clean sample.

### `qc2`

| key | default | meaning |
| :--- | :--- | :--- |
| `mode` | `probe` | `linear` is available with any graph and automatic without a reference. `merge` aliases `linear` |
| `probe_length` | `5000` | total flanking context in bp, 2500 per side by default, plus the ALT length |
| `probe_mode` | `allele` | `allele` or `haplotype` |
| `block_gap` / `max_block_span` | `10000` / `100000` | variant block grouping |
| `min_rank` | `cross_phylum` | minimum taxonomic distance to report |
| `merge_gap` | `1000` | merge intervals closer than this |
| `report_min_coverage` | `0.5` | taxon coverage of a GX report segment, `cvg_by_tax / seg_len` |
| `min_variant_overlap_bp` | `1000` | minimum bp shared with the variant region |
| `skip_snps` | `true` | do not build probes for SNPs |
| `require_phased` | `true` | enforce phasing in haplotype mode. Allele mode uses sample membership |
| `gx_division` | `""` | explicit FCS-GX division, e.g. `anml:primates`. Empty → derived from `species.taxid` |
| `gx_blast_names_map` | `""` | FCS-GX's `blast_names_mapping.tsv`, used by that derivation |
| `adapter_match_mode` | `tiered` | `exact` or `tiered`; an exact scan only finds an adapter copied without a single substitution |
| `adapter_tiers` | `50:0.98,100:0.94,200:0.90` | tiered identity thresholds by hit length |
| `adapter_short_review` | `true` | if tiers start at 50 bp, separately review short exact hits |
| `adapter_short_min` | `28` | minimum length (20–49 bp) for both segment and link review. Lower values admit more background matches |
| `adapter_junction_review` | `false` | also check one explicit 0M link at a time, requires short review |
| `vector_min_hits` / `vector_min_run` | `5` / `0` | exact mode only |
| `thresholds` | `""` | optional per-rank TSV |

When `gx_division` is empty the division is derived the way `run_gx` derives it
from `--tax-id`: the gx database's own `blast_div` table first, then the NCBI
taxdump's `division.dmp` (only unambiguous divisions are mapped), then a
built-in fallback. If none works, QC2 reports `SKIPPED` rather than asserting a
wrong direction. The source is recorded in the metrics.

The default `cross_phylum` scope includes cross-domain, cross-kingdom and cross-phylum calls. Sensitivity to close relatives is limited. The exploratory scopes `cross_order`, `within_order` and `within_family` return NA on an empty screen.

#### Per-rank QC2 thresholds

Set `qc2.thresholds` or pass `pgqc qc2 --thresholds` a tab-separated file. These rows reproduce the built-in gates for the default scope.

```tsv
rank	min_length	min_coverage	min_score	min_variant_overlap_bp	min_hit_coverage
cross_domain	300	0.5	0	1000	0.01
cross_kingdom	200	0.5	0	1000	0.02
cross_phylum	200	0.5	0	1000	0.02
```

- `min_length` is the minimum hit or report segment length in bp. A positive `min_score` excludes missing scores. Zero disables the score filter.
- `min_coverage` measures taxon coverage of a report segment. `min_hit_coverage` measures a single raw hit as a fraction of the full probe. For compatibility, omitting that column or leaving it blank sets both fractions to `min_coverage`. A 1 kb hit on a probe with 5 kb of flanks spans about 16.7% of the probe. A shared fraction of 0.5 would remove it.
- `min_variant_overlap_bp` counts bases inside the variant region. Hits must also pass the identity, repeat and clustering filters. An allele shorter than the overlap gate cannot supply enough evidence.
- Rows override global coverage and overlap gates for the listed ranks. To change only report coverage, use `qc2.report_min_coverage` and omit the TSV. A table does not extend the `min_rank` scope.
- Sample intervals are projections onto the reference. Check the probe ID, carrier and within-probe coordinates in `clusters.tsv` before locating boundaries in the assembly.

### `qc3`

| key | default | meaning |
| :--- | :--- | :--- |
| `score_engine` | `hybrid` | `hybrid` \| `kmc` \| `sourmash`. Hybrid scores first and sends only samples below the pass threshold to KMC |
| `graph_vs_assembly` | `0.9` | pass threshold for assembly-in-graph containment |
| `warn_threshold` / `fail_threshold` | `0.8` / `0.5` | below `fail_threshold` the inputs share almost nothing — localisation is skipped as meaningless |
| `length_ratio_min` / `length_ratio_max` | `0.5` / `2.0` | the length gate, before any sequence comparison |
| `diploid_suspect_ratio` | `1.5` | inside the gate but above this warns that a merged diploid is plausible |
| `localize_on_low_score` | `false` | force localisation below the fail threshold |
| `pair_mode` | `independent` | `paired` slices the graph paths out of the assembly so mismatches are attributable |
| `k` | `31` | k-mer size |
| `window` / `min_density` | `1000` / `5` | mismatch interval calling |
| `max_diff_kmers` | `100000000` | refuse to localise above this |
| `kmc_mem_gb` | `64` | KMC memory budget |
| `per_job_threads` | `8` | threads per KMC job |
| `alias_map` | `""` | contig name aliases |
| `within_graph` | `null` | **not implemented**; setting it reports `NA` |

QC3 runs sequentially by design: the whole thread budget goes to KMC and the
localiser rather than being split across samples. Whether sample-level
parallelism helps depends on numbers that need a real run — see
[Performance](PERFORMANCE.md).

### `qc4`

```yaml
qc4:
  genome_size_db:
    backend: tsv        # only 'tsv' is implemented
    tsv: /data/species_genome_size.txt
```

`databases.genome_size` is used when `qc4.genome_size_db.tsv` is empty. The
table is NCBI's `species_genome_size.txt`: six tab-separated columns
(`species_taxid`, `min_ungapped_length`, `max_ungapped_length`,
`expected_ungapped_length`, `number_of_genomes`, `method_determined`), `#`
starts a comment. It must be decompressed.

### `qc5`

| key | default | meaning |
| :--- | :--- | :--- |
| `short_threshold_bp` | `200` | paths shorter than this are reported |
| `min_depth` | `null` | not used by the current implementation |

The default has no calibration behind it; it is a convention, and `--short-threshold`
overrides it.

### `report`

| key | default | meaning |
| :--- | :--- | :--- |
| `lang` | `en` | `en` or `zh`; the report's toggle switches at view time regardless |
| `max_table_rows` | `500` | rows per page in the HTML tables |

## Provenance

Several sections carry a `provenance` block recording where the thresholds came
from, on what data, and what the caveat is. It is copied into the report, so a
result can be read together with the assumptions behind it. Keep it when you
change a threshold, or replace it with your own.
