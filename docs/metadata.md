# Metadata

The metadata file describes **what you are submitting**: the species, the
graph, how its paths are named, and which samples it contains. Every command
except `report` and `db` takes `--metadata`.

`pgqc init` writes a commented example. Paths in it are resolved against the
directory holding the metadata file, so it can live next to the data.

## Minimal example

```yaml
schema_version: 1

species:
  name: Homo sapiens
  taxid: 9606

graph:
  file: my-graph.gfa
  file_format: gfa          # auto | gfa | vg | gbz | odgi | rgfa
  path_lines: P             # P | W | None  (required when file_format is gfa)
  reference:                # omit entirely when the graph has no reference path
    name: CHM13
    fasta: chm13_v2.0.fa    # optional; used to verify the reference path length

naming:
  scheme: pansn             # pansn | custom

samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
    assembly:               # optional; needed by qc3
      "1": HG01106_h1.fa
      "2": HG01106_h2.fa
```

`species.name` and `species.taxid` are required — the taxid is what QC2's
taxonomic ranks and the FCS-GX division are derived from.

## Path naming

The graph's path names are how samples are found. Two schemes:

**`pansn`** — `SAMPLE#HAP#CONTIG`, with the reference carrying HAP `0`:

```
CHM13#0#chr10        -> sample CHM13, hap 0, contig chr10   (the reference)
HG01106#1#chr10      -> sample HG01106, hap 1
```

**`custom`** — a regular expression with named groups. `hap` may be absent, in
which case every path of a sample is treated as one haplotype labelled `1`:

```yaml
naming:
  scheme: custom
  regex: '^(?P<sample>[^_]+)_(?P<hap>\d+)_(?P<contig>.+)$'
```

The naming rule is applied in exactly one place (`pgqc.naming`), so a graph
cannot be parsed one way by `validate` and another by `qc3`.

### Assembly file names

QC3 compares each declared assembly against the matching graph haplotype. The
convention is `<SAMPLE>_h<HAP>.fa`, and `assembly:` in the metadata names the
file explicitly — so the graph's PanSN path names and the FASTA file names do
not have to agree in any particular way.

## Samples

Two ways to list them.

**Inline** — as above. `assembly:` may be a mapping of haplotype to file, or a
single path (taken as haplotype `1`).

**In a TSV** — better for many samples:

```yaml
samples_file: samples.tsv
```

The free-form table has a header and these columns:

| column | required | meaning |
| :--- | :--- | :--- |
| `sample` | yes | sample name as it appears in the graph |
| `ploidy` | no | integer |
| `haplotypes` | no | comma-separated, e.g. `1,2` |
| `assembly` | no | `1=mat.fa;2=pat.fa`, or a single path for haplotype 1 |
| `biosample_accession` | no | submission only |
| `haplotype_bioproject` | no | submission only |

A three-column manifest with `biosample_accession`, `pansn_name` and
`assembly_accession` (the v2 submission spec) is also accepted; it is detected
by the `pansn_name` header.

The v2 spelling `samples: {file: samples.tsv}` works as well as `samples_file:`.

## Excluded contigs

```yaml
excluded:
  organelle_contigs: [chrM, MT, chrC, CP]
  sex_chromosomes: [chrX, chrY]
  unplaced_prefixes: [HLA-, chrUn_]
```

`unplaced_prefix` (singular) is accepted as an older spelling.

## Graph file fields

| key | meaning |
| :--- | :--- |
| `file` | **required** — the graph |
| `file_format` | `auto` (default) \| `gfa` \| `vg` \| `gbz` \| `odgi` \| `rgfa` |
| `path_lines` | `P` \| `W` \| `None` — required when `file_format` is `gfa` |
| `compression` | `none` \| `gzip` \| `bgzip` |
| `file_md5` | 32 hex digits; submission only |
| `build_method`, `build_version`, `build_parameters`, `toolchain` | provenance, recorded in the report |
| `gbz_index` | index accompanying a GBZ |
| `deconstruct_vcf`, `deconstruct_vcf_md5` | a VCF you already have |
| `clip` | whether the graph was clipped |

`file_format` is a declaration; the file itself decides. If the two disagree,
`validate` warns and uses what it detected — except that `gfa` covers all three
text shapes (`gfa1.0`, `gfa1.1`, `rgfa`).

`format:` is accepted as an older spelling of `file_format:`.

## Reference

```yaml
graph:
  reference:
    name: CHM13
    fasta: chm13_v2.0.fa
    fasta_md5: 09de5349...      # submission only
```

Omit the block (or set `name: null`) when the graph has no reference path. That
is not a degraded mode: the pipeline branches on it, and QC2 falls back to merge
mode, which is less sensitive — so the report says so rather than pretending the
two are equivalent.

An rGFA has no declared reference name, but its rank-0 backbone *is* the
reference, and `validate` reconstructs it.

## Submission block

For a GWH batch submission, add a `submission:` block and `validate` checks the
submission fields too. Without it, submission completeness is reported as `NA`,
not as a pass.

```yaml
submission:
  assembly_type: pan genome
  assembly_level: "2"
  sequencing_technology: "PacBio; Illumina HiSeq 4000"
  sequencing_depth: "42.0; 120"
```

`pgqc validate --emit-gwh-tsv` prints the 38-column table (one row per
haplotype); `--gwh-out FILE` writes it instead. That formats what the metadata
declares — it is not a QC verdict.

## What `validate` checks

Only structure is checked when the file is loaded. `pgqc validate` is what
checks the metadata against reality:

* the species and taxid resolve in the taxdump;
* the graph exists, its format is recognisable, and vg/odgi will accept it;
* the naming rule parses the graph's paths, and every declared sample is there;
* the declared reference is in the graph, and its length matches the reference
  FASTA;
* declared assemblies exist and are non-empty;
* the databases this run will actually read are configured and present.

## Next

[Configuration](configuration.md) — thresholds, tool paths and database paths.
