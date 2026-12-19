# 元信息

元信息文件描述**你要提交什么**：物种、图、路径如何命名、包含哪些样本。除 `report` 和 `db` 外，每个命令都接受 `--metadata`。

`pgqc init` 会写出一份带注释的示例。文件里的路径相对于**元信息文件所在目录**解析，所以它可以和数据放在一起。

## 最小示例

```yaml
schema_version: 1

species:
  name: Homo sapiens
  taxid: 9606

graph:
  file: my-graph.gfa
  file_format: gfa          # auto | gfa | vg | gbz | odgi | rgfa
  path_lines: P             # P | W | None（file_format 为 gfa 时必填）
  reference:                # 图没有参考路径时整块省略
    name: CHM13
    fasta: chm13_v2.0.fa    # 可选；用于核对参考路径长度

naming:
  scheme: pansn             # pansn | custom

samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
    assembly:               # 可选；qc3 需要
      "1": HG01106_h1.fa
      "2": HG01106_h2.fa
```

`species.name` 与 `species.taxid` 必填——QC2 的分类阶元和 FCS-GX division 都由 taxid 推导。

## 路径命名

样本是靠图里的路径名找到的。两种方案：

**`pansn`** —— `SAMPLE#HAP#CONTIG`，参考的 HAP 为 `0`：

```
CHM13#0#chr10        -> 样本 CHM13，hap 0，contig chr10（参考）
HG01106#1#chr10      -> 样本 HG01106，hap 1
```

**`custom`** —— 带命名分组的正则。`hap` 可以缺省，此时该样本的所有路径视为标号为 `1` 的一个单倍体：

```yaml
naming:
  scheme: custom
  regex: '^(?P<sample>[^_]+)_(?P<hap>\d+)_(?P<contig>.+)$'
```

命名规则只在一处实现（`pgqc.naming`），所以不会出现 `validate` 按一种方式解析、`qc3` 按另一种方式解析的情况。

### 组装文件名

QC3 把每个声明的组装与对应的图单倍体做比较。约定是 `<SAMPLE>_h<HAP>.fa`，而元信息里的 `assembly:` 显式写文件名——所以图里的 PanSN 路径名和 FASTA 文件名不必遵循同一种写法。

## 样本

两种列法。

**内联** —— 如上。`assembly:` 可以是「单倍体 → 文件」的映射，也可以是单个路径（视为单倍体 `1`）。

**写在 TSV 里** —— 样本多时更省事：

```yaml
samples_file: samples.tsv
```

自由格式表带表头，列如下：

| 列 | 必填 | 含义 |
| :--- | :--- | :--- |
| `sample` | 是 | 样本名，须与图中一致 |
| `ploidy` | 否 | 整数 |
| `haplotypes` | 否 | 逗号分隔，如 `1,2` |
| `assembly` | 否 | `1=mat.fa;2=pat.fa`，或单个路径（视为单倍体 1） |
| `biosample_accession` | 否 | 仅提交用 |
| `haplotype_bioproject` | 否 | 仅提交用 |

三列清单（`biosample_accession`、`pansn_name`、`assembly_accession`，即 v2 提交规范）也接受，靠 `pansn_name` 表头识别。

v2 写法 `samples: {file: samples.tsv}` 与 `samples_file:` 等价。

## 排除的 contig

```yaml
excluded:
  organelle_contigs: [chrM, MT, chrC, CP]
  sex_chromosomes: [chrX, chrY]
  unplaced_prefixes: [HLA-, chrUn_]
```

`unplaced_prefix`（单数）作为旧写法也接受。

## 图文件字段

| 键 | 含义 |
| :--- | :--- |
| `file` | **必填** —— 图文件 |
| `file_format` | `auto`（默认）\| `gfa` \| `vg` \| `gbz` \| `odgi` \| `rgfa` |
| `path_lines` | `P` \| `W` \| `None` —— `file_format` 为 `gfa` 时必填 |
| `compression` | `none` \| `gzip` \| `bgzip` |
| `file_md5` | 32 位十六进制；仅提交用 |
| `build_method`、`build_version`、`build_parameters`、`toolchain` | 溯源信息，记入报告 |
| `gbz_index` | GBZ 配套索引 |
| `deconstruct_vcf`、`deconstruct_vcf_md5` | 你已有的 VCF |
| `clip` | 图是否被裁剪过 |

`file_format` 是声明，以文件本身为准。两者不符时 `validate` 告警并采用检测到的格式——但 `gfa` 涵盖三种文本形态（`gfa1.0`、`gfa1.1`、`rgfa`）。

`format:` 作为 `file_format:` 的旧写法也接受。

## 参考

```yaml
graph:
  reference:
    name: CHM13
    fasta: chm13_v2.0.fa
    fasta_md5: 09de5349...      # 仅提交用
```

图没有参考路径时省略整块（或设 `name: null`）。这不是降级模式：流程据此分支，QC2 会退回 merge 模式，而 merge 灵敏度更低——报告会把这点说出来，而不是假装两者等价。

rGFA 没有声明的参考名，但它的 rank-0 主干**就是**参考，`validate` 会重建它。

## 提交块

面向 GWH 批量提交时，加一个 `submission:` 块，`validate` 就会一并检查提交字段。没有这个块时，提交完整性报 `NA`，而不是通过。

```yaml
submission:
  assembly_type: pan genome
  assembly_level: "2"
  sequencing_technology: "PacBio; Illumina HiSeq 4000"
  sequencing_depth: "42.0; 120"
```

`pgqc validate --emit-gwh-tsv` 打印 38 列表格（每个单倍体一行），`--gwh-out FILE` 改为写文件。它只是把元信息声明的内容格式化，**不是**质控结论。

## `validate` 检查什么

加载文件时只检查结构。真正拿元信息对照现实的是 `pgqc validate`：

* 物种与 taxid 能在 taxdump 中解析；
* 图存在、格式可识别、且 vg/odgi 读得进去；
* 命名规则能解析图里的路径，且每个声明的样本都在；
* 声明的参考在图中，且长度与参考 FASTA 一致；
* 声明的组装存在且非空；
* 这次运行真正会读到的数据库都已配置且存在。

## 接下来

[配置](configuration.zh.md)——阈值、工具路径、数据库路径。
