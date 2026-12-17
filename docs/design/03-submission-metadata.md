# 图形泛基因组提交元信息规范

依据 GWH 批量提交模板 `GWH-batchsubmission-Chinese-template.xlsx`（!Version 1.1，38 列，3 个 sheet）。用途是给需要向数据库提交图形泛基因组的人一份可照填的清单，同时作为 pgqc 元数据 schema 与 `validate` 提交完整性检查的依据。

## 1. 字段级别约定

| 标记 | 级别 | 含义 |
| :---: | :--- | :--- |
| `*` | 必填 | 提交时必须有 |
| `#` | 条件必填 | 触发条件成立时必须有，否则可空 |
| — | 选填 | 无法提供时可以为空 |
| 受控词 | — | 只能取给定词表中的值 |

所有输入必须为英文半角字符。

## 2. 图形泛基因组字段

能从图里算出来的字段不要求用户填，由 `pgqc stats` 和 `pgqc validate` 写入报告，提交时直接取用。

### 2.1 必填

| 字段 | 说明 | 校验规则 |
| :--- | :--- | :--- |
| `species.name` | 物种拉丁学名 | 非空 |
| `species.taxid` | NCBI Taxonomy ID | 纯数字 |
| `graph.file` | 图文件 | 存在、非空 |
| `graph.file_md5` | 图文件 MD5 | 32 位十六进制 |
| `graph.file_format` | `gfa` / `vg` / `gbz` / `odgi` | 受控词表 |
| `graph.compression` | `none` / `gzip` / `bgzip` | 受控词表 |
| `graph.build_method` | `minigraph-cactus` / `pggb` / `minigraph` / `vg construct` / `others` | ≥2 字符；others 需补充说明 |
| `samples[].name` | 样本名，图有路径行时须等于路径名 PanSN 的 SAMPLE 段 | 非空；图路径里须能找到 `<name>#` 前缀 |
| `samples[].ploidy` | 样本倍性 | 整数，通常为 1 或 2 |
| `samples[].biosample_accession` | 样本 BioSample 号 | 8–11 字符，`SAMC` 开头 |

样本较多时可不写 `samples[]`，改用 `samples.file` 指向一个 tsv，与 `samples[]` 二选一。tsv 三列固定为 `biosample_accession`、`pansn_name`、`assembly_accession`，其中 `pansn_name` 写 PanSN 的 SAMPLE 段，`assembly_accession` 写 GCA/GCF 号。

### 2.2 条件必填

| 字段 | 触发条件 | 理由 |
| :--- | :--- | :--- |
| `graph.path_lines` | `graph.file_format` 为 `gfa` | 取值 `P` / `W` / `None`，说明图里有没有现成路径：P 为 GFA1.0 的 P 行，W 为 GFA1.1 的 W 行，None 为无路径行；无路径的图需外部重建后才能做单倍型比对 |
| `graph.reference.name` | 图含参考 backbone（minigraph-cactus、vg construct、minigraph） | QC1 前两步、QC2 probe、QC4/QC5 都要参考坐标 |
| `graph.reference.fasta` + `md5` | 声明了 `graph.reference.name` | 校验参考路径长度，避免图和参考 FASTA 版本不一致 |
| `samples[].assembly` + `md5` | 样本提供了线性组装 | QC3 图与组装一致性的输入 |
| `samples[].haplotype_bioproject` | 提交名后缀为 `.pri/.alt/.hap1–4/.pat/.mat` | 单倍型数据的 BioProject 归属 |
| `excluded.organelle_contigs` | 图含细胞器序列 | 细胞器序列常见于污染或冗余 |
| `excluded.unplaced_prefixes` | 图含未锚定序列 | 未锚定序列是常见污染来源 |

### 2.3 选填

| 字段 | 说明 |
| :--- | :--- |
| `graph.build_parameters` | 完整构建命令行 |
| `graph.build_version` | 版本号或发布日期 |
| `graph.gbz_index` | Giraffe 索引文件 |
| `graph.clip` | 图是否剪切过；剪切会导致线性和图中的序列不一致 |
| `graph.toolchain` | 构建与转换用到的软件版本 |
| `graph.deconstruct_vcf` + `md5` | QC2 probe 的输入；不提交时由 prepare 代码生成 |

### 2.4 派生字段（pgqc 计算）

节点数、边数、图总长、非参考序列长度、路径数、样本数、单倍型数、每条路径长度、拓扑指标（孤立节点、环占比、hub 度）由 `pgqc stats` 产出，用户不填。

## 3. 例子

### 3.1 人类 HPRC Minigraph-Cactus 图（有参考）

```yaml
species:
  name: Homo sapiens
  taxid: 9606

graph:
  file: hprc-v1.1-mc-chm13.gfa.gz
  file_md5: 20c57749b61edb0815ccd0418eb8f3b2
  file_format: gfa
  compression: bgzip
  path_lines: W
  build_method: minigraph-cactus
  build_version: "2.8.1"
  build_parameters: "minigraph-cactus -i seqfile.txt -o out -t 40"
  reference:
    name: CHM13
    fasta: chm13_v2.0.fa.gz
    fasta_md5: 09de5349b61edb0815ccd0418eb8f3b2
  deconstruct_vcf: chm13.vcf.gz
  deconstruct_vcf_md5: 62df7749b61edb0815ccd0418eb8f3b2

samples:
  - name: HG01106
    ploidy: 2
    biosample_accession: SAMC012208
    assembly:
      "1": HG01106_mat.fa.gz
      "2": HG01106_pat.fa.gz
    assembly_md5:
      "1": 5a1b2c3d4e5f60718293a4b5c6d7e8f9
      "2": 6b2c3d4e5f60718293a4b5c6d7e8f9a0
    haplotype_bioproject: PRJCA000001
  - name: HG01071
    ploidy: 2
    biosample_accession: SAMC012209

excluded:
  organelle_contigs: [chrM]
  unplaced_prefixes: [HLA-, chrUn_]
```

### 3.2 植物 PGGB 图（无参考）

```yaml
species:
  name: Vigna radiata
  taxid: 3916

graph:
  file: mungbean.pggb.gfa
  file_md5: 38fe8949b61edb0815ccd0418eb8f3b2
  file_format: gfa
  compression: none
  path_lines: P
  build_method: pggb
  build_version: "0.6.1"

samples:
  - name: VC1973A
    ploidy: 2
    biosample_accession: SAMC040001

excluded:
  organelle_contigs: [CP, MT]
```

### 3.3 细菌 minigraph 图（无路径行）

```yaml
species:
  name: Escherichia coli
  taxid: 562

graph:
  file: ecoli.minigraph.gfa
  file_md5: f9a99b19b61edb0815ccd0418eb8f3b2
  file_format: gfa
  compression: none
  path_lines: None
  build_method: minigraph
  build_version: "0.21"
  reference:
    name: K12
    fasta: k12.fa.gz
    fasta_md5: a1b2c3d4e5f60718293a4b5c6d7e8f9a

samples:
  - name: K12
    ploidy: 1
    biosample_accession: SAMC050001
```

### 3.4 导出表：GWH 风格提交表（每行一个单倍体组装）

`pgqc validate --emit-gwh-tsv` 按下表的 38 列顺序输出，列名与 GWH 模板一致，制表符分隔。

表头：

```tsv
* Biosample Accession	* Assembly name	* Assembly method	* Program version or release date	* Sequencing technology	* Sequencing depth	* Genome composition	* Assembly level	* Genome sequence file name	* Genome sequence file MD5 code	Genome annotation file name	Genome annotation file MD5 code	# Reference accession	# Existing genome accession	# Chromosome assignment file name	# Chromosome assignment file MD5 code	# Plasmid assignment file name	# Plasmid assignment file MD5 code	# Organella assignment file name	# Organella assignment file MD5 code	# Minimum number of Ns that represents a gap	# Number of Ns that represents a unknown length gap	# Linkage evidence	# Gap type	# Metagenome assembly data type	# GSA experiment accession	# BioSample for Metagenome Primary Assembly	# Binning software	# Binning parameters	# Completeness software	# Completeness score(%)	Completeness approach	# Contamination score	Decontamination software	# taxonomic identity marker	Reference database(s)	Assembly type	#Haplotype BioProject
```

示例行（HG01106 父源单倍体）：

```tsv
SAMC012208	HG01106.pat	minigraph-cactus	2.8.1	PacBio; Illumina HiSeq 4000	42.0; 120	1	2	HG01106_pat.fa.gz	20c57749b61edb0815ccd0418eb8f3b2					chr.csv	62df7749b61edb0815ccd0418eb8f3b2			organella.csv	38fe8949b61edb0815ccd0418eb8f3b2	10		paired-ends	scaffold													pan genome	PRJCA000001
```

示例行对应的列：

| # | 列名 | 示例值 |
| :---: | :--- | :--- |
| 1 | `* Biosample Accession` | SAMC012208 |
| 2 | `* Assembly name` | HG01106.pat |
| 3 | `* Assembly method` | minigraph-cactus |
| 4 | `* Program version or release date` | 2.8.1 |
| 5 | `* Sequencing technology` | PacBio; Illumina HiSeq 4000 |
| 6 | `* Sequencing depth` | 42.0; 120 |
| 7 | `* Genome composition` | 1 |
| 8 | `* Assembly level` | 2 |
| 9 | `* Genome sequence file name` | HG01106_pat.fa.gz |
| 10 | `* Genome sequence file MD5 code` | 20c57749b61edb0815ccd0418eb8f3b2 |
| 13 | `# Reference accession` | （空） |
| 15 | `# Chromosome assignment file name` | chr.csv |
| 16 | `# Chromosome assignment file MD5 code` | 62df7749b61edb0815ccd0418eb8f3b2 |
| 19 | `# Organella assignment file name` | organella.csv |
| 20 | `# Organella assignment file MD5 code` | 38fe8949b61edb0815ccd0418eb8f3b2 |
| 21 | `# Minimum number of Ns that represents a gap` | 10 |
| 23 | `# Linkage evidence` | paired-ends |
| 24 | `# Gap type` | scaffold |
| 37 | `Assembly type` | pan genome |
| 38 | `#Haplotype BioProject` | PRJCA000001 |

未列出的列在示例行中为空。

## 4. 在 pgqc 中的落地

| 落地位置 | 内容 |
| :--- | :--- |
| `pgqc/submission.py` | 字段目录：每字段的级别（required / conditional / optional）、触发条件、校验规则、来源标注 |
| `pgqc validate` | 新增 `VALIDATE.SUBMISSION.*` 检查项：必填缺失、条件必填未满足、MD5 格式、提交名后缀不合规、BioSample 格式、样本名与图中路径前缀不符 |
| `pgqc metadata` | 新增 `submission:` 块；`samples[]` 增加 `name`、`ploidy`、`biosample_accession`、`haplotype_bioproject`，并支持 `samples.file` 清单 |
| 导出 | `pgqc validate --emit-gwh-tsv` 按 §3.4 的 38 列表头输出 |

原因码沿用现有双语 i18n 目录：

| 原因码 | 级别 | 含义 |
| :--- | :---: | :--- |
| `E_SUBMISSION_FIELD_MISSING` | FAIL | 必填提交字段缺失 |
| `E_SUBMISSION_CONDITION_UNMET` | FAIL | 条件必填的触发条件成立但字段缺失 |
| `E_SUBMISSION_MD5_FORMAT` | FAIL | MD5 不是 32 位十六进制 |
| `E_SUBMISSION_NAME_SUFFIX` | FAIL | 单倍型提交名后缀不合规 |
| `E_SUBMISSION_BIOSAMPLE_FORMAT` | FAIL | BioSample 号不是 `SAMC` + 8–11 字符 |
| `W_SUBMISSION_FIELD_EMPTY` | WARN | 选填字段为空，仅提示 |
| `NA_SUBMISSION_NOT_REQUESTED` | NA | 未声明提交意图（不填 `submission:` 块） |

## 5. 待确认的清单

1. 图形泛基因组的 `Assembly level`（1–4）怎么填：图没有 contig 或 scaffold 的概念。
2. `Genome sequence file name` 的 `.fasta` 校验对 gfa 是否放宽。
3. 图的 MD5 是否需要：模板只对序列、注释和 assignment 文件要求 MD5。
4. 一个图对应多个 BioSample 时，表格是每行一个单倍体，还是每行一个样本。
5. `Assembly type = pan genome` 时，第 38 列 `#Haplotype BioProject` 的条件是否同样适用。
