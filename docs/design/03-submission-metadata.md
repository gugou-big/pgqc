# 图形泛基因组提交元信息规范

> 参考：GWH 批量提交模板 `GWH-batchsubmission-Chinese-template.xlsx`（!Version: 1.1，38 列，3 个 sheet）
> 用途：① 给"要向数据库提交图形泛基因组的人"一份可照填的清单；② 作为 pgqc 元数据 schema 与 `validate` 的提交完整性检查依据

---

## 0. 前提与边界（先读这一节）

**GWH 目前没有图形泛基因组提交通道。** 这不是推断，是 GWH 自己的表述：2024 年更新论文
（*The Updated Genome Warehouse*，arXiv:2411.15467）在展望中写的是 "GWH aims to broaden its
accepted data types and reinforce quality control measures, **including the incorporation of
pan-genome data in gfa format**"——即把 gfa 格式泛基因组列为**计划中的扩展**，尚未上线。

已核实的现状：

| 事实 | 依据 |
| :--- | :--- |
| 批量提交模板面向**线性组装**（`Genome sequence file name` 校验要求 `.fasta`） | 模板 I 列数据校验 `RIGHT(...,4)` 规则与列注释 |
| 模板 `Assembly type`（第 37 列）**已接受 `pan genome` 取值** | Sheet1 受控词表第 1 行 |
| 模板无任何图文件、路径、样本清单相关列 | 38 列逐列核对 |
| 图形泛基因组（gfa）**未上线** | arXiv:2411.15467 展望段 |

因此本规范分两类，**每条都标注来源**：

- **【模板】** = GWH 线性模板已明确规定的，照抄其级别、条件与校验规则；
- **【提案】** = 图形泛基因组特有的、GWH 尚未规定的，由本规范提出，**需与 GWH 确认后才能当作提交要求**。

把两者混在一起写成"GWH 要求"是不诚实的，会让提交者按一份不存在的规范准备材料。

---

## 1. 三级必填编码（照抄模板约定）

模板用标题列底色 + 列名前缀双重编码，pgqc 元数据沿用同一套语义：

| 底色 | 前缀 | 含义 | 模板原文 |
| :--- | :---: | :--- | :--- |
| 绿 `FF92D050` | `*` | **必填** | "绿色标题列"为必填项 |
| 蓝 `FF00B0F0` | `#` | **条件必填** | "蓝色标题列"为特定条件必填项 |
| 灰（主题色 tint −0.10） | 无 | **选填** | "灰色标题列"为选填项，如果无法提供，可以为空 |
| 黄 | — | 下拉受控词表 | "黄色区域"有下拉菜单，允许您从受控词汇表中选择 |

模板另有一条全局约束，对图形提交同样适用：**所有输入必须为英文输入法**
（每条数据校验都含 `LEN(x)=LENB(x)`，即不允许全角字符）。

---

## 2. 沿用线性模板的字段（【模板】）

### 2.1 必填（绿，`*`）— 10 项

| # | 字段 | 校验规则（模板数据校验） | 对图形泛基因组的适用性 |
| :---: | :--- | :--- | :--- |
| 1 | `* Biosample Accession` | 8–11 字符，以 `SAMC` 开头 | **适用**：每个样本一个 BioSample |
| 2 | `* Assembly name` | 1–50 字符，**全列唯一**，仅字母/数字/下划线 | **需改写**：见 §2.4 命名冲突 |
| 3 | `* Assembly method` | ≥2 字符，多值用 `;` 分隔 | **适用**：图的构建方法 |
| 4 | `* Program version or release date` | ≥1 字符，多值 `;` 分隔，与方法一一对应 | **适用** |
| 5 | `* Sequencing technology` | >2 字符，多值 `;` 分隔 | **适用**（样本级） |
| 6 | `* Sequencing depth` | ≥1 字符，多值 `;` 分隔，与技术一一对应 | **适用**（样本级） |
| 7 | `* Genome composition` | 1–5 组合，≤11 字符 | **适用**：1 全基因组 / 2 核 / 3 质粒 / 4 线粒体 / 5 叶绿体 |
| 8 | `* Assembly level` | 下拉 `1,2,3,4` | **语义待定**：见 §6 待确认清单 |
| 9 | `* Genome sequence file name` | 4–50 字符，全列唯一 | **适用**：每个单倍体的线性 FASTA |
| 10 | `* Genome sequence file MD5 code` | 恰好 32 字符 | **适用** |

### 2.2 条件必填（蓝，`#`）— 条件原文照抄

| # | 字段 | 触发条件（模板列注释原文） |
| :---: | :--- | :--- |
| 11 | `# Reference accession` | 非 de novo 拼接时必填 |
| 12 | `# Existing genome accession` | update GWH 中已有基因组时必填（须以 `GWH` 开头，4–18 字符） |
| 13 | `# Chromosome assignment file name` | 除病毒外，组装水平为染色体草图或完成图时，**三种 assignment 文件至少提供一种** |
| 14 | `# Chromosome assignment file MD5 code` | 有染色体命名文件时必填 |
| 15 | `# Plasmid assignment file name` | 同 13 |
| 16 | `# Plasmid assignment file MD5 code` | 有质粒序列命名文件时必填 |
| 17 | `# Organella assignment file name` | 同 13 |
| 18 | `# Organella assignment file MD5 code` | 有细胞器序列命名文件时必填 |
| 19 | `# Minimum number of Ns that represents a gap` | 组装水平为 scaffold 或 chromosome 时必填（下拉 1–10） |
| 20 | `# Number of Ns that represents a unknown length gap` | 模板未写触发条件（列注释仅解释含义）——**按选填处理** |
| 21 | `# Linkage evidence` | 组装水平为 scaffold 或 chromosome 时必填 |
| 22 | `# Gap type` | 组装水平为 Contig / Scaffold / Chromosome 时必填 |
| 23 | `# Metagenome assembly data type` | 提交宏基因组数据时（下拉 `Primary,Bin,MAG`） |
| 24 | `# GSA experiment accession` | 提交宏基因组数据时必填 |
| 25 | `# BioSample for Metagenome Primary Assembly` | 宏基因组类型为 Bin 或 MAG 时必填 |
| 26 | `# Binning software` | 宏基因组类型为 Bin 或 MAG 时必填 |
| 27 | `# Binning parameters` | 宏基因组类型为 Bin 或 MAG 时必填 |
| 28 | `# Completeness software` | 宏基因组类型为 MAG 时必填 |
| 29 | `# Completeness score(%)` | 宏基因组类型为 MAG 时必填 |
| 30 | `# Contamination score` | 宏基因组类型为 MAG 时必填 |
| 31 | `# taxonomic identity marker` | 宏基因组类型为 MAG 时必填 |
| 32 | `#Haplotype BioProject` | **当第 37 列（Assembly type）为** Principal haplotype / Alternate haplotype / Maternal haplotype / Paternal haplotype / Haplotype 1 / Haplotype 2 / Haplotype 3 / Haplotype 4 **之一时必填**；与 step2 中的 BioProject 是伞状关系 |

### 2.3 选填（灰，无前缀）— 6 项

`Genome annotation file name`、`Genome annotation file MD5 code`（有注释文件时必填）、
`Completeness approach`、`Decontamination software`、`Reference database(s)`、`Assembly type`。

`Assembly type` 虽标为选填，但**图形泛基因组应填 `pan genome`**——这是模板中唯一已存在的泛基因组取值。

### 2.4 与 pgqc 现有命名的冲突（必须解决）

模板对单倍型类数据的 `Assembly name` 有硬性后缀要求：

> 当提交的数据为单倍型类数据时，此信息需体现单倍型类编号/名称，即以 `*.pri`/`*.alt`/
> `*.hap1`/`*.hap2`/`*.hap3`/`*.hap4` 或 `*.pat`/`*.mat`… 等编号结尾。

而 pgqc 内部约定是 `<SAMPLE>_h<HAP>`（`naming.make_stem`），**不符合 GWH 后缀规则**。
因此 pgqc 需要一个"提交名"映射层，把内部 stem 翻译成 GWH 合规名，而不是让用户手工改文件名
（手工改会打断 QC3 的图-组装对应关系）。

---

## 3. 图形泛基因组新增字段（【提案】）

设计原则：**能由 pgqc 从图里算出来的，不要求用户声明**；用户只声明推不出来的部分。
下表中标"派生"的字段由 `pgqc stats` / `pgqc validate` 写入报告，提交时直接取用。

### 3.1 必填（提案）

| 字段 | 说明 | 校验规则 |
| :--- | :--- | :--- |
| `graph.file` | 图文件 | 存在、非空 |
| `graph.file_md5` | 图文件 MD5 | 恰好 32 字符（沿用模板 J 列规则） |
| `graph.format` | `gfa1.0` / `gfa1.1` / `gbz` / `odgi` / `rgfa` | 受控词表 |
| `graph.build_method` | `minigraph-cactus` / `pggb` / `minigraph` / `vg construct` / `others` | ≥2 字符，多值 `;` |
| `graph.build_version` | 版本号或发布日期 | 与 build_method 一一对应 |
| `graph.naming_scheme` | `pansn` / `custom`（+ `regex`） | custom 时 regex 必填 |
| `samples[].biosample_accession` | 每个样本的 BioSample 号 | 8–11 字符，`SAMC` 开头 |

### 3.2 条件必填（提案）

| 字段 | 触发条件 | 理由 |
| :--- | :--- | :--- |
| `graph.reference.name` | 图含参考 backbone 时（minigraph-cactus、vg construct、rGFA rank 0） | QC1 前两步、QC2 probe、QC4/QC5 都要参考坐标 |
| `graph.reference.fasta` + `md5` | 声明了 `graph.reference.name` 时 | 校验参考路径长度，防止图与参考 FASTA 不同版本 |
| `graph.walks_file` + `md5` | `graph.format = rgfa` 时 | rGFA 不含样本路径，须外部 `minigraph -cxasm --vc` + `gfa-to-tabix from-gaf` 重建 W 行 |
| `graph.deconstruct_vcf` + `md5` | 有参考路径且需要变异层时 | QC2 probe 提取的输入 |
| `samples[].assembly` + `md5` | 样本声明了线性组装时 | QC3 图-组装一致性的输入 |
| `samples[].haplotype_bioproject` | 提交名后缀为 `.pri/.alt/.hap1–4/.pat/.mat` 时 | 照抄模板第 38 列条件 |
| `excluded.organelle_contigs` | 图含细胞器序列时 | 对应模板第 19 列 |
| `excluded.unplaced_prefixes` | 图含未锚定序列时 | 未锚定序列是常见污染来源 |

### 3.3 选填（提案）

| 字段 | 说明 |
| :--- | :--- |
| `graph.build_parameters` | 完整构建命令行（可复现性） |
| `graph.gbz_index` | giraffe 索引文件 |
| `graph.annotation_file` + `md5` | 图坐标注释（对应模板 K/L 列） |
| `graph.toolchain` | 构建与转换用到的全部软件版本 |

### 3.4 派生字段（pgqc 计算，提交时取用）

节点数、边数、图总长、非参考序列长度、路径数、样本数、单倍体数、
每条路径长度、拓扑指标（孤立节点/环占比/hub 度）——全部由 `pgqc stats` 产出，
**不要求用户填**，也避免手填数字与图不一致。

---

## 4. 例子

### 4.1 人类 HPRC Minigraph-Cactus 图（有参考）

```yaml
schema_version: 1

species:
  name: Homo sapiens
  taxid: 9606

graph:
  file: hprc-v1.1-mc-chm13.gfa.gz
  file_md5: 20c57749b61edb0815ccd0418eb8f3b2
  format: gfa1.0
  build_method: minigraph-cactus
  build_version: "2.8.1"
  build_parameters: "minigraph-cactus -i seqfile.txt -o out -t 40"
  reference:                        # 条件必填：有参考 backbone
    name: CHM13
    fasta: chm13_v2.0.fa.gz
    fasta_md5: 09des349b61edb0815ccd0418eb8f3b2
  deconstruct_vcf: chm13.vcf.gz     # 条件必填：需要变异层
  deconstruct_vcf_md5: 62df7749b61edb0815ccd0418eb8f3b2

naming:
  scheme: pansn

samples:
  - name: HG01106
    biosample_accession: SAMC012208  # 必填
    ploidy: 2
    haplotypes: ["1", "2"]
    assembly:                        # 条件必填：声明了线性组装
      "1": HG01106_mat.fa.gz
      "2": HG01106_pat.fa.gz
    submission_name:                 # GWH 合规名（见 §2.4）
      "1": HG01106.pat
      "2": HG01106.mat
    haplotype_bioproject: PRJCA000001 # 条件必填：后缀为 .pat/.mat
  - name: HG01071
    biosample_accession: SAMC012209
    ploidy: 2
    haplotypes: ["1", "2"]

excluded:
  organelle_contigs: [chrM]          # 条件必填：图含细胞器序列
  sex_chromosomes: [chrX, chrY]
  unplaced_prefixes: [HLA-, chrUn_]  # 条件必填：图含未锚定序列
```

### 4.2 植物 PGGB 图（无参考）

```yaml
schema_version: 1

species:
  name: Vigna radiata
  taxid: 3916

graph:
  file: mungbean.pggb.gfa
  file_md5: 38we8949b61edb0815ccd0418eb8f3b2
  format: gfa1.0
  build_method: pggb
  build_version: "0.6.1"
  reference: null                   # 无参考 backbone：不填
  # deconstruct_vcf 不填：无参考路径，无法 deconstruct

naming:
  scheme: pansn

samples:
  - name: VC1973A
    biosample_accession: SAMC040001
    ploidy: 2
    haplotypes: ["1", "2"]

excluded:
  organelle_contigs: [CP, MT]
```

### 4.3 细菌 minigraph rGFA（需外部重建路径）

```yaml
schema_version: 1

species:
  name: Escherichia coli
  taxid: 562

graph:
  file: ecoli.minigraph.rgfa
  file_md5: k9w99j19b61edb0815ccd0418eb8f3b2
  format: rgfa
  build_method: minigraph
  build_version: "0.21"
  reference:                        # rGFA rank 0 即参考 backbone
    name: K12
  walks_file: ecoli.walks.gfa       # 条件必填：rGFA 无样本路径
  walks_file_md5: 5a1b2c3d4e5f60718293a4b5c6d7e8f9

naming:
  scheme: pansn

samples:
  - name: K12
    biosample_accession: SAMC050001
    ploidy: 1
    haplotypes: ["1"]
```

### 4.4 GWH 风格提交表（每行一个单倍体组装）

pgqc 导出时按此表头，列序与模板一致：```
* Biosample Accession	* Assembly name	* Assembly method	* Program version or release date	* Sequencing technology	* Sequencing depth	* Genome composition	* Assembly level	* Genome sequence file name	* Genome sequence file MD5 code	Genome annotation file name	Genome annotation file MD5 code	# Reference accession	# Existing genome accession	# Chromosome assignment file name	# Chromosome assignment file MD5 code	# Plasmid assignment file name	# Plasmid assignment file MD5 code	# Organella assignment file name	# Organella assignment file MD5 code	# Minimum number of Ns that represents a gap	# Number of Ns that represents a unknown length gap	# Linkage evidence	# Gap type	# Metagenome assembly data type	# GSA experiment accession	# BioSample for Metagenome Primary Assembly	# Binning software	# Binning parameters	# Completeness software	# Completeness score(%)	Completeness approach	# Contamination score	Decontamination software	# taxonomic identity marker	Reference database(s)	Assembly type	#Haplotype BioProject
```

示例行（HG01106 父源单倍体）：

```
SAMC012208	HG01106.pat	minigraph-cactus	2.8.1	PacBio; Illumina HiSeq 4000	42.0; 120	1	2	HG01106_pat.fa.gz	20c57749b61edb0815ccd0418eb8f3b2								chr.csv	62df7749b61edb0815ccd0418eb8f3b2					organella.csv	38we8949b61edb0815ccd0418eb8f3b2	10		paired-ends	scaffold								pan genome	PRJCA000001
```

---

## 5. 在 pgqc 中的落地

| 落地位置 | 内容 |
| :--- | :--- |
| `pgqc/submission.py` | 字段目录：每字段的级别（required / conditional / optional）、触发条件、校验规则、来源标注（模板列号 or 提案） |
| `pgqc validate` | 新增 `VALIDATE.SUBMISSION.*` 检查项：必填缺失、条件必填未满足、MD5 格式、提交名后缀不合规、BioSample 格式 |
| `pgqc metadata` | 新增 `submission:` 块；`samples[]` 增加 `biosample_accession`、`submission_name`、`haplotype_bioproject` |
| 导出 | `pgqc validate --emit-gwh-tsv` 按 §4.4 表头输出 |

**原因码**（沿用现有双语 i18n 目录）：

| 原因码 | 级别 | 含义 |
| :--- | :---: | :--- |
| `E_SUBMISSION_FIELD_MISSING` | FAIL | 必填提交字段缺失 |
| `E_SUBMISSION_CONDITION_UNMET` | FAIL | 条件必填的触发条件成立但字段缺失 |
| `E_SUBMISSION_MD5_FORMAT` | FAIL | MD5 不是 32 位 ASCII |
| `E_SUBMISSION_NAME_SUFFIX` | FAIL | 单倍型提交名后缀不符合 GWH 规则 |
| `E_SUBMISSION_BIOSAMPLE_FORMAT` | FAIL | BioSample 号不是 `SAMC` + 8–11 字符 |
| `W_SUBMISSION_FIELD_EMPTY` | WARN | 选填字段为空（提示，不阻断） |
| `NA_SUBMISSION_NOT_REQUESTED` | NA | 未声明提交意图（不填 `submission:` 块） |

---

## 6. 待与 GWH 确认的清单

以下问题模板回答不了，必须问 GWH，**在得到答复前不要写进"提交要求"**：

1. 图形泛基因组的 `Assembly level`（1–4）如何填？图没有 contig/scaffold 概念。
2. 图文件本身是否作为一个"assembly"提交，还是只提交各单倍体的线性 FASTA + 图作为附件？
3. `Genome sequence file name` 的 `.fasta` 校验对 gfa 是否放宽？
4. 图的 MD5 是否需要（模板只对序列/注释/assignment 文件要求 MD5）？
5. 一个图对应多个 BioSample 时，表格是每行一个单倍体，还是每行一个样本？
6. rGFA 重建的 W 行文件是否接受，还是要求提交原始 rGFA？
7. `Assembly type = pan genome` 时，第 38 列 `#Haplotype BioProject` 的条件是否同样适用？
