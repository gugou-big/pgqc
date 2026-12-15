# pgqc 封装 · 阶段二：设计文档

> 日期：2026-12-15
> 前置：`01-审计报告.md`
> 需求依据：`E:\261211\封装命令优化.md`
> 状态：**待用户确认后开始实践**

---

## 1. 定位与范围（写入 README 的第一段）

**pgqc**（PanGenome Quality Control）对**已完成构建的泛基因组图谱及其配套单倍体组装序列**
做装配层与图层的一致性、完整性质控，服务于泛基因组数据库的入库审核。

**不做**：reads 层质控、基因注释、BUSCO、表达量等序列内容层分析。

**覆盖**：动物 / 植物 / 原核生物；图格式 GFA 1.0（P 行）、GFA 1.1（W 行）、GBZ、ODGI、rGFA。

**流程分支的判据是"是否存在可用参考路径"，不是构建软件的名字。**

---

## 2. 命令体系

```
pgqc validate   元数据与输入预检（不跑重计算）
pgqc prepare    数据准备（格式统一、图中单倍型提取、deconstruct VCF、sketch）
pgqc stats      图基本统计（结构完整性 + 拓扑硬标准）
pgqc qc1        物种身份鉴定
pgqc qc2        外源污染检测
pgqc qc3        图-组装一致性
pgqc qc4        基因组大小核验
pgqc qc5        异常短序列
pgqc report     汇总报告（HTML + summary.json）
pgqc run        串行执行以上全部
pgqc db         数据库管理（list / download / check / info）
pgqc util       辅助（annotate-bed / compare-samples / clip）
```

### 2.1 统一参数

| 参数 | 说明 |
| :--- | :--- |
| `--metadata` | 元数据 YAML（`validate` 之后所有命令都读它） |
| `--outdir` | 输出目录 |
| `--tmpdir` | 临时目录（磁盘占用大的中间文件） |
| `--threads` | **总线程预算**；工具内部线程按此分配，不叠加 |
| `--config` | 阈值与参数 YAML（默认 `config/default.yaml`） |
| `--log-level` | DEBUG / INFO / WARNING / ERROR |
| `--resume` / `--force` | 断点续跑 / 强制重跑 |
| `--lang` | 报告语言（zh / en） |

### 2.2 线程预算的分配规则

样本级并行与工具内部线程**不能都取满**。pgqc 采用总预算分配：

```
--threads N  →  jobs = max(1, N // per_job_threads)   # 样本级并行度
                per_job_threads = N // jobs            # 每个子任务的工具线程数
```

各模块的默认 `per_job_threads`：
- QC1 sketch / containment：4
- QC2 probe 提取：4；gx align：全部（不并行样本，gx 自身多线程）
- QC3 KMC：8
- QC4/QC5：1（纯 Python 解析，样本级并行）

---

## 3. 元数据 schema（`pgqc validate` 的输入）

```yaml
# pgqc-metadata.yaml
schema_version: 1

species:
  name: Homo sapiens          # 与 taxdump 核验一致性
  taxid: 9606

graph:
  file: hprc-v1.1-mc-chm13.gfa.gz
  format: auto                # auto | gfa1.0 | gfa1.1 | gbz | odgi | rgfa
  build_method: minigraph-cactus
  build_version: "2.8.1"
  reference:                  # 没有参考路径就写 null
    name: CHM13
    fasta: chm13_v2.0.fa.gz   # 可选，仅用于校验图中参考路径长度

naming:
  scheme: pansn               # pansn | custom
  regex: null                 # custom 时必填，如 '^(?P<sample>[^_]+)_(?P<hap>\d+)_(?P<contig>.+)$'

samples:
  - name: HG01106
    ploidy: 2
    haplotypes: [1, 2]
    assembly:                 # 每个单倍体的线性组装（可选）
      1: HG01106_mat.fa.gz
      2: HG01106_pat.fa.gz
  # ... 或用 samples_file 指向一份 TSV（样本多时更方便）

excluded:
  organelle_contigs: [chrM, MT, chrC, CP]
  sex_chromosomes: [chrX, chrY]
  unplaced_prefix: [HLA-, chrUn_]     # 未锚定序列（常见污染来源）
```

### 3.1 `validate` 必须查出的问题

| 检查项 | 级别 | 原因码 |
| :--- | :---: | :--- |
| 物种名与 TaxID 不一致 | FAIL | `E_TAXID_MISMATCH` |
| taxdump 缺失 | FAIL | `E_TAXDUMP_MISSING` |
| 图文件不存在 / 不可读 | FAIL | `E_GRAPH_MISSING` |
| 格式无法探测 | FAIL | `E_FORMAT_UNKNOWN` |
| rGFA（无路径）但后续模块需要路径 | WARN | `W_NO_PATHS_RGFA` |
| 图中样本名与元数据不一致（缺失） | FAIL | `E_SAMPLE_MISSING_IN_GRAPH` |
| 图中样本名与元数据不一致（多余） | FAIL | `E_SAMPLE_EXTRA_IN_GRAPH` |
| 每个样本的单倍体数与图不符 | FAIL | `E_HAPLOTYPE_COUNT_MISMATCH` |
| 组装 FASTA 缺失但声明了 assembly | FAIL | `E_ASSEMBLY_MISSING` |
| 组装 contig 名与图中路径无法对应 | WARN | `W_ASSEMBLY_PATH_UNMATCHED` |
| 命名规则无法解析任何路径 | FAIL | `E_NAMING_NO_MATCH` |
| 有参考路径但长度与参考 FASTA 不符 | WARN | `W_REFERENCE_LENGTH_MISMATCH` |
| 资源不足（内存 / 磁盘 / 时间预估） | WARN | `W_RESOURCE_INSUFFICIENT` |
| 必需数据库缺失 | FAIL | `E_DB_MISSING` |

### 3.2 资源预估（validate 阶段给出）

按图大小、样本数、基因组大小估算：

| 模块 | 内存 | 磁盘 | 时间（实测外推） |
| :--- | :--- | :--- | :--- |
| prepare | ~1× 图大小 | 3× 图大小 | 与图大小线性 |
| stats | odgi 需 2–4× 图大小 | 1× | 与节点数线性 |
| qc1 | 16 GB + sketch 数 × 100 MB | 小 | 样本数 × 秒级 |
| qc2 probe | 8 GB | 2× probe 大小 | 分钟级 |
| qc2 gx | **464 GiB（库）+ 余量** | 库 464 GiB | 载入 ~2 h + 处理 |
| qc3 | KMC 8 GB × jobs | 2× 组装大小 | 样本数 × 分钟级 |
| qc4 / qc5 | < 2 GB | 小 | 分钟级 |

实测依据：`E:\261214` run_gx 载入 2 h 3 min、总计 3 h 19 min，`MemAvailable 937 GiB`，
库 464 GiB。

---

## 4. 格式探测与转换层

### 4.1 探测规则

```
.gbz / .gbz.gz                → gbz
.og                           → odgi
.gfa / .gfa.gz                → 读头部：
                                 有 W 行        → gfa1.1
                                 有 P 行无 W 行  → gfa1.0
                                 只有 S/L 行     → rgfa
```

### 4.2 转换能力矩阵（诚实标注）

| 目标 \ 源 | GFA 1.0 | GFA 1.1 | GBZ | ODGI | rGFA |
| :--- | :---: | :---: | :---: | :---: | :---: |
| P-line GFA | 本身 | `vg convert -W` | `vg convert -g` | `odgi view -g` | **不可** |
| GBZ | `vg convert -g` | `vg convert -g` | 本身 | `odgi view -g \| vg convert` | **不可** |
| OG | `odgi build` | `odgi build` | `odgi build` | 本身 | `odgi build` |
| deconstruct VCF | 可 | 可 | 可 | 可 | **不可** |
| 图中单倍型 FASTA | 可 | 可 | 可 | 可 | **不可** |

### 4.3 rGFA 的处理（当前最大功能缺口）

rGFA（minigraph 产出）只有 S/L 行加 SN/SO/SR 标签，没有路径。因此：

| 模块 | rGFA 能否运行 | 说明 |
| :--- | :---: | :--- |
| validate | 可 | 报告 `W_NO_PATHS_RGFA` |
| prepare | 部分 | 只能生成 OG；无 GBZ、无 VCF、无单倍型 FASTA |
| stats | 可 | 结构与拓扑统计 |
| qc1 | 部分 | **只能跑 containment + sylph**，且输入需用户自己提供 FASTA |
| qc2 | 部分 | **只能跑 `--mode merge`**，输入需用户自己提供 FASTA |
| qc3 | 不可 | SKIPPED（`NA_NO_GRAPH_PATHS`） |
| qc4 / qc5 | 不可 | SKIPPED（依赖路径长度） |

**这是能力边界，不是缺陷**。需求文档要求"支持多种图形式"，本设计的答案是：
rGFA 能进入的模块如实标注，**不能进入的模块明确 SKIPPED 并给出原因**，而不是
让用户以为"跑过了"。

> **待确认**：是否要为 rGFA 增加"从 SN/SO/SR 标签重建参考路径"的功能（minigraph 的
> rGFA 带参考坐标，理论上可重建参考路径，但样本路径无法重建）。这会让 rGFA 支持
> QC4/QC5 与 QC1 前两步。工程量中等，建议放 P2。

---

## 5. 模块设计

### 5.1 `prepare`

| 输入 | 输出 | 备注 |
| :--- | :--- | :--- |
| 图 + 元数据 | `<outdir>/prepare/` | 后续模块的唯一数据源 |

产物：
- `graph.p.gfa`（P 行）、`graph.gbz`、`graph.og`
- `graph.deconstruct.vcf.gz`（+ `.tbi`）、`graph.pb`（snarl 索引）
- `haplotypes/<SAMPLE>_h<HAP>.fa`（图中单倍型）
- `sigs/<SAMPLE>_h<HAP>.sig`（sourmash sketch）
- `paths.tsv`（路径表：sample / hap / contig / length）
- `prepare_manifest.json`（产物 checksum + 校验结果）

**参数**：
- `--keep-fa`：保留提取的单倍型 FASTA（默认提取完即删，只留 manifest）
- `--sketch-only`：只对已有 FASTA 建 sketch
- `--no-vcf`：不生成 deconstruct VCF（无参考路径时自动跳过）

**校验**（对应审计 §2.4 的静默截断问题）：
- 每个单倍型 FASTA 长度必须 ≥ 参考长度的 50%（明显截断即 FAIL）
- VCF 样本数必须等于元数据样本数
- 路径表的 sample/hap 集合必须与元数据一致
- 任何一项不过 → 写 `prepare_manifest.json` 的 FAIL 项并退出码 2

### 5.2 `stats`

现有 `basic_stats.sh` 的六类统计 + 新增拓扑硬标准。

| 检查项 | 级别 | 阈值来源 |
| :--- | :---: | :--- |
| S 行缺序列（`*`） | FAIL | 格式规范 |
| L 行引用不存在的节点 | FAIL | 格式规范 |
| L 行方向非法 | FAIL | 格式规范 |
| P 行格式错误 | FAIL | 格式规范 |
| 无 P 行且无 W 行 | WARN | 需要路径的模块会 SKIP |
| P 行与 W 行混用 | WARN | 建议统一 |
| **孤立节点（度为 0 且无路径覆盖）** | FAIL | 新增硬标准 |
| **节点数与路径数完全相同（无变异）** | WARN | 新增 |
| **自环 / 串联重复 loop 占比 > 阈值** | WARN | 新增，默认 5% |
| **节点度 > 阈值（异常 hub）** | WARN | 新增，默认 32 |
| 路径长度与节点累加不符 | FAIL | 内容匹配度 |
| 路径覆盖矩阵不完整（缺 sample×hap×contig） | WARN | 现有 |
| 节点长度 N50 过低 | WARN | 需按物种标定，P3 |

> **待确认**：孤立节点、loop、hub 的默认阈值是我按经验给的，需要用户确认或用真实图标定。
> 建议：先全部做成配置项、默认给保守值，报告里显示实测值与阈值。

### 5.3 `qc1` 物种身份鉴定

**分支**：
```
有参考路径 → [1] compare_ref  [2] vcf_score  [3] containment  [4] sylph
无参考路径 →                                        [3] containment  [4] sylph
```

**参数**：
- `--skip-taxid`：跳过的 TaxID 白名单
- `--top-k`：每库返回 top-k（默认 2）
- `--rank-level`：判定层级，默认 `genus`（需求已确认属级）
- `--scaled`：sketch 缩放，默认 30000

**判定**：
| 指标 | PASS | WARN | FAIL |
| :--- | :---: | :---: | :---: |
| containment | ≥ 0.95 | 0.80–0.95 | < 0.80 |
| sylph top-1 属 | == 目标属 | — | ≠ 目标属 |

阈值来源：`documentation/docs/12-QC-v2设计方案.md` §12.3（草案，待标定）。
**必须写进配置文件的 `provenance` 字段**，并在报告里提示"该阈值在非目标人群上未验证"。

**属级判定的取舍（审计 §4.5）**：报告同时给出种级 top-1 作为 INFO，不参与判定；
文档写明"种级误标不会被检出"。

**sketch 规模**（审计 §4.6）：默认要求 sketch 大小 n ≥ 100,000（scaled≈30,000 对应
3 Gb 基因组）。若实际样本长度不足，按 `n ≳ 100 / (f·(1−f))` 反推并在报告给出
"本样本仅 n 个 hash，可分辨的最小外来占比为 f"。

### 5.4 `qc2` 外源污染检测

**双模式**：

| 模式 | 流程 | 适用 | 灵敏度 | 速度 |
| :--- | :--- | :--- | :---: | :---: |
| `probe`（默认） | probe 提取 → `gx align` → `gx taxify` → 报告 | 有参考路径 + phased VCF | 高 | 慢 |
| `merge` | 所有 FASTA 合并 → `run_gx` | 无参考路径 / rGFA | 低 | 快 |

**probe 参数**（语义化，内部映射）：

| 用户参数 | 内部映射 | 默认 |
| :--- | :--- | :--- |
| `--probe-length L` | `--flank = (L − median_allele_len) / 2` | 5000 → flank 2500 |
| `--probe-mode` | `--mode` | `allele` |
| `--block-gap` | 同名 | 10000 |
| `--max-block-span` | 同名 | 100000 |

**默认值的实证依据**（审计 §4.3）：

| 配置 | probe 中位长度 | 5 kb+ recall | 1–5 kb recall |
| :--- | ---: | ---: | ---: |
| allele, flank 2500（当前默认） | ~5 kb | 0.97–0.99 | 0.25 |
| haplotype, flank 1000, span 50000（261208） | 51.4 kb | 0.33 | — |

**分类学过滤**（审计 §4.1）：
- `--min-rank` 默认 **`cross_phylum`**（不是 `cross_kingdom`）
- 实测：cross_kingdom 下果蝇 10 样本全部 recall 0（总体 0.5836）；
  cross_phylum 下总体 0.8664、precision 0.9978
- 报告必须显示本次使用的 `--min-rank` 与 `--exclude-divisions`

**阈值**：`config/thresholds.yaml`，内容来自 `E:\261208\qc2_out\qc2_thresholds.tsv`，
逐档位记录 `min_length / min_coverage / min_score / min_variant_overlap_bp` 与标定来源。
后三档（cross_order / within_order / within_family）recall 为 0，必须标 `calibrated: false`，
报告状态为 `NA` 而非 `PASS`。

**可信度分级**（现有 `EvidenceLevel`：HIGH / MEDIUM / LOW / INFO），按
`EVIDENCE_PRIORITY` 排序输出。报告按可信度分组，HIGH 优先。

**内存优化**（审计 P2）：`qc2_pan_fcs_report.py` 的三处大结构：
1. `load_metadata`：407,188 条 probe（4.2 GB TSV）全进 dict → 改按 probe_id 排序后
   与 hits 做归并流式处理，或用 SQLite 落盘索引
2. `load_hits`：13.5 亿行 hits（16 GB gzip）全进 `hits_by_probe` → 改流式：
   按 probe 分组处理完即丢弃
3. `load_gx_report`：`by_probe` 全量索引 → 改为只保留 hits 中出现的 probe

预期效果：峰值内存从 O(全量) 降到 O(单个 probe 的 hits)。**建议放 P2，先把骨架搭好，
用真实 16 GB hits 测出当前峰值再定优化目标。**

### 5.5 `qc3` 图-组装一致性

**前置**：元数据 `samples[].assembly` 全部为 null → SKIPPED（`NA_NO_ASSEMBLY`）。

**流程**（沿用 `qc3_v2.sh`）：
1. 长度粗检：graph_len / asm_len 比值超出 `[0.5, 2.0]` → 直接标记 FAIL，不做序列比较
2. sourmash 打分（默认阈值 0.9，图与组装比较；图内比较 0.99）
3. 未达阈值的对 → KMC 双向差集 + `locate_mismatch` 定位

**新增**：
- 样本级并行（`jobs = threads // 8`）
- 阈值拆成 `graph_vs_assembly`（0.9）与 `within_graph`（0.99）两个
- `--score-engine hybrid|kmc|sourmash`

**判定**：
| 结果 | 状态 |
| :--- | :---: |
| 长度比正常 + sourmash ≥ 0.9 | PASS |
| 长度比正常 + sourmash 0.8–0.9 | WARN |
| 长度比正常 + sourmash < 0.8 | FAIL |
| 长度比超出 [0.5, 2.0] | FAIL（`E_LENGTH_RATIO`） |

### 5.6 `qc4` 基因组大小核验

沿用 `qc45_genome_size_check.py` 的 `--checks genome`。

**数据库**：txt 文件（NCBI `species_genome_size`），预留 MySQL 占位：

```yaml
# config/default.yaml
qc4:
  genome_size_db:
    backend: tsv          # tsv | mysql（mysql 为占位，未激活）
    tsv: /path/species_genome_size.txt
    mysql:               # 占位，填好后把 backend 改成 mysql
      host: null
      database: null
      table: null
      columns: {taxid: null, min: null, max: null, expected: null}
```

**判定**：`haploid_len = Σ_path_len / ploidy`，落在 `[min, max]` → PASS，
`TOO_SHORT` / `TOO_LONG` → FAIL。

### 5.7 `qc5` 异常短序列

沿用 `--checks short`。**阈值必须显式配置**（审计 §4.9）：

```yaml
qc5:
  short_threshold_bp: 200   # 默认 200；用户定义，报告必须显示所用值
  min_depth: null           # 可选：按节点深度过滤
```

### 5.8 `report`

**状态模型**：`PASS / WARN / FAIL / SKIPPED / NA`

每条结果：
```json
{
  "check_id": "QC2.CONTAM.CLUSTER",
  "status": "FAIL",
  "reason_code": "CONTAM_CROSS_PHYLUM",
  "observed": {"contam_bp": 128456, "coverage": 0.97, "score": 512},
  "threshold": {"min_coverage": 0.95, "min_score": 500, "min_length": 2042},
  "action": "remove the interval or re-assemble the sample",
  "evidence": "HIGH",
  "scope": {"sample": "HG01106", "haplotype": 1, "chrom": "chr10", "start": 1234, "end": 1340}
}
```

**退出码**：0 = 全 PASS；1 = 有 WARN；2 = 有 FAIL；3 = 运行错误；4 = 全 SKIP

**输出**：
- `<outdir>/<module>/summary.json`（机器可读，入库用）
- `<outdir>/<module>/report.html`（分报告）
- `<outdir>/report.html`（总报告：顶部整体状态 + FAIL/WARN 列表，导航栏链各分报告）
- `<outdir>/summary.json`（汇总）

**HTML 要求**：自包含（内联 CSS/JS，无 CDN）；大表格前端分页；
FAIL 项加粗红字；内置中英切换（读 `i18n/zh.yaml`、`i18n/en.yaml`）。

**数据库版本**：报告必须记录每个库的版本/日期（FCS-GX db build-date、sylph 库版本、
taxdump 日期、UniVec 版本）。

---

## 6. 断点续跑

**选型**：Python 内建 checkpoint（基于输出文件存在性 + checksum），**不用 Snakemake**。
理由：模块间是线性依赖、并行只在模块内部；引入 Snakemake 会增加依赖且对 HPC 用户
多一层学习成本。

机制：每个模块写 `<outdir>/.pgqc_state.json`：
```json
{
  "pgqc_version": "1.0.0",
  "modules": {
    "prepare": {"status": "done", "checksum": "sha256:...", "finished": "2026-12-15T10:00:00Z", "params_hash": "..."},
    "qc2": {"status": "running", "step": "gx_align", "started": "..."}
  }
}
```
- `params_hash` 变化 → 该模块及下游全部失效重跑
- `--resume`（默认）：跳过 `done` 且 `params_hash` 一致的模块
- `--force [module]`：强制重跑

---

## 7. 数据库管理 `pgqc db`

| 子命令 | 作用 |
| :--- | :--- |
| `list` | 列出所有库、当前路径、版本、是否就绪 |
| `download <name>` | 联网下载（给出 URL 与校验和） |
| `check [name]` | 完整性校验（文件存在、大小、checksum、可选加载测试） |
| `info <name>` | 版本、日期、来源、体积、需求 |

| 库 | 用途 | 体积 | 更新方式 |
| :--- | :--- | :--- | :--- |
| sylph GTDB r232 | QC1 原核 | ~19 GB | 手动下载 + 路径 |
| sylph 真核库 | QC1 真核 | 待测 | 手动下载 + 路径 |
| sylph 病毒库 | QC1 病毒（默认关） | 170 MB | 手动下载 + 路径 |
| taxdump | validate + QC2 分类 | ~500 MB | 手动下载 + 路径 |
| FCS-GX 库 | QC2 污染 | **464 GiB** | 官方分发 |
| UniVec | QC2 载体 | 小 | 手动下载 + 路径 |
| 物种基因组大小 | QC4 | 小 | 手动下载 + 路径 |

**离线优先**：`download` 是可选便利；所有库都必须支持"手动下载 + 配置里指定路径"。

---

## 8. 仓库结构

```
pgqc/
├── README.md                    # 全英文
├── LICENSE                      # 待定（见 §10）
├── CITATION.cff
├── CHANGELOG.md
├── pyproject.toml
├── environment.yml              # conda
├── Dockerfile / Apptainer.def
├── pgqc/
│   ├── __init__.py              # __version__
│   ├── cli.py                   # argparse 子命令
│   ├── config.py                # YAML 加载 + 环境变量覆盖
│   ├── metadata.py              # 元数据 schema + 校验
│   ├── graphfmt.py              # 格式探测与转换
│   ├── naming.py                # PanSN / 自定义正则（唯一命名规则来源）
│   ├── checkpoint.py            # 断点续跑
│   ├── logging.py               # logs/ + 资源记录
│   ├── runner.py                # 子进程调用 + 线程预算 + 峰值内存记录
│   ├── status.py                # 状态模型 + 原因码
│   ├── db.py                    # 数据库管理
│   ├── modules/
│   │   ├── validate.py
│   │   ├── prepare.py
│   │   ├── stats.py
│   │   ├── qc1.py
│   │   ├── qc2.py
│   │   ├── qc3.py
│   │   ├── qc4.py
│   │   └── qc5.py
│   ├── report/
│   │   ├── html.py              # 自包含 HTML 生成
│   │   └── summary.py           # summary.json
│   └── i18n/
│       ├── zh.yaml
│       └── en.yaml
├── scripts/                     # 迁移自 261211 的算法脚本（保持原逻辑，只改 CLI 契约）
│   ├── qc1_containment.py
│   ├── qc1_sylph_assign.py
│   ├── qc1_compare_ref.py
│   ├── qc1_vcf_score.py
│   ├── qc2_vcf_to_fcs_gx_probes.py
│   ├── qc2_pan_fcs_report.py
│   ├── qc3_build_asm_subset.py
│   ├── qc3_locate_mismatch.py
│   ├── qc3_sourmash_score.py
│   ├── qc45_genome_size_check.py
│   ├── vector_scan.py
│   ├── vector_tiered.py
│   └── species_taxonomy.py
├── config/
│   ├── default.yaml
│   ├── thresholds.yaml          # QC2 阈值（含 provenance）
│   └── example-metadata.yaml
├── data/example/                # 小型示例数据集（< 10 MB）
├── tests/
│   ├── test_naming.py
│   ├── test_metadata.py
│   ├── test_graphfmt.py
│   ├── test_status.py
│   └── test_smoke.py            # 示例数据端到端
├── docs/                        # mkdocs，中英双语
└── .github/workflows/ci.yml
```

**为什么保留 `scripts/` 而不是全部重写成 Python 包**：`qc2_pan_fcs_report.py`（2,452 行）
和 `qc2_vcf_to_fcs_gx_probes.py`（1,409 行）是经过真实数据验证的核心算法，
重写风险远大于收益。封装层的职责是"给它们一个稳定的 CLI 契约 + 统一输入输出 +
状态映射"，不改算法。

---

## 9. 依赖与版本

| 软件 | 版本 | 安装 | 备注 |
| :--- | :--- | :--- | :--- |
| python | ≥ 3.10（实测 3.13 / 3.15） | conda | |
| numpy | 2.5.x | conda | |
| pyyaml | 6.x | pip/conda | |
| samtools | 1.24 | bioconda | |
| bcftools | 1.25 | bioconda | |
| odgi | 0.9.4 | bioconda | |
| sourmash | 4.9.4 | bioconda | |
| sylph | 1.0.0 | bioconda | |
| taxonkit | 0.20.0 | bioconda | |
| pysam | 0.24.1 | bioconda | |
| biopython | 1.88 | conda | |
| matplotlib | 3.11 | conda | 仅报告绘图 |
| kmc | 3.2.4 | 源码编译 / bioconda | QC3 |
| vg | 1.78 | 官方二进制 / bioconda | |
| fcs-gx | 0.5.5 | 官方分发 | **需 464 GiB 内存** |

**许可证待核查**：fcs-gx、vg、odgi、sylph、sourmash、kmc 的许可证与 pgqc 许可证的
兼容性需要在写 LICENSE 前逐个确认（审计遗留项）。

---

## 10. 需要用户确认的决策点

以下 6 项影响后续所有实现，建议先定：

### D1. 仓库可见性
`pgqc` 创建为 **private** 还是 **public**？
- 推荐 **private**：与现有两个仓库一致；论文发表后再公开。
- 需求文档写"GitHub 仓库全英文介绍"，未指明可见性。

### D2. 许可证
- 推荐 **MIT**（与多数生信工具兼容，HPC 用户无顾虑）
- 需先核查 fcs-gx 许可证是否允许再分发（只调用不打包则通常无碍）

### D3. rGFA 支持深度
- **A（推荐，P1）**：如实标注 rGFA 能/不能进入的模块，不能的 SKIPPED + 原因
- **B（P2，额外工作量）**：从 SN/SO/SR 标签重建参考路径，使 rGFA 支持 QC4/QC5 与 QC1 前两步

### D4. `stats` 新增拓扑硬标准的阈值
孤立节点、loop 占比、hub 度阈值是我按经验给的（5%、32）。是否：
- **A（推荐）**：先做成配置项，默认保守值，报告显示实测值
- **B**：先在 HPRC 真实图上统计分布，用分布定阈值（需要服务器跑一次 odgi）

### D5. QC2 probe 默认长度是否随基因组大小自适应
需求文档问"probe 长度在面对不同物种（基因组大小）时，是否应该有适配性调整"。
- **A（推荐）**：固定 5 kb 默认 + 显式 `--probe-length`，文档给"probe 长度 ↔ 最小可检出
  插入长度"关系表（当前数据：5 kb probe → 1–5 kb 插入 recall 0.25，5 kb+ 0.97–0.99）
- **B**：按基因组大小自动缩放（无实证依据，不推荐）

### D6. QC2 `--mode merge` 的定位
- **A（推荐）**：作为无参考路径/rGFA 的**回退模式**，报告明确标注"低灵敏度模式"
- **B**：作为可选的快速初筛模式（用户可主动选）

---

## 11. 实施阶段划分

| 阶段 | 内容 | 产出 | 预估 |
| :---: | :--- | :--- | :--- |
| 0 | 确认 D1–D6 | — | — |
| 1 | 骨架：CLI、config、checkpoint、logging、status、naming、graphfmt | 可运行的空壳 + 单元测试 | 中 |
| 2 | `validate` + `db` | 预检可用 | 中 |
| 3 | `prepare` + `stats` | 数据准备与统计可用 | 中 |
| 4 | 迁移 QC1/QC2/QC3/QC4/QC5 | 各模块可独立运行 | 大 |
| 5 | `report`（HTML + summary.json + i18n） | 报告可用 | 中 |
| 6 | 示例数据 + smoke test + CI | 安装可验证 | 中 |
| 7 | 中英双语文档 | 用户可用 | 中 |
| 8 | 性能优化（QC2 内存、QC3 并行） | 大图可跑 | 大 |

**建议先做阶段 1–3**（骨架 + validate + db + prepare + stats），产出可验证的骨架后
再迁 QC 模块——因为 QC 模块的迁移依赖 `validate` 判定的分支和 `prepare` 的产物。

---

## 12. 本阶段不做的事

- 不改 QC 算法逻辑（只加 CLI 契约与状态映射）
- 不做 QC2 内存优化（P2，需先测出基线）
- 不做 QC3 并行（P2）
- 不做 Docker/Apptainer（P3）
- 不迁移 benchmark / 模拟代码
