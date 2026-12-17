# pgqc 封装 · 阶段二：设计文档

> 日期：2026-12-15
> 前置：`01-审计报告.md`
> 需求依据：`E:\261211\封装命令优化.md`
> 状态：**阶段 0 已完成**（D1、D3–D6 已定，D2 推迟）。可开始阶段 1（骨架）。
> 决策记录见 §10。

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
| :--- | :---: | :---: | :---: | :---: | :--- |
| P-line GFA | 本身 | `vg convert -W` | `vg convert -g` | `odgi view -g` | **重建后可用**（§4.3.1） |
| GBZ | `vg convert -g` | `vg convert -g` | 本身 | `odgi view -g \| vg convert` | **重建后可用** |
| OG | `odgi build` | `odgi build` | `odgi build` | 本身 | `odgi build` |
| deconstruct VCF | 可 | 可 | 可 | 可 | **重建后可用** |
| 图中单倍型 FASTA | 可 | 可 | 可 | 可 | **重建后可用** |

rGFA 一列的"重建后可用"前提是 §4.3.1 的 rank 0 backbone 重建成功（`SO` 连续 + L 行存在）。
重建失败时报 `E_RGFA_BACKBONE_BROKEN`，该列全部退回"不可"，并由 `validate` 提前判定。

### 4.3 rGFA 的处理

rGFA（minigraph 产出）只有 S/L 行加 `SN`/`SO`/`SR` 标签，没有路径行。

**已核实 rGFA 标签语义**（gfatools 官方 `doc/rGFA.md`、minigraph 论文 Genome Biology 2020
§"Reference pangenome graphs"）：

| 标签 | 类型 | 含义 |
| :--- | :---: | :--- |
| `SN` | Z | 节点来源的 stable sequence 名（即参考序列名，如 `chr1`） |
| `SO` | i | 节点在该 stable sequence 上的偏移 |
| `SR` | i | rank。**`0` = 节点在线性参考上；`>0` = 非参考** |

L 行也带 `SR` 标签，语义相同。rGFA 规范还要求：不允许节点间 overlap、**不允许同一对节点间
有多条边**、每个节点只对应一个来源（因此无法表示 collapsed graph）。

**决策 D3 = B：实现参考路径重建，并按需重建样本路径。**

#### 4.3.1 参考路径重建（rank 0 backbone）

```
1. 流式读 S 行，收集 SR:i:0 的节点 → 按 SN 分组
2. 每组内按 SO 升序排序
3. 用 L 行（SR:i:0）验证相邻性：SO[i+1] 应等于 SO[i] + len(node[i])，且存在 L 连接
4. 全部通过 → 生成 P 行 / W 行，路径名 = SN（作为参考样本）
5. 任一不通过 → 报 E_RGFA_BACKBONE_BROKEN，列出断裂位置，不生成路径
```

**为什么必须验证相邻性**：只按 `SO` 排序不能保证节点在图上确实相连（节点可能被后续步骤
拆分或孤立）。只有 `SO` 连续且 L 行存在时，重建的路径才是一条真实 walk。

**重建后 rGFA 的能力矩阵**：

| 模块 | 重建前 | 重建后 | 说明 |
| :--- | :---: | :---: | :--- |
| validate | 可 | 可 | 额外报告 backbone 重建结果 |
| prepare | 部分 | 可 | 可生成 P 行 GFA / GBZ / deconstruct VCF |
| stats | 可 | 可 | 拓扑统计 + 参考路径校验 |
| qc1 | 部分 | **全部** | compare_ref / vcf_score 可运行（仅参考样本） |
| qc2 | 部分 | **probe 模式可用** | 见下方限制 |
| qc3 | 不可 | **需样本路径** | 见 4.3.2 |
| qc4 / qc5 | 不可 | **可** | 需要路径长度 |

#### 4.3.2 样本路径重建（可选，需用户提供组装 FASTA）

minigraph 的 rGFA 不记录"哪个样本走过哪些节点"。要恢复样本路径只能把每个组装重新比对回图：

```bash
# 每样本一条：输出 GAF，--vc 让 col6 直接写节点 id
minigraph -cxasm --vc -t <threads> graph.rgfa.gz <SAMPLE>.fa > <SAMPLE>.gaf
# GAF → W 行
gfa-to-tabix from-gaf graph.rgfa.gz <SAMPLE>.gaf -o walks.gfa.gz
```

来源：JBrowse 2 官方文档 "Make walks for an rGFA"（`gfa-to-tabix` 工具）。

**这是可选步骤**，因为：
- 需要用户额外提供每个样本的组装 FASTA（rGFA 本身不含）
- 每个样本一次全图比对，成本随样本数线性增长
- 依赖 `minigraph`（pgqc 现有依赖清单里没有）与 `gfa-to-tabix`（JBrowse 生态工具）

**因此 rGFA 的最终能力矩阵**：

| 情况 | qc1 | qc2 | qc3 | qc4 | qc5 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| 仅有 rGFA（无组装 FASTA） | 全部 | probe（仅参考样本的 probe，见限制） | SKIP | 可 | 可 |
| rGFA + 组装 FASTA + `--rgfa-walks` | 全部 | probe | **可** | 可 | 可 |

#### 4.3.3 重建后仍存在的限制（必须写进报告）

| 限制 | 原因 | 报告状态 |
| :--- | :--- | :--- |
| qc2 probe 只覆盖 rank 0 区域 | 非参考节点的 `SN` 指向的是"首次贡献该序列的组装"，
  没有样本归属信息；把 rank>0 节点全部并入会让 probe 归属不明 | `W_RGFA_PROBE_REFERENCE_ONLY` |
| qc1 compare_ref 只对参考样本有意义 | 重建的路径只有参考一条 | `NA_SINGLE_REFERENCE_PATH` |
| 样本级污染检测需 `--rgfa-walks` | rGFA 不含样本路径 | 未提供则 SKIP |
| 无法检测"样本与图不一致" | 同上 | 未提供则 SKIP |

> **D7（次要，已倾向）**：`minigraph` 和 `gfa-to-tabix` **不纳入** pgqc 的依赖清单。
> `--rgfa-walks` 作为"外部预处理 + pgqc 读 W 行"的可选流程：用户自己跑那两条命令，
> pgqc 只负责读结果。这样不引入新依赖，也不增加许可证核查范围。

### 4.4 格式探测的输出

`pgqc validate` 的格式探测结果写进 `validate_summary.json`：

```json
{
  "graph": {
    "detected_format": "rgfa",
    "has_p_lines": false,
    "has_w_lines": false,
    "rgfa_tags": {"SN": true, "SO": true, "SR": true},
    "backbone": {"status": "reconstructable", "stable_sequences": 25, "nodes_rank0": 812345}
  }
}
```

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
| S 行缺序列（`*`） | WARN | 格式规范；带 `LN:i:` 时合法，见下方更正 |
| `*` 且无 `LN:i:`（长度未知） | WARN | 该节点被排除出总长与 N50 |
| S 行缺字段 / 节点 id 重复 | FAIL | 格式规范 |
| L 行引用不存在的节点 | FAIL | 格式规范 |
| L 行方向非法 | FAIL | 格式规范 |
| L 行缺字段 | FAIL | 格式规范 |
| L 行平行边 | WARN | GFA 合法，但 rGFA 禁止 |
| P / W 行格式错误 | FAIL | 格式规范 |
| 路径名重复（两条行占用同一名字） | WARN | 会使路径数少于行数 |
| 无 P 行且无 W 行 | WARN | 需要路径的模块会 SKIP |
| P 行与 W 行混用 | WARN | 建议统一 |
| 孤立节点（度为 0 且无路径覆盖） | FAIL | 新增硬标准 |
| 节点数与路径数完全相同（无变异） | WARN | 新增 |
| 自环占比 > 阈值 | WARN | 新增，默认 5% |
| 节点度 > 阈值（异常 hub） | WARN | 新增，默认 32 |
| 路径长度与节点累加不符 | FAIL | 内容匹配度 |
| 路径覆盖矩阵不完整（缺 sample×hap×contig） | WARN | 现有 |
| 路径覆盖矩阵重复（同一组合被多条路径占据） | WARN | 新增 |
| 节点长度 N50 过低 | 仅报告 | 需按物种标定，P3；未实现判定 |

> **2026-12-16 更正（三处与实现/研究代码不一致）**：本表早期版本与 `basic_stats.sh` 及实现均不符，
> 已按研究代码的实际判定更正——判定级别是"图能否通过"的依据，不能与实现两套说法。
>
> 1. **`*` 序列是 WARN，不是 FAIL。** `basic_stats.sh` 判 `WARN_SEQUENCE_IS_STAR`
>    （`s_status=(malformed_s==0&&duplicated_nodes==0 ? (s_missing_sequence==0?"PASS":"WARN_SEQUENCE_IS_STAR") : "FAIL")`），
>    即"格式错误或 id 重复才是 FAIL，`*` 只是 WARN"。`*` 本身是合法 GFA（序列列可为 `*`），
>    真正的问题是缺少 `LN:i:` 时长度未知，单列为一条 WARN。
>    注：`vg convert` 导出的图是否带 `*` **未在本机验证**（本地无 vg），此处不作为依据。
> 2. **loop 占比只数自环，不含"串联重复"。** 研究代码是 `if (a == b) n_loop += 1`，
>    "节点位于环上"对自环本身就有歧义（自环按定义只触及一个节点），因此按**边**计数。
> 3. **路径覆盖矩阵拆成"不完整"与"重复"两条。** 研究代码把重复单列为
>    `WARN_DUPLICATED_SAMPLE_HAP_CONTIG_PATHS`，与不完整（`WARN_INCOMPLETE_SAMPLE_HAP_CONTIG_MATRIX`）不同。
>    实现路径覆盖矩阵时发现扫描器按名字存路径、**重名被静默覆盖**（`p_lines=5` 而 `n_paths=4`），
>    矩阵因此会误报"完整"；已改为计数重复。

**决策 D4 = A：新增的三项拓扑标准全部做成配置项，默认给保守值，报告显示实测值与阈值。**

理由：这三项阈值目前没有实证依据（审计 §4.x），用 HPRC 真实图统计分布再定阈值需要
服务器跑一次 odgi，且不同物种/构建方法的分布可能差别很大。先做成配置项，
用户可以按自己的数据调整，报告里同时给出实测值与所用阈值，让判定可复核。

```yaml
# config/default.yaml
stats:
  topology:
    isolated_nodes: {level: FAIL, min_count: 1}
    loop_fraction:   {level: WARN, max_fraction: 0.05}
    hub_degree:      {level: WARN, max_degree: 32}
    report_observed: true      # 报告里始终给出实测值，即使未触发阈值
```

> **后续（不阻塞封装）**：在 HPRC 真实图上统计这三项的分布，若发现保守值过严或过松，
> 再调整默认值并把分布写进文档。

### 5.3 `qc1` 物种身份鉴定

**分支**：
```
有参考路径 → [1] compare_ref  [2] vcf_score  [3] containment  [4] sylph
无参考路径 →                                        [3] containment  [4] sylph
```

**参数**：
- `--skip-taxid`：跳过的 TaxID 白名单
- `--top-k`：每库返回 top-k（默认 5；实测 sylph 多数样本只返回 1 个命中，加大 k 基本不改变结果）
- `--rank-level`：判定层级，默认 `genus`（需求已确认属级）
- `--scaled`：sketch 缩放，默认 30000
- `--ani-tiebreak`：abundance 排第一，只有两个 taxon 丰度差在 ±1 个百分点以内才用 ANI 破平
  （默认 1.0；0 恢复纯 abundance 排序）。**不按 ANI 主排**：ANI 是相似度不是含量，且会在 100 饱和
  （261206 profiles 里 0.0148% 的人类 trace ANI=100 压过 99.985% 的酵母 ANI=98.05）。

**判定**：
| 指标 | PASS | WARN | FAIL |
| :--- | :---: | :---: | :---: |
| containment | ≥ 0.95 | 0.80–0.95 | < 0.80 |
| sylph 外来属 | 能给出任一属（识别） | — | 无法分配（unassigned） |

> 与上表原草案的差异（阶段 4 落地后修订）：`qc1_sylph_assign` 在排序前已把**目标物种自身**的
> 命中移除，因此报告给出的是"外来序列的属"——属于**识别**，不做「top-1 属 == 目标属」的
> 样本身份核对（验证过的流水线从不做该比较）。模块在 findings 里以 `QC1.SPECIES.NOTE`
> 说明这一点。

阈值来源：`documentation/docs/12-QC-v2设计方案.md` §12.3（草案，待标定）。
**必须写进配置文件的 `provenance` 字段**，并在报告里提示"该阈值在非目标人群上未验证"。

**属级判定的取舍（审计 §4.5）**：报告同时给出种级 top-1 作为 INFO，不参与判定；
文档写明"种级误标不会被检出"。

**sketch 规模**（审计 §4.6）：默认要求 sketch 大小 `n ≥ 2,000`（`qc1.min_sketch_size`；
scaled=30,000 下对应约 60 Mb 样本）。依据：p=0.95 时 95% CI 半宽 `1.96·sqrt(p(1−p)/n)` 在
n=2,000 为 0.0096，低于「5% 污染(0.95) vs 干净(1.00)」之间 0.01 的间隔。原草案写 100,000
（对应 3 Gb 基因组）在任何 QC1 样本上都达不到，仅作为告警常量存在，已作废。
若实际样本长度不足，报告里给出实测 hash 数并据此说明可分辨的最小外来占比。

### 5.4 `qc2` 外源污染检测

**双模式**：

| 模式 | 流程 | 适用 | 灵敏度 | 速度 |
| :--- | :--- | :--- | :---: | :---: |
| `probe`（默认） | probe 提取 → `gx align` → `gx taxify` → 报告 | 有参考路径 + phased VCF | 高 | 慢 |
| `merge` | 所有 FASTA 合并 → `run_gx` | 无参考路径时的回退 | 低 | 快 |

**决策 D6 = A：`merge` 是无参考路径场景的回退模式，不是可选的快速初筛。**

选 A 的理由：`merge` 模式的灵敏度低是结构性的（整个单倍型作为一条序列交给 FCS-GX，
短插入被全基因组尺度的序列稀释，覆盖度过不了阈值），把它作为用户可主动选的"快速模式"
会让用户拿到一份灵敏度未知的报告却以为是正式结论。作为回退模式时，工具已经知道
"这里没有参考路径"，可以在报告里明确标注灵敏度下降和原因。

**约束**：
- 用户显式传 `--mode merge` 且**存在**参考路径 → 拒绝执行，报
  `E_MERGE_MODE_REQUIRES_NO_REFERENCE`，说明"有参考路径时必须用 probe 模式"
- 由 `validate` 判定为无参考路径 → 自动使用 `merge`，并在报告里写
  `W_LOW_SENSITIVITY_MODE`，附上"该模式下短插入（< 5 kb）检出率显著下降"的说明
- `merge` 模式的报告状态最高只能是 `WARN`（不能给 `PASS`），因为灵敏度未知

**D3 = B 对 D6 的影响**：rGFA 重建参考路径后**也走 probe 模式**（见 §4.3.3 的限制：
probe 只覆盖 rank 0 区域），因此 `merge` 的适用面缩小到"图确实没有可用参考路径"
这一种情况（典型例子：PGGB 无参考图）。这是预期行为——回退模式用得越少越好。

> **待验证**：`merge` 模式在真实数据上的 recall 尚未测出（261214 的 linear 一侧
> 因 consensus 截断 bug 没有有效结果，261211 已修但未重跑）。上面关于"短插入被稀释"
> 的描述是基于 probe 模式的机理推断，不是实测结论。服务器重跑 linprobe 后需要补上
> merge 模式的实测 recall，再确认这段表述是否准确。
>
> 唯一相关的实测数据点（不能直接外推到全长）：261214 的 linear 报告在**截断到
> 1.23 Mb** 的 consensus 上给出 6 行整序列 EXCLUDE（`agg_cont_cov` 41–57）。
> 这说明在 1.23 Mb 这个尺度上 FCS-GX 能给出整序列判定，但不能说明 134 Mb 全长下
> 的行为，也不能推出 recall（这 6 行只覆盖 3 个样本，且截断区域里只有约 40 个
> truth 事件，占 4,911 个的 0.81%）。

**probe 参数**（语义化，内部映射）：

| 用户参数 | 内部映射 | 默认 |
| :--- | :--- | :--- |
| `--probe-length L` | `--flank = (L − median_allele_len) / 2` | 5000 → flank 2500 |
| `--probe-mode` | `--mode` | `allele` |
| `--block-gap` | 同名 | 10000 |
| `--max-block-span` | 同名 | 100000 |

**决策 D5 = A：固定 5 kb 默认 + 显式 `--probe-length`，不做随基因组大小自适应。**

不做自适应的理由：目前没有跨物种（不同基因组大小、高重复区、低复杂度区）的 probe 行为
数据，"按基因组大小缩放"没有任何实证依据，擅自引入只会让结论不可比。

**替代方案：文档给出"probe 长度 ↔ 最小可检出插入长度"的定量关系表**，
让用户按自己关心的最小污染尺度选参数（当前实测，allele 模式，flank 2500）：

| 插入长度 | 事件数 | Recall@50% |
| :--- | ---: | ---: |
| < 1 kb | 8 | 0.000 |
| 1–5 kb | 775 | 0.248 |
| 5–10 kb | 852 | 0.994 |
| 10–50 kb | 818 | 0.991 |
| 50–200 kb | 832 | 0.990 |
| 200–500 kb | 806 | 0.979 |
| ≥ 500 kb | 820 | 0.966 |

来源：`E:\261214\qc2_linprobe\new`（3 物种 × 30 样本，4,911 个事件，precision 0.9978）。

**文档必须写明**：默认 5 kb probe 下，**1–5 kb 的插入检出率只有 25%**，<1 kb 无法检出。
若用户关心 kb 级污染，需要**减小 probe 长度**（对应更短的 flank），但 probe 越短，
FCS-GX 能给出的覆盖度估计越不稳定，且 probe 总数（计算量）会上升。
这条取舍必须由用户显式选择，不能由工具默认决定。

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
- `qc2.gx_division`（FCS-GX 的 division，`run_gx --tax-id` 路径需要它）：**默认留空，按
  `species.taxid` 自动推导**，顺序为
  `gx 库的 <db>.blast_div.tsv.gz` → `taxdump nodes.dmp/division.dmp`（仅无歧义项）
  → FCS-GX 的 `blast_names_mapping.tsv`（或 `qc2.gx_blast_names_map` 指定的路径）；
  也可以显式写值（如 `anml:primates`）覆盖。推导失败时 QC2 记 SKIPPED 并说明原因，
  metrics 里的 `gx_division_source` 记录来源链。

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

**阶段 5 落地后的实现（与上文一致的部分不再重复）**：
- 结构：`pgqc/report/summary.py`（读取 `<outdir>/<module>/summary.json` 与
  `logs/<module>.run.json`，生成聚合 payload）+ `pgqc/report/html.py`（渲染）；
  命令入口 `pgqc/modules/report.py`。`report` 不做检查、不重算任何结果。
- **未运行的模块必须列出来，不能省略**：`pgqc run --until qc2` 之后 `qc3`
  没有输出目录，若从报告里消失，一次不完整的运行看起来就像完成了。缺失的
  期望模块各贡献一条 `REPORT.NOT_RUN.<MODULE>`（SKIPPED），因此总体状态不可能是
  PASS、退出码为 4。`validate` 不算期望模块（`pgqc run` 本就不执行它）。
- **读不出来的结果文件是 FAIL，不是「没有结果」**：无法解析的 `summary.json`
  生成一条 `<MODULE>.RESULT` FAIL 并点名文件；否则一个静默缺失的模块就会凭空
  造出「干净」的总体状态。
- 报告的 `summary.json` 顶层字段：`pgqc_version`、`run`（物种/taxid/图/样本数/
  outdir/lang）、`status`、`exit_code`、`complete`、`not_run`、`counts`、
  `modules[]`、`problems[]`（FAIL/WARN，最严重在前）、`findings[]`、
  `databases[]`（跨模块去重）、`run_records[]`。
- 双语实现：每条 finding 按**另一种语言重新渲染**（用 `reason_code` + 实测值 +
  `detail`），因此 `Finding` 把 `detail` 与成品 `message` 分开保存；
  `pgqc.i18n.text_for()` 是唯一实现「detail 永不丢失」规则的地方，
  模块侧 `_script.finding()` 与报告侧共用它。模板里填不上的占位符会让渲染结果
  留下字面量 `{token}`，报告此时退回模块自己写的 `message`。
- 分页：`report.max_table_rows`（或 `--max-table-rows`）为每页行数，行留在文档里、
  JS 只切换显示；只有一页的表隐藏分页器。分页文案按语言整句给出
  （en `Page {p} of {n}` / zh `第 {p} 页 / 共 {n} 页`），不做定序拼接。
- 断点续跑补接：阶段 1 写好了 `Checkpoint` 但 CLI 从未调用 `start/finish`，
  `--resume` 实际不生效；阶段 5 把每个命令路径都接到 `_run_and_record()`，
  先写 `summary.json` 再记 `finish`，并把该文件登记为复用时要校验的产物。
  模块抛异常时仍落一条 FAIL 结果（报告才能解释原因），但状态记 `failed`
  而不是 `done`，`--resume` 会重跑。
- `pgqc run` 在某个模块 FAIL 后停止后续 QC 模块，但**仍然写报告**（否则一次
  部分运行没有任何汇总）；`--until` 之后没跑的模块在报告里显示为未运行。
  `run` 打印的 payload 取自磁盘而不是本次调用，因此被 `--resume` 跳过的模块
  仍出现在汇总里。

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
│   ├── test_rgfa_backbone.py    # D3=B：rank 0 重建 + 相邻性校验
│   ├── test_status.py
│   └── test_smoke.py            # 示例数据端到端
├── docs/                        # mkdocs，中英双语
└── .github/workflows/ci.yml
```

> **现状（阶段 5 结束）与上图的差异**：`scripts/` 实际位于 `pgqc/scripts/`
> （以 `python -m pgqc.scripts.<name>` 调用），多出 `extract_from_action_report.py`，
> 没有 `species_taxonomy.py`（物种分类由 `pgqc.taxonomy` 承担，该脚本未迁移）；
> `report/` 在阶段 5 已落地（`summary.py` + `html.py`），`pgqc/modules/report.py`
> 是命令入口；`config/`、`data/example/`、`environment.yml`、`Dockerfile`、
> `CITATION.cff`、`CHANGELOG.md` 尚未建立（阶段 6–8）；`tests/` 现有 22 个文件 /
> 599 项测试。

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

**工具路径**：以上可执行文件默认取 `PATH` 上的同名命令，可在配置的 `tools:` 段里
逐个改（键为 `vg / odgi / sourmash / sylph / samtools / kmc / kmc_tools / bgzip /
tabix / gx / run_gx`，值为命令名或绝对路径）。

---

## 10. 决策记录

阶段 0 已完成（2026-12-15）。D1、D3–D6 已定，D2 推迟到发布前。

| ID | 议题 | 决策 | 落点 |
| :---: | :--- | :--- | :--- |
| D1 | 仓库可见性 | **private**（与现有两个仓库一致；论文发表后再公开） | 已创建 `gugou-big/pgqc` |
| D2 | 许可证 | **推迟**，发布前再定 | — |
| D3 | rGFA 支持深度 | **B**：从 `SN`/`SO`/`SR` 重建参考路径，按需重建样本路径 | §4.3 |
| D4 | `stats` 拓扑硬标准阈值 | **A**：全部做成配置项，默认保守值，报告显示实测值 | §5.2 |
| D5 | QC2 probe 长度是否自适应 | **A**：固定 5 kb 默认 + 显式 `--probe-length`，文档给定量关系表 | §5.4 |
| D6 | QC2 `--mode merge` 定位 | **A**：无参考路径场景的回退模式，不作为可选快速初筛 | §5.4 |

### D1 仓库可见性
`pgqc` 创建为 **private**。需求文档写"GitHub 仓库全英文介绍"，未指明可见性；
按现有两个仓库（`PanHiC`、`pangenome-qc`）的惯例保持私有。

### D2 许可证（推迟）
发布前再定。倾向 MIT（与多数生信工具兼容，HPC 用户无顾虑），但需先核查
fcs-gx / vg / odgi / sylph / sourmash / kmc 的许可证兼容性（审计遗留项）。
**在 LICENSE 落地前，仓库内不写许可证声明**，README 里保持"to be decided"。

### D3 rGFA 支持深度 = B
从 `SN`/`SO`/`SR` 标签重建 rank 0 参考路径（必须验证 `SO` 连续 + L 行存在），
使 rGFA 支持 QC1 全部步骤、QC2 probe 模式、QC4/QC5；样本路径需用户提供组装 FASTA
后用 `minigraph -cxasm --vc` + `gfa-to-tabix from-gaf` 重建（可选）。详见 §4.3。

### D4 `stats` 拓扑硬标准阈值 = A
孤立节点、loop 占比、hub 度三项全部做成配置项，默认保守值（FAIL / 5% / 32），
报告始终显示实测值与所用阈值。后续在 HPRC 真实图上统计分布后再调整默认值，
但不阻塞封装。详见 §5.2。

### D5 QC2 probe 长度 = A
固定 5 kb 默认 + 显式 `--probe-length`，不做随基因组大小自适应（无实证依据）。
文档给出"probe 长度 ↔ 最小可检出插入长度"的定量关系表。详见 §5.4。

### D6 QC2 `--mode merge` = A
`merge` 是无参考路径场景的回退模式。有参考路径时显式传 `--mode merge` 会被拒绝。
`merge` 模式报告状态最高只能是 WARN。详见 §5.4。

### 遗留的次要决策（不阻塞阶段 1）

| ID | 议题 | 倾向 |
| :---: | :--- | :--- |
| D7 | `minigraph` / `gfa-to-tabix` 是否纳入依赖清单 | **不纳入**：`--rgfa-walks` 作为"外部预处理 + pgqc 读 W 行"的可选流程，用户自己跑那两条命令 |
| D8 | 依赖许可证核查范围 | 写 LICENSE 前逐个确认，纳入阶段 8 |

---

## 11. 实施阶段划分

| 阶段 | 内容 | 产出 | 预估 |
| :---: | :--- | :--- | :---: |
| 0 | 确认 D1–D6 | — | **已完成** |
| 1 | 骨架：CLI、config、checkpoint、logging、status、naming、graphfmt（含 rGFA 探测与 backbone 重建） | 可运行的空壳 + 单元测试 | 中 |
| 2 | `validate` + `db` | 预检可用 | 中 |
| 3 | `prepare` + `stats` | 数据准备与统计可用 | 中 |
| 4 | 迁移 QC1/QC2/QC3/QC4/QC5 | 各模块可独立运行 | 大 |
| 5 | `report`（HTML + summary.json + i18n） | 报告可用 | 中 |
| 6 | 示例数据 + smoke test + CI | 安装可验证 | 中 |
| 7 | 中英双语文档 | 用户可用 | 中 |
| 8 | 性能优化（QC2 内存、QC3 并行）+ 许可证核查 | 大图可跑、可发布 | 大 |

**建议先做阶段 1–3**（骨架 + validate + db + prepare + stats），产出可验证的骨架后
再迁 QC 模块——因为 QC 模块的迁移依赖 `validate` 判定的分支和 `prepare` 的产物。

---

## 12. 本阶段不做的事

- 不改 QC 算法逻辑（只加 CLI 契约与状态映射）
- 不做 QC2 内存优化（P2，需先测出基线）
- 不做 QC3 并行（P2）
- 不做 Docker/Apptainer（P3）
- 不迁移 benchmark / 模拟代码
- 不写 LICENSE（D2 推迟到发布前）
