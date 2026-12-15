# pgqc 封装 · 阶段一：现有代码审计报告

> 日期：2026-12-15
> 审计对象：`E:\261211\code`（53 个文件，17,399 行）、`documentation/src`（QC3 / QC4 / QC5 / 基本统计 / 格式转换）、
> GitHub `gugou-big/pangenome-qc`（143 个文件，HEAD）、实测结果 `E:\261208`、`E:\261214`
> 依据需求：`E:\261211\封装命令优化.md`

---

## 0. 结论摘要

现有质控逻辑本身是可用的，三个核心质控点（QC1 物种、QC2 污染、QC3 图-组装一致性）都已在真实数据
（HPRC Minigraph-Cactus）上跑通，并且有模拟金标准评估。但**当前形态不是一个可交付的软件**，
差距集中在四个方面：

| 方面 | 现状 | 封装必须解决 |
| :--- | :--- | :--- |
| 代码组织 | 两套分叉副本，质控与 benchmark 混放 | 单一代码源，剥离模拟/评估代码 |
| 可移植性 | 服务器绝对路径、conda 环境名、SLURM 头硬编码 | 全部改为配置项 |
| 输入契约 | 无元数据文件，参考样本靠人工指定，rGFA 直接报错 | `validate` 预检 + 格式探测层 |
| 输出契约 | 文本 / TSV，无统一状态，无 JSON，无 HTML | 状态模型 + `summary.json` + 自包含 HTML |

**一个必须先说的风险**：GitHub 上 `pangenome-qc` 仓库的 `src/` 是**旧版本**。三个关键文件与
`261211/code` 不一致（见 §2.1）。任何人从仓库 clone 下来跑，用的是旧逻辑。封装的第一件事是
确定唯一代码源，否则新仓库会继承这个隐患。

---

## 1. 现有实现清单

### 1.1 `E:\261211\code`（当前代码基准）

| 模块 | 文件 | 行数 | 说明 |
| :--- | :--- | ---: | :--- |
| 数据准备 | `prepare_data.sh` | 886 | GFA→P-line GFA / GBZ / OG / deconstruct VCF / 图中单倍型 FASTA / sourmash sketch |
| QC1 | `qc1_species_v2.sh` | 416 | 外部参考 containment（sourmash）+ sylph 物种归属 |
| QC1 | `qc1_containment.py` | 300 | FracMinHash containment 计算 |
| QC1 | `qc1_sylph_assign.py` | 366 | sylph 结果属/种汇总、古菌过滤 |
| QC1 | `qc1_compare_ref.py` | 530 | 参考路径一致性（需 GBZ） |
| QC1 | `qc1_vcf_score.py` | 372 | 变异碱基差异分数（需 deconstruct VCF） |
| QC1 | `run_qc1_v2.sh` | 345 | 7 步流程，含模拟与评估 |
| QC2 | `qc2_vcf_to_fcs_gx_probes.py` | 1,409 | probe 提取（allele / haplotype 双模式） |
| QC2 | `qc2_pan_fcs_report.py` | 2,452 | gx hits → 污染簇 / 区间 / 样本汇总（内存瓶颈在此） |
| QC2 | `run_qc2_threshold_panel.sh` | 337 | 阈值标定面板（含模拟） |
| QC2 | `run_qc2_linear_probe_benchmark.sh` | 394 | linear vs probe 对照（含模拟） |
| 辅助 | `vector_scan.py` / `vector_tiered.py` | 573 / 210 | 载体/接头筛查（exact / tiered） |
| 辅助 | `names.py` | 264 | PanSN 路径名解析（唯一命名规则来源） |
| 辅助 | `species_taxonomy.py` | 228 | 分类学谱系处理 |
| 辅助 | `setup_species_db.sh` / `setup_univec_db.sh` | 805 / 88 | 数据库构建 |
| 公共 | `common.sh` | 444 | 全部路径、环境、阈值、probe 参数 |
| 模拟/评估 | `pangenome_sim.py` 等 15 个文件 | ~5,800 | **封装时必须剥离** |

### 1.2 `documentation/src`（261211 中没有，必须从这里取）

| 模块 | 文件 | 行数 | 说明 |
| :--- | :--- | ---: | :--- |
| QC3 | `qc/qc3_v2.sh` | 472 | 图单倍型 vs 组装单倍型，KMC 双向差集 + 定位 |
| QC3 | `qc/qc3_build_asm_subset.py` | 270 | 组装子集构建 |
| QC3 | `qc/qc3_locate_mismatch.py` | 463 | k-mer 差异 → 坐标区间 |
| QC3 | `qc/qc3_sourmash_score.py` | 193 | sourmash 打分（可替代 KMC） |
| QC4/QC5 | `qc/qc45_genome_size_check.py` | 817 | 基因组大小 + 异常短片段 |
| 统计 | `basic_tools/pangenome_stats/basic_stats.sh` | 677 | 六类图统计 |
| 统计 | `basic_tools/pangenome_stats/compare_samples.py` | — | 样本名集合差比对 |
| 转换 | `basic_tools/format_conversion/graph_format.sh` | — | GFA ↔ rGFA ↔ GBZ |
| 辅助 | `basic_tools/format_conversion/annotate_bed.sh` | — | 线性报告迁移到图 |

> QC3 已在 `E:\261122` 有一份同内容副本（`diff` 确认与 `documentation/src` 完全一致），
> 说明 `documentation/src` 是 QC3 的当前版本。

### 1.3 实测结果现状

| 结果 | 位置 | 关键数字 |
| :--- | :--- | :--- |
| QC2 阈值标定 | `E:\261208\qc2_out\qc2_thresholds.tsv` | 7 个分类档，cross_domain recall 0.647 / FPR 0.0100 |
| QC2 probe 方法 | `E:\261214\qc2_linprobe\new` | bp_recall 0.9667，event_recall@50% 0.8664，precision 0.9978 |
| QC2 linear 方法 | 同上 | **尚无有效结果**（consensus 截断 bug，261211 已修未验证） |
| QC1 benchmark | `E:\261214\qc1_benchmark` | 4 Mb 样本仅 117–150 个 hash，低占比档不稳定 |
| 接头检测 | `E:\261214\adaptor` | exact 模式：0 错配 99.9%，错配 5% 降至 0.1%；tiered 未跑 |

---

## 2. 代码一致性问题（封装前必须解决）

### 2.1 两套代码副本已经分叉

| 文件 | `documentation/src`（= GitHub） | `E:\261211\code` | 差异 |
| :--- | ---: | ---: | :--- |
| `qc2_pan_fcs_report.py` | 2,318 行 | 2,452 行 | 261211 多出 `alt_spans` 插入内过滤、`lift_to_genome_span`、`;` 分隔修复 |
| `qc1_sylph_assign.py` | 242 行 | 366 行 | 261211 多出属级汇总 |
| `vector_scan.py` | 534 行 | 573 行 | 261211 多出 `--match-mode tiered` |
| `qc2_vcf_to_fcs_gx_probes.py` | 1,385 行 | 1,409 行 | 261211 多出 `alt_spans` 列、variant_count 修复 |

其余 5 个文件（`qc1_containment.py`、`qc1_compare_ref.py`、`qc1_vcf_score.py`、`names.py`、
`prepare_data.sh`）两边一致。

**处理方式**：以 `261211/code` 为唯一代码源，GitHub `pangenome-qc` 仓库标记为归档（只读），
不再维护。

### 2.2 硬编码的服务器环境

`common.sh` 中的默认值全部绑定在一台服务器上：

```
ROOT=/disk/gulin/guoxin            # 全部数据/结果根目录
CONDA_ENV=guoxin                   # 环境名
VG=${ROOT}/code/vg-1-78            # vg 以二进制副本形式放在代码目录
GX_DIST=/home1/gulin/code/fcs-gx/dist
```

`qc3_v2.sh`、`qc45_size_check.sh` 带 `#SBATCH` 头和 `<CODE_DIR>` / `<DATA_DIR>` 占位符，
只能在 SLURM 上跑。`pangenome_sim.py` 里的注释也写死了服务器路径。

**处理方式**：全部移到 `config/default.yaml` + 环境变量覆盖；SLURM 头剥离为可选的
`--slurm` 模板生成器。

### 2.3 质控代码与模拟/评估代码混放

`261211/code` 中有 15 个文件（~5,800 行）属于 benchmark：模拟（`pangenome_sim.py`、
`mk_species_spikes.py`、`mk_qc1_fa_series.py`、`spike_probe_adapters.py`）、评估
（`benchmark_eval.py`、`benchmark_interval_eval.py`、`stratified_recall.py`、`roc_sweep.py`、
`qc2_calibrate_thresholds.py`、`compare_gx_modes.py`、`eval_*.py`）、测试
（`test_*.py`、`tests_alt_spans.py`）。

**处理方式**：新仓库只保留 `tests/` 下的单元测试和 smoke test；benchmark 留在
`pangenome-qc`（归档仓库）或单独仓库，并在文档中给出复现实验的指针。

### 2.4 缺少输入完整性硬校验（已造成一次实际错误）

261214 的 linear 方法里，`bcftools consensus` 在 chr10:1235441 遇到多等位位点中止，
所有 78 个单倍型 FASTA 只有 1.23 Mb（chr10 的 0.9%），而**没有任何检查**，run_gx 照常跑完、
报告照常生成，只是"报告只有 6 行"。这条错误直到对比 probe 结果时才被发现。

**处理方式**：`validate` 和 `prepare` 阶段对每个产物做"长度/行数/ID 集合"三重校验，
不通过直接 FAIL 并给出原因码，而不是继续往下跑。

---

## 3. 用户视角：提交数据的人会卡在哪里

### 3.1 没有入口，也没有"我该提供什么"的契约

现在要跑 QC2，需要知道：先跑 `prepare_data.sh --gbz --vcf`，再跑
`qc2_vcf_to_fcs_gx_probes.py`，再手动 `zcat | gx split-fasta | gx align`，再跑
`qc2_pan_fcs_report.py`，并且要自己拼 6 个路径参数。没有一个命令能说清"给我图和元数据，
我告诉你缺什么"。

### 3.2 格式支持有硬缺口

`prepare_data.sh` 要求 GFA 含 P 行或 W 行；**rGFA（仅 S/L 行）直接报错退出**。这意味着
minigraph 构建的图完全无法进入 QC1/QC2/QC3，只能做 QC4/QC5 和基本统计。而需求里明确写了
要支持 rGFA。这是当前最大的功能缺口。

> **阶段 0 决策（D3 = B）**：rGFA 的 `SN`/`SO`/`SR` 标签语义已核实（gfatools 官方
> `doc/rGFA.md`、minigraph 论文），rank 0 节点按 `SN` 分组、按 `SO` 排序即参考
> backbone，因此可以重建参考路径。设计见 `02-设计文档.md` §4.3。样本路径需用户
> 提供组装 FASTA 后用 minigraph 重新比对回图（可选）。
> **本节描述的是现有代码的缺口，不是最终能力边界。**

### 3.3 参考样本要人工指定

`prepare_data.sh` 的 `-P/--ref-sample` 必须显式给（或从 W/P 行推断）。给错不会报错，
会让 deconstruct 静默错位。v2.1 已改为"多候选时报错并列出"，但仍需人工判断。

### 3.4 输出不是给机器看的

所有模块输出文本报告和 TSV，没有 JSON，没有统一状态字段，没有退出码约定。数据库入库流程
无法自动判断"这个样本能不能入库"，只能人工读文本。

### 3.5 数据库要自己准备，且没有版本记录

FCS-GX 库 464 GiB（`gx-db` 实测），sylph 三个库、taxdump、UniVec、物种大小文件都要手工
下载放到固定路径。报告里不记录库版本，换库之后结论无法复现。

### 3.6 资源门槛高且没有预估

实测 run_gx 单次运行：15:19 启动 → 17:22 载入完成 → 20:38 结束，共 3 小时 19 分，
`MemAvailable 937 GiB`（库需 464 GiB）。用户在小服务器上会直接 OOM，而当前没有任何
"你这台机器跑不了"的预检。

### 3.7 没有断点续跑和资源预估

每个脚本各自实现"产物存在就跳过"，但跨模块没有 checkpoint。大图跑到 QC2 失败，
需要人工判断从哪一步继续。

---

## 4. 专家视角：对质控逻辑的技术性质疑

### 4.1 QC2 的 `min-rank` 默认值会整组丢弃同界污染（已实测确认）

`cross_kingdom` 意味着只保留"与目标物种不同界"的污染。对人类图谱：

| 污染物种 | 分类关系 | FCS-GX div | cross_kingdom 能通过 |
| :--- | :--- | :--- | :--- |
| E. coli | 原核 → 跨界 | `prok:g-proteobacteria` | 是 |
| 酿酒酵母 | 真菌 → 跨界 | `fung:budding yeasts` | 是 |
| 果蝇 | 昆虫，与人同属动物界 | `anml:insects` | **否，全部丢弃** |

实测后果：30 个样本中果蝇 10 个样本 recall 全部为 0，总体 event_recall@50% 只有 0.5836。
改为 `cross_phylum` 后：bp_recall 0.6582 → 0.9667，event_recall@50% 0.5836 → 0.8664，
三个物种均落在 0.849–0.876，precision 保持 0.9978。

**结论**：默认值必须改为 `cross_phylum`，并写进配置文件和报告的"本次参数"栏。
这一条同时也说明：**任何涉及分类学过滤的参数，默认值都必须用多物种模拟验证过**。

### 4.2 QC2 阈值只在"人 chr10 + 12 物种"上标定，近缘档没有可用阈值

`E:\261208\qc2_out\qc2_thresholds.tsv` 的 7 个档位中：

| rank | min_length | recall | 状态 |
| :--- | ---: | ---: | :--- |
| cross_domain | 2040 | 0.6473 | 有效 |
| cross_kingdom | 2040 | 0.6553 | 有效（clamped） |
| cross_phylum | 2042 | 0.5604 | 有效（clamped） |
| cross_class | 2042 | 0.5287 | 有效（clamped） |
| cross_order | 24458 | **0.0000** | 无正样本，未标定 |
| within_order | 24458 | **0.0000** | 无正样本，未标定 |
| within_family | 24458 | **0.0000** | 无正样本，未标定 |

后三档的 `min_length` 被钳到 24458（模拟里没有这么短的近缘污染），recall 为 0。

**结论**：报告里这三档必须显示 `NA`（未标定）而不是 `PASS`（未检出）。文档必须写明
"本工具对同科/同目/同属污染没有经验证的检测能力"。这是能力边界，不是 bug，但必须诚实呈现。

### 4.3 probe 长度没有跨物种适配

当前固定 `allele` 模式、flank 2500、单变异一个 probe（中位 ~5 kb）。
对比数据：

| 方案 | probe 中位长度 | 20 kb+ 事件 recall |
| :--- | ---: | ---: |
| FCS4 基准（alt_allele） | 4,695 bp | 0.94–1.00 |
| 261208（haplotype, flank 1000, span 50000） | 51,394 bp | 0.33 |
| 261214（allele, flank 2500） | ~5 kb | 0.94–1.00 |

机理明确：FCS-GX 在每条 probe 内算外来序列覆盖度，52 kb 的 probe 里 1 kb 插入只占 2%，
过不了覆盖度阈值。但"5 kb 对所有物种都合适吗"没有验证过——大基因组、高重复区域、
低复杂度区域的 probe 行为可能不同。

**结论**：`--probe-length` 必须暴露给用户，并在文档给出"probe 长度 ↔ 最小可检出插入长度"
的定量关系（当前数据：5 kb probe 下 1–5 kb 插入 recall 0.25，5 kb 以上 0.97–0.99）。

### 4.4 QC1 用单一外部参考做 containment，会把群体结构算成"不一致"

QC1 v2 的核心是"样本 vs 外部参考"的 FracMinHash containment。这个设计避免了自己图和自己
比的循环论证（这是对的），但对多人群泛基因组，样本与参考的遗传距离本身就会拉低 containment。
当前 PASS ≥ 0.95 / WARN ≥ 0.80 的阈值是在什么人群上标定的，文档里没有交代。

**结论**：阈值来源必须写进配置文件（数据集 + 日期 + 人群），并且报告要给出
"该阈值在非目标人群上未验证"的提示。

### 4.5 QC1 属级判定会放过种级误标

按需求 QC1 改为"命中属即可"。这提高了对近缘物种的容忍度，代价是**种级误标不会被检出**
（例如把黑猩猩样本标成人类，属级判定为 Homo 通过）。这是用户明确的选择，但必须：
- 在报告里同时给出种级 top-1 结果（作为 INFO，不参与判定）；
- 文档写明这一取舍。

### 4.6 QC1 的 sketch 规模不足，低占比档不稳定

4 Mb 固定样本长度、`SCALED=30000` → 只有 117–150 个 hash（4,000,000 / 30,000 ≈ 133）。
实测 0.10–0.20 污染占比档位结果在 0/10 与 8/10 之间跳动；旧实验用 134 Mb chr10 时有
约 4,467 个 hash，结果稳定。酵母在 0.50 档 sylph 0 命中（2 Mb 酵母序列用 20 kb 片段
只覆盖 12 Mb 酵母基因组的 ~17%）。

**结论**：默认样本长度建议 ≥ 20 Mb（~667 hash），或按"要分辨的最小污染占比"反推所需 hash 数
（文档给出公式）。当前 4 Mb 只适合作为快速 smoke test。

### 4.7 QC2 依赖 phased VCF，无参考路径的图会失效

`qc2_vcf_to_fcs_gx_probes.py --require-phased` 要求 deconstruct VCF 是相位的。
PGGB 产出的图通常没有单一参考路径，`vg deconstruct` 无从谈起。此时必须走
"所有 fa 合并后直接 run_gx"（`--mode merge`）的回退路径。

**结论**：这个分支必须由"是否存在可用参考路径"驱动（不是由构建软件名字驱动），并且
`validate` 阶段就要判定出来、写进报告的 SKIPPED 原因。

### 4.8 QC3 串行，且只在有组装时可用

`qc3_v2.sh` 单样本单倍型串行处理，44 样本 × 2 单倍型 = 88 次 KMC 往返。
需求要求样本级并行并受 `--threads` 总预算控制。

### 4.9 QC4/QC5 阈值缺乏依据

`qc45_genome_size_check.py` 的 `short_threshold` 默认 200 bp。异常短序列的判定标准没有
文献依据或标定过程。需求里用户也说"这部分较为简单，用户定义好即可"，因此必须做成显式配置项
并在报告里显示所用阈值。

### 4.10 载体筛查的假阳性集中在少数条目

`E:\261214\adaptor` 的 control（20,000 个未植入接头的 probe）有 263 个假阳性（1.315%），
集中在少数 UniVec 条目（例如 `gnl|uv|U03498.1:4889-5243` 出现 153 次）。这些条目与人类 DNA
本身重合。

**结论**：提供 `--exclude-vectors` 或在库构建阶段剔除，并在报告里列出被排除的条目。

---

## 5. 任务优先级

判据：**不完成则整体不可用** = P0。

| 优先级 | 任务 | 不做的后果 | 难度 | 依赖 |
| :---: | :--- | :--- | :---: | :--- |
| **P0** | 确定唯一代码源（261211），GitHub 旧仓库归档 | 新仓库继承分叉代码，结论不可复现 | 低 | — |
| **P0** | 剥离模拟/benchmark 代码 | 软件包带着 5,800 行无关代码，用户困惑 | 低 | — |
| **P0** | 去硬编码（路径 / 环境名 / SLURM 头） | 换机器即失败 | 中 | — |
| **P0** | 元数据 schema + `pgqc validate` | 无法在跑重计算前发现输入错误 | 中 | taxdump |
| **P0** | 统一状态模型 + `summary.json` + 退出码 | 数据库入库无法自动化 | 中 | — |
| **P0** | 输入完整性硬校验（长度/行数/ID 集合） | 重演 261214 的静默截断 | 中 | — |
| **P1** | 格式探测与转换层（含 rGFA） | minigraph 图完全无法质控 | 高 | vg / odgi |
| **P1** | `pgqc db`（list/download/check/info + 版本入报告） | 结果不可复现 | 中 | — |
| **P1** | 断点续跑（统一 checkpoint 机制） | 大任务中断即重跑 | 中 | — |
| **P1** | 线程预算统一（`--threads` 总预算，工具内部分配） | 线程超订反而更慢 / OOM | 中 | — |
| **P1** | QC2 双模式（probe / merge）+ 无参考分支 | PGGB 类图无法做 QC2 | 中 | P0 validate |
| **P1** | `config/thresholds.yaml`（含来源数据集与日期） | 阈值来源不明 | 低 | — |
| **P1** | QC2 `min-rank` 默认改 `cross_phylum` | 同界污染整组漏检 | 低 | — |
| **P1** | 资源预估（validate 阶段给出内存/磁盘/时间） | 小服务器直接 OOM | 中 | — |
| **P2** | `qc2_pan_fcs_report.py` 内存优化（流式/分批） | 大图 OOM | 高 | — |
| **P2** | QC3 样本级并行 | 88 次 KMC 往返太慢 | 中 | 线程预算 |
| **P2** | QC1 无参考分支（跳过前两步） | 无参考图 QC1 报错 | 低 | P0 validate |
| **P2** | `stats` 硬标准（孤立节点 / loop 等 FAIL 项） | 统计部分没有判定力 | 中 | — |
| **P2** | i18n 双语原因码 + 自包含 HTML 报告 | 用户读不懂 / 离线环境打不开 | 中 | 状态模型 |
| **P2** | 中英双语文档（mkdocs） | 用户不会用 | 中 | — |
| **P3** | QC4 MySQL 占位接口 | — | 低 | — |
| **P3** | 容器（Docker / Apptainer） | HPC 部署不便 | 中 | — |
| **P3** | 示例数据集 + smoke test + CI | 安装无法验证 | 中 | — |

---

## 6. 本轮（12-11 → 12-15）已修复但**尚未在服务器验证**的项

这些改动都在 `E:\261211\code`，本地只做了语法检查和合成数据测试：

| 项 | 改动 | 本地验证 | 服务器状态 |
| :--- | :--- | :--- | :--- |
| linprobe linear consensus 截断 | step 3 重写：改用 biallelic CLEAN_VCF、per-haplotype 命名、长度硬校验 | `bash -n`；awk 逻辑用合成行验证 | 未跑 |
| linprobe 缺失的 truth lift / pred 解析 | 补回 `lift_truth_to_consensus.py` 和 `extract_from_action_report.py` 调用 | `bash -n` | 未跑 |
| QC2 `min-rank` | 默认 `cross_kingdom` → `cross_phylum` | 已在 261214 结果上验证有效 | 已在 linprobe 生效；qc2panel 未重跑 |
| probe 默认参数 | `haplotype`(flank 1000/5000/50000) → `allele`(2500/10000/100000) | 已在 261214 结果上验证有效 | 已在 linprobe 生效 |
| 插入内过滤（`alt_spans`） | probe 元数据记录插入区间，报告只计插入内碱基并换算回参考坐标 | `tests_alt_spans.py` ALL_OK | 未用真实 VCF 跑 |
| `variant_count` 截断 bug | 截断前计数；`variant_list` 按 `;` 切分 | `py_compile` | 未跑 |
| 接头 tiered 模式 | `--match-mode exact\|tiered`，分档阈值 | `test_vector_tiered.py` 通过（合成数据 0 假阳性） | 未跑 |
| QC1 纯 FASTA benchmark | 新增 `mk_qc1_fa_series.py` + `run_qc1_fa_benchmark.sh` | `test_mk_qc1_fa_series.py` ALL_OK | 已跑（4 Mb 规模偏小） |

---

## 7. 审计中发现的需求文档与代码不一致之处

| 需求文档写法 | 代码现状 | 建议 |
| :--- | :--- | :--- |
| "QC4 的物种大小文件支持 txt，预留 MySQL 接口" | 只有 txt，无 MySQL 占位 | 封装时加占位配置（不激活） |
| "QC5 用户定义好即可" | `short_threshold` 默认 200 bp，无文档 | 做成配置项 + 报告显示 |
| "probe 长度 `--probe-length`" | 现为 `--flank` + `--mode` + `--block-gap` + `--max-block-span` 四个参数 | 封装时给一个语义化的 `--probe-length`，内部映射到 flank |
| "QC3 图内比较 0.99 / 图与组装 0.9" | `qc3_v2.sh` 只有 `PASS_THRESHOLD=0.90` | 需要拆成两个阈值 |
| "basic_stats 需补充硬标准" | 现有 PASS/WARN 只覆盖 S/L/P/W 行格式，无拓扑判定 | 新增孤立节点、loop、度分布异常等 |
| "检测阈值暂用当前测试结果，写入 config/thresholds.yaml" | 阈值在 `E:\261208\qc2_out\qc2_thresholds.tsv`，未进代码 | 封装时转成 YAML 并注明来源 |

---

## 8. 下一步

见 `02-设计文档.md`。审计阶段到此结束，不在本文档中展开实现细节。
