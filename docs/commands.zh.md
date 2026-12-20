# 命令

每个质控点一个子命令，另加 `run` 跑整条流水线。公共选项挂在每个子命令上，所以 `pgqc qc2 --threads 8` 与 `pgqc --threads 8 qc2` 都可以。

## 公共选项

| 选项 | 含义 |
| :--- | :--- |
| `--metadata YAML` | 元信息文件；除 `report`、`db`、`util` 外均必填 |
| `--outdir DIR` | 输出目录（默认 `pgqc_out`） |
| `--config YAML` | 阈值、工具路径、数据库路径 |
| `--threads N` | 总线程预算，内部分配 |
| `--tmpdir DIR` | 大型中间文件的暂存目录 |
| `--lang {zh,en}` | 报告语言 |
| `--log-level {DEBUG,INFO,WARNING,ERROR}` | 默认 `INFO` |
| `--resume` / `--force` | 复用已完成模块（默认）/ 全部重算 |
| `--dry-run` | 只解析输入并打印计划，不实际运行 |

## `pgqc validate`

预检。几秒内回答一个问题：*这套输入跑流水线能得到有意义的结果吗？* 在这里发现的问题只花一分钟；三小时 FCS-GX 跑完才发现的同一个问题，要花掉整次运行。

| 选项 | 含义 |
| :--- | :--- |
| `--skip-resources` | 不估算内存、磁盘与耗时 |
| `--emit-gwh-tsv` | 打印 38 列 GWH 提交表并退出 |
| `--gwh-out TSV` | 把该表写到此文件而非标准输出 |

检查物种与 taxid 能否在 taxdump 中解析、图的格式以及 vg/odgi 是否读得进去、命名规则对图里路径是否成立、声明的样本、参考路径与参考 FASTA 是否一致、声明的组装，以及这次运行真正会读到的数据库。

`validate` 不属于 `pgqc run` 的一部分；请先单独跑。

## `pgqc prepare`

统一格式，产出各 QC 模块要读的一切。

| 选项 | 含义 |
| :--- | :--- |
| `--keep-fa` | 保留提取出的单倍体 FASTA（默认 sketch 后删除） |
| `--sketch-only` | 只为已存在的 FASTA 建 sketch |
| `--no-vcf` | 不构建 deconstruct VCF |
| `--rgfa-walks GFA` | 由 rGFA 在外部构建出的、带 W 行的 GFA |

写出 `graph.p.gfa`、`graph.gbz`、`graph.og`、`graph.pb`、`graph.deconstruct.vcf.gz`（+ `.tbi`）、`paths.tsv`、`haplotypes/<stem>.fa`、`sigs/<stem>.sig`，以及记录每个产物与每项校验的清单。

提取出的单倍体会先对照路径表校验，之后才被使用。`prepare` 之后的每一步读的是它的产物，不是原始图。

## `pgqc stats`

图统计与拓扑硬检查。不需要外部工具。只读 GFA 文本；GBZ 或 ODGI 图必须先转换，`stats` 会直说，而不是报出一份它从没读过的文件的数字。

## `pgqc qc1`

物种身份。

| 选项 | 含义 |
| :--- | :--- |
| `--rank-level {genus,species,family}` | 判定所在的分类阶元（默认 genus） |
| `--top-k N` | 每个库报告的命中数 |
| `--skip-taxid TAXID` | 在 sylph 报告中忽略某个 taxid（可重复） |

四步：参考路径检查 → VCF 等位基因评分 → 对外部组装的 containment → 对 containment 标记出的样本跑 sylph。

sylph 回答的是*外源序列是什么*，不是*这是不是声明的物种*：目标自身的命中在排序前已被剔除，所以被标记样本的首位必然是污染。它作为**鉴定结果**报告，不与声明的属做比对。

## `pgqc qc2`

外源污染。

| 选项 | 含义 |
| :--- | :--- |
| `--mode {probe,merge}` | `probe`（默认）或 `merge`；merge 仅在无参考路径时有效 |
| `--probe-length BP` | 目标探针长度（默认 5000） |
| `--probe-mode {allele,haplotype}` | 探针构建方式 |
| `--min-rank RANK` | 报告的最小分类距离（默认 `cross_phylum`） |
| `--thresholds YAML` | 校准过的阈值文件 |

`min-rank` 可取 `cross_domain`、`cross_kingdom`、`cross_phylum`、`cross_class`、`cross_order`、`within_order`、`within_family`。后三个在校准集里没有阳性样本，未校准。

probe 模式：由 deconstruct VCF 构建变异探针 → `gx split-fasta | gx align` → `gx taxify` → 区间报告。merge 模式把每条完整单倍体作为一条序列交给 `run_gx`；它的状态上限是 `WARN`，因为短插入会被全基因组序列稀释、检出概率低得多。

配置了 UniVec 库时，接头筛查会在 `graph.p.gfa` 上运行。

## `pgqc qc3`

图与组装一致性。

| 选项 | 含义 |
| :--- | :--- |
| `--score-engine {hybrid,kmc,sourmash}` | `hybrid` 先打分，只把低于通过阈值的样本交给 KMC |

把每个声明的组装与对应的图单倍体做比较。长度门控在任何序列比较之前执行：超出 `[length_ratio_min, length_ratio_max]` 则比较无意义、跳过；高于 `diploid_suspect_ratio` 则告警「可能是合并的二倍体」。

`sourmash` 引擎只给分数——sketch 是 k-mer 的抽样，无法从中推出错配区间。

## `pgqc qc4`

单样本单倍体基因组大小，对照该物种可接受范围。不需要外部工具。

## `pgqc qc5`

长度低于阈值的路径。

| 选项 | 含义 |
| :--- | :--- |
| `--short-threshold BP` | 报告短于此长度的路径（默认 200） |

## `pgqc report`

汇总各模块写出的结果。不做 QC，也不需要元信息，所以可以只凭输出目录生成报告。

| 选项 | 含义 |
| :--- | :--- |
| `--max-table-rows N` | HTML 表格每页行数（默认 500） |

写出 `<outdir>/summary.json`、`<outdir>/report.html` 以及每个模块的 `<outdir>/<module>/report.html`。没跑过的模块会被列为「未运行」而不是被丢掉；结果文件读不懂算 `FAIL`，不算「不存在」。

## `pgqc run`

按顺序跑整条流水线：

```
prepare → stats → qc4 → qc5 → qc1 → qc2 → qc3 → report
```

| 选项 | 含义 |
| :--- | :--- |
| `--until MODULE` | 跑完该模块后停止（默认 `report`） |
| `--skip MODULE` | 跳过某模块（可重复） |
| `--stop-on-fail` | 在第一个 `FAIL` 的 QC 模块处停止 |

**默认情况下 `FAIL` 不会终止流水线。** 每个 QC 点是彼此独立的结论：几秒钟的 `stats` FAIL 说明不了 QC3 的长度门控或 QC4 的基因组大小会不会过，在那里停下会隐藏掉用户随后得重跑（可能长达数小时）才能拿到的结果。所有模块都会跑，报告如实呈现每一条结论。想省时间请用 `--skip` 或 `--until` 主动排除某个模块，`--stop-on-fail` 可恢复旧行为。

真正无法运行的模块会报 `SKIPPED` 并写明原因，它不是 `FAIL`，也不会终止任何东西。

报告**总会**写，即使带了 `--until`：之后的模块显示为未运行，这正是让运行看起来不完整、而不是静默半成品的原因。

`validate` 不由 `run` 执行。

## `pgqc db`

| 命令 | 含义 |
| :--- | :--- |
| `pgqc db list` | 所有数据库、用途与体积 |
| `pgqc db info NAME` | 单个数据库详情 |
| `pgqc db check [NAME]` | 哪些已配置且存在 |
| `pgqc db download NAME` | 来源与放置方法——**不下载** |

`download` 是刻意的离线优先设计：单是 FCS-GX 库就 464 GiB，而多数集群没有外网。报告会记录所配置的路径与版本，这对可复现性已经够了。

## `pgqc util`

| 命令 | 状态 |
| :--- | :--- |
| `pgqc util formats GRAPH` | 报告检测到的格式 |
| `pgqc util annotate-bed` | 未实现（退出码 4） |
| `pgqc util compare-samples` | 未实现（退出码 4） |
| `pgqc util clip` | 未实现（退出码 4） |

## 接下来

[输出与状态](output.zh.md)——一次运行写出什么，各状态是什么意思。
