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
| `--rank-level {genus,species,family}` | 正式判定使用属。种名供参考，科级暂不支持 |
| `--top-k N` | 每个库报告的命中数 |
| `--sylph-min-count-correct N` | 真核库的 Sylph 丰度校正参数，默认 1，设为 3 可恢复较严格设置 |
| `--skip-taxid TAXID` | 兼容选项。目前记录 NA，不执行 TaxID 过滤 |

QC1 检查参考路径和 VCF 等位基因，随后用外部参考评估包含度。仅对被标记的单倍体运行 Sylph。剔除声明宿主后，同库同一分类单元下的不同基因组丰度相加，重复行去重，跨库不相加。丰度表示该库中保留参考的相对支持，不能直接解读为样本污染比例。不同库独立归一化，跨库首位仅供排查。近缘物种可能共享序列，命名仍需独立证据。

## `pgqc qc2`

外源污染。

| 选项 | 含义 |
| :--- | :--- |
| `--mode {probe,linear}` | 默认 `probe`。有无参考均可指定 `linear`。旧名 `merge` 调用相同的逐单倍体流程 |
| `--probe-length BP` | 两侧上下文总长度，默认 5000 bp，实际探针还含 ALT |
| `--probe-mode {allele,haplotype}` | 探针构建方式 |
| `--min-rank RANK` | 最小分类距离，默认 `cross_phylum` |
| `--thresholds TSV` | 按分类等级指定的[阈值表](configuration.zh.md) |
| `--no-adapter-short-review` | 关闭默认的 28–49 bp 完全匹配候选输出 |
| `--probe-review` | 在 probe 模式另存单条支持的新增候选到 `qc2/probe_review.tsv`，标为 LOW。坐标为探针内从 1 开始的闭区间。同一探针可有多个物种，仅供复核，不改变正式结论。 |
| `--adapter-short-min BP` | 短候选下限，20–49 之间的整数，默认 28。仅在正式规则从 50 bp 起的 tiered 模式生效 |
| `--adapter-junction-review` | 额外复核跨单个 0M 连接的短匹配，需要临时磁盘空间 |

`probe` 从 deconstruct VCF 构建等位序列探针。GX 筛查后可按探针追溯变异和携带样本。无参考路径时自动转用 `linear`。该模式对每个完整单倍体 FASTA 各运行一次 `run_gx`，先还原原始坐标，再拼接区间表。完成的 GX 报告可续用。发现可疑区间需人工复核，单倍体缺失或运行失败会报告失败。

默认仅报告跨域、跨界和跨门的远缘信号。近缘阈值证据有限。配置 UniVec 后对图节点独立筛查接头，短候选另表保存。用 `pgqc run --qc2-mode linear` 可在完整流程中指定线性模式。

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
