# 输出与状态

## 输出目录

```
<outdir>/
├── summary.json            汇总（由 `report` / `run` 写出）
├── report.html             汇总报告，自包含、双语
├── logs/
│   ├── <module>.log        给人看的日志
│   ├── <module>.run.json   机器可读的运行记录
│   └── <label>.cmd.log     每次外部工具调用的 stdout/stderr
├── validate/               每个跑过的模块一个目录
│   ├── summary.json
│   └── report.html
├── prepare/
│   ├── graph.p.gfa、graph.gbz、graph.og、graph.pb
│   ├── graph.deconstruct.vcf.gz（+ .tbi）
│   ├── paths.tsv
│   ├── haplotypes/<stem>.fa
│   └── sigs/<stem>.sig
├── stats/、qc1/、qc2/、qc3/、qc4/、qc5/
└── report/summary.json     汇总的一份副本，方便只收集这个文件的人
```

工具的原始输出进 `logs/<label>.cmd.log`，不进流水线日志——所以长时间运行之后，失败的真实信息仍在。工具失败时，它声明的输出会被**删除**，这样后续「输出存在就跳过」的判断就不会把截断的文件当成完成的文件。

## 如何理解 QC2 的位置

探针模式下，`qc2/samples.tsv` 中的位置是以参考为锚点的合并投影。大插入可能投影到参考范围以外，也可能与另一等位序列的投影重叠。请用 `qc2/clusters.tsv` 确认实际探针、携带样本和命中区间。该文件的探针坐标从 1 开始，包含右端点。`qc2/probes.meta.tsv.gz` 中的探针内变异区间从 0 开始，不含右端点。编辑前应回到原始单倍体核实位置。全单倍体模式下，`qc2/gx_sequences.tsv` 可将 GX 标识对应到单倍体和序列。

### 逐单倍体筛查与接头候选

`qc2/linear_status.tsv` 逐一列出完成、复用与失败的单倍体。`qc2/linear_intervals.tsv` 按单倍体和原始 contig 记录区间，从 1 开始，包含右端点。原始 GX 报告保存在 `qc2/gx_linear/<haplotype>/`。请先核对状态再判断是否存在可疑区间。

`qc2/adapter_hits.tsv` 保存正式匹配。默认将 28–49 bp 完全匹配另存为 `adapter_short_candidates.tsv`。开启跨节点复核还会生成 `adapter_junction_candidates.tsv`。这些位置均按原始节点正链计数，从 0 开始，不包含右端点。候选不改变结论，需核对未插入接头的背景和真实路径。跨节点复核只尝试一条明确的 0M 连接，无法由连接本身推断携带样本。

检查很短的已知接头时，可将 `--adapter-short-min` 设为 25 或 20。此选项只改变候选长度下限。请用同一数据库和未插入的宿主做对照，短序列在正常宿主中也可能完全匹配。长片段按实际比对长度和一致性判定，允许替换。PGQC 的分级匹配不处理插入或缺失。

## 状态

五种，只有五种：

| 状态 | 含义 |
| :--- | :--- |
| `PASS` | 检查运行了，实测值可接受 |
| `WARN` | 检查运行了，值值得注意，但不算失败 |
| `FAIL` | 检查运行了，实测值不可接受 |
| `SKIPPED` | 检查无法运行——缺工具、数据库或输入 |
| `NA` | 该检查对此输入不适用 |

**没能运行的检查绝不会被报成通过。** 这正是把 `SKIPPED` 和 `NA` 单独设为状态、而不是并进 `PASS` 的原因。

显示顺序为 `FAIL`、`WARN`、`SKIPPED`、`NA`、`PASS`。有适用检查时，`NA` 不影响汇总结论。

## 退出码

| 码 | 含义 |
| :--- | :--- |
| 0 | 至少一项 `PASS`，其余为 `PASS` 或 `NA` |
| 1 | 有 `WARN`，无 `FAIL` |
| 2 | 有 `FAIL`，含模块内记录的工具故障或崩溃 |
| 3 | 启动失败，例如元信息无法解析或配置错误 |
| 4 | 无警告或失败，但有 `SKIPPED`、全为 `NA` 或无结果 |

## 一条 finding

每项检查产出一个 `Finding`：

| 字段 | 含义 |
| :--- | :--- |
| `check_id` | 稳定标识，如 `QC3.LENGTH` |
| `status` | 上述五种之一 |
| `reason_code` | 在双语目录里查找的稳定原因码，如 `E_LENGTH_RATIO` |
| `observed` | 实测值 |
| `threshold` | 比较所用的阈值 |
| `action` | 建议动作 |
| `scope` | 适用的样本/单倍体（若相关） |
| `detail` | 调用方自己的说明 |
| `message` | 渲染好的英文文本 |

原因码前缀与状态一致：`E_` = `FAIL`，`W_` = `WARN`，`NA_` = `NA`。少数码是某项检查专有的、不遵循前缀规则（例如 `GRAPH_ASM_DIVERGENT`），所以原因码是**查表**得到的，而不是解析出来的。

中英两个目录逐键相同，并有测试守卫——一个码不可能只存在于一种语言里。

## `summary.json`

每个模块的 `<outdir>/<module>/summary.json`：

```json
{
  "module": "qc3",
  "status": "FAIL",
  "counts": {"PASS": 3, "WARN": 1, "FAIL": 1, "SKIPPED": 0, "NA": 2},
  "findings": [ ... ],
  "metrics": { ... },
  "databases": [ ... ],
  "params": { ... }
}
```

汇总 `<outdir>/summary.json` 额外包含总体状态、退出码、各模块摘要、`complete` 与 `not_run`——即本该运行却没有任何产出的模块。没跑过的模块会被列出而不是丢掉：静默的半成品读起来和干净的结果一样。

## 运行记录

`<outdir>/logs/<module>.run.json` 记录一次调用做了什么：

| 字段 | 含义 |
| :--- | :--- |
| `command`、`argv` | 调用方式 |
| `params` | 其变化会使 checkpoint 失效的参数 |
| `tool_versions` | 各工具版本输出的首行，缺失为 `null` |
| `started`、`finished`、`elapsed_s` | 计时 |
| `peak_rss_mb` | pgqc 进程的峰值内存 |
| `child_peak_rss_mb` | 最大子进程的内存高水位 |
| `exit_code` | 进程退出码 |

`child_peak_rss_mb` 才是评估机器够不够用的那个数：pgqc 本身很小，内存都花在 `vg`、`gx`、`kmc` 上。它是本进程回收过的**所有**子进程的累计高水位，所以是会话级而非逐步的数字。两个内存字段在操作系统不提供时为 `null`，而不是编造一个 0。

## HTML 报告

`<outdir>/report.html` 是**自包含**的：CSS 与 JavaScript 内联，无 CDN，查看时不联网。在没有外网的集群上也能打开。

* 双语——切换按钮换掉整页，选择会被记住。`--lang` 决定初始语言。
* 大表格在浏览器里分页，行数上千的结果也打得开。
* `FAIL` 行粗体红色。
* 每个模块另有自己的 `<outdir>/<module>/report.html`。

## 断点续跑

`--resume`（默认）检查模块状态、参数摘要、结果文件和关键产物。输入文件使用路径、大小和修改时间识别。如果手动替换了文件并保留大小和时间，或更换了同路径工具，请加 `--force` 重算。重新执行 prepare 会使下游检查失效。崩溃或执行不完整的模块会在续跑时重试。

使用 `--skip`、`--until` 或 `--stop-on-fail` 后，重新生成报告仍会排除上轮同目录里的旧结果。单独重跑对应模块后，新的输出会重新纳入报告。输入图或元信息改变后，请重做 `pgqc validate`。程序在能确认旧预检对应其他输入时会将其排除。

`--force` 忽略 checkpoint 全部重算。
