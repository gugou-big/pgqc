---
hide:
  - toc
---

<div class="pg-cover" markdown="1">
<p class="pg-kicker">PANGENOME QUALITY CONTROL</p>

# PGQC

在泛基因组入库前，检查图结构、外源序列和单倍型组装的一致性。打开一份离线报告，就能从总体结论定位到具体样本。

[快速开始](quickstart.zh.md) [安装指南](install.zh.md)

</div>

## 选择检查项

| 步骤 | 检查内容 | 重点查看 |
| :-- | :-- | :-- |
| `STATS` | 图结构 | 孤立节点、自环、异常连接和路径长度 |
| `QC1` | 物种身份 | 与外部参考的一致性、可疑样本的属种线索 |
| `QC2` | 外源污染 | 变异探针或逐单倍体线性筛查中的异源片段，载体和接头残留 |
| `QC3` | 图与组装 | 单倍型路径和配套组装之间的长度或序列差异 |
| `QC4` | 基因组大小 | 单倍体长度是否落在该物种的预期范围内 |
| `QC5` | 短序列 | 低于指定长度的路径 |

## 准备与运行

<div class="pg-guide" markdown="1">

- [准备元数据](metadata.zh.md) 说明物种、参考路径、样本和单倍型的对应关系。
- [设置参数](configuration.zh.md) 指定工具路径、数据库和阈值。
- [查看命令](commands.zh.md) 运行整套流程或单独复查其中一步。
- [解读报告](output.zh.md) 在总览与各步骤之间切换，导出结构化结果。

</div>

## 输入与输出

支持 GFA 1.0 的 P 行、GFA 1.1 的 W 行、GBZ、ODGI 和 rGFA。可运行的步骤取决于参考路径、配套文件和工具是否可用。集群环境请参阅[部署指南](deployment.zh.md)。

HTML 报告提供中英文切换和问题筛选。`summary.json` 保留每项检查的结果，便于批量处理。查看结果时，请区分 **PASS**、**WARN**、**FAIL**、**SKIPPED** 和 **NA**。后两种状态不能作为通过的证据。
