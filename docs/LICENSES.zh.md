# 依赖许可证审计

决定 pgqc 自身的 `LICENSE` 可以是什么（设计决策 D2，自阶段 0 起搁置）。每一行都读自该依赖自己的许可证文件（2026-12-18），不是搜索摘要：对每个项目查询 GitHub 的 `repos/<owner>/<repo>/license` 接口，返回 `NOASSERTION`（意为「机器无法识别」，不是「未知」）的那些，再直接读许可证正文。

## pgqc 如何使用依赖

这比许可证列表本身更重要：**这些 pgqc 一个都不分发。** 它是一个把外部工具作为**子进程**运行的 Python 包（`pgqc/runner.py` 调用 `subprocess.run`），只 import 两个 Python 库。

| 依赖 | pgqc 如何使用 | 是否在 wheel 里 |
| :--- | :--- | :--- |
| `PyYAML`、`numpy` | `import` | 是——声明的运行时依赖 |
| `pysam` | `import`（可选 extra） | 否——由用户安装 |
| `vg`、`odgi`、`sourmash`、`sylph`、`samtools`、`kmc`、`kmc_tools`、`bgzip`、`tabix`、`gx`、`run_gx` | **仅子进程** | 否——须在 `PATH` 上，或在 `tools:` 中指明 |

没有任何依赖的源码被 vendor、复制或链接。`pgqc/scripts/` 里只有本项目自己迁移过来的脚本。

## 核查结果

| 项目 | 许可证 | 依据 |
| :--- | :--- | :--- |
| vg | MIT | LICENSE：「VG itself is licensed under the MIT license. Contrib scripts and submodules are licensed under their own licenses.」 |
| odgi | MIT | GitHub SPDX `MIT` |
| sourmash | BSD-3-Clause | LICENSE：`License: BSD-3-Clause`，© 2016 The Regents of the University of California |
| sylph | MIT | GitHub SPDX `MIT` |
| **kmc / kmc_tools** | **GPL-3.0** | GitHub SPDX `GPL-3.0` |
| pysam | MIT | GitHub SPDX `MIT` |
| PyYAML | MIT | GitHub SPDX `MIT` |
| numpy | BSD-3-Clause | LICENSE：© 2005-2026 NumPy Developers，三条款再分发条款 |
| samtools | MIT/Expat | LICENSE：「The MIT/Expat License」，© 2008-2026 Genome Research Ltd. |
| bcftools | MIT/Expat **或** GPL，由用户选择 | LICENSE：双重许可；仅当与可选的 GSL 一起编译时适用 GPL |
| htslib | MIT/Expat | LICENSE：`cram/` 之外为 MIT/Expat |
| fcs-gx | **美国政府公有领域** | LICENSE：「PUBLIC DOMAIN NOTICE … a 'United States Government Work' … cannot be copyrighted … freely available to the public for use」 |
| pytest（仅开发） | MIT | GitHub SPDX `MIT` |

## 唯一需要做决定的一条：KMC 是 GPL-3.0

GPL-3.0 是这组里唯一的 copyleft 许可证，也是泛基因组质控软件最可能被问到的那一条。

**为什么它不约束 pgqc 的许可证。** GPL-3.0 的 copyleft 附着在 *KMC 的衍生作品*上——链接它的库，或打包、修改它的源码。pgqc 这些都没做：它把 `kmc` 与 `kmc_tools` 二进制作为独立进程执行，通过磁盘文件交换数据。把另一个程序作为独立进程运行、并通过文件或管道通信，正是*不*构成组合作品的教科书情形，所以 GPL 的 copyleft 触及不到 pgqc 自身的代码。

这是自由软件社区对 GPL 的通常解读，不是法律意见，也是 FSF 自己的指南对独立程序「纯粹聚合」所采取的解读。如果 pgqc 将来在某个这一点有商业意义的司法辖区分发，值得请律师确认——这里写的是建议背后的推理，不是建议本身。

**它确实约束的。** 把 KMC *二进制*随 pgqc 一起分发（例如打包了整套工具链的容器镜像或压缩包），会使该分发成为 GPL-3.0 分发：接收者必须能按 GPL-3.0 拿到 KMC 的源码，镜像必须附带 GPL-3.0 正文与声明。pgqc 绝不能静态链接 KMC，也不能把任何 KMC 源码抄进 `pgqc/`。

**对打包的影响。**

* PyPI wheel / git 仓库不含任何 KMC 代码——无义务。
* 安装了 KMC 的 Docker 或 Apptainer 镜像必须包含 KMC 的许可证并提供其源码（GPL-3.0 §6）。阶段 8 不提供这样的镜像；若日后构建，这就是要求。
* 部署指南必须继续要求用户自行安装 KMC，而不是打包分发。

## 对 pgqc 自身许可证的建议

**BSD-3-Clause**（或 MIT）。

理由：依赖集合里只有 MIT、BSD-3-Clause、GPL-3.0（KMC，仅子进程）和公有领域（FCS-GX）。给 pgqc 用宽松的 BSD-3-Clause/MIT 与它们每一个都相容，因为 pgqc 一个都没有并入。选 BSD-3-Clause 还与它确实 import 的两个库（numpy，以及 sourmash 的许可证）一致，也与泛基因组生态一致（vg、odgi、samtools 都是 MIT/Expat）。

另一种选择是出于对 KMC 的谨慎而选 GPL-3.0——但那会在没有法律理由的情况下限制 pgqc 的用户，因为并不存在链接或打包。

**这是建议，不是决定。** 许可证由项目所有者定；在选定之前，仓库里没有任何声明。

## 本次审计未覆盖

* pgqc 读取的**数据库**——sylph GTDB/真核/病毒、FCS-GX 库（约 470 GiB）、UniVec、NCBI taxdump、NCBI 基因组大小表。这些是数据而非代码，各有各的条款。UniVec 与 NCBI 分类学是 NCBI 的公有领域作品；sylph 库派生自 GTDB 与 RefSeq，携带其来源的条款；FCS-GX 库由 NCBI 分发。pgqc 从不再分发其中任何一个，`pgqc db download` 也刻意只*打印*各自的来源。重新分发需要另行审查。
* **FCS-GX 的输出。** 公有领域声明覆盖的是软件；筛查结果是用户自己的数据。
* **其他工具的动态链接。** 不适用：pgqc 什么都不链接。
