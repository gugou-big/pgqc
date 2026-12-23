# 安装

## 环境要求

* Python ≥ 3.10（已在 3.10、3.12、3.13 上测试）
* 外部工具，按模块而定——见[下表](#tools-per-module)

## Python 包

从 [GitHub Releases](https://github.com/gugou-big/pgqc/releases) 获取 wheel，在下载目录中运行以下命令。

```bash
python -m pip install "./pgqc-0.2.0-py3-none-any.whl[all]"
```

开发时可以从源码根目录安装。

```bash
python -m pip install -e ".[all]"
```

会装上 `PyYAML`、`numpy` 和 `pysam`。

| extra | 安装内容 | 用于 |
| :--- | :--- | :--- |
| *（无）* | `PyYAML`、`numpy` | `validate`、`stats`、`qc4`、`qc5`、`report` |
| `vcf` | `pysam` | QC1 的变异评分与 QC2 的探针提取 |
| `all` | 以上全部 | 一次真实运行 |
| `dev` | `pytest` | 跑测试 |

**`pysam` 不能省。** 有两个迁移过来的脚本在模块顶层就 import 它。缺了它，这两步会报 `SKIPPED` 而不是失败——但那意味着 QC1 的变异评分和 QC2 的探针提取根本没跑。

请装到**有工具的那个解释器**里。`pgqc` 用 `sys.executable` 以子进程方式跑自己的脚本，所以脚本用的是 pgqc 所装的那个解释器。

检查安装：

```bash
python -m pgqc --version
pgqc --version          # 控制台脚本同样可用
pgqc --help
```

## 外部工具

`pgqc` 不自带任何外部工具。它以子进程方式调用它们，所以它们必须在 `PATH` 上，或在配置的 `tools:` 段里指明。缺工具会报 `SKIPPED` 并写明缺哪个，既不会崩，也不会被报成通过。

### 各模块需要哪些工具 { #tools-per-module }

| 模块 | 外部工具 |
| :--- | :--- |
| `prepare` | `vg`、`odgi`、`bgzip`、`tabix`、`sourmash` |
| `stats` | 无 |
| `qc1` | `vg`、`samtools`、`sourmash`、`sylph`（+ `pysam`） |
| `qc2` | `vg`、`samtools`、`gx`、`run_gx`（+ `pysam`） |
| `qc3` | `vg`、`samtools`、`sourmash`、`kmc`、`kmc_tools` |
| `qc4`、`qc5`、`report` | 无 |

`bgzip` 和 `tabix` 随 `htslib` 分发，装了 `samtools` 通常就有了。`gx` 与 `run_gx` 来自 FCS-GX 发行包。

### 用路径指定工具

```yaml
tools:
  vg: /opt/vg-1.78/vg
  gx: /opt/fcs-gx/dist/gx
  run_gx: /opt/fcs-gx/dist/run_gx
```

值可以是命令名，也可以是绝对路径。未列出的项使用 `PATH` 上的同名命令。

## 数据库

`pgqc` **不下载**任何数据库——单是 FCS-GX 库就有 464 GiB，而且多数集群没有外网。每个库都用路径配置，实际使用的版本会记进每份报告。

```bash
pgqc db list      # 每个库的用途与体积
pgqc db check     # 哪些已配置且存在
pgqc db download <name>   # 打印来源与放置方法，不下载
```

| 数据库 | 用于 | 体积 |
| :--- | :--- | :--- |
| Sylph GTDB r232 | `qc1`（原核） | ~19 GB |
| Sylph 真核 | `qc1`（真核） | — |
| Sylph 病毒（默认关） | `qc1`（病毒） | 170 MB |
| NCBI taxdump | `validate`、`qc1`、`qc2` | ~500 MB |
| FCS-GX 库 | `qc2` | **464 GiB** |
| UniVec | `qc2` | 小 |
| 物种基因组大小 | `qc4` | 小 |

两个容易踩的细节：

* **`databases.univec` 填 FASTA**，不要填已建好的索引——`pgqc` 首次使用时自己建索引。
* **基因组大小表必须是纯文本。** NCBI 发布的是 `species_genome_size.txt.gz`，先解压。

## 不需要的东西

报告是自包含 HTML，CSS 与 JS 内联：不需要绘图库、不需要 CDN、查看时不联网。

## 接下来

[快速开始](quickstart.zh.md)——生成一份小数据集，对着它跑一遍流程。
