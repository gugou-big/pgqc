# pgqc 服务器部署与测试说明

本文档说明如何在 Linux 服务器上安装 PGQC，配置已有数据库，并用真实工具验收示例。

下文以 `/srv/pgqc` 和 `/opt/fcs-gx/dist` 为例。请按实际目录修改配置。

---

## 0. 先读这两条

1. **QC4 的基因组大小表必须是解压后的纯文本。** `qc45_genome_size_check.py` 用 `open()` 读，不认 `.gz`。NCBI 的 `species_genome_size.txt.gz` 列布局与它完全一致（6 列、`#` 开头表头），解压即可直接用。
2. **QC2 的耗时对 FCS-GX 数据库的缓存状态很敏感。** 首次读取大型数据库可能远比处理示例序列耗时。运行前请检查 §5.3 中的资源条件。

---

## 1. 安装

### 1.1 在测试目录安装

先激活已安装外部工具和 Python 依赖的环境。下例假设 Conda 环境名为 `pgqc`。在新建的可写测试目录中准备 `dist/` 和待测 wheel，以下命令只向测试目录安装包。

```bash
source ~/.bashrc
conda activate pgqc
python -c 'import yaml, numpy, pysam'
python -m pip install --no-index --no-deps --target "$PWD/installed" ./dist/pgqc-*.whl
export PYTHONPATH="$PWD/installed"
export PATH="$PWD/installed/bin:$PATH"
export PYTHONNOUSERSITE=1
python -c 'import pgqc; print(pgqc.__file__)'
```

在其他环境可通过 `python -m pip install ".[all]"` 从源码安装。`pysam` 用于 QC1 变异评分和 QC2 探针提取。请确保 `python` 和 `pgqc` 对应同一解释器。

### 1.2 自检

```bash
python -m pgqc --version
pgqc --version
pgqc --help
pgqc-example --help
pgqc-check-example --help
# 若在测试目录中另备了 tests 副本
python -m pytest tests/ -q
```

单元测试使用合成数据。请按 §2.2 与 §3 验证当前环境中的外部工具和数据库。

### 1.3 不需要的东西

- **不需要 matplotlib。** 报告是自包含 HTML，内联 CSS/JS，无 CDN、无绘图库。
- **不需要 taxonkit、biopython、node。** 设计文档 §9 的依赖表列了它们，但包内没有任何一处 import 或调用。
- **不需要 bcftools。** 它只在运行时被记录版本号，不参与任何计算。

---

## 2. 工具与数据库对接

### 2.1 生成配置骨架

```bash
pgqc init --force        # 写出 pgqc-metadata.yaml 与 pgqc-config.yaml
```

`pgqc-config.yaml` 是 `DEFAULTS` 的完整转储（含 `tools:`、`databases:`、`qc1`–`qc5`、`report`、`resources` 各段）。下面在此基础上改。

### 2.2 工具路径

服务器现状（`common.sh`）：conda 环境提供 `samtools / odgi / bgzip / tabix / sourmash / sylph / kmc / kmc_tools`；`vg` 是独立二进制；`gx` 与 `run_gx` 在 `GX_DIST` 下，均为可直接执行的文件（`run_gx` 不带 `.py` 后缀，与 `gx` 一样直接调用即可）。

在 `pgqc-config.yaml` 的 `tools:` 段写：

```yaml
tools:
  vg: /srv/pgqc/code/vg-1-78
  odgi: odgi
  sourmash: sourmash
  sylph: sylph
  samtools: samtools
  kmc: kmc
  kmc_tools: kmc_tools
  bgzip: bgzip
  tabix: tabix
  gx: /opt/fcs-gx/dist/gx
  run_gx: /opt/fcs-gx/dist/run_gx
```

`tools:` 的值可以是命令名，也可以是绝对路径；缺工具的模块报 SKIPPED 并写明缺哪个，不会崩。

各模块实际需要哪些工具：

| 模块 | 外部工具 |
| :--- | :--- |
| `prepare` | `vg`、`odgi`、`bgzip`、`tabix`、`sourmash` |
| `stats` | 无 |
| `qc1` | `vg`、`samtools`、`sourmash`、`sylph`（+ pysam） |
| `qc2` | `vg`、`samtools`、`gx`、`run_gx`（+ pysam） |
| `qc3` | `vg`、`samtools`、`sourmash`、`kmc`、`kmc_tools` |
| `qc4` / `qc5` / `report` | 无 |

### 2.3 数据库

服务器 `data/` 里的现有文件与 pgqc 配置键的对应关系：

| 配置键 | 服务器路径 | 用途 | 备注 |
| :--- | :--- | :--- | :--- |
| `databases.taxdump` | `/srv/pgqc/data/ncbi_taxonomy` | validate、QC1、QC2 | 需含 `nodes.dmp`/`names.dmp`/`division.dmp` |
| `databases.sylph_gtdb` | `/srv/pgqc/data/gtdb-r232-c200-dbv2.syl2db` | QC1 | ~19 GB |
| `databases.sylph_euk` | `/srv/pgqc/data/euk_db.syldb` | QC1 | |
| `databases.sylph_viral` | 留空 | QC1 | **默认关闭**：病毒丰度在查询内部归一化，人内源性逆转录病毒会盖过真实污染 |
| `databases.fcs_gx` | `/srv/pgqc/data/all.gxi` | QC2 | 464 GiB，见 §5.3 |
| `databases.univec` | `/srv/pgqc/data/univec_db/UniVec.fa` | QC2 | **填 FASTA，不要填已有的 `univec_k25.npz`**：pgqc 自己调 `vector_scan build` 建索引 |
| `databases.genome_size` | 见下 | QC4 | 必须是解压后的纯文本 |
| `qc1.taxonomy_gtdb` | `/srv/pgqc/data/species_db/gtdb-taxonomy.tsv` | QC1 | 缺了只能报基因组级命中，无法归到属/种 |
| `qc1.taxonomy_euk` | `/srv/pgqc/data/species_db/euk/taxonomy.tsv` | QC1 | 同上 |
| `qc1.taxonomy_viral` | `/srv/pgqc/data/species_db/viral/taxonomy.tsv` | QC1 | 同上 |

QC4 需提供已解压的大小表。优先复用已有文件。若缺少该表，可在可写目录下载并将路径写入配置。

```bash
curl -fSL -O https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/species_genome_size.txt.gz
gunzip -k species_genome_size.txt.gz          # 必须解压，脚本不认 .gz
```

已核对：人（taxid 9606）一行是 `9606  2700000000  3400000000  3000000000  2109  manually-set`，6 列，与 `load_genome_db` 的解析完全对应。

配好后逐项确认：

```bash
pgqc db check --config pgqc-config.yaml
```

全部 `ok: true` 才继续。`pgqc db list` 可查每个库的用途与体积；`pgqc db download <name>` 只打印来源与放置方法，**不会真的下载**（离线优先设计）。

### 2.4 路径解析规则

配置里的**相对路径相对于配置文件所在目录解析**（不是当前工作目录），所以配置文件可以整体搬走。绝对路径原样使用。这一条对 Windows 盘符路径（`C:/...`）和 POSIX 路径都成立。

---

## 3. 示例验收

在新测试目录中用 Bash 执行下面两组命令。干净对照应全部返回 0。带缺陷样例的预检应返回 1，完整运行应返回 2，两种样例的 `pgqc-check-example` 均应返回 0。错误码 3 或跳过 4 都需要查日志。

```bash
DATA=/srv/pgqc/data
CODE=/srv/pgqc/code
GX_DIST=/opt/fcs-gx/dist
example_args=(--bundled --data-dir "$DATA" --code-dir "$CODE" --gx-dist "$GX_DIST")
EX="$PWD/example_clean"
pgqc-example "${example_args[@]}" --variant clean --outdir "$EX"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4 --lang zh)
pgqc validate "${common[@]}"
pgqc run "${common[@]}"
pgqc-check-example --variant clean --require-preflight --outdir "$EX/out"
```

```bash
EX="$PWD/example_defective"
pgqc-example "${example_args[@]}" --variant defective --outdir "$EX"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4 --lang zh)
v=0
pgqc validate "${common[@]}" || v=$?
test "$v" = 1 || exit 1
r=0
pgqc run "${common[@]}" || r=$?
test "$r" = 2 || exit 1
pgqc-check-example --variant defective --require-preflight --outdir "$EX/out"
```

使用生成器写出的 `config.yaml`。小示例使用适合 100 kb 区间的大小表，`prepare.sketch_scaled` 和 `qc1.scaled` 均为 25。该区间等价于 `samtools faidx REF chr1:1000000-1099999`。`external.fa` 是未编辑的对照切片，正式研究应另备独立参考。

### 3.1 核对植入与检出

| 植入 | 预期观察 |
| :--- | :--- |
| 节点 8 无连接、无路径 | `stats` 孤立节点 |
| 节点 9 自环 | `stats` 自环比例 |
| 参考 FASTA 少 10% | `validate` 长度告警及 `qc1` 参考路径不一致 |
| `HG3#1#short` 长 150 bp | `qc5` 短序列 |
| HG3 总长度约为对照的 75% | `qc4` 基因组大小 |
| `HG1_h1.fa` 包含两套等位序列 | `qc3` 长度比提示 |
| `HG2#2` 路径经节点 10 插入 35 kb | `qc1` 包含度下降及 `qc2` 外源片段 |

`PLANTED.tsv` 记录实际植入。小样本可能无法定属。若需额外验收 Sylph，请新建目录，将 `--bundled` 改为 `--reference "$DATA/chm13_v2.0.fa" --region chr1:1000000-4000000 --foreign "$DATA/contam_multi_species_chroms.fa" --foreign-length 1000000`，并给验收命令增加 `--require-genus Escherichia`。

### 3.2 结果

查看 `$EX/out/report.html`、`$EX/out/summary.json` 及 `$EX/out/logs/`。报告支持总览、分步问题、状态筛选、中英文切换和离线查看。QC2 报告中的 UniVec 相似性提示需要结合原始位置核查。

---

## 4. 测试二：真实 HPRC 图

### 4.1 metadata

`pgqc init` 给的模板已经按 HPRC 写好，按实际文件改名即可：

```yaml
schema_version: 1

species:
  name: Homo sapiens
  taxid: 9606

graph:
  file: /srv/pgqc/data/hprc-v1.1-mc-chm13.gfa
  file_format: gfa
  path_lines: W            # minigraph-cactus 1.1 用 W 行；按实际文件改
  build_method: minigraph-cactus
  build_version: "1.1"
  reference:
    name: CHM13
    fasta: /srv/pgqc/data/chm13_v2.0.fa

naming:
  scheme: pansn            # SAMPLE#HAP#CONTIG，参考为 HAP 0

samples:                  # 或用 samples_file 指向 TSV，样本多时更省事
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
    assembly:              # QC3 需要；没有就整块省略
      "1": HG01106_h1.fa
      "2": HG01106_h2.fa

excluded:
  organelle_contigs: [chrM, MT]
  sex_chromosomes: [chrX, chrY]
  unplaced_prefixes: [HLA-, chrUn_]
```

**命名契约**：QC3 要求组装文件名为 `<SAMPLE>_h<HAP>.fa`。图里的路径名是 PanSN 的 `SAMPLE#HAP#CONTIG`，两者是不同体系，metadata 里 `assembly:` 显式写文件名即可，不需要改名。

### 4.2 QC1 的外部参考

`qc1.reference_fasta` 必须指向**声明物种的外部组装**，不能是图自己的参考：

```yaml
qc1:
  reference_fasta: /srv/pgqc/data/GRCh38.fa   # 或其他外部人参考
```

使用独立的目标物种参考可以降低同源输入带来的偏差。多个组装建议使用 YAML 列表，例如 `reference_fasta: [ref1.fa, "ref 2.fa"]`。

### 4.3 先只跑不需要重资源的部分

真实图上，建议第一步只跑到不需要 FCS-GX 的模块：

```bash
pgqc validate --metadata meta.yaml --config pgqc-config.yaml --outdir out
pgqc run --metadata meta.yaml --config pgqc-config.yaml --outdir out \
         --until qc5
```

管线顺序是 `prepare → stats → qc4 → qc5 → qc1 → qc2 → qc3`，所以 `--until qc5` 已经把需要 FCS-GX 的 QC2 和需要 sylph 库的 QC1 排除在外，无需再 `--skip`。`--until qc5` 之后 `report` 仍会写，未跑的模块在报告里显示为「未运行」，不会静默消失。`--resume` 默认开启：参数未变的已完成模块会跳过，改了参数则失效重跑。

### 4.4 逐模块单独跑（定位问题用）

```bash
pgqc stats --metadata meta.yaml --config pgqc-config.yaml --outdir out
pgqc qc4   --metadata meta.yaml --config pgqc-config.yaml --outdir out
pgqc qc5   --metadata meta.yaml --config pgqc-config.yaml --outdir out
pgqc qc1   --metadata meta.yaml --config pgqc-config.yaml --outdir out
pgqc qc3   --metadata meta.yaml --config pgqc-config.yaml --outdir out --score-engine hybrid
pgqc qc2   --metadata meta.yaml --config pgqc-config.yaml --outdir out
pgqc report --outdir out            # 纯读盘，不做 QC
```

### 4.5 退出码

| 码 | 含义 |
| :--- | :--- |
| 0 | 至少一项 `PASS`，其余为 `PASS` 或 `NA` |
| 1 | 有 `WARN`，无 `FAIL` |
| 2 | 有 `FAIL`，含模块内记录的工具故障或崩溃 |
| 3 | 启动失败，例如元信息无法解析或配置错误 |
| 4 | 无警告或失败，但有 `SKIPPED`、全为 `NA` 或无结果 |

---

## 5. 已知限制

### 5.1 停止与继续

默认情况下，一项质控 `FAIL` 后继续执行后面的独立模块。使用 `--stop-on-fail` 可在首个质控失败后停止。工具执行出错时应先检查日志并确认各模块的实际运行状态。

### 5.2 `pgqc util` 三个子动作未实现

`util annotate-bed`、`compare-samples`、`clip` 返回「not implemented」（退出码 4）。`util formats` 可用。

### 5.3 QC2 与 FCS-GX 数据库常驻

PGQC 在当前计算节点调用 `gx split-fasta | gx align` 和 `gx taxify`（probe 模式），或为每个单倍体单独调用 `run_gx`（linear 模式）。

数据库体积随版本变化。示例数据库的 `.gxi` 和 `.gxs` 合计约 464 GiB。可用内存充足时，磁盘缺页仍可能拖慢运行。Linux 下可用以下命令检查。

```bash
awk '/MemAvailable/ {printf "%d GiB\n", $2/1048576}' /proc/meminfo
du -h /srv/pgqc/data/all.gxi /srv/pgqc/data/all.gxs
# fincore 的 RES 和 SIZE 分别为已缓存的数据量和文件大小
fincore /srv/pgqc/data/all.gxi /srv/pgqc/data/all.gxs
```

如果节点资源紧张，可先按 §4.3 运行其他模块。比较两种模式的耗时时，请记录缓存状态、线程数、查询碱基数和建图时间。输入量之比不能直接换算为加速倍数。

### 5.4 rGFA 需要外部预处理

rGFA 没有 P/W 行，pgqc 会从 rank-0 backbone 重建参考路径。要拿到带 W 行的 GFA，需在外部先跑 `minigraph -cxasm --vc` 加 `gfa-to-tabix from-gaf`，再用 `pgqc prepare --rgfa-walks <GFA>` 传入。

### 5.5 许可证

项目许可证仍待维护者确定。依赖审计见 [LICENSES.md](LICENSES.md)。分发前请复核外部程序、数据库与示例数据的使用条款。

---

## 6. 复核证据

请保存命令及版本、生成配置、`PLANTED.tsv`、验收 JSON、退出码、模块级 `summary.json`、`logs/*.run.json` 和工具日志。对外共享前请移除本地文件路径与敏感标识。

---

## 附：服务器路径速查

```
/srv/pgqc/
├── code/                    研究代码 + vg-1-78/
├── data/
│   ├── hprc-v1.1-mc-chm13.gfa
│   ├── chm13_v2.0.fa
│   ├── all.gxi                      FCS-GX 库（464 GiB）
│   ├── ncbi_taxonomy/               taxdump
│   ├── gtdb-r232-c200-dbv2.syl2db
│   ├── euk_db.syldb
│   ├── species_db/
│   │   ├── gtdb-taxonomy.tsv
│   │   ├── euk/taxonomy.tsv
│   │   └── viral/taxonomy.tsv
│   ├── univec_db/
│   │   ├── UniVec.fa                ← 配置填这个
│   │   ├── UniVec_Core.fa
│   │   └── univec_k25.npz           ← 不要填这个
│   └── species_genome_size.txt      ← 使用纯文本
└── result/

/opt/fcs-gx/dist/       gx、run_gx
```
