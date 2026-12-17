# pgqc 服务器部署与测试说明

本文档说明如何把 pgqc 装到国信项目的服务器上，并对接服务器 `data/` 目录里已有的数据库与环境完成测试。

文档中的路径取自研究代码的 `common.sh`（`ROOT=/disk/gulin/guoxin`），与服务器实际布局一致。若路径不同，按 §2.3 改配置即可，代码本身不含任何服务器路径。

---

## 0. 先读这三条

1. **`run_gx` 在服务器上不是可执行文件。** 现有环境里它是 `/home1/gulin/code/fcs-gx/dist/run_gx.py`，必须以 `python run_gx.py` 调用；pgqc 的 `tools.run_gx` 只能是单个命令。**必须先按 §2.2 建一个 wrapper**，否则 QC2 的 merge 模式会报 `command not found`。
2. **QC4 的基因组大小表必须是解压后的纯文本。** `qc45_genome_size_check.py` 用 `open()` 读，不认 `.gz`。NCBI 的 `species_genome_size.txt.gz` 列布局与它完全一致（6 列、`#` 开头表头），解压即可直接用。
3. **QC2 的 FCS-GX 步骤在这台机器上会非常慢。** 现有记录显示该机受 locked-memory 限制，无法让 ~470 GiB 的 gx 库常驻内存，研究代码是先把 FASTA 送到另一台机器筛查再取回报告（`fcs_remote.sh`）。pgqc 没有这个远程分支：它在本地直接调 `gx`。**跑 QC2 前先读 §5.3。**

---

## 1. 安装

### 1.1 复用现有 conda 环境

服务器已有一个环境 `guoxin`，内含 samtools、odgi、bcftools、sourmash、sylph、kmc。pgqc 只需要在这个环境里再装 Python 包本身：

```bash
conda activate guoxin
cd /disk/gulin/guoxin/code            # 或任意工作目录
git clone https://github.com/gugou-big/pgqc.git
cd pgqc
python -m pip install -e ".[all]"
```

`".[all]"` 会装 `PyYAML`、`numpy` 和 `pysam`。**`pysam` 不能省**：QC1 的变异评分与 QC2 的探针提取在脚本顶层 `import pysam`，缺了这两步会报 SKIPPED 而不是失败，但也就等于没跑。

不要用系统 Python 装。pgqc 用 `sys.executable` 调子进程跑 `pgqc.scripts.*`，装在哪个解释器下，脚本就用哪个解释器。

### 1.2 自检

```bash
python -m pgqc --version        # 期望：pgqc 0.1.0
pgqc --version                  # 控制台脚本同样可用
pgqc --help
python -m pytest tests/ -q      # 期望：607 passed（本机无外部工具也能全过）
```

`pytest` 全过说明包本身完好。**它不说明外部工具可用**——测试全部用合成数据，不调 vg/gx。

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

### 2.2 工具路径（含 run_gx wrapper）

服务器现状（`common.sh`）：conda 环境提供 `samtools / odgi / bgzip / tabix / sourmash / sylph / kmc / kmc_tools`；`vg` 是独立二进制；`gx` 与 `run_gx.py` 在 `GX_DIST` 下。

先建 wrapper：

```bash
mkdir -p /disk/gulin/guoxin/bin
cat > /disk/gulin/guoxin/bin/run_gx <<'EOF'
#!/usr/bin/env bash
exec python /home1/gulin/code/fcs-gx/dist/run_gx.py "$@"
EOF
chmod +x /disk/gulin/guoxin/bin/run_gx
```

再在 `pgqc-config.yaml` 的 `tools:` 段写：

```yaml
tools:
  vg: /disk/gulin/guoxin/code/vg-1-78
  odgi: odgi
  sourmash: sourmash
  sylph: sylph
  samtools: samtools
  kmc: kmc
  kmc_tools: kmc_tools
  bgzip: bgzip
  tabix: tabix
  gx: /home1/gulin/code/fcs-gx/dist/gx
  run_gx: /disk/gulin/guoxin/bin/run_gx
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
| `databases.taxdump` | `/disk/gulin/guoxin/data/ncbi_taxonomy` | validate、QC1、QC2 | 需含 `nodes.dmp`/`names.dmp`/`division.dmp` |
| `databases.sylph_gtdb` | `/disk/gulin/guoxin/data/gtdb-r232-c200-dbv2.syl2db` | QC1 | ~19 GB |
| `databases.sylph_euk` | `/disk/gulin/guoxin/data/euk_db.syldb` | QC1 | |
| `databases.sylph_viral` | 留空 | QC1 | **默认关闭**：病毒丰度在查询内部归一化，人内源性逆转录病毒会盖过真实污染 |
| `databases.fcs_gx` | `/disk/gulin/guoxin/data/all.gxi` | QC2 | 464 GiB，见 §5.3 |
| `databases.univec` | `/disk/gulin/guoxin/data/univec_db/UniVec.fa` | QC2 | **填 FASTA，不要填已有的 `univec_k25.npz`**：pgqc 自己调 `vector_scan build` 建索引 |
| `databases.genome_size` | 见下 | QC4 | 必须是解压后的纯文本 |
| `qc1.taxonomy_gtdb` | `/disk/gulin/guoxin/data/species_db/gtdb-taxonomy.tsv` | QC1 | 缺了只能报基因组级命中，无法归到属/种 |
| `qc1.taxonomy_euk` | `/disk/gulin/guoxin/data/species_db/euk/taxonomy.tsv` | QC1 | 同上 |
| `qc1.taxonomy_viral` | `/disk/gulin/guoxin/data/species_db/viral/taxonomy.tsv` | QC1 | 同上 |

QC4 的基因组大小表服务器上没有现成文件，从 NCBI 取（108 KB）：

```bash
cd /disk/gulin/guoxin/data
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

## 3. 测试一：示例数据（不需要任何外部工具）

示例数据是**合成的**，由 `data/example/make_example.py` 生成（纯标准库）。它给每个命令一点可读的东西和一处**已知**的缺陷，用来把结果和植入清单对照。

```bash
cd /disk/gulin/guoxin/code/pgqc
python data/example/make_example.py --outdir /tmp/pgqc_example --variant defective
python data/example/make_example.py --outdir /tmp/pgqc_example_clean --variant clean

pgqc validate --metadata /tmp/pgqc_example/metadata.yaml \
              --config   /tmp/pgqc_example/config.yaml \
              --outdir   /tmp/pgqc_example/out --skip-resources
```

再跑整条流水线（示例不带 sylph/FCS-GX/UniVec 库，`qc1`/`qc2` 会 SKIPPED，这是预期的）：

```bash
pgqc run --metadata /tmp/pgqc_example/metadata.yaml \
         --config   /tmp/pgqc_example/config.yaml \
         --outdir   /tmp/pgqc_example/out
```

### 3.1 验收清单

`/tmp/pgqc_example/PLANTED.tsv` 逐条列出植入的缺陷。**对照它检查报告**，不要凭印象判断：

| 植入 | 位置 | 意在触发 |
| :--- | :--- | :--- |
| `s9` 无 link 无 path | `graph.gfa` | `stats` 孤立节点 |
| `s7` 自环 | `graph.gfa` | `stats` 自环占比 |
| 参考 FASTA 短 10%（540 bp） | `reference.fa` | `validate` 参考长度 |
| `HG3#1#chr1` 仅 150 bp | `graph.gfa` | `qc5` 短序列 |
| HG3 单倍体大小 150 bp | `metadata.yaml` | `qc4` 基因组大小 |
| `HG1_h1.fa` 为两条等位基因拼接（1230 bp） | `HG1_h1.fa` | `qc3` 长度比（**需 vg**） |

### 3.2 预期行为（不是缺陷）

- **clean 变体的 `validate` 也不会全 PASS**：sylph / FCS-GX / UniVec 四个库未配置，报 `E_DB_MISSING`。示例不带 464 GiB 库，这是正确行为。
- **QC1 报 NA 而非 PASS**：`qc1.reference_fasta` 故意留空。用图自身的参考做 containment 是循环论证。
- **QC3 的植入缺陷需要 vg**：没有 vg 时 `qc3` 在长度门控之前就 SKIPPED。

### 3.3 报告

```bash
ls /tmp/pgqc_example/out/report.html      # 聚合报告，自包含双语
cat /tmp/pgqc_example/out/summary.json    # 机器可读汇总
```

打开 `report.html` 请**实际点一次**语言切换按钮和表格分页器。这两处只做过静态审查（标签闭合、零外部引用、零残留占位符、选择器与标记一致），**没有在浏览器里跑过**。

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
  file: /disk/gulin/guoxin/data/hprc-v1.1-mc-chm13.gfa
  file_format: gfa
  path_lines: W            # minigraph-cactus 1.1 用 W 行；按实际文件改
  build_method: minigraph-cactus
  build_version: "1.1"
  reference:
    name: CHM13
    fasta: /disk/gulin/guoxin/data/chm13_v2.0.fa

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
  reference_fasta: /disk/gulin/guoxin/data/GRCh38.fa   # 或其他外部人参考
```

用图自身的参考做 containment 是循环论证，结果恒为 ~1.0，什么也检不出来。留空则该步报 NA（不是 PASS）。多个组装用空格分隔，哈希会合并成一个参考集。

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
| 0 | 全部 PASS（或 NA） |
| 1 | 至少一个 WARN，无 FAIL |
| 2 | 至少一个 FAIL |
| 3 | 运行本身出错（输入缺失、工具崩溃） |
| 4 | 全部检查 SKIPPED / NA |

状态只有五个：PASS / WARN / FAIL / SKIPPED / NA。

---

## 5. 已知限制

### 5.1 `pgqc run` 遇 FAIL 会停下

某个 QC 模块 FAIL 后，后续 QC 模块不再执行，但**报告仍会写**，未跑的模块显示为「未运行」。这是有意的：让运行结果看起来不完整，而不是静默半成品。

### 5.2 `pgqc util` 三个子动作未实现

`util annotate-bed`、`compare-samples`、`clip` 返回「not implemented」（退出码 4）。`util formats` 可用。

### 5.3 QC2 与 FCS-GX 数据库常驻

pgqc 在本地直接调 `gx split-fasta | gx align` 和 `gx taxify`（probe 模式）或 `run_gx`（merge 模式），**没有研究代码里「送另一台机器筛再取回」的远程分支**。

FCS-GX 只有在整个库（~470 GiB）常驻内存时才快，否则可慢到 ~10000 倍。现有记录显示这台机器受 locked-memory 限制做不到常驻，研究代码因此把 FASTA 送走。跑之前先确认：

```bash
awk '/MemAvailable/ {printf "%d GiB\n", $2/1048576}' /proc/meminfo
```

可用内存明显低于库体积时，不要在本地跑 QC2；先跑 §4.3 的其余模块，QC2 另行安排。

### 5.4 rGFA 需要外部预处理

rGFA 没有 P/W 行，pgqc 会从 rank-0 backbone 重建参考路径。要拿到带 W 行的 GFA，需在外部先跑 `minigraph -cxasm --vc` 加 `gfa-to-tabix from-gaf`，再用 `pgqc prepare --rgfa-walks <GFA>` 传入。

### 5.5 许可证未决

`pyproject.toml` 的 `license` 仍是 `TBD`。fcs-gx、vg、odgi、sylph、sourmash、kmc 的许可证与 pgqc 的兼容性尚未逐个核查（阶段 8 待办）。对外分发前必须先解决。

---

## 6. 反馈什么给我

服务器跑完后，请把这些发回，我据此判断哪些是代码问题、哪些是示例设计问题：

1. `pgqc validate` 的完整输出（尤其 `E_DB_MISSING` 与 `VALIDATE.DB.*` 各行）；
2. 示例 defective 变体的 `out/summary.json`，对照 `PLANTED.tsv` 逐条标注「报了 / 没报 / 报成别的」；
3. `out/logs/` 下任何 `*.cmd.log` 的尾部（工具失败的原始信息在这里）；
4. `report.html` 的截图，尤其是语言切换与分页是否正常。

---

## 附：服务器路径速查

```
/disk/gulin/guoxin/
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
│   └── species_genome_size.txt      ← 需自行下载解压
└── result/

/home1/gulin/code/fcs-gx/dist/       gx、run_gx.py
```
