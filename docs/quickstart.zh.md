# 快速开始

## 用示例验收安装

请先安装 PGQC 的完整依赖，按[部署指南](deployment.zh.md)准备工具和数据库。小示例也要调用真实的 FCS-GX，请预留加载数据库所需的内存和时间。

在 Bash 中把下列路径换成本机路径。软件包内置示例所用的两段序列。数据目录只需提供配置中列出的外部数据库。代码目录含带版本号的 `vg`，FCS-GX 的 `dist` 目录含 `gx` 和 `run_gx`。

```bash
DATA=/path/to/data
CODE=/path/to/code
GX_DIST=/path/to/fcs-gx/dist
example_args=(--bundled --data-dir "$DATA" --code-dir "$CODE" --gx-dist "$GX_DIST")
EX="$PWD/example_clean"
pgqc-example "${example_args[@]}" --variant clean --outdir "$EX"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4)
pgqc validate "${common[@]}"
pgqc run "${common[@]}"
pgqc-check-example --variant clean --require-preflight --outdir "$EX/out"
```

干净对照的命令应全部返回 0。运行结束后打开 `$EX/out/report.html`。生成器以 1 为起点，不包含右端点。示例的 100 kb 区间等价于 `samtools faidx REF chr1:1000000-1099999`。

### 验收带缺陷的示例

请用独立的输出目录。参考 FASTA 被刻意缩短，预检应返回 1。完整质控应检出植入的问题并返回 2。最后的验收命令应返回 0，并向标准输出写入 JSON 核对结果。

```bash
EX="$PWD/example_defective"
pgqc-example "${example_args[@]}" --variant defective --outdir "$EX"
common=(--metadata "$EX/metadata.yaml" --config "$EX/config.yaml" --outdir "$EX/out" --threads 4)
v=0
pgqc validate "${common[@]}" || v=$?
test "$v" = 1 || exit 1
r=0
pgqc run "${common[@]}" || r=$?
test "$r" = 2 || exit 1
pgqc-check-example --variant defective --require-preflight --outdir "$EX/out"
```

请把 `PLANTED.tsv` 与报告对照。示例含六处局部缺陷、35 kb 外源插入和 58 bp 载体标记。请在 `qc2/adapter_hits.tsv` 确认节点 11 全长命中。35 kb 插入可触发包含度异常和 QC2 跨门命中。Sylph 在这个长度可能无法定属。

如需验证定属，请另备完整参考和外源面板，将上面生成命令中的 `--bundled` 换为 `--reference "$DATA/chm13_v2.0.fa" --region chr1:1000000-4000000 --foreign "$DATA/contam_multi_species_chroms.fa" --foreign-length 1000000`。使用新目录并在验收时增加 `--require-genus Escherichia`。

示例用未修改的线性切片作为包含度对照。正式评估请提供目标物种的独立外部参考。

## 用你自己的图

### 1. 描述这次运行

```bash
pgqc init --force      # 写出 pgqc-metadata.yaml 与 pgqc-config.yaml
```

改元信息，填上图、参考和样本——见[元信息](metadata.zh.md)。最少要填：

```yaml
schema_version: 1
species:
  name: Homo sapiens
  taxid: 9606
graph:
  file: my-graph.gfa
  file_format: gfa
  path_lines: P              # P | W | None
  reference:
    name: CHM13              # 图没有参考路径时整块省略
naming:
  scheme: pansn              # SAMPLE#HAP#CONTIG
samples:
  - name: HG01106
    ploidy: 2
    haplotypes: ["1", "2"]
```

### 2. 指向数据库

在配置里：

```yaml
databases:
  taxdump: /data/ncbi_taxonomy
  sylph_gtdb: /data/gtdb-r232-c200-dbv2.syl2db
  sylph_euk: /data/euk_db.syldb
  fcs_gx: /data/all.gxi
  univec: /data/univec_db/UniVec.fa
  genome_size: /data/species_genome_size.txt
```

相对路径相对于**配置文件所在目录**解析，所以配置可以随数据一起搬走。

### 3. 先 validate，再 run

```bash
pgqc validate --metadata pgqc-metadata.yaml --config pgqc-config.yaml --outdir out
pgqc run      --metadata pgqc-metadata.yaml --config pgqc-config.yaml --outdir out
```

想在昂贵步骤之前停下：

```bash
pgqc run --metadata pgqc-metadata.yaml --config pgqc-config.yaml --outdir out --until qc5
```

管线顺序是 `prepare → stats → qc4 → qc5 → qc1 → qc2 → qc3`，所以 `--until qc5` 已经把需要大数据库的两步（`qc1` 和 `qc2`）排除在外。报告仍会写，之后的模块显示为「未运行」，而不是静默消失。

### 4. 重跑

`--resume` 默认开启。缓存核对参数、输入文件大小与修改时间，并检查必要输出是否还在。重新执行 `prepare` 会使下游缓存失效。原地替换工具、数据库或保留时间戳的输入时，请使用 `--force`。部分运行只汇总本次执行和复用的步骤。单独执行 `report` 时读取目录中已有的模块文件。

## 退出码

| 码 | 含义 |
| :--- | :--- |
| 0 | 至少一项 `PASS`，其余为 `PASS` 或 `NA` |
| 1 | 有 `WARN`，无 `FAIL` |
| 2 | 有 `FAIL`，含模块内记录的工具故障或崩溃 |
| 3 | 启动失败，例如元信息无法解析或配置错误 |
| 4 | 无警告或失败，但有 `SKIPPED`、全为 `NA` 或无结果 |

默认情况下，单项质控 `FAIL` 后继续执行独立模块。需要在首个质控失败后停止时加 `--stop-on-fail`。运行出错时请先检查 `logs/`。
