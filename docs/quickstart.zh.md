# 快速开始

两条路：一份能演示每一步的小型生成数据集，或者你自己的图。

## 用示例数据集

示例由**真实参考区间**切出，设计上就是要在真实工具与真实数据库配齐的情况下运行——全部跳过的那次运行什么都教不了。先把工具和数据库配好（见[部署](deployment.zh.md)）。

```bash
python3 data/example/make_example.py \
    --outdir    /tmp/pgqc_example \
    --reference /path/to/chm13_v2.0.fa \
    --region    chr1:1000000-1100000 \
    --data-dir  /path/to/data \
    --variant   clean
```

`--region` 是 1-based、**end 排他**，与 `samtools faidx chr1:1000000-1100000` 完全一致。生成器会写出一个小变异图（两个气泡：一个 SNP、一个 30 bp 插入）、参考与样本 FASTA、元信息文件、一份指向真实数据库的配置，以及 *Homo sapiens* 的真实 NCBI 谱系子集。

然后：

```bash
META=/tmp/pgqc_example/metadata.yaml
CFG=/tmp/pgqc_example/config.yaml
OUT=/tmp/pgqc_example/out

pgqc validate --metadata $META --config $CFG --outdir $OUT
pgqc run      --metadata $META --config $CFG --outdir $OUT
```

`validate` 只需几秒，应当在跑别的之前先通过。

跑完打开 `$OUT/report.html`。

### 看看「有问题」长什么样

```bash
python3 data/example/make_example.py \
    --outdir /tmp/pgqc_example_defective \
    --reference /path/to/chm13_v2.0.fa \
    --region chr1:1000000-1100000 \
    --variant defective
```

这个变体植入六个缺陷，每个只落在一处，并记在 `PLANTED.tsv` 里。请拿报告对照这个文件，而不是凭预期判断：它记录的是生成器做了什么，不是 pgqc 对此说了什么。

`data/example/README.md` 在这份数据集上逐步讲清每个命令的输入、参数与输出。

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

`--resume` 默认开启：参数未变的已完成模块会跳过。改了参数，该模块及其下游全部失效。`--force` 全部重算。

## 退出码

| 码 | 含义 |
| :--- | :--- |
| 0 | 全部 `PASS`（或 `NA`） |
| 1 | 至少一个 `WARN`，无 `FAIL` |
| 2 | 至少一个 `FAIL` |
| 3 | 运行本身出错（输入缺失、工具崩溃） |
| 4 | 全部检查 `SKIPPED` / `NA` |

某个 QC 模块 `FAIL` 后，其后的模块不再执行，但报告仍会写——不完整的运行就该看起来不完整。
