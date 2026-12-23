# 配置

配置文件放阈值、工具路径和数据库路径。它是可选的：每项设置都有默认值，不带 `--config` 的运行会全部使用默认值。

```bash
pgqc init --force     # 写出 pgqc-config.yaml：完整的默认值集合
```

你自己的文件里只需要写想改的键——不完整的文件会按段合并到默认值之上。

## 优先级

1. 内置默认值
2. YAML 文件（`--config`）
3. 环境变量
4. 命令行参数

## 环境变量覆盖

任何叶子节点都能用环境变量 `PGQC_<SECTION>_<KEY>`（大写）设置，变量名由叶子节点的**真实路径**拼成：

```bash
export PGQC_QC2_MIN_RANK=cross_class
export PGQC_STATS_TOPOLOGY_HUB_DEGREE_MAX_DEGREE=64
export PGQC_DATABASES_TAXDUMP=/data/ncbi_taxonomy
```

只有已存在的叶子才会被读取，所以拼错不会凭空造出一个没人用的设置。两个不同路径映射到同一个变量名时（例如 `a.b_c` 与 `a_b.c`）会告警，而不是静默让后者生效。

环境变量按**原样**使用，**不会**相对配置文件所在目录解析。

## 路径

以下键里的相对路径相对于**配置文件所在目录**解析，所以自带数据集可以整体搬走：

`databases.*`、`qc1.reference_fasta`、`qc1.taxonomy_gtdb`、`qc1.taxonomy_euk`、`qc1.taxonomy_viral`、`qc2.thresholds`、`qc2.gx_blast_names_map`、`qc3.alias_map`、`qc4.genome_size_db.tsv`。

绝对路径原样使用，包括在 Linux 上读到的 Windows 盘符路径，以及反过来。

## 各段

### `resources`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `threads` | `0` | 总线程预算；`0` = `min(nproc, 40)`。内部分配，任务不会超订 |
| `tmpdir` | `""` | 大型中间文件的暂存目录 |
| `keep_intermediate` | `false` | 步骤成功后保留中间文件 |

命令行的 `--threads` 与 `--tmpdir` 会覆盖这两项。

### `tools`

每个值是命令名或绝对路径，默认取 `PATH` 上的同名命令。

| 键 | 默认 |
| :--- | :--- |
| `vg`、`odgi`、`sourmash`、`sylph`、`samtools` | 同名命令 |
| `kmc`、`kmc_tools`、`bgzip`、`tabix` | 同名命令 |
| `gx`、`run_gx` | 同名命令 |

### `databases`

| 键 | 用于 |
| :--- | :--- |
| `taxdump` | `validate`、`qc1`、`qc2` |
| `sylph_gtdb`、`sylph_euk` | `qc1` |
| `sylph_viral` | `qc1` —— **默认留空**：病毒丰度在查询内部归一化，目标自身携带的病毒（如人内源性逆转录病毒）会盖过真实物种 |
| `fcs_gx` | `qc2` |
| `univec` | `qc2` —— 填 **FASTA**，不要填预建索引 |
| `genome_size` | `qc4` —— 纯文本，不是 `.gz` |

`validate` 只要求这次运行**真正会读**的数据库：没有参考路径的图永远到不了 QC2，所以不会为它索要 464 GiB 的 FCS-GX 库。

### `prepare`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `keep_fa` | `false` | 保留提取出的单倍体 FASTA |
| `sketch_scaled` | `30000` | sourmash sketch 分辨率 |
| `min_haplotype_len_ratio` | `0.5` | 单倍体短于参考的这个比例则拒绝 |

### `stats.topology`

每项检查有 `level`（`FAIL` 或 `WARN`）和阈值。

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `isolated_nodes` | `level: FAIL`，`min_count: 1` | 不在任何 link 也不在任何路径上的节点 |
| `loop_fraction` | `level: WARN`，`max_fraction: 0.05` | 自环边占全部边的比例 |
| `hub_degree` | `level: WARN`，`max_degree: 32` | 无向度超过此值 |
| `report_observed` | `true` | 报告中附实测值 |

### `qc1`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `reference_fasta` | `""` | 声明物种的**外部**组装，多个用空格分隔。留空 → containment 报 `NA`，绝不是通过 |
| `scaled` | `30000` | sketch 分辨率 |
| `min_sketch_size` | `2000` | hash 数低于此值则估计不可靠 |
| `pass_threshold` / `warn_threshold` | `0.95` / `0.80` | containment 判定 |
| `rank_level` | `genus` | 判定所在的分类阶元 |
| `top_k` | `5` | 每个库报告的命中数 |
| `ani_tiebreak_pp` | `1.0` | 丰度是主排序键；丰度差在此百分点数以内的类群里 ANI 高者胜出。`0` 关闭 |
| `min_ani` | `90.0` | sylph 命中过滤 |
| `exclude_domain` | `Archaea` | 从排序中剔除 |
| `keep_uncultured` | `false` | 是否让 GTDB 占位属参与排序 |
| `taxonomy_gtdb`、`taxonomy_euk`、`taxonomy_viral` | `""` | 谱系表；缺了只能报基因组级命中 |
| `skip_taxids` | `[]` | 保留的兼容项，暂无过滤功能 |
| `sylph_min_count_correct` | `1` | 正整数，仅传给真核库。GTDB 和病毒库保留原始参数 |
| `vcf_score_warning_threshold` | `0.05` | 变异评分告警阈值 |
| `ref_check_tolerance_percent` | `0.0` | 参考长度容差 |

**containment 的参考不能是图自己的参考。** 样本在包含它的泛基因组里的 containment 是循环论证，恒为 ≈1.0，什么也检不出来。

`min_sketch_size` 在研究代码里是 `100000`，对应 3 Gb 样本，QC1 的样本永远达不到——于是告警在每个样本上都响，不携带任何信息。`2000` 对应 60 Mb 样本，在 0.95 判定边界上给出 95% CI 半宽 0.0096，低于把 5% 污染（0.95）与干净样本（1.00）分开所需的 0.01。

### `qc2`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `mode` | `probe` | 有无参考均可选 `linear`，缺参考自动切换。旧名 `merge` 逐单倍体运行 |
| `probe_length` | `5000` | 两侧上下文预算。默认每侧 2500 bp，另加 ALT 长度 |
| `probe_mode` | `allele` | `allele` 或 `haplotype` |
| `block_gap` / `max_block_span` | `10000` / `100000` | 主要用于 haplotype 模式的变异块分组 |
| `min_rank` | `cross_phylum` | 报告的最小分类距离 |
| `merge_gap` | `1000` | 合并间隔小于此值的区间 |
| `report_min_coverage` | `0.5` | GX 报告片段的分类覆盖比例 `cvg_by_tax / seg_len` |
| `min_variant_overlap_bp` | `1000` | 证据与探针变异区的最小重叠（bp） |
| `skip_snps` | `true` | 不为 SNP 建探针 |
| `require_phased` | `true` | 在 haplotype 模式检查定相。allele 模式按携带样本归属 |
| `gx_division` | `""` | 显式指定 FCS-GX division，如 `anml:primates`。留空 → 由 `species.taxid` 推导 |
| `gx_blast_names_map` | `""` | FCS-GX 的 `blast_names_mapping.tsv`，供上述推导使用 |
| `adapter_match_mode` | `tiered` | `exact` 或 `tiered`；exact 只能找到未发生任何替换的接头拷贝 |
| `adapter_tiers` | `50:0.98,100:0.94,200:0.90` | tiered 模式按命中长度分的 identity 阈值 |
| `adapter_short_review` | `true` | 正式规则从 50 bp 起时另存短片段完全匹配，供复核 |
| `adapter_short_min` | `28` | 短候选下限（20–49 bp），同时用于单节点和跨节点复核。下调后请检查未植入背景中的偶合匹配 |
| `adapter_junction_review` | `false` | 额外检查跨一条明确 0M 连接的短匹配，需要启用短匹配复核 |
| `vector_min_hits` / `vector_min_run` | `5` / `0` | 仅用于 exact 模式 |
| `thresholds` | `""` | 可选的分级 TSV 文件 |

`gx_division` 留空时，division 按 `run_gx` 从 `--tax-id` 推导的同一套办法推导：先查 gx 库自带的 `blast_div` 表，再查 NCBI taxdump 的 `division.dmp`（只映射无歧义的 division），最后用内置兜底。都不行则 QC2 报 `SKIPPED`，而不是断言一个错的方向。来源会记进 metrics。

默认 `cross_phylum` 只报告跨域、跨界、跨门三类。近缘样本的检出能力有限，`cross_order`、`within_order` 和 `within_family` 仅用于探索。未检出时显示 NA。

#### 设置 QC2 分级阈值

通过 `qc2.thresholds` 或 `pgqc qc2 --thresholds` 提供制表符分隔的文件。下例复现当前三个默认级别，空白配置也使用这些阈值。

```tsv
rank	min_length	min_coverage	min_score	min_variant_overlap_bp	min_hit_coverage
cross_domain	300	0.5	0	1000	0.01
cross_kingdom	200	0.5	0	1000	0.02
cross_phylum	200	0.5	0	1000	0.02
```

- `min_length` 是单条命中或报告片段的最短长度（bp）。`min_score` 为 0 时关闭分数过滤，正数会排除缺少分数的证据。
- `min_coverage` 的分母是报告片段长度。`min_hit_coverage` 的分母是整条探针长度，分子是单条原始命中的长度。旧表省略或留空 `min_hit_coverage` 时，两个分支都使用 `min_coverage`。例如 1 kb 命中在含 5 kb 侧翼的探针上只占约 16.7%，统一设成 0.5 会滤掉它。
- `min_variant_overlap_bp` 只计算与变异区域重叠的长度。命中路径还要检查一致性、重复和聚类。短于阈值的等位序列无法提供足够的重叠。
- 文件中的级别优先使用表里的覆盖度和重叠设置。未写入的级别沿用全局设置。若仅调整报告覆盖度，直接配置 `qc2.report_min_coverage` 并省略 TSV。设置分级表不会扩大 `min_rank` 的报告范围。
- 样本区间是探针坐标向参考序列的投影。请先在 `clusters.tsv` 中核对探针 ID、携带样本和探针内坐标，再回到组装确认边界。

### `qc3`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `score_engine` | `hybrid` | `hybrid` \| `kmc` \| `sourmash`。hybrid 先打分，只把低于通过阈值的样本交给 KMC |
| `graph_vs_assembly` | `0.9` | 组装在图中 containment 的通过阈值 |
| `warn_threshold` / `fail_threshold` | `0.8` / `0.5` | 低于 `fail_threshold` 说明两个输入几乎没有共同之处——定位无意义，跳过 |
| `length_ratio_min` / `length_ratio_max` | `0.5` / `2.0` | 长度门控，在任何序列比较之前 |
| `diploid_suspect_ratio` | `1.5` | 门控内但高于此值时，告警「可能是合并的二倍体」 |
| `localize_on_low_score` | `false` | 低于失败阈值时仍强制定位 |
| `pair_mode` | `independent` | `paired` 会把图路径从组装里切出来，使错配可归因 |
| `k` | `31` | k-mer 长度 |
| `window` / `min_density` | `1000` / `5` | 错配区间判定 |
| `max_diff_kmers` | `100000000` | 超过此数则拒绝定位 |
| `kmc_mem_gb` | `64` | KMC 内存预算 |
| `per_job_threads` | `8` | 每个 KMC 任务的线程数 |
| `alias_map` | `""` | contig 名别名表 |
| `within_graph` | `null` | **未实现**；设置它会报 `NA` |

QC3 按设计是串行的：整个线程预算都交给 KMC 和定位器，而不是在样本间拆分。样本级并行是否有益，取决于真实运行才能得到的数字——见[性能](PERFORMANCE.zh.md)。

### `qc4`

```yaml
qc4:
  genome_size_db:
    backend: tsv        # 只实现了 'tsv'
    tsv: /data/species_genome_size.txt
```

`qc4.genome_size_db.tsv` 为空时用 `databases.genome_size`。该表即 NCBI 的 `species_genome_size.txt`：六个制表符分隔的列（`species_taxid`、`min_ungapped_length`、`max_ungapped_length`、`expected_ungapped_length`、`number_of_genomes`、`method_determined`），`#` 开头为注释。**必须解压。**

### `qc5`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `short_threshold_bp` | `200` | 短于此长度的路径会被报告 |
| `min_depth` | `null` | 当前实现不使用 |

默认阈值背后没有校准，只是一个约定；`--short-threshold` 可覆盖。

### `report`

| 键 | 默认 | 含义 |
| :--- | :--- | :--- |
| `lang` | `en` | `en` 或 `zh`；报告内的切换按钮在查看时随时可换 |
| `max_table_rows` | `500` | HTML 表格每页行数 |

## 溯源

若干段带 `provenance` 块，记录阈值来自哪里、用什么数据、有什么注意事项。它会被抄进报告，所以结果能和背后的假设一起被读到。改阈值时请一并更新，或换成你自己的。
