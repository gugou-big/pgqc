# 部署

本页是导览；详细的服务器操作手册是
[`DEPLOY.md`](https://github.com/gugou-big/pgqc/blob/main/docs/DEPLOY.md)（中文，含参考环境的实际路径）。

## 部署的形状

`pgqc` 是一个 Python 包，以子进程方式驱动外部工具，并从磁盘读数据库。所以部署就是三件事：

1. **把包装进有工具的那个解释器**（`pip install -e ".[all]"`）。见[安装](install.zh.md)。
2. **用 `tools:` 指向可执行文件**——在 `PATH` 上就写命令名，否则写绝对路径。
3. **用 `databases:` 指向机器上已有的数据文件**。什么都不下载。

## 离线优先

`pgqc db download <name>` 打印数据库的来源以及放置后该核对什么。它不下载：单是 FCS-GX 库就 464 GiB，而多数集群没有外网。每份报告都会记录所配置的每个库的路径与版本，这就是在没有网络的情况下结果仍可复现的原因。

HTML 报告同样是自包含的——CSS 与 JavaScript 内联、无 CDN——所以在没有外网的机器上也打得开。

## 第一次长时间运行之前

`pgqc validate` 的存在就是为了让失败变便宜。它只需几秒，检查一切原本要几小时后才会暴露的问题：

```bash
pgqc validate --metadata meta.yaml --config config.yaml --outdir out
```

开始 `pgqc run` 之前先读它的输出。

### 内存

FCS-GX 只有在整座 ~470 GiB 的库常驻内存时才快，否则可能慢上几个数量级。开始 QC2 之前，先把可用内存和库体积比一比。`pgqc` 在本地调 `gx`，没有远程筛查分支，所以撑不住这个库的机器会非常慢——先用 `--until qc5` 跑其余模块，QC2 另行安排。

运行结束后，`<outdir>/logs/<module>.run.json` 里的 `child_peak_rss_mb` 记录了最大工具进程的内存高水位，这才是评估机器够不够用的数字。

## 首次部署最常踩的两件事

* **`databases.univec` 必须填 FASTA**，不要填预建索引——`pgqc` 首次使用时自己建。
* **基因组大小表必须是纯文本。** NCBI 发布的是 gzip 压缩的，先解压。

## 未覆盖

`pgqc` 不提供容器镜像。构建一个安装了整套工具链的镜像，会因为 KMC 而构成 GPL-3.0 分发——见[许可证](LICENSES.zh.md)。
