# Deployment

This page is the orientation; the detailed server runbook is
[`DEPLOY.md`](https://github.com/gugou-big/pgqc/blob/main/docs/DEPLOY.md), which
is written in Chinese and carries the concrete paths for the reference setup.

## The shape of a deployment

`pgqc` is a Python package that drives external tools as subprocesses and reads
databases from disk. Deploying it therefore means three things:

1. **Install the package** into the interpreter that also has the tools
   (`pip install -e ".[all]"`). See [Install](install.md).
2. **Point `tools:` at the executables** — by command name if they are on
   `PATH`, otherwise by absolute path.
3. **Point `databases:` at the data files** already on the machine. Nothing is
   downloaded.

## Offline by design

`pgqc db download <name>` prints where a database comes from and what to verify
after placing it. It fetches nothing: the FCS-GX database alone is 464 GiB and
most clusters have no outbound access. Every report records the path and version
of each database that was configured, which is what makes a result reproducible
without a network.

The HTML report is equally self-contained — inline CSS and JavaScript, no CDN —
so it opens on a machine with no outbound connection.

## Before the first long run

`pgqc validate` exists to make a failure cheap. It takes seconds and checks
everything that would otherwise surface hours in:

```bash
pgqc validate --metadata meta.yaml --config config.yaml --outdir out
```

Read its output before starting `pgqc run`.

### Memory

FCS-GX is only fast when the whole ~470 GiB database is resident in memory;
otherwise a run can be orders of magnitude slower. Check available memory
against the database size before starting QC2. `pgqc` calls `gx` locally and has
no remote-screening branch, so a machine that cannot hold the database will be
slow — run the other modules first with `--until qc5` and arrange QC2
separately.

After a run, `child_peak_rss_mb` in `<outdir>/logs/<module>.run.json` records
the high-water mark of the largest tool process, which is the number that
matters for sizing a machine.

## The two things that most often break a first deployment

* **`databases.univec` must be the FASTA**, not a pre-built index — `pgqc`
  builds the index itself on first use.
* **The genome-size table must be plain text.** NCBI ships it gzipped;
  decompress it first.

## Not covered

`pgqc` does not ship a container image. Building one that installs the
toolchain would make it a GPL-3.0 distribution because of KMC — see
[Licences](LICENSES.md).
