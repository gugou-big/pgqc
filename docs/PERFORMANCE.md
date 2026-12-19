# Performance

Stage 8. Two of the three items the audit deferred (P2) need a machine with the
real tools and a real graph, so they are **not** resolved here; what this
document does is (a) fix what was measurable, (b) record the baseline that was
measured, and (c) say exactly what has to be measured on the server and how.

## What was measured, and where

Only the pure-Python passes can be measured on the build machine, because they
need no external tool: `graphfmt.detect`, `gfastats.scan_gfa`,
`paths.iter_gfa_paths` and `graphfmt.check_conformance`. Each is a single
streaming pass over GFA text.

Synthetic chains of 1,000–500,000 segments, 60 bp each, one path per 10
segments. Median of 3 runs per size, `tracemalloc` for the Python-side peak.
`detect`'s cache is cleared before each timing so every number is a real scan.

| segments | file | `detect` | `gfastats` | `paths` | `conformance` | Python peak |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,000 | 0.1 MB | 0.013 s | 0.032 s | 0.001 s | 0.004 s | 0.6 MB |
| 10,000 | 0.9 MB | 0.076 s | 0.262 s | 0.012 s | 0.045 s | 5.9 MB |
| 50,000 | 4.7 MB | 0.388 s | 1.305 s | 0.060 s | 0.214 s | 32 MB |
| 200,000 | 19 MB | 1.605 s | 5.395 s | 0.236 s | 0.867 s | 126 MB |
| 500,000 | 49 MB | 3.857 s | 14.441 s | 0.641 s | 2.266 s | 303 MB |

Per-segment cost, which is what shows whether anything is super-linear:

| segments | `detect` | `gfastats` | `paths` | `conformance` |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 12.9 µs | 32.0 µs | 1.4 µs | 4.1 µs |
| 10,000 | 7.6 µs | 26.3 µs | 1.2 µs | 4.6 µs |
| 50,000 | 7.8 µs | 26.1 µs | 1.2 µs | 4.3 µs |
| 200,000 | 8.0 µs | 27.0 µs | 1.2 µs | 4.3 µs |
| 500,000 | 7.7 µs | 28.9 µs | 1.3 µs | 4.5 µs |

**All four are linear** — the per-segment cost is flat from 10k to 500k, and
memory grows linearly with the node count rather than with the file size
(node names and lengths are held, sequences are not). At these rates a
whole-genome human graph of a few million segments is minutes, not hours, and
a few GB.

## A real bug the measurement exposed

`detect()` used to stop after `max_lines = 200_000`. A minigraph-cactus GFA
writes its S and L lines first and its P/W lines last, so **any graph with more
than 200,000 lines had every path line past the bound** and came back:

```
unknown: S/L lines without P or W lines, and not rGFA
```

That would have failed exactly the graphs pgqc exists for — HPRC chr10 is far
larger than the bound — while every small test graph, including the example
dataset, passed. A 300,000-segment graph also had its segment count truncated
at 199,999.

Fixed: `detect()` now reads to the end by default (`max_lines=None`). `max_lines`
remains as an explicit option. Because `prepare` calls `detect` four times on
the same file and each call is a full scan, results are cached per
`(path, size, mtime)`, and the cache returns a copy so a caller cannot poison
it. Six regression tests cover the bound, the counts and the cache.

## Child-process memory is now recorded

`pgqc/runner.py` had `peak_rss_of(pid)`, which was **never called**: the run
record's `peak_rss_mb` measured pgqc's own process, which is small. The memory
that decides whether a run fits on a machine is the tools' — `vg`, `gx`, `kmc`.

`runner.peak_rss_of_children()` (from `getrusage(RUSAGE_CHILDREN)`) is now
recorded as `child_peak_rss_mb` in every `<outdir>/logs/<module>.run.json`. It
is a cumulative high-water mark over all reaped children, so it is a
session-level figure, not a per-step one; `None` where the OS does not expose it
(Windows) rather than a fabricated zero.

**This is the number the QC2 memory question needs.** It was not available
before, which is one reason that work stayed deferred.

## What still needs the server

### QC2 memory (audit P2)

`qc2_pan_fcs_report.py` (2,452 lines) holds its data in memory by design: every
segment-hit block becomes a `GXSegmentHit` in a list, and `GXReportIndex` indexes
them per probe. On a large graph the number of blocks is what decides the
footprint, and that number is only known from a real `gx` run.

**Do not optimise before measuring.** The first server run should collect:

```bash
grep -h '"child_peak_rss_mb"\|"elapsed_s"' out/logs/qc2.run.json
grep -h "segment-hit blocks\|Loaded .* hits" out/logs/qc2_*.cmd.log
```

The block count from the log and the peak from the run record together say
whether the list is the problem. A streaming rewrite is only worth it if the
peak is actually large; the obvious refactor (streaming the report into the
index instead of materialising the list) is a substantial change to a validated
script, and its only justification would be a measured need.

### QC3 sample-level parallelism (audit P2)

QC3 is sequential by design (design §12): the whole thread budget goes to KMC
and the localiser rather than being split across samples. The audit's note was
"88 KMC round-trips are too slow".

Whether parallelism helps depends on how much of the wall time is KMC versus
pgqc's own overhead, and on whether KMC is already using every core — which
cannot be known without a real run. The per-haplotype loop in
`qc3.run()` is the place it would go, and `_run_one` already takes `threads`,
so the change is mechanical once the numbers justify it.

## Reproducing the measurement

`data/example/make_example.py` is not a benchmark; the pure-pass numbers above
came from a throwaway script that builds a synthetic chain of N segments. The
method, if it is wanted again:

1. write a chain of N segments with one path per 10 segments, S/L lines first
   and path lines last;
2. for each size, take the **median** of 3 runs — a shared machine makes the
   minimum meaningless, and `detect`'s cache must be cleared between runs or the
   timing measures the cache;
3. report per-segment cost as well as totals: a flat per-segment cost is the
   evidence that a pass is linear.

The first attempt at this produced numbers that looked like a 2× speed-up at
500k segments. Both causes were measurement artefacts — a cache hit in `detect`
and background load on the machine — not real behaviour.
