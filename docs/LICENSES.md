# Dependency licence audit

Decides what pgqc's own `LICENSE` may be (design decision D2, deferred since
stage 0). Every row was read from the dependency's own licence file on
2026-12-18, not from a search snippet: GitHub's `repos/<owner>/<repo>/license`
endpoint was queried for each project, and where it returned `NOASSERTION` —
meaning "not machine-identifiable", not "unknown" — the licence text itself was
read.

## How pgqc uses its dependencies

This matters more than the licence list: **pgqc ships none of these.** It is a
Python package that runs the external tools as **subprocesses** (`pgqc/runner.py`
calls `subprocess.run`), and imports only two Python libraries.

| dependency | how pgqc uses it | shipped in the wheel? |
| :--- | :--- | :--- |
| `PyYAML`, `numpy` | `import` | yes — declared runtime dependencies |
| `pysam` | `import` (optional extra) | no — installed by the user |
| `vg`, `odgi`, `sourmash`, `sylph`, `samtools`, `kmc`, `kmc_tools`, `bgzip`, `tabix`, `gx`, `run_gx` | **subprocess only** | no — must be on `PATH` or named in `tools:` |

No dependency's source is vendored, copied or linked. `pgqc/scripts/` contains
the project's own migrated scripts only.

## Findings

| project | licence | evidence |
| :--- | :--- | :--- |
| vg | MIT | LICENSE: "VG itself is licensed under the MIT license. Contrib scripts and submodules are licensed under their own licenses." |
| odgi | MIT | GitHub SPDX `MIT` |
| sourmash | BSD-3-Clause | LICENSE: `License: BSD-3-Clause`, © 2016 The Regents of the University of California |
| sylph | MIT | GitHub SPDX `MIT` |
| **kmc / kmc_tools** | **GPL-3.0** | GitHub SPDX `GPL-3.0` |
| pysam | MIT | GitHub SPDX `MIT` |
| PyYAML | MIT | GitHub SPDX `MIT` |
| numpy | BSD-3-Clause | LICENSE: © 2005-2026 NumPy Developers, 3-clause redistribution terms |
| samtools | MIT/Expat | LICENSE: "The MIT/Expat License", © 2008-2026 Genome Research Ltd. |
| bcftools | MIT/Expat **or** GPL, user's choice | LICENSE: dual-licensed; GPL applies only when compiled with the optional GSL |
| htslib | MIT/Expat | LICENSE: MIT/Expat outside `cram/` |
| fcs-gx | **US Government public domain** | LICENSE: "PUBLIC DOMAIN NOTICE … a 'United States Government Work' … cannot be copyrighted … freely available to the public for use" |
| pytest (dev only) | MIT | GitHub SPDX `MIT` |

## The one that needs a decision: KMC is GPL-3.0

GPL-3.0 is the only copyleft licence in the set, and it is the one a pangenome
QC package is most likely to be asked about.

**Why it does not constrain pgqc's licence.** GPL-3.0's copyleft attaches to
*derivative works of KMC* — linking against its libraries, or bundling or
modifying its source. pgqc does none of these: it executes the `kmc` and
`kmc_tools` binaries as separate processes, exchanging files on disk. A program
that runs another program as a separate process and communicates through files
or pipes is the textbook case of *not* forming a combined work, so the GPL's
copyleft does not reach pgqc's own code.

This is the conventional reading of the GPL in the free-software community, not
a legal opinion, and it is the reading the FSF's own guidance takes for
"mere aggregation" of separate programs. If pgqc is ever distributed in a
jurisdiction where this matters commercially, the point is worth confirming with
counsel — it is stated here as the reasoning behind the recommendation, not as
advice.

**What it does constrain.** Distributing KMC *binaries* alongside pgqc (for
example in a container image or a tarball that bundles the toolchain) makes that
distribution a GPL-3.0 distribution: the recipients must get KMC's source under
GPL-3.0, and the image must carry the GPL-3.0 text and notices. pgqc must not
statically link KMC or copy any KMC source into `pgqc/`.

**Consequence for packaging.**

* The PyPI wheel / git repository contains no KMC code — no obligation.
* A Docker or Apptainer image that installs KMC must include KMC's licence and
  offer its source (GPL-3.0 §6). Stage 8 does not ship such an image; if one is
  built later, this is the requirement.
* The deployment guide must keep telling users to install KMC themselves rather
  than bundling it.

## Recommendation for pgqc's own licence

**BSD-3-Clause** (or MIT).

Reasoning: the only licences in the dependency set are MIT, BSD-3-Clause,
GPL-3.0 (KMC, subprocess-only) and public domain (FCS-GX). A permissive
BSD-3-Clause/MIT licence for pgqc is compatible with every one of them, because
pgqc incorporates none of them. Matching BSD-3-Clause also aligns with the two
libraries it does import (numpy, sourmash's licence) and with the pangenome
ecosystem (vg, odgi, samtools are all MIT/Expat).

The alternative would be GPL-3.0 out of caution about KMC — but that would
restrict pgqc's users for no legal reason, since there is no linking or
bundling.

**This is a recommendation, not a decision.** The licence is the project owner's
call; nothing in the repository states one until it is chosen.

## Not covered by this audit

* **The databases** pgqc reads — sylph GTDB/euk/viral, the FCS-GX database
  (~470 GiB), UniVec, the NCBI taxdump, the NCBI genome-size table. These are
  data, not code, and each has its own terms. UniVec and the NCBI taxonomy are
  public-domain NCBI works; the sylph databases derive from GTDB and RefSeq and
  carry their sources' terms; the FCS-GX database is distributed by NCBI. pgqc
  never redistributes any of them, and `pgqc db download` deliberately only
  *prints* where each comes from. Redistribution would need a separate review.
* **FCS-GX output.** The public-domain notice covers the software. Screening
  results are the user's data.
* **Dynamic linking by other tools.** Not applicable: pgqc links nothing.
