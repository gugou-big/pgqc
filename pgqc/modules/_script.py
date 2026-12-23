"""Running a migrated script, and reading what ``prepare`` left behind.

The scripts in :mod:`pgqc.scripts` are executed as subprocesses
(``python -m pgqc.scripts.<name>``) rather than imported.  Three reasons:

* ``qc3_locate_mismatch`` calls ``sys.exit()`` at module level when numpy is
  absent, so importing it would take the pgqc process down;
* a script's own ``argparse`` stays the contract, which is what the migration
  was verified against;
* a crash inside a 2,453-line report script cannot corrupt pgqc's own state.

Nothing here interprets a result: that is each module's job.
"""

from __future__ import annotations

import csv
import json
import os
import sys
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .. import runner
from ..runner import CmdResult


#: Messages a script prints when a Python dependency is missing.  Matching them
#: is what turns "exit 1" into "this check was skipped because pysam is not
#: installed" instead of "the tool failed".
_MISSING_DEP = ("No module named", "is required")


def script_cmd(name: str, args: Sequence[str]) -> List[str]:
    """``python -m pgqc.scripts.<name> <args>``.

    ``sys.executable`` rather than ``python``: the script must run under the
    interpreter that has pgqc installed, which is not necessarily first on PATH.
    """
    return [sys.executable, "-m", f"pgqc.scripts.{name}"] + [str(a) for a in args]


def missing_dependency(res: CmdResult) -> Optional[str]:
    """Name of the Python module a failed script was missing, if that was why.

    Returns ``None`` when the failure was something else, so the caller can
    report a real tool failure rather than a missing package.
    """
    text = f"{res.stdout}\n{res.stderr}"
    for line in text.splitlines():
        if "No module named" in line:
            return line.split("No module named", 1)[1].strip().strip("'\"")
        if "is required" in line:
            # "ERROR: numpy is required (conda install numpy)"
            head = line.split("ERROR:", 1)[-1].strip()
            return head.split(" is required", 1)[0].strip()
    return None


# ── findings ────────────────────────────────────────────────────────────────

def finding(check_id: str, status: Any, code: str, lang: str = "en",
            **fields: Any):
    """A :class:`~pgqc.status.Finding` whose text comes from the catalogue.

    The catalogue entry supplies the title, the message and the suggested
    action, with ``{observed}``/``{threshold}``/``{sample}``/``{detail}``
    filled from ``fields``.

    One rule matters more than it looks: **a ``detail`` the caller computed is
    never dropped.**  Many catalogue templates describe the problem in general
    terms and take no ``{detail}`` placeholder; without this, the specific
    sentence the caller worked out -- the measured ratio, the offending path
    name, the reason a step was skipped -- would vanish and the user would read
    only a generic line.  It is appended instead, so no information is lost
    whichever template the code uses (:func:`pgqc.i18n.text_for` owns that rule;
    this is its module-side caller).

    The raw ``detail`` is stored on the finding too, so the report can render
    the same result in the other language instead of copying the finished text.
    """
    from ..i18n import text_for
    from ..status import Finding, Status

    text = text_for(code, lang, detail=fields.get("detail"), **{
        k: v for k, v in fields.items() if k != "detail"})
    if isinstance(status, str):
        status = Status(status)
    return Finding(
        check_id=check_id, status=status, reason_code=code,
        message=text["message"], action=text["action"],
        observed=fields.get("observed"), threshold=fields.get("threshold"),
        scope={k: v for k, v in fields.items()
               if k in ("sample", "hap", "contig")},
        detail=str(fields.get("detail") or ""),
    )


def plain(check_id: str, status: Any, message: str, observed: Any = None,
          threshold: Any = None, action: str = ""):
    """A finding whose text is written at the call site (no catalogue entry)."""
    from ..status import Finding, Status

    if isinstance(status, str):
        status = Status(status)
    return Finding(check_id=check_id, status=status, reason_code="",
                   message=message, observed=observed, threshold=threshold,
                   action=action)


def run_script(name: str, args: Sequence[str], logdir: str, label: str,
               inputs: Sequence[str] = (), outputs: Sequence[str] = (),
               check: bool = True, timeout: Optional[float] = None) -> CmdResult:
    """Run one migrated script, with its output going to ``<logdir>/<label>.cmd.log``.

    ``outputs`` are removed when the script fails, so a later "the file exists"
    check cannot mistake a partial file for a finished one.
    """
    return runner.run(script_cmd(name, args), logdir=logdir, label=label,
                      inputs=inputs, outputs=outputs, check=check,
                      timeout=timeout)


# ── reading tables ──────────────────────────────────────────────────────────

def read_tsv(path: str) -> Tuple[List[str], List[Dict[str, str]]]:
    """``(header, rows)`` of a tab-separated file with a header line.

    An empty or header-only file yields ``([], [])`` rather than raising, so the
    caller can report "the script wrote no rows" with its own wording.
    """
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = list(reader.fieldnames or [])
        rows = [dict(r) for r in reader]
    return header, rows


def read_whitespace_table(path: str, header_prefix: str = "Sample"
                          ) -> List[List[str]]:
    """Rows of a fixed-width table written with padded columns.

    ``qc1_vcf_score`` writes its table with ``f"{'Sample':<25}{'Raw_Score':>15}..."``
    rather than tabs, so it has to be split on whitespace.  The header line and
    the rule of dashes under it are dropped.
    """
    out: List[List[str]] = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if set(line.strip()) <= set("- "):
                continue
            fields = line.split()
            if fields and fields[0] == header_prefix:
                continue
            out.append(fields)
    return out


# ── prepare products ────────────────────────────────────────────────────────

def prepare_manifest(outdir: str) -> Optional[Dict[str, Any]]:
    """The manifest ``pgqc prepare`` wrote, or ``None`` when there is none.

    Modules read this instead of listing the directory: the manifest records
    which products were *verified*, and a product that was rejected (renamed to
    ``*.mismatch`` / ``*.truncated``) is absent from it on purpose.
    """
    path = os.path.join(outdir, "prepare", "prepare_manifest.json")
    if not os.path.exists(path):
        return None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
    except (OSError, json.JSONDecodeError):
        return None
    return data if isinstance(data, dict) else None


def prepare_products(outdir: str) -> Dict[str, Dict[str, Any]]:
    """``{key: entry}`` of the manifest's products (empty when it is missing)."""
    manifest = prepare_manifest(outdir)
    if not manifest:
        return {}
    products = manifest.get("products")
    return products if isinstance(products, dict) else {}


def product_path(outdir: str, key: str) -> Optional[str]:
    """Path of a prepare product that exists and was not deleted.

    ``None`` covers three different situations -- the manifest is absent, the
    key is not in it, and the file was deleted after sketching -- and the caller
    has to say which one applied, so this does not guess.
    """
    entry = prepare_products(outdir).get(key)
    if not entry:
        return None
    if entry.get("missing") or entry.get("deleted"):
        return None
    path = entry.get("path")
    if not path or not os.path.exists(path):
        return None
    return path


def products_with_prefix(outdir: str, prefix: str) -> List[Tuple[str, Dict[str, Any]]]:
    """Products whose key starts with ``prefix``, sorted by key."""
    return sorted(((k, v) for k, v in prepare_products(outdir).items()
                   if k.startswith(prefix)), key=lambda kv: kv[0])


def usable_products(outdir: str, prefix: str) -> List[Tuple[str, str]]:
    """``(key, path)`` for every existing, non-deleted product under ``prefix``."""
    out: List[Tuple[str, str]] = []
    for key, entry in products_with_prefix(outdir, prefix):
        if entry.get("missing") or entry.get("deleted"):
            continue
        path = entry.get("path")
        if path and os.path.exists(path):
            out.append((key, path))
    return out


def as_float(value: Any, default: Optional[float] = None) -> Optional[float]:
    """Parse a table cell into a float, or ``default`` when it is not one."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def as_int(value: Any, default: Optional[int] = None) -> Optional[int]:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def stem_of(key: str, prefix: str, suffix: str) -> str:
    """``('sigs/HG1_h1.sig', 'sigs/', '.sig') -> 'HG1_h1'``."""
    return key[len(prefix):-len(suffix)] if suffix and key.endswith(suffix) \
        else key[len(prefix):]


def iter_existing(paths: Iterable[Optional[str]]) -> List[str]:
    return [p for p in paths if p and os.path.exists(p)]


# ── graph paths and haplotypes ──────────────────────────────────────────────

def paths_by_stem(outdir: str) -> Dict[str, Tuple[List[str], int, bool]]:
    """``{stem: (path names, expected bp, every length known)}`` from paths.tsv.

    Reference paths (hap ``0``) are excluded: they are not sample haplotypes.
    ``expected bp`` is only meaningful when the third element is True -- a path
    whose length could not be computed contributes nothing rather than a
    silent zero, so a caller cannot mistake "unknown" for "empty".
    """
    from ..naming import make_stem

    path = product_path(outdir, "paths.tsv")
    if path is None:
        return {}
    _header, rows = read_tsv(path)
    out: Dict[str, Tuple[List[str], int, bool]] = {}
    for row in rows:
        sample, hap = row.get("sample", ""), row.get("hap", "")
        name = row.get("path", "")
        if not sample or not hap or not name or hap == "0":
            continue
        stem = make_stem(sample, hap)
        names, bp, known = out.get(stem, ([], 0, True))
        names = names + [name]
        length = as_int(row.get("length"))
        if length is None or length < 0:
            known = False
        else:
            bp += length
        out[stem] = (names, bp, known)
    return out


def extract_haplotype(gbz: str, stem: str, names: Sequence[str], out_fa: str,
                      expected_bp: int, known: bool, logdir: str, vg: str
                      ) -> Optional[str]:
    """``vg paths -F`` for one sample/haplotype, verified against the path table.

    ``prepare`` deletes the FASTA after sketching (a whole-genome set is tens of
    GB), but QC1's sylph step and QC3 both need the sequence back.  The
    re-extracted file is checked the same way ``prepare`` checks its own: when
    the path table says what the length should be, a file that disagrees is
    kept as ``*.mismatch`` and ``None`` is returned, so no caller consumes it.
    """
    from .. import fasta as fasta_mod

    listing = out_fa + ".paths.txt"
    # vg 1.78 stores a GBWT thread suffix on GBZ path names (#0).  The path
    # table uses the GFA P-line spelling, so translate before asking vg to
    # extract; otherwise `vg paths -F -p` returns an empty file.
    gbz_listing = out_fa + ".gbz_paths.txt"
    try:
        runner.run([vg, "paths", "-L", "-x", gbz], logdir=logdir,
                   label=f"vg_paths_names_{stem}", inputs=[gbz],
                   outputs=[gbz_listing], stdout_path=gbz_listing)
        with open(gbz_listing, encoding="utf-8", errors="replace") as afh:
            stored = [ln.strip() for ln in afh if ln.strip()]
        aliases: Dict[str, str] = {}
        for actual in stored:
            aliases[actual] = actual
            base, sep, suffix = actual.rpartition("#")
            if sep and suffix.isdigit():
                aliases.setdefault(base, actual)
        names = [aliases.get(n, n) for n in names]
    finally:
        if os.path.exists(gbz_listing):
            os.remove(gbz_listing)
    with open(listing, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(names) + "\n")
    part = out_fa + ".part"
    try:
        runner.run([vg, "paths", "-x", gbz, "-F", "-p", listing],
                   logdir=logdir, label=f"vg_paths_F_{stem}", inputs=[gbz],
                   outputs=[part], stdout_path=part)
    except runner.ToolError:
        return None
    if not os.path.exists(part) or os.path.getsize(part) == 0:
        return None
    os.replace(part, out_fa)

    if known:
        got = fasta_mod.contig_lengths(out_fa, prefer_index=False)
        if sum(got[0].values()) != expected_bp:
            os.replace(out_fa, out_fa + ".mismatch")
            return None
    return out_fa
