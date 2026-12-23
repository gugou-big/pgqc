"""Per-haplotype FCS-GX inputs and results for QC2.

The same contig name can occur on several graph paths. Surrogate identifiers
are local to a run, unique across its FASTAs, and always mapped back before
any intervals are combined. Only one haplotype is materialized at a time.
"""
from __future__ import annotations

import csv
import errno
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
from tempfile import NamedTemporaryFile, TemporaryDirectory
from typing import Iterator

from .. import __version__, runner
from ..naming import make_stem
from . import _script as S

COLUMNS = ("sample_id", "contig", "start", "end")
MAP = ("gx_id", "sample_id", "contig")
ACTION = "all.fcs_gx_report.txt"
INTERVALS = "linear_intervals.tsv"
SEQUENCES = "gx_sequences.tsv"
RECEIPT = "completed.json"


def haplotypes(md) -> Iterator[tuple[str, str, str]]:
    seen = set()
    for sample in md.samples:
        haps = sample.haplotypes or range(1, (sample.ploidy or 1) + 1)
        for hap in haps:
            stem = make_stem(sample.name, str(hap))
            if stem in seen or any(c in stem for c in "/\\\t\r\n"):
                raise ValueError(f"invalid or duplicate haplotype ID {stem!r}")
            seen.add(stem)
            yield stem, sample.name, str(hap)


def _source(root, stem, scratch, paths, vg, logdir):
    fasta = S.product_path(str(root), f"haplotypes/{stem}.fa")
    if fasta:
        return Path(fasta)
    names, bp, known = paths.get(stem, ([], 0, False))
    gbz = S.product_path(str(root), "graph.gbz")
    if not gbz or not names or not runner.which(vg):
        raise ValueError(f"{stem}: missing FASTA. Run pgqc prepare --keep-fa or install vg")
    fasta = S.extract_haplotype(gbz, stem, names, str(scratch / "source.fa"),
                                bp, known, logdir, vg)
    if not fasta:
        raise ValueError(f"{stem}: unable to verify extracted FASTA against the path table")
    return Path(fasta)


def prepare(source: Path, stem: str, index: int, dest: Path):
    """Write a GX-safe FASTA and return a reversible mapping and content hash."""
    by_id = {}
    by_contig = {}
    digest = hashlib.sha256()
    op = gzip.open if source.suffix == ".gz" else open
    current = ""
    with op(source, "rb") as src, dest.open("wb") as dst:
        for line in src:
            if line.startswith(b">"):
                fields = line[1:].split(None, 1)
                current = fields[0].decode("utf-8") if fields else ""
                if not current or current in by_contig:
                    raise ValueError(f"empty or repeated FASTA identifier in {source}")
                gx_id = f"PGQC{index:06d}_{len(by_id)+1:08d}"
                by_contig[current] = 0
                by_id[gx_id] = (stem, current)
                line = f">{gx_id}\n".encode("ascii")
            else:
                line = b"".join(line.split())
                if not line:
                    continue
                if not current:
                    raise ValueError(f"sequence before the first header in {source}")
                by_contig[current] += len(line)
                line += b"\n"
            digest.update(line)
            dst.write(line)
    if not by_id or not all(by_contig.values()):
        raise ValueError(f"missing or empty sequence in {source}")
    return by_id, by_contig, digest.hexdigest()


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _publish(source: Path, dest: Path) -> None:
    """Publish atomically even when the workspace forbids cross-directory renames."""
    try:
        source.replace(dest)
        return
    except OSError as exc:
        if exc.errno != errno.EXDEV:
            raise
    # The original lives in the per-job TemporaryDirectory. Keep the previous
    # completed product intact until a full copy is ready beside it.
    with NamedTemporaryFile(dir=dest.parent, prefix=".pending-", delete=False) as tmp:
        copy = Path(tmp.name)
    try:
        shutil.copyfile(source, copy)
        copy.replace(dest)
    finally:
        copy.unlink(missing_ok=True)


def _fingerprint(path):
    path = Path(path)
    if not path.is_file():
        return [str(path), None]
    st = path.stat()
    return [str(path.resolve()), st.st_size, st.st_mtime_ns]


def _hash(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024**2), b""):
            h.update(block)
    return h.hexdigest()


def _reusable(previous, expected):
    try:
        meta = json.loads((previous / RECEIPT).read_text(encoding="utf-8"))
        return (isinstance(meta, dict) and meta.get("input") == expected
                and meta.get("report_sha256") == _hash(previous / ACTION))
    except (OSError, ValueError):
        return False


def _check_report(path, ids, lengths):
    # No actions is legitimate only for a complete report with the GX header.
    with path.open(encoding="utf-8") as f:
        prefix = f.readline()
        if not prefix.startswith('##'):
            raise ValueError("missing FCS-GX report metadata")
        heading = json.loads(prefix[2:])
        if not (isinstance(heading, list) and heading and isinstance(heading[0], list)
                and heading[0] and heading[0][0] == "FCS genome report"):
            raise ValueError("unexpected FCS-GX report format")
        if f.readline().rstrip().split("\t")[:5] != [
                "#seq_id", "start_pos", "end_pos", "seq_len", "action"]:
            raise ValueError("invalid FCS-GX action report header")
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or parts[0] not in ids or not parts[4].strip():
                raise ValueError("unknown sequence or incomplete GX action row")
            start, end, reported = map(int, parts[1:4])
            if not 1 <= start <= end <= reported == lengths[ids[parts[0]][1]]:
                raise ValueError("action outside its haplotype contig or incorrect length")


def screen_one(*, stem, index, root, base, paths, tools, logdir, taxid,
               division, gx_db, threads, resume, keep):
    """Publish only verified output, reusing a completed action report if valid."""
    gx = tools["run_gx"]
    binary = Path(shutil.which(gx) or gx).absolute()
    db = Path(gx_db)
    previous = base / "gx_linear" / stem
    previous.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(prefix="work-", dir=previous) as work:
        scratch = Path(work)
        source = _source(root, stem, scratch, paths, tools["vg"], logdir)
        fasta = scratch / f"{stem}.fa"
        ids, lengths, digest = prepare(source, stem, index, fasta)
        mapping = scratch / SEQUENCES
        write_table(mapping, MAP, ((key, *value) for key, value in ids.items()))
        expected = dict(pgqc=__version__, fasta=digest, mapping=_hash(mapping),
                        taxid=str(taxid), division=division,
                        inputs=[_fingerprint(p) for p in (
                            binary, binary.parent / "gx", binary.parent / "action_report",
                            binary.parent / "classify_taxonomy", db, db.with_suffix(".gxs"))])
        reused = resume and _reusable(previous, expected)
        if reused:
            report = previous / ACTION
        else:
            report = scratch / ACTION
            runner.run([gx, "--fasta", str(fasta), "--tax-id", str(taxid),
                        "--gx-db", gx_db, "--div", division, "--out-dir", str(scratch),
                        "--out-basename", "all", "--action-report", "true"],
                       logdir=logdir, label=f"run_gx_{stem}", inputs=[str(fasta)],
                       env=dict(os.environ, GX_NUM_CORES=str(threads),
                                GX_BIN_DIR=str(binary.parent),
                                PATH=str(binary.parent)+os.pathsep+os.environ.get("PATH", "")),
                       outputs=[str(report)])
        _check_report(report, ids, lengths)
        local = scratch / INTERVALS
        S.run_script("extract_from_action_report",
                     ["--report", str(report), "--sequence-map", str(mapping),
                      "--output", str(local)],
                     logdir, f"extract_action_report_{stem}",
                     inputs=[str(report), str(mapping)], outputs=[str(local)], check=True)
        header, rows = S.read_tsv(str(local))
        if tuple(header) != COLUMNS or any(
                r.get("sample_id") != stem or r.get("contig") not in lengths
                or not 1 <= int(r["start"]) <= int(r["end"]) <= lengths[r["contig"]]
                for r in rows):
            raise ValueError("invalid or incomplete linear_intervals.tsv")
        receipt = dict(input=expected, report_sha256=_hash(report))
        (scratch / RECEIPT).write_text(json.dumps(receipt, indent=2), encoding="utf-8")
        if keep:
            _publish(fasta, previous / fasta.name)
        for name in [ACTION, "all.taxonomy.rpt", SEQUENCES, INTERVALS, RECEIPT]:
            file = scratch / name
            if file.is_file():
                _publish(file, previous / name)
        return ids, rows, reused
