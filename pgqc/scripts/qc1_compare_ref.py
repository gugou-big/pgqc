#!/usr/bin/env python3
"""compare_ref.py -- consistency between the reference FASTA and the graph's reference path (QC1 indicator 1).

Stage: QC1, species consistency (indicator 1: reference-path consistency).

Background
----------
In a pangenome graph the reference sample's paths (CHM13, GRCh38, ...) should be
identical to its linear reference sequence.  A length or base difference means
the graph construction introduced an error, or the reference path was handled
incorrectly in the graph.  This module compares the two at **sequence level**
via SHA-256 digests, giving an end-to-end check of graph construction
correctness.

Algorithm
---------
1. Stream the reference FASTA (plain or .gz) and compute length and SHA-256 for
   every chromosome.
2. Call ``vg paths -x graph -S SAMPLE -F`` to extract all path sequences of the
   reference sample, and compute length and SHA-256 the same way.
3. Normalise path names: ``GRCh38#0#chr1`` -> ``chr1`` (see pgqc.naming).
4. Compare path by path and print one of: ``OK`` / ``OK_WITH_TOLERANCE`` /
   ``LENGTH_MISMATCH`` / ``SEQUENCE_MISMATCH`` / ``EXTRA_GRAPH_PATH`` /
   ``MISSING_GRAPH_PATH`` / ``DUPLICATE_NORMALIZED_PATH``.

Options added in this version
-----------------------------
* ``--ignore-paths``: chromosomes to exclude entirely (comma separated).
* ``--tolerance-percent``: allowed length difference in percent; a difference
  within the tolerance is reported as ``OK_WITH_TOLERANCE``.
* ``--ignore-mismatches``: return exit code 0 even when a mismatch was found
  (useful in batch scripts that must not stop).
* ``-Q/--query``: regular expression restricting the path names compared.

Exit codes: 0 = everything matches (or --ignore-mismatches); 1 = a difference
exists; 2 = the run itself failed.

Usage:
    python3 compare_ref.py \\
        -x "graph.gbz" \\
        -r "chm13v2.0.fa.gz" \\
        -S CHM13 --vg vg --ignore-paths chrY,chrM --tolerance-percent 0.01
"""

import argparse
import gzip
import hashlib
import os
import subprocess
import sys
from dataclasses import dataclass
from typing import BinaryIO, Iterator

from pgqc import naming as N      # single source of truth for path names


@dataclass
class SeqSummary:
    name: str
    length: int
    sha256: str


def open_binary(filename: str) -> BinaryIO:
    """Open a plain or gzip-compressed FASTA in binary mode."""
    if filename.endswith(".gz"):
        return gzip.open(filename, "rb")
    return open(filename, "rb")


def normalize_graph_path_name(path_name: str) -> str:
    """Graph path -> linear contig name, via pgqc.naming.contig_of.

        GRCh38#0#chr1 -> chr1     CHM13#chr10 -> chr10     chr10 -> chr10
    """
    return N.contig_of(path_name)


def normalize_fasta_name(name: str) -> str:
    """The first whitespace-separated field of a FASTA header is the contig name.

        >chr1 GRCh38 chromosome 1   ->   chr1
    """
    return name


def fasta_records(
    handle: BinaryIO,
) -> Iterator[tuple[str, Iterator[bytes]]]:
    """Stream a FASTA, yielding ``(name, chunks)`` per record."""
    current_name = None
    chunks = []

    for raw_line in handle:
        line = raw_line.strip()

        if not line:
            continue

        if line.startswith(b">"):
            if current_name is not None:
                yield current_name, iter(chunks)

            header = line[1:].decode("utf-8", errors="replace")
            fasta_name = header.split()[0]
            current_name = normalize_fasta_name(fasta_name)

            if not current_name:
                raise ValueError("empty sequence name in FASTA")

            chunks = []

        else:
            if current_name is None:
                raise ValueError(
                    "malformed FASTA: sequence data before the first header"
                )

            seq = b"".join(line.split()).upper()

            if seq:
                chunks.append(seq)

    if current_name is not None:
        yield current_name, iter(chunks)


def summarize_sequence(
    name: str,
    chunks: Iterator[bytes],
) -> SeqSummary:
    """Stream a sequence and return its length and SHA-256.

    hashlib is a C implementation, so hashing is not the bottleneck here.
    """
    sha256 = hashlib.sha256()
    length = 0

    for chunk in chunks:
        sha256.update(chunk)
        length += len(chunk)

    return SeqSummary(
        name=name,
        length=length,
        sha256=sha256.hexdigest(),
    )


def load_reference_fasta(
    fasta_file: str,
) -> dict[str, SeqSummary]:
    """Read the reference FASTA, computing length and SHA-256 per chromosome."""
    result = {}

    with open_binary(fasta_file) as handle:
        for name, chunks in fasta_records(handle):
            if name in result:
                raise RuntimeError(
                    f"duplicate sequence name in the reference FASTA: {name}"
                )

            result[name] = summarize_sequence(name, chunks)

    return result


def list_graph_paths(vg_binary: str, graph_file: str) -> list:
    out = subprocess.run([vg_binary, "paths", "-x", graph_file, "-E"],
                         capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError("vg paths -E failed: " + out.stderr[-300:])
    return [l.split("\t")[0] for l in out.stdout.splitlines() if l.strip()]


def run_vg_paths(
    vg_binary: str,
    graph_file: str,
    sample_name: str,
    query: str | None = None,
):
    """Extract the reference path(s) named by ``sample_name``.

    ``sample_name`` may be a PanSN sample (CHM13, GRCh38) -> ``vg paths -S``, or
    the bare name of a reference path (chr10, as in graphs made by vg autoindex
    from a FASTA) -> ``vg paths -p <list>``.  Which one it is comes from the
    graph's own path table (pgqc.naming), never from a guess.
    """
    paths = list_graph_paths(vg_binary, graph_file)
    by_sample = N.ref_paths(paths, sample_name)
    matched = N.match_sample(sample_name, {N.split_path(p)[0] for p in paths if N.split_path(p)[0]})
    if matched and matched != sample_name:
        print(f"[INFO] reference sample {sample_name} -> graph spelling {matched}", file=sys.stderr)
        sample_name = matched
        by_sample = N.ref_paths(paths, sample_name)

    pfile = None
    if by_sample:
        command = [vg_binary, "paths", "-x", graph_file, "-S", sample_name, "-F"]
        if query:
            command.extend(["-Q", query])
    else:
        bare = [p for p in paths if N.same_contig(p, sample_name) and not N.split_path(p)[0]]
        if not bare:
            bare = [p for p in paths if N.contig_key(p) == N.contig_key(sample_name)]
        if not bare:
            raise RuntimeError(
                f"the graph has no reference {sample_name!r} (neither a sample nor a "
                f"path name); example paths: {paths[:5]}")
        import tempfile
        fd, pfile = tempfile.mkstemp(suffix=".paths.txt")
        with os.fdopen(fd, "w") as fh:
            fh.write("\n".join(bare) + "\n")
        command = [vg_binary, "paths", "-x", graph_file, "-p", pfile, "-F"]

    print("[INFO] running:", " ".join(command), file=sys.stderr)
    try:
        process = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=sys.stderr,
            bufsize=1024 * 1024,
        )
    except FileNotFoundError:
        raise RuntimeError(f"vg executable not found: {vg_binary}")

    if process.stdout is None:
        raise RuntimeError("cannot read the vg paths output")

    return process


def compare_paths(
    vg_binary: str,
    graph_file: str,
    reference_fasta: str,
    sample_name: str,
    query: str | None = None,
    ignore_paths: set[str] | None = None,
    tolerance_percent: float = 0.0,
    ignore_mismatches: bool = False,
) -> int:
    """Compare the graph's reference paths against the reference FASTA.

    Returns:
        0: everything matches (or mismatches are ignored via ignore_mismatches)
        1: a path is missing, or differs in length or sequence
        2: the run itself failed
    """
    if ignore_paths is None:
        ignore_paths = set()

    print("[INFO] reading the reference FASTA ...", file=sys.stderr)

    reference = load_reference_fasta(reference_fasta)

    # drop the chromosomes the user asked to ignore
    for name in list(reference.keys()):
        if name in ignore_paths:
            print(
                f"[INFO] ignoring reference chromosome: {name}",
                file=sys.stderr,
            )
            del reference[name]

    print(
        f"[INFO] reference FASTA sequences: {len(reference)}"
        f" (ignored: {len(ignore_paths)})",
        file=sys.stderr,
    )

    try:
        process = run_vg_paths(
            vg_binary=vg_binary,
            graph_file=graph_file,
            sample_name=sample_name,
            query=query,
        )
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr)
        return 2

    found_in_graph = set()
    failed = False

    try:
        for raw_graph_path_name, chunks in fasta_records(process.stdout):
            # e.g. GRCh38#0#chr1 -> chr1
            graph_path_name = normalize_graph_path_name(
                raw_graph_path_name
            )

            # skip the chromosomes the user asked to ignore
            if graph_path_name in ignore_paths:
                # the sequence stream still has to be consumed: fasta_records is lazy
                for _ in chunks:
                    pass
                continue

            if graph_path_name in found_in_graph:
                print(
                    f"DUPLICATE_NORMALIZED_PATH\t"
                    f"{graph_path_name}\t"
                    f"raw_path={raw_graph_path_name}"
                )
                failed = True
                continue

            found_in_graph.add(graph_path_name)

            graph_summary = summarize_sequence(
                graph_path_name,
                chunks,
            )

            if graph_path_name not in reference:
                print(
                    f"EXTRA_GRAPH_PATH\t"
                    f"raw_path={raw_graph_path_name}\t"
                    f"normalized_name={graph_path_name}\t"
                    f"graph_len={graph_summary.length}\t"
                    f"graph_sha256={graph_summary.sha256}"
                )
                failed = True
                continue

            reference_summary = reference[graph_path_name]

            if graph_summary.length != reference_summary.length:
                diff = abs(
                    graph_summary.length
                    - reference_summary.length
                )
                diff_percent = (
                    diff / reference_summary.length * 100
                    if reference_summary.length > 0
                    else 0.0
                )

                if diff_percent <= tolerance_percent:
                    print(
                        f"OK_WITH_TOLERANCE\t"
                        f"{graph_path_name}\t"
                        f"raw_path={raw_graph_path_name}\t"
                        f"reference_len={reference_summary.length}\t"
                        f"graph_len={graph_summary.length}\t"
                        f"diff={diff}\t"
                        f"diff_percent={diff_percent:.4f}"
                    )
                else:
                    print(
                        f"LENGTH_MISMATCH\t"
                        f"{graph_path_name}\t"
                        f"raw_path={raw_graph_path_name}\t"
                        f"reference_len={reference_summary.length}\t"
                        f"graph_len={graph_summary.length}\t"
                        f"diff={diff}\t"
                        f"diff_percent={diff_percent:.4f}\t"
                        f"reference_sha256={reference_summary.sha256}\t"
                        f"graph_sha256={graph_summary.sha256}"
                    )
                    failed = True

            elif graph_summary.sha256 != reference_summary.sha256:
                print(
                    f"SEQUENCE_MISMATCH\t"
                    f"{graph_path_name}\t"
                    f"raw_path={raw_graph_path_name}\t"
                    f"length={reference_summary.length}\t"
                    f"reference_sha256={reference_summary.sha256}\t"
                    f"graph_sha256={graph_summary.sha256}"
                )
                failed = True

            else:
                print(
                    f"OK\t"
                    f"{graph_path_name}\t"
                    f"raw_path={raw_graph_path_name}\t"
                    f"length={reference_summary.length}\t"
                    f"sha256={graph_summary.sha256}"
                )

    except Exception as e:
        process.kill()
        process.wait()
        print(f"[ERROR] failed to parse the vg output: {e}", file=sys.stderr)
        return 2

    return_code = process.wait()

    if return_code != 0:
        print(
            f"[ERROR] vg paths failed, exit code: {return_code}",
            file=sys.stderr,
        )
        return 2

    # paths present in the reference FASTA but absent from the named sample
    missing_in_graph = set(reference) - found_in_graph

    for path_name in sorted(missing_in_graph):
        ref = reference[path_name]

        print(
            f"MISSING_GRAPH_PATH\t{path_name}\t"
            f"reference_len={ref.length}\t"
            f"reference_sha256={ref.sha256}"
        )

        failed = True

    print(
        "[INFO] done: "
        f"sample={sample_name}, "
        f"graph_paths={len(found_in_graph)}, "
        f"reference_paths={len(reference)}, "
        f"missing={len(missing_in_graph)}",
        file=sys.stderr,
    )

    if failed and ignore_mismatches:
        print(
            "[WARNING] mismatches were found, but --ignore-mismatches is set; "
            "returning exit code 0",
            file=sys.stderr,
        )
        return 0

    return 1 if failed else 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Extract the reference path of a named sample with vg paths and "
            "compare it against the linear reference FASTA"
        )
    )

    parser.add_argument(
        "-x",
        "--graph",
        required=True,
        help="vg graph file, e.g. graph.gbz",
    )

    parser.add_argument(
        "-r",
        "--reference-fasta",
        required=True,
        help="downloaded reference FASTA, e.g. GRCh38.fa.gz",
    )

    parser.add_argument(
        "-S",
        "--sample",
        required=True,
        help="reference sample name, e.g. GRCh38, CHM13, HG002",
    )

    parser.add_argument(
        "--vg",
        default="vg",
        help="vg executable (default: vg)",
    )

    parser.add_argument(
        "-Q",
        "--query",
        default=None,
        help=(
            "optional: further restrict the path names, "
            "e.g. '^(?:chr1|chr2|chrX|chrY)$'"
        ),
    )

    parser.add_argument(
        "--ignore-paths",
        default="",
        help=(
            "optional: chromosomes to ignore (comma separated), e.g. 'chrY,chrM'. "
            "They take no part in the comparison."
        ),
    )

    parser.add_argument(
        "--tolerance-percent",
        type=float,
        default=0.0,
        help=(
            "optional: allowed length difference in percent (default 0), "
            "e.g. 0.01 allows 0.01%%"
        ),
    )

    parser.add_argument(
        "--ignore-mismatches",
        action="store_true",
        help=(
            "return exit code 0 even when a mismatch is found (report only). "
            "Useful in batch scripts that must not stop."
        ),
    )

    args = parser.parse_args()

    ignore_paths = set()
    if args.ignore_paths:
        for name in args.ignore_paths.split(","):
            name = name.strip()
            if name:
                ignore_paths.add(name)

    return compare_paths(
        vg_binary=args.vg,
        graph_file=args.graph,
        reference_fasta=args.reference_fasta,
        sample_name=args.sample,
        query=args.query,
        ignore_paths=ignore_paths,
        tolerance_percent=args.tolerance_percent,
        ignore_mismatches=args.ignore_mismatches,
    )


if __name__ == "__main__":
    sys.exit(main())
