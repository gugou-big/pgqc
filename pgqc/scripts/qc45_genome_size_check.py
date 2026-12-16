#!/usr/bin/env python3
"""
genome_size_check.py -- GFA path-length QC (genome size / abnormally short fragments)

Stage: QC4 (genome size and continuity) - QC5 (abnormally short fragments) -
content matching.

Background
----------
GFA (Graphical Fragment Assembly) is the standard text format for pangenome
graphs; its P lines (path) and W lines (walk) record the reference path and the
sample haplotype walks respectively.  Assembly completeness and continuity
directly affect downstream analysis: an abnormally short path suggests a broken
assembly or a local deletion, while a genome that deviates from the species
reference size suggests contamination, mis-assembly or a ploidy error.

Two checks
----------
  1. short  -- abnormally short sequences: a single path shorter than
     short_threshold (default 200 bp) is reported.  This is the "abnormally
     short fragment" dimension.
  2. genome -- genome size: sum the lengths of all paths of one sample, divide
     by the chromosome multiplicity (ploidy) to get a haploid genome estimate,
     and compare it with the [min, max] reference range for that TaxID in the
     NCBI species_genome_size database, giving TOO_SHORT / OK / TOO_LONG:

         haploid_len = sum of path length(sample) // ploidy

Assembly-type semantics
-----------------------
Different assembly types (Haploid / Diploid / Tetraploid, ...) imply different
ploidy; Alternate haplotype, Haploid-with-alt-loci and Unresolved-diploid are
not applicable to the genome-size check and are skipped automatically.

Output
------
A text report with a summary, the list of abnormally short paths, the samples
whose genome size is out of range, the samples that are fine, and any parse
warnings.
"""

import argparse
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Set, Tuple


# ── data classes ────────────────────────────────────────────────────────────
@dataclass
class PathInfo:
    name: str
    sample: str
    chrom: str
    length: int
    line_type: str  # 'P' / 'W'
    haplotype: str = ""


@dataclass
class ShortSeqResult:
    path: PathInfo
    threshold: int


@dataclass
class GenomeSizeResult:
    sample: str
    total_length: int
    normalized_length: int  # length after dividing by the ploidy
    path_count: int
    expected_length: int
    min_length: int
    max_length: int
    flag: str  # OK / TOO_SHORT / TOO_LONG


@dataclass
class GenomeRecord:
    taxid: int
    min_length: int
    max_length: int
    expected_length: int
    n_genomes: int
    method: str


@dataclass
class QCReport:
    taxid: int
    assembly_type: str
    ploidy: Optional[int]
    short_threshold: int
    genome_record: Optional[GenomeRecord]
    check_short: bool
    check_genome: bool
    path_line_type: str  # 'P' / 'W'
    skip_samples: Set[str]
    total_paths: int = 0
    skipped_paths: int = 0
    total_samples: int = 0
    short_seq_hits: list = field(default_factory=list)
    genome_size_abnormal: list = field(default_factory=list)
    genome_size_ok: list = field(default_factory=list)
    parse_errors: list = field(default_factory=list)


def resolve_assembly_config(assembly_type: str, manual_ploidy: Optional[int]) -> Tuple[bool, Optional[int]]:
    """
    Decide whether to run the genome-size check, and which ploidy to use, from
    the assembly type.

    Args:
        assembly_type: assembly type
        manual_ploidy: ploidy given by the user (optional; overrides the
            automatic decision)

    Returns:
        (whether to run the genome-size check, ploidy)
    """
    # these types are not applicable to the genome-size check
    skip_types = {
        "Alternate haplotype",
        "Haploid-with-alt-loci",
        "Unresolved-diploid"
    }

    # ploidy per assembly type
    ploidy_map = {
        "Haploid": 1,
        "Diploid": 2,
        "Autodiploid": 2,
        "Allodiploid": 2,
        "Autotriploid": 3,
        "Allotriploid": 3,
        "Other Polyploid": 3,
        "Autotetraploid": 4,
        "Allotetraploid": 4,
        "Other Autopolyploid": 5,
        "Other Allopolyploid": 5,
    }

    # is the check applicable at all?
    if assembly_type in skip_types:
        print(f"[INFO] assembly type '{assembly_type}' does not need the genome-size check")
        return False, None

    # which ploidy?
    if manual_ploidy is not None:
        ploidy = manual_ploidy
        print(f"[INFO] using the ploidy given on the command line: {ploidy}")
    elif assembly_type in ploidy_map:
        ploidy = ploidy_map[assembly_type]
        print(f"[INFO] ploidy from assembly type '{assembly_type}': {ploidy}")
    else:
        ploidy = 1
        print(f"[WARN] unknown assembly type '{assembly_type}', defaulting to ploidy 1")

    return True, ploidy


def resolve_taxid(manual_taxid: Optional[int]) -> Optional[int]:
    if manual_taxid is not None:
        print(f"[INFO] using the taxid given on the command line: {manual_taxid}")
        return manual_taxid
    return None


# ── genome-size database ────────────────────────────────────────────────────
def load_genome_db(db_path: str, taxid: int) -> Optional[GenomeRecord]:
    """
    Look up the record for a taxid in a TSV file.

    File format (tab separated, '#' starts a comment):
      species_taxid  min_ungapped_length  max_ungapped_length
      expected_ungapped_length  number_of_genomes  method_determined
    """
    path = Path(db_path)
    if not path.exists():
        print(f"[ERROR] genome-size file does not exist: {db_path}", file=sys.stderr)
        sys.exit(1)

    with open(db_path, 'r') as f:
        for lineno, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            parts = line.split('\t')
            if len(parts) < 6:
                print(f"[WARN] line {lineno} has too few columns, skipped: {line[:60]}")
                continue

            try:
                row_taxid = int(parts[0])
            except ValueError:
                print(f"[WARN] line {lineno}: taxid does not parse, skipped: {parts[0]}")
                continue

            if row_taxid != taxid:
                continue

            try:
                return GenomeRecord(
                    taxid=row_taxid,
                    min_length=int(parts[1]),
                    max_length=int(parts[2]),
                    expected_length=int(parts[3]),
                    n_genomes=int(parts[4]),
                    method=parts[5].strip()
                )
            except (ValueError, IndexError) as e:
                print(f"[ERROR] line {lineno}: failed to parse the record: {e}", file=sys.stderr)
                sys.exit(1)

    return None


def load_skip_samples(skip_paths: Optional[list], skip_file: Optional[str]) -> Set[str]:
    """
    Load the set of sample names to skip.

    Args:
        skip_paths: sample names given on the command line
        skip_file: path of a file holding one sample name per line

    Returns:
        the set of sample names
    """
    skip_set = set()

    if skip_paths:
        skip_set.update(skip_paths)

    if skip_file:
        path = Path(skip_file)
        if not path.exists():
            print(f"[ERROR] skip-list file does not exist: {skip_file}", file=sys.stderr)
            sys.exit(1)
        with open(path, 'r') as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    skip_set.add(line)

    if skip_set:
        print(f"[INFO] skipping {len(skip_set)} sample(s): {', '.join(sorted(skip_set))}")

    return skip_set


# ── GFA parsing ─────────────────────────────────────────────────────────────
def parse_segment_lengths(gfa_path: str) -> dict[str, int]:
    """Parse the S lines of a GFA into a segment_name -> length map."""
    seg_lens: dict[str, int] = {}

    with open(gfa_path, 'r') as f:
        for line in f:
            if not line.startswith('S\t'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 3:
                continue
            seg_name = parts[1]
            seq = parts[2]
            if seq == '*':
                ln_tag = next(
                    (p for p in parts[3:] if p.startswith('LN:i:')), None
                )
                if ln_tag:
                    seg_lens[seg_name] = int(ln_tag.split(':')[2])
            else:
                seg_lens[seg_name] = len(seq)

    return seg_lens


def parse_chrom_from_path_name(path_name: str) -> tuple[str, str]:
    """
    Split a path name into a sample name and a chromosome name.

    Supported forms:
      sample#hap#chrom  ->  (sample, chrom)
      sample#chrom      ->  (sample, chrom)
      sample_chrN       ->  (sample, chrN)
      chrN              ->  (chrN,   chrN)
    """
    if '#' in path_name:
        parts = path_name.split('#')
        if len(parts) >= 3:
            return parts[0], parts[2]
        return parts[0], parts[1]

    m = re.match(r'^(.+?)_(chr[\w]+)$', path_name, re.IGNORECASE)
    if m:
        return m.group(1), m.group(2)

    if re.match(r'^chr[\w]+$', path_name, re.IGNORECASE):
        return path_name, path_name

    return path_name, 'unknown'


def parse_p_line(parts: list[str],
                 seg_lens: dict[str, int],
                 errors: list) -> Optional[PathInfo]:
    """Parse a P line; path length = sum(segments) - sum(overlaps)."""
    if len(parts) < 3:
        errors.append(f"P line has too few fields: {' '.join(parts[:5])}")
        return None

    path_name = parts[1]
    seg_field = parts[2]
    overlap_field = parts[3] if len(parts) > 3 else '*'

    segments = [s[:-1] if s and s[-1] in '+-' else s
                for s in seg_field.split(',')]

    total_len = 0
    missing = []
    for seg in segments:
        seg = seg.strip()
        if not seg:
            continue
        if seg in seg_lens:
            total_len += seg_lens[seg]
        else:
            missing.append(seg)

    if missing:
        errors.append(f"path {path_name}: segment(s) not found {missing[:5]}")

    if overlap_field and overlap_field != '*':
        for ov in overlap_field.split(','):
            ov = ov.strip()
            if not ov or ov == '*':
                continue
            for m in re.finditer(r'(\d+)M', ov):
                total_len -= int(m.group(1))

    sample, chrom = parse_chrom_from_path_name(path_name)
    return PathInfo(
        name=path_name, sample=sample, chrom=chrom,
        length=max(0, total_len), line_type='P'
    )


def parse_w_line(parts: list[str], errors: list) -> Optional[PathInfo]:
    """
    Parse a W line, taking column 6 (seq_end) directly as the length.
    Statistics are grouped by "sample#haplotype".

    W line format: W  sample  haplotype  seq_id  seq_start  seq_end  walk
    """
    if len(parts) < 6:
        errors.append(f"W line has too few fields: {' '.join(parts[:7])}")
        return None

    sample = parts[1]
    hap_idx = parts[2]
    seq_id = parts[3]

    try:
        seq_end = int(parts[5])
        seq_start = int(parts[4])
    except ValueError:
        errors.append(f"W line coordinates do not parse: sample={sample}, seq_end={parts[5]}")
        return None

    # "sample#haplotype" identifies the sample
    sample_hap = f"{sample}#{hap_idx}"

    return PathInfo(
        name=f"{sample}#{hap_idx}#{seq_id}",
        sample=sample_hap,
        chrom=seq_id,
        length=seq_end-seq_start,
        line_type='W',
        haplotype=hap_idx
    )


def parse_gfa_paths(gfa_path: str, line_type: str, skip_samples: Set[str]) -> tuple[list[PathInfo], list[str], int]:
    """
    Walk a GFA and parse its P or W lines according to line_type.

    Args:
        gfa_path: path of the GFA file
        line_type: 'P' or 'W'
        skip_samples: sample names to skip

    Returns:
        (paths, errors, number of skipped paths)
    """
    errors: list[str] = []
    paths: list[PathInfo] = []

    print(f"[INFO] reading GFA file: {gfa_path}")
    print(f"[INFO] parsing path type: {line_type} lines")

    # P lines need the S lines first
    seg_lens = {}
    if line_type == 'P':
        seg_lens = parse_segment_lengths(gfa_path)
        print(f"[INFO] read {len(seg_lens):,} segment(s)")

    count = 0
    skipped = 0
    with open(gfa_path, 'r') as f:
        for line in f:
            if not line or line[0] != line_type:
                continue
            parts = line.rstrip('\n').split('\t')

            if line_type == 'P':
                info = parse_p_line(parts, seg_lens, errors)
            else:  # line_type == 'W'
                info = parse_w_line(parts, errors)

            if info:
                # skip this sample?
                if info.sample in skip_samples:
                    skipped += 1
                    continue

                paths.append(info)
                count += 1

    print(f"[INFO] parsed: {line_type} lines {count} ({skipped} skipped)")

    return paths, errors, skipped


# ── QC logic ────────────────────────────────────────────────────────────────
def run_qc(paths: list[PathInfo],
           taxid: int,
           assembly_type: str,
           ploidy: Optional[int],
           short_threshold: int,
           genome_record: Optional[GenomeRecord],
           check_short: bool,
           check_genome: bool,
           path_line_type: str,
           skip_samples: Set[str],
           skipped_count: int) -> QCReport:
    report = QCReport(
        taxid=taxid,
        assembly_type=assembly_type,
        ploidy=ploidy,
        short_threshold=short_threshold,
        genome_record=genome_record,
        check_short=check_short,
        check_genome=check_genome,
        path_line_type=path_line_type,
        skip_samples=skip_samples,
        total_paths=len(paths),
        skipped_paths=skipped_count,
    )

    # ── check 1: short sequences (per path) ────────────────
    if check_short:
        for path in paths:
            if path.length < short_threshold:
                report.short_seq_hits.append(
                    ShortSeqResult(path=path, threshold=short_threshold))

    # ── check 2: genome size (per sample; summed paths divided by ploidy) ──
    if check_genome:
        if not genome_record:
            print("[WARN] no genome reference record found, genome-size check skipped")
        elif ploidy is None:
            print("[WARN] this assembly type does not need the genome-size check")
        else:
            sample_lengths: dict[str, int] = defaultdict(int)
            sample_path_counts: dict[str, int] = defaultdict(int)

            for path in paths:
                sample_lengths[path.sample] += path.length
                sample_path_counts[path.sample] += 1

            report.total_samples = len(sample_lengths)

            for sample, total_len in sorted(sample_lengths.items()):
                # normalise: total length divided by the ploidy
                normalized_len = total_len // ploidy

                if normalized_len < genome_record.min_length:
                    flag = 'TOO_SHORT'
                elif normalized_len > genome_record.max_length:
                    flag = 'TOO_LONG'
                else:
                    flag = 'OK'

                result = GenomeSizeResult(
                    sample=sample,
                    total_length=total_len,
                    normalized_length=normalized_len,
                    path_count=sample_path_counts[sample],
                    expected_length=genome_record.expected_length,
                    min_length=genome_record.min_length,
                    max_length=genome_record.max_length,
                    flag=flag
                )
                if flag == 'OK':
                    report.genome_size_ok.append(result)
                else:
                    report.genome_size_abnormal.append(result)

    return report


# ── report ──────────────────────────────────────────────────────────────────
def format_bp(n: int) -> str:
    if n >= 1_000_000_000:
        return f"{n / 1_000_000_000:.3f} Gb"
    elif n >= 1_000_000:
        return f"{n / 1_000_000:.3f} Mb"
    elif n >= 1_000:
        return f"{n / 1_000:.1f} kb"
    return f"{n} bp"


def write_report(report: QCReport, output_path: Optional[str]):
    lines = []
    gr = report.genome_record

    enabled = []
    if report.check_short:
        enabled.append("short-sequence check")
    if report.check_genome:
        enabled.append("genome-size check")

    lines.append("=" * 70)
    lines.append("GFA path-length QC report")
    lines.append("=" * 70)
    lines.append(f"Taxid:          {report.taxid}")
    lines.append(f"Path type:      {report.path_line_type} lines")
    lines.append(f"Assembly type:  {report.assembly_type}")

    if report.ploidy is not None:
        lines.append(f"Ploidy:         {report.ploidy}")
    else:
        lines.append(f"Ploidy:         not applicable (this assembly type skips the genome-size check)")

    lines.append(f"Checks enabled: {' / '.join(enabled)}")

    if report.skip_samples:
        skip_preview = ', '.join(sorted(list(report.skip_samples)[:5]))
        if len(report.skip_samples) > 5:
            skip_preview += '...'
        lines.append(f"Skipped samples: {len(report.skip_samples)} ({skip_preview})")

    if report.check_genome:
        if gr:
            lines.append(f"Expected size:   {format_bp(gr.expected_length)}")
            lines.append(f"Allowed range:   {format_bp(gr.min_length)} ~ "
                         f"{format_bp(gr.max_length)}"
                         f"  (from {gr.n_genomes} genome(s), {gr.method})")
        else:
            lines.append("Reference data:  not found, genome-size check skipped")

    if report.check_short:
        lines.append(f"Short threshold: < {format_bp(report.short_threshold)}")

    lines.append(f"Total paths:     {report.total_paths} ({report.skipped_paths} skipped)")
    if report.check_genome and report.ploidy is not None:
        lines.append(f"Total samples:   {report.total_samples}")
    lines.append("")

    # ── summary ───────────────────────────────────────────────
    lines.append("-- summary " + "-" * 62)
    if report.check_short:
        lines.append(f"  [check 1] abnormally short paths: {len(report.short_seq_hits)}"
                     f"  (of {report.total_paths} path(s))")
    else:
        lines.append("  [check 1] short-sequence check:   skipped")

    if report.check_genome:
        if report.ploidy is None:
            lines.append("  [check 2] genome-size check:      skipped (not applicable to this assembly type)")
        else:
            total_s = max(report.total_samples, 1)
            n_abnorm = len(report.genome_size_abnormal)
            n_ok = len(report.genome_size_ok)
            lines.append(f"  [check 2] genome size abnormal:   {n_abnorm} sample(s)"
                         f"  ({n_abnorm / total_s * 100:.1f}%)")
            lines.append(f"  [check 2] genome size normal:     {n_ok} sample(s)"
                         f"  ({n_ok / total_s * 100:.1f}%)")
    else:
        lines.append("  [check 2] genome-size check:      skipped")
    lines.append("")

    # ── check 1: abnormally short sequences ─────────────────
    if report.check_short:
        lines.append("-- [check 1] abnormally short sequences " + "-" * 48)
        lines.append(f"  criterion: a single path shorter than {format_bp(report.short_threshold)}")
        lines.append("")
        if not report.short_seq_hits:
            lines.append("  none")
        else:
            lines.append(f"  {'path':<45} {'sample':<20} {'type':<5} {'length':>12}")
            lines.append(f"  {'-' * 45} {'-' * 20} {'-' * 5} {'-' * 12}")
            for r in sorted(report.short_seq_hits, key=lambda x: x.path.length):
                lines.append(
                    f"  {r.path.name:<45} {r.path.sample:<20}"
                    f" {r.path.line_type:<5} {format_bp(r.path.length):>12}"
                )
        lines.append("")

    # ── check 2: genome size ─────────────────────────────────
    if report.check_genome and gr and report.ploidy is not None:
        lines.append("-- [check 2] genome size abnormal " + "-" * 44)
        lines.append(f"  criterion: the summed path length of a sample divided by the "
                     f"ploidy ({report.ploidy}) falls outside "
                     f"{format_bp(gr.min_length)} ~ {format_bp(gr.max_length)} range")
        lines.append("")
        if not report.genome_size_abnormal:
            lines.append("  none")
        else:
            lines.append(
                f"  {'sample':<20} {'paths':>6} {'total length':>14} {'normalised':>14}"
                f" {'expected':>14} {'allowed range':<30} {'flag':<10}"
            )
            lines.append(
                f"  {'-' * 20} {'-' * 6} {'-' * 14} {'-' * 14}"
                f" {'-' * 14} {'-' * 30} {'-' * 10}"
            )
            for r in sorted(report.genome_size_abnormal,
                            key=lambda x: x.normalized_length):
                allowed = f"{format_bp(r.min_length)} ~ {format_bp(r.max_length)}"
                lines.append(
                    f"  {r.sample:<20} {r.path_count:>6}"
                    f" {format_bp(r.total_length):>14}"
                    f" {format_bp(r.normalized_length):>14}"
                    f" {format_bp(r.expected_length):>14}"
                    f" {allowed:<30} {r.flag:<10}"
                )
        lines.append("")

        lines.append("-- [check 2] genome size normal " + "-" * 44)
        if not report.genome_size_ok:
            lines.append("  none")
        else:
            lines.append(
                f"  {'sample':<20} {'paths':>6} {'total length':>14} {'normalised':>14}"
                f" {'expected':>14} {'allowed range':<30}"
            )
            lines.append(
                f"  {'-' * 20} {'-' * 6} {'-' * 14} {'-' * 14}"
                f" {'-' * 14} {'-' * 30}"
            )
            for r in sorted(report.genome_size_ok, key=lambda x: x.sample):
                allowed = f"{format_bp(r.min_length)} ~ {format_bp(r.max_length)}"
                lines.append(
                    f"  {r.sample:<20} {r.path_count:>6}"
                    f" {format_bp(r.total_length):>14}"
                    f" {format_bp(r.normalized_length):>14}"
                    f" {format_bp(r.expected_length):>14}"
                    f" {allowed:<30}"
                )
        lines.append("")

    # ── parse warnings ──────────────────────────────────────
    if report.parse_errors:
        lines.append("-- parse warnings " + "-" * 58)
        for err in report.parse_errors[:20]:
            lines.append(f"  [WARN] {err}")
        if len(report.parse_errors) > 20:
            lines.append(
                f"  ... {len(report.parse_errors)} in total (only the first 20 are shown)"
            )
        lines.append("")

    lines.append("=" * 70)

    output = '\n'.join(lines)
    print(output)

    if output_path:
        Path(output_path).write_text(output, encoding='utf-8')
        print(f"\n[INFO] QC report written to: {output_path}")


# ── command line ────────────────────────────────────────────────────────────
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="GFA path-length QC",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Assembly types:
  Types that skip the genome-size check:
    - Alternate haplotype
    - Haploid-with-alt-loci
    - Unresolved-diploid

  Types whose ploidy is inferred automatically:
    - Haploid (1)
    - Diploid, Autodiploid, Allodiploid (2)
    - Autotriploid, Allotriploid, Other Polyploid (3)
    - Autotetraploid, Allotetraploid (4)
    - Other Autopolyploid, Other Allopolyploid (5)

--checks values:
  short   only check whether a single path is too short
  genome  only check whether a sample's total genome length is in range
  with neither given, both checks run

Two ways to skip samples:
  --skip-paths SAMPLE1 SAMPLE2    name them on the command line
  --skip-paths-file skip.txt      read from a file (one sample name per line)
        """
    )
    p.add_argument('--gfa', required=True,
                   help='input GFA file')
    p.add_argument('--genome-db', required=True,
                   help='NCBI genome-size TSV file')
    p.add_argument('--line-type', required=True,
                   choices=['P', 'W'],
                   help='which path lines to parse: P or W')
    p.add_argument('--assembly-type', required=True,
                   help='assembly type (e.g. Diploid, Haploid)')
    p.add_argument('--ploidy', type=int,
                   help='chromosome multiplicity (overrides the value inferred '
                        'from the assembly type)')
    p.add_argument('--checks',
                   nargs='+',
                   choices=['short', 'genome'],
                   default=None,
                   metavar='CHECK',
                   help='checks to run (short / genome); both by default')
    p.add_argument('--short-threshold', type=int, default=200,
                   help='short-sequence threshold in bp (default: 200); '
                        'only used when the short check is enabled')
    p.add_argument('--taxid', type=int, required=True,
                   help='species taxid')
    p.add_argument('--skip-paths', nargs='+',
                   help='sample names to skip (sample#haplotype is accepted)')
    p.add_argument('--skip-paths-file',
                   help='file holding the sample names to skip (one per line)')
    p.add_argument('--output',
                   help='where to write the report (default: terminal only)')
    return p


def main():
    parser = build_parser()
    args = parser.parse_args()

    # which checks are enabled; both by default
    checks = set(args.checks) if args.checks else {'short', 'genome'}
    check_short = 'short' in checks
    check_genome_requested = 'genome' in checks

    print(f"[INFO] checks enabled: "
          f"{'short sequences' if check_short else ''}"
          f"{' / ' if check_short and check_genome_requested else ''}"
          f"{'genome size' if check_genome_requested else ''}")

    # whether the genome-size check applies, and with which ploidy
    should_check_genome, ploidy = resolve_assembly_config(args.assembly_type, args.ploidy)

    # run the genome-size check only if the user asked for it AND the type allows it
    check_genome = check_genome_requested and should_check_genome

    if check_genome_requested and not should_check_genome:
        print(f"[INFO] the genome-size check was requested, but assembly type "
              f"'{args.assembly_type}' does not need it")

    # skip list
    skip_samples = load_skip_samples(args.skip_paths, args.skip_paths_file)

    # taxid and genome record
    taxid = resolve_taxid(args.taxid)
    genome_record = None

    if check_genome:
        if taxid is None:
            print(f"[ERROR] could not determine the taxid", file=sys.stderr)
            sys.exit(1)

        genome_record = load_genome_db(args.genome_db, taxid)
        if genome_record is None:
            print(f"[WARN] taxid={taxid} not found in the database, genome-size check skipped")
            check_genome = False
        else:
            print(f"[INFO] reference range: {format_bp(genome_record.min_length)} ~ "
                  f"{format_bp(genome_record.max_length)}, "
                  f"expected: {format_bp(genome_record.expected_length)}, "
                  f"from {genome_record.n_genomes} genome(s) ({genome_record.method})")

    # parse the input
    paths, errors, skipped_count = parse_gfa_paths(args.gfa, args.line_type, skip_samples)

    if not paths:
        print("[ERROR] no path could be parsed (all of them may have been skipped)", file=sys.stderr)
        sys.exit(1)

    # QC
    report = run_qc(
        paths=paths,
        taxid=taxid,
        assembly_type=args.assembly_type,
        ploidy=ploidy,
        short_threshold=args.short_threshold,
        genome_record=genome_record,
        check_short=check_short,
        check_genome=check_genome,
        path_line_type=args.line_type,
        skip_samples=skip_samples,
        skipped_count=skipped_count,
    )
    report.parse_errors = errors

    # report
    write_report(report, args.output)


if __name__ == '__main__':
    main()
