#!/usr/bin/env python3
"""vcf_score.py -- species-consistency indicator 1: variant divergence score.

Stage: QC1, species consistency check, the first intuitive indicator.

Background
----------
Eukaryotes lack a mature species-consistency test comparable to ANI (average
nucleotide identity) in prokaryotes.  A pangenome is a graph representation
built by aligning and merging many genomes -- regions identical across samples
collapse into a single path -- and most current builders are reference-based, so
this project defines species consistency as "each sample's deviation from the
reference genome lies in a reasonable range".

Definition
----------
For every sample, sum the absolute base-length difference between each non-
reference allele (ALT) and the reference allele (REF) over all variant sites:

    RawScore(s) = sum over variants, sum over alleles of | len(ALT_a) - len(REF) |

To remove the scale difference between species and chromosome lengths and make
the value comparable across species, divide by the total length of the
chromosomes that carry variants:

    NormalizedScore(s) = RawScore(s) / sum over chrom in variant_chroms of len(chrom)

Verdict
-------
Default threshold 0.05: NormalizedScore >= 0.05 is WARNING (suspected
contamination or foreign sequence), otherwise PASS.  With normalisation turned
off (--no-normalize) no absolute threshold can be applied and the status is N/A.

Input / output: a VCF (plain or .gz) plus an indexed reference FASTA; one row
per sample with raw and normalised score and the QC status (TSV).
"""

import sys
import gzip
import argparse
from collections import defaultdict
import pysam


WARNING_THRESHOLD = 0.05  # normalized score >= this value triggers WARNING


def open_vcf(path):
    """Open a VCF, choosing plain or gzip by file extension."""
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8')
    return open(path, 'r', encoding='utf-8')


def load_chromosome_lengths(fasta_path):
    """
    Load chromosome lengths from a FASTA file.

    Returns:
        {chrom_name: length}
    """
    print("Loading chromosome lengths from reference...", file=sys.stderr)

    try:
        fasta = pysam.FastaFile(fasta_path)
    except Exception:
        print(f"Error: Could not open FASTA file. Make sure it's indexed:", file=sys.stderr)
        print(f"  samtools faidx {fasta_path}", file=sys.stderr)
        sys.exit(1)

    chrom_lengths = {}
    for chrom in fasta.references:
        chrom_lengths[chrom] = fasta.get_reference_length(chrom)

    fasta.close()

    total_length = sum(chrom_lengths.values())
    print(f"  Loaded {len(chrom_lengths)} chromosomes, total length: {total_length:,} bp",
          file=sys.stderr)

    return chrom_lengths


def parse_gt(gt_str):
    """Parse a GT field into a list of allele indices; a missing allele is None."""
    sep = '|' if '|' in gt_str else '/'
    result = []
    for a in gt_str.split(sep):
        result.append(None if a == '.' else int(a))
    return result


def allele_diff(allele_idx, ref, alts):
    """Absolute base-length difference between this allele and the REF allele."""
    if allele_idx is None or allele_idx == 0:
        return 0
    return abs(len(alts[allele_idx - 1]) - len(ref))


def calc_scores(vcf_path, chrom_lengths, normalize=True):
    """
    Compute the variant score for every sample.

    Returns:
        samples: list of sample names
        raw_scores: {sample: raw_score}
        normalized_scores: {sample: normalized_score}
        variant_chroms: set of chromosomes with variants
        stats: additional statistics
    """
    samples        = []
    raw_scores     = defaultdict(int)
    variant_chroms = set()
    n_variants     = 0
    n_variant_sites_per_sample = defaultdict(int)

    with open_vcf(vcf_path) as f:
        for line in f:
            if line.startswith('##'):
                continue

            if line.startswith('#CHROM'):
                fields  = line.strip().split('\t')
                samples = fields[9:]
                for s in samples:
                    raw_scores[s] = 0
                continue

            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue

            chrom   = parts[0]
            ref     = parts[3]
            alt_str = parts[4]
            fmt     = parts[8]

            if alt_str == '.':
                continue

            variant_chroms.add(chrom)
            n_variants += 1

            alts       = alt_str.split(',')
            fmt_fields = fmt.split(':')
            if 'GT' not in fmt_fields:
                continue
            gt_idx = fmt_fields.index('GT')

            for i, sample in enumerate(samples):
                col_idx = 9 + i
                if col_idx >= len(parts):
                    continue

                sample_fields = parts[col_idx].split(':')
                if gt_idx >= len(sample_fields):
                    continue

                gt_str     = sample_fields[gt_idx]
                gt_alleles = parse_gt(gt_str)

                has_variant = any(a is not None and a > 0 for a in gt_alleles)
                if has_variant:
                    n_variant_sites_per_sample[sample] += 1

                for allele_idx in gt_alleles:
                    raw_scores[sample] += allele_diff(allele_idx, ref, alts)

    # ── Normalization ─────────────────────────────────────────────────────────
    normalized_scores        = {}
    total_variant_chrom_length = None

    if normalize:
        total_variant_chrom_length = 0
        missing_chroms = []

        for chrom in variant_chroms:
            if chrom in chrom_lengths:
                total_variant_chrom_length += chrom_lengths[chrom]
            else:
                missing_chroms.append(chrom)

        if missing_chroms:
            print(f"\nWarning: {len(missing_chroms)} chromosomes in VCF not found in reference:",
                  file=sys.stderr)
            for chrom in sorted(missing_chroms)[:5]:
                print(f"  - {chrom}", file=sys.stderr)
            if len(missing_chroms) > 5:
                print(f"  ... and {len(missing_chroms) - 5} more", file=sys.stderr)

        if total_variant_chrom_length == 0:
            print("\nError: No valid chromosome lengths found for normalization",
                  file=sys.stderr)
            sys.exit(1)

        for sample in samples:
            normalized_scores[sample] = raw_scores[sample] / total_variant_chrom_length
    else:
        for sample in samples:
            normalized_scores[sample] = raw_scores[sample]

    stats = {
        'n_variants'               : n_variants,
        'n_variant_chroms'         : len(variant_chroms),
        'total_variant_chrom_length': total_variant_chrom_length,
        'variant_sites_per_sample' : n_variant_sites_per_sample,
    }

    return samples, raw_scores, normalized_scores, variant_chroms, stats


def qc_status(normalized_score, normalize, threshold=WARNING_THRESHOLD):
    """
    Return the QC status string.

    - without normalisation no absolute threshold can be applied: 'N/A'
    - normalized_score >= threshold  ->  'WARNING'
    - otherwise                      ->  'PASS'
    """
    if not normalize:
        return 'N/A'
    return 'WARNING' if normalized_score >= threshold else 'PASS'


def main():
    parser = argparse.ArgumentParser(
        description='Calculate normalized variant scores from VCF',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Normalized score = Raw score / Total chromosome length

QC status:
  PASS     normalized score < 0.05
  WARNING  normalized score >= 0.05  (possible contamination)
  N/A      --no-normalize mode, threshold not applicable

Examples:
  # Basic usage with normalization
  %(prog)s variants.vcf.gz reference.fa

  # Output to file
  %(prog)s variants.vcf.gz reference.fa -o scores.tsv

  # Show raw scores only (no normalization)
  %(prog)s variants.vcf.gz reference.fa --no-normalize

  # Detailed statistics
  %(prog)s variants.vcf.gz reference.fa --stats

  # Custom warning threshold
  %(prog)s variants.vcf.gz reference.fa --warning-threshold 0.03
        """
    )

    parser.add_argument('vcf',       help='Input VCF/VCF.gz file')
    parser.add_argument('reference', help='Reference FASTA file (must be indexed)')
    parser.add_argument('-o', '--output',   help='Output TSV file (default: stdout)')
    parser.add_argument('--no-normalize',   action='store_true',
                        help='Do not normalize (output raw scores)')
    parser.add_argument('--stats',          action='store_true',
                        help='Show detailed statistics')
    parser.add_argument('--warning-threshold', type=float, default=WARNING_THRESHOLD,
                        metavar='FLOAT',
                        help=f'Normalized score threshold for WARNING status '
                             f'(default: {WARNING_THRESHOLD})')

    args     = parser.parse_args()
    normalize = not args.no_normalize
    threshold = args.warning_threshold

    # ── Load chromosome lengths ───────────────────────────────────────────────
    chrom_lengths = load_chromosome_lengths(args.reference)

    # ── Calculate scores ──────────────────────────────────────────────────────
    print(f"\nProcessing VCF file: {args.vcf}", file=sys.stderr)

    samples, raw_scores, normalized_scores, variant_chroms, stats = calc_scores(
        args.vcf,
        chrom_lengths,
        normalize=normalize,
    )

    # ── QC status per sample ──────────────────────────────────────────────────
    qc = {s: qc_status(normalized_scores[s], normalize, threshold) for s in samples}
    n_warnings = sum(1 for v in qc.values() if v == 'WARNING')

    if n_warnings:
        print(f"\nQC: {n_warnings}/{len(samples)} sample(s) exceed "
              f"WARNING threshold ({threshold})", file=sys.stderr)

    # ── Output ────────────────────────────────────────────────────────────────
    out = open(args.output, 'w') if args.output else sys.stdout

    try:
        if args.no_normalize:
            # no-normalize: raw score + QC (N/A)
            col_w = max(25, max((len(s) for s in samples), default=0) + 2)
            header = f"{'Sample':<{col_w}}{'Raw_Score':>15}{'QC_Status':>12}\n"
            out.write(header)
            out.write("-" * (col_w + 27) + "\n")

            for sample in samples:
                out.write(
                    f"{sample:<{col_w}}"
                    f"{raw_scores[sample]:>15}"
                    f"{qc[sample]:>12}\n"
                )
        else:
            col_w = max(25, max((len(s) for s in samples), default=0) + 2)
            header = (
                f"{'Sample':<{col_w}}"
                f"{'Raw_Score':>15}"
                f"{'Normalized_Score':>20}"
                f"{'Variant_Sites':>15}"
                f"{'QC_Status':>12}\n"
            )
            out.write(header)
            out.write("-" * (col_w + 62) + "\n")

            for sample in samples:
                status = qc[sample]
                # append a visible marker to WARNING rows so they are easy to scan
                flag = "  <<<" if status == 'WARNING' else ""
                out.write(
                    f"{sample:<{col_w}}"
                    f"{raw_scores[sample]:>15}"
                    f"{normalized_scores[sample]:>20.10f}"
                    f"{stats['variant_sites_per_sample'][sample]:>15}"
                    f"{status:>12}"
                    f"{flag}\n"
                )

    finally:
        if args.output:
            out.close()
            print(f"\nResults written to {args.output}", file=sys.stderr)

    # ── Statistics ────────────────────────────────────────────────────────────
    if args.stats:
        print("\n" + "=" * 70, file=sys.stderr)
        print("STATISTICS", file=sys.stderr)
        print("=" * 70, file=sys.stderr)
        print(f"Total samples:                {len(samples)}", file=sys.stderr)
        print(f"Total variant sites:          {stats['n_variants']:,}", file=sys.stderr)
        print(f"Chromosomes with variants:    {stats['n_variant_chroms']}", file=sys.stderr)

        if stats['total_variant_chrom_length']:
            print(f"Total chromosome length:      "
                  f"{stats['total_variant_chrom_length']:,} bp", file=sys.stderr)
            print(f"Variant density:              "
                  f"{stats['n_variants'] / stats['total_variant_chrom_length'] * 1e6:.2f} "
                  f"variants/Mb", file=sys.stderr)

        if normalize:
            print(f"\nQC threshold (WARNING):       >= {threshold}", file=sys.stderr)
            print(f"Samples passing QC:           "
                  f"{len(samples) - n_warnings}/{len(samples)}", file=sys.stderr)
            if n_warnings:
                print(f"Samples with WARNING:", file=sys.stderr)
                for s in samples:
                    if qc[s] == 'WARNING':
                        print(f"  - {s:<22} norm={normalized_scores[s]:.8f}",
                              file=sys.stderr)

        print("\nTop 5 samples by raw score:", file=sys.stderr)
        sorted_samples = sorted(samples, key=lambda s: raw_scores[s], reverse=True)
        for i, sample in enumerate(sorted_samples[:5], 1):
            if args.no_normalize:
                print(f"  {i}. {sample:<20} {raw_scores[sample]:>12}  [{qc[sample]}]",
                      file=sys.stderr)
            else:
                print(f"  {i}. {sample:<20} raw={raw_scores[sample]:>10} "
                      f"norm={normalized_scores[sample]:.8f}  [{qc[sample]}]",
                      file=sys.stderr)

        print("=" * 70, file=sys.stderr)


if __name__ == '__main__':
    main()
