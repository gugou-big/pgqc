#!/usr/bin/env python3
"""
vcf_to_fcs_gx_probes.py (Ultra-optimized version)

Build non-reference allele or haplotype FASTA probes from a VCF for FCS-GX.

Ultra-fast version with:
1. Batch buffering (10k records at once)
2. No gzip for temp files (raw text)
3. Binary I/O for concatenation
4. Minimal string operations
5. Large I/O buffers (8MB)

Requirements:
  Python >= 3.8
  pysam

Example:
  python3 vcf_to_fcs_gx_probes.py \
      reference.fa \
      pangenome.phased.vcf.gz \
      --mode haplotype \
      --require-phased \
      --exclude-sample GRCh38 \
      --flank 3000 \
      --block-gap 10000 \
      --max-block-span 100000 \
      --skip-snps \
      --threads 16 \
      --output-fasta pangenome_haplotype_probes.fa.gz \
      --metadata pangenome_haplotype_probes.tsv.gz
"""

import argparse
import gzip
import hashlib
import multiprocessing as mp
import os
import re
import sys
import tempfile
import time
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import pysam

SYMBOLIC_ALT_RE = re.compile(r"^<[^>]+>$")


@dataclass
class Variant:
    """A compact VCF record representation for one active variant block."""
    chrom: str
    pos0: int
    ref: str
    alts: Tuple[str, ...]
    genotypes: Tuple[Optional[Tuple[Optional[int], ...]], ...]
    phased: Tuple[bool, ...]
    vcf_id: str


@dataclass
class ChromosomeRegion:
    """Information about a chromosome's variant records in the VCF."""
    chrom: str
    n_records: int
    first_pos: int
    last_pos: int


def normalize_sequence(sequence: str) -> str:
    """Normalize probe sequence for FASTA output and sequence hashing."""
    return sequence.upper().replace("\n", "").replace("\r", "").replace(" ", "")


def is_supported_alt(alt: Optional[str]) -> bool:
    """
    Return whether ALT can be directly reconstructed from VCF REF/ALT.

    Symbolic alleles such as <DEL>, <INS>, <CNV>, breakends, and non-IUPAC
    alleles are skipped because the actual alternate sequence is unavailable.
    """
    if not alt:
        return False

    alt = alt.upper()

    if SYMBOLIC_ALT_RE.match(alt):
        return False

    if "[" in alt or "]" in alt:
        return False

    return all(base in "ACGTN" for base in alt)


def is_snp(ref: str, alts: Tuple[str, ...]) -> bool:
    """
    Check if a variant is a single nucleotide polymorphism (SNP).

    A variant is considered a SNP if:
    - REF is a single base
    - All ALT alleles are single bases
    """
    if len(ref) != 1:
        return False

    return all(len(alt) == 1 for alt in alts)


def variant_label(variant: Variant) -> str:
    """Create a compact stable variant representation for metadata."""
    return (
        f"{variant.chrom}:{variant.pos0 + 1}:"
        f"{variant.ref}>{','.join(variant.alts)}"
    )


class FastProbeWriter:
    """
    Ultra-fast probe writer with:
    - Large memory buffers (flush every 10k probes)
    - No gzip for temp files
    - Minimal string formatting
    - No line wrapping in FASTA (FCS-GX can handle long lines)
    """

    def __init__(self, fasta_path: str, metadata_path: str, start_id: int = 1):
        # Force non-gzip for temp files, use large buffers
        self.fasta = open(fasta_path, "w", buffering=8192 * 1024)  # 8MB buffer
        self.metadata = open(metadata_path, "w", buffering=8192 * 1024)

        self.next_id = start_id
        self.written_count = 0  # unique probes actually written by this writer (excludes start_id offset)

        # Write metadata header
        self.metadata.write(
            "probe_id\tprobe_type\tsequence_digest\tchrom\tprobe_start\t"
            "probe_end\tvariant_start\tvariant_end\tsample\thaplotype\t"
            "allele_ids\tvariant_count\tvariant_list\tsequence_length\t"
            "variant_region_start\tvariant_region_end\talt_spans\n"
        )

        # Buffers
        self.fasta_buffer: List[str] = []
        self.metadata_buffer: List[str] = []
        self.buffer_size = 0
        self.FLUSH_THRESHOLD = 10000  # Flush every 10k probes

    def close(self) -> None:
        self._flush()
        if self.fasta is not sys.stdout:
            self.fasta.close()
        if self.metadata is not sys.stdout:
            self.metadata.close()

    @property
    def unique_probe_count(self) -> int:
        return self.written_count

    def _flush(self) -> None:
        """Write buffered data to disk."""
        if self.fasta_buffer:
            self.fasta.write("".join(self.fasta_buffer))
            self.fasta_buffer = []

        if self.metadata_buffer:
            self.metadata.write("".join(self.metadata_buffer))
            self.metadata_buffer = []

        self.buffer_size = 0

    def add_probe(
            self,
            sequence: str,
            *,
            probe_type: str,
            chrom: str,
            probe_start0: int,
            probe_end0: int,
            variant_start0: int,
            variant_end0: int,
            sample: str,
            haplotype: str,
            allele_ids: str,
            variant_list: str,
            variant_region_start0: int,
            variant_region_end0: int,
            alt_spans: Sequence[Tuple[int, int, int, int]] = (),
    ) -> Tuple[str, bool]:
        """
        Write one FASTA record and one metadata row for each probe origin.

        Batches writes for performance.
        """
        sequence = normalize_sequence(sequence)

        if not sequence:
            raise ValueError("Refusing to write an empty probe sequence")

        # Fast digest
        digest = hashlib.blake2b(
            sequence.encode("ascii"),
            digest_size=16,
        ).hexdigest()

        # An identical sequence can represent distinct genomic coordinates,
        # or different haplotypes. Downstream evidence is indexed by probe ID.
        # The digest is content provenance, not the key for carrier metadata.
        probe_id = f"PGGX{self.next_id:012d}"
        self.next_id += 1
        self.written_count += 1
        self.fasta_buffer.append(
            f">{probe_id}|type={probe_type}|chrom={chrom}\n{sequence}\n"
        )

        # Count variants BEFORE truncating: labels carry the full ALT sequence,
        # so long insertions fill the limit after one or two entries and a
        # post-truncation count is meaningless.
        variant_count = (
            variant_list.count(";") + 1
            if variant_list != "."
            else 0
        )

        # Truncate extremely long variant_list
        if len(variant_list) > 10000:
            variant_list = variant_list[:10000] + "...[truncated]"

        # alt_spans: start-end-refpos0-reflen of each carried ALT allele inside
        # the probe sequence (0-based half-open), ';'-separated, '.' if none.
        alt_spans_str = (
            ";".join(f"{a}-{b}-{c}-{d}" for a, b, c, d in alt_spans)
            if alt_spans else "."
        )

        # Buffer metadata
        self.metadata_buffer.append(
            f"{probe_id}\t{probe_type}\t{digest}\t{chrom}\t{probe_start0 + 1}\t"
            f"{probe_end0}\t{variant_start0 + 1}\t{variant_end0}\t{sample}\t{haplotype}\t"
            f"{allele_ids}\t{variant_count}\t{variant_list}\t{len(sequence)}\t"
            f"{variant_region_start0}\t{variant_region_end0}\t{alt_spans_str}\n"
        )

        self.buffer_size += 1

        # Periodic flush
        if self.buffer_size >= self.FLUSH_THRESHOLD:
            self._flush()

        return probe_id, True


def get_record_genotypes(
        record: pysam.VariantRecord,
        samples: Sequence[str],
) -> Tuple[
    Tuple[Optional[Tuple[Optional[int], ...]], ...],
    Tuple[bool, ...],
]:
    """
    Extract GT and phase status only for samples retained for processing.
    """
    genotypes = []
    phased = []

    for sample_name in samples:
        sample_data = record.samples[sample_name]
        gt = sample_data.get("GT")

        if gt is None:
            genotypes.append(None)
        else:
            genotypes.append(tuple(gt))

        phased.append(bool(sample_data.phased))

    return tuple(genotypes), tuple(phased)


def make_variant(
        record: pysam.VariantRecord,
        samples: Sequence[str],
        pass_only: bool,
        skip_snps: bool,
) -> Optional[Variant]:
    """
    Convert one pysam VariantRecord into a compact Variant object.

    Unsupported symbolic alleles are skipped as a whole.
    If skip_snps is True, SNPs are skipped.
    """
    if pass_only and set(record.filter.keys()) not in (set(), {"PASS"}):
        return None

    if not record.alts:
        return None

    ref = str(record.ref).upper()
    alts = tuple(str(alt).upper() for alt in record.alts)

    if not ref or not all(base in "ACGTN" for base in ref):
        return None

    if not all(is_supported_alt(alt) for alt in alts):
        return None

    if skip_snps and is_snp(ref, alts):
        return None

    genotypes, phased = get_record_genotypes(record, samples)

    return Variant(
        chrom=record.chrom,
        pos0=record.pos - 1,
        ref=ref,
        alts=alts,
        genotypes=genotypes,
        phased=phased,
        vcf_id=record.id if record.id else ".",
    )


def check_reference(
        fasta: pysam.FastaFile,
        chrom: str,
        pos0: int,
        ref: str,
) -> None:
    """Fail clearly if a VCF REF allele disagrees with the supplied FASTA."""
    observed_ref = fasta.fetch(chrom, pos0, pos0 + len(ref)).upper()

    if observed_ref != ref:
        raise ValueError(
            f"Reference mismatch at {chrom}:{pos0 + 1}: "
            f"VCF_REF={ref}, FASTA_REF={observed_ref}"
        )


def build_single_allele_probe(
        fasta: pysam.FastaFile,
        variant: Variant,
        allele: str,
        flank: int,
) -> Tuple[str, int, int, int, int]:
    """
    Construct one REF or ALT probe around a single variant.

    Returns:
      sequence
      probe_start0
      probe_end0
      variant_region_start0
      variant_region_end0
    """
    check_reference(fasta, variant.chrom, variant.pos0, variant.ref)

    probe_start0 = max(0, variant.pos0 - flank)
    probe_end0 = variant.pos0 + len(variant.ref) + flank

    reference_context = fasta.fetch(
        variant.chrom,
        probe_start0,
        probe_end0,
    ).upper()

    ref_start_in_probe = variant.pos0 - probe_start0
    ref_end_in_probe = ref_start_in_probe + len(variant.ref)

    left = reference_context[:ref_start_in_probe]
    right = reference_context[ref_end_in_probe:]

    sequence = left + allele + right

    variant_region_start0 = len(left)
    variant_region_end0 = variant_region_start0 + len(allele)

    return (
        sequence,
        probe_start0,
        probe_end0,
        variant_region_start0,
        variant_region_end0,
    )


def build_haplotype_probe(
        fasta: pysam.FastaFile,
        block: Sequence[Variant],
        selected_alleles: Sequence[int],
        flank: int,
) -> Tuple[str, int, int, int, int, List[Tuple[int, int, int, int]]]:
    """
    Reconstruct one local haplotype sequence over a VCF variant block.

    Returns:
      sequence
      probe_start0
      probe_end0
      variant_region_start0
      variant_region_end0
    """
    if not block:
        raise ValueError("Cannot build a haplotype probe from an empty block")

    if len(block) != len(selected_alleles):
        raise ValueError("Block and selected_alleles length differ")

    chrom = block[0].chrom
    block_start0 = block[0].pos0
    block_end0 = max(
        variant.pos0 + len(variant.ref)
        for variant in block
    )

    probe_start0 = max(0, block_start0 - flank)
    probe_end0 = block_end0 + flank

    reference = fasta.fetch(chrom, probe_start0, probe_end0).upper()

    parts: List[str] = []
    cursor0 = probe_start0
    variant_region_start0 = -1
    variant_region_end0 = -1
    # (start, end) of every carried non-reference allele inside the probe
    # sequence (0-based, half-open), plus its reference start and REF length.
    alt_spans: List[Tuple[int, int, int, int]] = []

    for variant, allele_index in zip(block, selected_alleles):
        if variant.chrom != chrom:
            raise ValueError("Variant block contains multiple chromosomes")

        if variant.pos0 < cursor0:
            raise ValueError(
                "Overlapping or unsorted variants are not supported: "
                f"{chrom}:{variant.pos0 + 1}"
            )

        if allele_index < 0 or allele_index > len(variant.alts):
            raise ValueError(
                f"Invalid allele index {allele_index} at "
                f"{chrom}:{variant.pos0 + 1}"
            )

        cursor_in_probe = cursor0 - probe_start0
        variant_in_probe = variant.pos0 - probe_start0

        parts.append(reference[cursor_in_probe:variant_in_probe])

        observed_ref = reference[
            variant_in_probe:variant_in_probe + len(variant.ref)
        ]

        if observed_ref != variant.ref:
            raise ValueError(
                f"Reference mismatch at {chrom}:{variant.pos0 + 1}: "
                f"VCF_REF={variant.ref}, FASTA_REF={observed_ref}"
            )

        if variant_region_start0 < 0:
            variant_region_start0 = sum(len(part) for part in parts)

        allele = (
            variant.ref
            if allele_index == 0
            else variant.alts[allele_index - 1]
        )

        if allele_index != 0:
            span_start = sum(len(part) for part in parts)
            alt_spans.append(
                (span_start, span_start + len(allele),
                 variant.pos0, len(variant.ref))
            )

        parts.append(allele)
        cursor0 = variant.pos0 + len(variant.ref)

    variant_region_end0 = sum(len(part) for part in parts)
    parts.append(reference[cursor0 - probe_start0:])

    sequence = "".join(parts)

    return (
        sequence,
        probe_start0,
        probe_end0,
        variant_region_start0,
        variant_region_end0,
        alt_spans,
    )


def emit_allele_probes(
        fasta: pysam.FastaFile,
        writer: FastProbeWriter,
        variant: Variant,
        samples: Sequence[str],
        flank: int,
        include_ref: bool,
) -> int:
    """
    Emit ALT probes for one variant and optionally one REF control probe.
    """
    source_count = 0

    allele_indices = list(range(1, len(variant.alts) + 1))

    if include_ref:
        allele_indices.insert(0, 0)

    for allele_index in allele_indices:
        allele = (
            variant.ref
            if allele_index == 0
            else variant.alts[allele_index - 1]
        )

        carriers = []

        for sample_index, genotype in enumerate(variant.genotypes):
            if genotype is None:
                continue

            if allele_index in genotype:
                carriers.append(samples[sample_index])

        (
            sequence,
            probe_start0,
            probe_end0,
            variant_region_start0,
            variant_region_end0,
        ) = build_single_allele_probe(
            fasta=fasta,
            variant=variant,
            allele=allele,
            flank=flank,
        )

        writer.add_probe(
            sequence,
            probe_type="ref_allele" if allele_index == 0 else "alt_allele",
            chrom=variant.chrom,
            probe_start0=probe_start0,
            probe_end0=probe_end0,
            variant_start0=variant.pos0,
            variant_end0=variant.pos0 + len(variant.ref),
            sample=",".join(carriers) if carriers else ".",
            haplotype=".",
            allele_ids=str(allele_index),
            variant_list=variant_label(variant),
            variant_region_start0=variant_region_start0,
            variant_region_end0=variant_region_end0,
        )

        source_count += 1

    return source_count


def emit_haplotype_probes(
        fasta: pysam.FastaFile,
        writer: FastProbeWriter,
        block: Sequence[Variant],
        samples: Sequence[str],
        flank: int,
        require_phased: bool,
        include_reference_haplotypes: bool,
) -> int:
    """
    Emit one reconstructed haplotype probe per sample per haplotype.
    """
    if not block:
        return 0

    if require_phased:
        for variant in block:
            for sample_index, genotype in enumerate(variant.genotypes):
                if genotype is not None and not variant.phased[sample_index]:
                    raise ValueError(
                        "Unphased genotype found with --require-phased at "
                        f"{variant.chrom}:{variant.pos0 + 1}, "
                        f"sample={samples[sample_index]}"
                    )

    source_count = 0

    variant_list = ";".join(variant_label(variant) for variant in block)

    block_variant_start0 = block[0].pos0
    block_variant_end0 = max(
        variant.pos0 + len(variant.ref)
        for variant in block
    )

    for sample_index, sample_name in enumerate(samples):
        ploidy = max((len(v.genotypes[sample_index] or ()) for v in block), default=0)
        for hap_index in range(ploidy):
            selected_alleles: List[int] = []
            valid = True

            for variant in block:
                genotype = variant.genotypes[sample_index]

                if genotype is None or len(genotype) <= hap_index:
                    valid = False
                    break

                allele_index = genotype[hap_index]

                if allele_index is None:
                    valid = False
                    break

                if allele_index < 0 or allele_index > len(variant.alts):
                    valid = False
                    break

                selected_alleles.append(allele_index)

            if not valid:
                continue

            is_reference_haplotype = all(
                allele_index == 0
                for allele_index in selected_alleles
            )

            if is_reference_haplotype and not include_reference_haplotypes:
                continue

            (
                sequence,
                probe_start0,
                probe_end0,
                variant_region_start0,
                variant_region_end0,
                alt_spans,
            ) = build_haplotype_probe(
                fasta=fasta,
                block=block,
                selected_alleles=selected_alleles,
                flank=flank,
            )

            writer.add_probe(
                sequence,
                probe_type=(
                    "reference_haplotype"
                    if is_reference_haplotype
                    else "haplotype"
                ),
                chrom=block[0].chrom,
                probe_start0=probe_start0,
                probe_end0=probe_end0,
                variant_start0=block_variant_start0,
                variant_end0=block_variant_end0,
                sample=sample_name,
                haplotype=f"h{hap_index}",
                allele_ids=",".join(
                    str(allele_index)
                    for allele_index in selected_alleles
                ),
                variant_list=variant_list,
                variant_region_start0=variant_region_start0,
                variant_region_end0=variant_region_end0,
                alt_spans=alt_spans,
            )

            source_count += 1

    return source_count


def process_block(
        fasta: pysam.FastaFile,
        writer: FastProbeWriter,
        block: Sequence[Variant],
        samples: Sequence[str],
        args: argparse.Namespace,
) -> Tuple[int, int]:
    """Process one variant block and return allele/haplotype metadata counts."""
    allele_source_count = 0
    haplotype_source_count = 0

    if args.mode in ("allele", "both"):
        for variant in block:
            allele_source_count += emit_allele_probes(
                fasta=fasta,
                writer=writer,
                variant=variant,
                samples=samples,
                flank=args.flank,
                include_ref=args.include_ref,
            )

    if args.mode in ("haplotype", "both"):
        haplotype_source_count += emit_haplotype_probes(
            fasta=fasta,
            writer=writer,
            block=block,
            samples=samples,
            flank=args.flank,
            require_phased=args.require_phased,
            include_reference_haplotypes=args.include_reference_haplotypes,
        )

    return allele_source_count, haplotype_source_count


def scan_chromosomes(vcf_path: str) -> List[ChromosomeRegion]:
    """
    Scan VCF to identify chromosome regions for parallel processing.
    """
    print("Scanning VCF for chromosome regions...", file=sys.stderr)
    start_time = time.time()

    vcf = pysam.VariantFile(vcf_path)

    regions: Dict[str, ChromosomeRegion] = {}
    current_chrom: Optional[str] = None

    n_records = 0

    try:
        for record in vcf:
            n_records += 1

            if record.chrom != current_chrom:
                current_chrom = record.chrom

                if current_chrom not in regions:
                    regions[current_chrom] = ChromosomeRegion(
                        chrom=current_chrom,
                        n_records=0,
                        first_pos=record.pos,
                        last_pos=record.pos,
                    )

            region = regions[current_chrom]
            region.n_records += 1
            region.last_pos = record.pos

            if n_records % 100000 == 0:
                print(f"  Scanned {n_records:,} records, "
                      f"{len(regions)} chromosomes...",
                      file=sys.stderr, flush=True)

    finally:
        vcf.close()

    elapsed = time.time() - start_time
    region_list = list(regions.values())

    print(f"Scan complete in {elapsed:.1f}s:", file=sys.stderr)
    print(f"  Total records: {n_records:,}", file=sys.stderr)
    print(f"  Chromosomes: {len(region_list)}", file=sys.stderr)

    for region in region_list:
        print(f"    {region.chrom}: {region.n_records:,} records "
              f"({region.first_pos:,}-{region.last_pos:,})",
              file=sys.stderr)

    return region_list


def process_chromosome(
        reference_path: str,
        vcf_path: str,
        chrom: str,
        samples: List[str],
        args: argparse.Namespace,
        temp_dir: str,
        worker_id: int,
        id_offset: int = 1,
) -> Tuple[str, str, Dict]:
    """
    Process one chromosome and write to temporary files.

    Returns:
      (temp_fasta_path, temp_metadata_path, statistics_dict)
    """
    print(f"[Worker {worker_id}] Processing {chrom}...",
          file=sys.stderr, flush=True)
    start_time = time.time()

    fasta = pysam.FastaFile(reference_path)
    vcf = pysam.VariantFile(vcf_path)

    # Use plain text temp files (no gzip for speed)
    temp_fasta = os.path.join(temp_dir, f"probes_{worker_id}.fa")
    temp_metadata = os.path.join(temp_dir, f"metadata_{worker_id}.tsv")

    writer = FastProbeWriter(
        fasta_path=temp_fasta,
        metadata_path=temp_metadata,
        start_id=id_offset,
    )

    current_block: List[Variant] = []
    current_block_end0 = -1

    n_input_records = 0
    n_supported_records = 0
    n_skipped_records = 0
    n_skipped_snps = 0
    n_blocks = 0
    n_allele_sources = 0
    n_haplotype_sources = 0

    def flush_block() -> None:
        nonlocal current_block
        nonlocal n_blocks
        nonlocal n_allele_sources
        nonlocal n_haplotype_sources

        if not current_block:
            return

        allele_sources, haplotype_sources = process_block(
            fasta=fasta,
            writer=writer,
            block=current_block,
            samples=samples,
            args=args,
        )

        n_blocks += 1
        n_allele_sources += allele_sources
        n_haplotype_sources += haplotype_sources

        current_block = []

    try:
        for record in vcf.fetch(chrom):
            n_input_records += 1

            if args.skip_snps and record.alts:
                ref = str(record.ref).upper()
                alts = tuple(str(alt).upper() for alt in record.alts)
                if is_snp(ref, alts):
                    n_skipped_snps += 1
                    n_skipped_records += 1
                    continue

            variant = make_variant(
                record=record,
                samples=samples,
                pass_only=args.pass_only,
                skip_snps=args.skip_snps,
            )

            if variant is None:
                n_skipped_records += 1
                continue

            n_supported_records += 1
            variant_end0 = variant.pos0 + len(variant.ref)

            if not current_block:
                current_block = [variant]
                current_block_end0 = variant_end0
                continue

            gap_from_current_block = variant.pos0 - current_block_end0
            span_if_merged = variant_end0 - current_block[0].pos0

            should_merge = (
                    gap_from_current_block <= args.block_gap
                    and span_if_merged <= args.max_block_span
            )

            if should_merge:
                current_block.append(variant)
                current_block_end0 = max(current_block_end0, variant_end0)
            else:
                flush_block()

                current_block = [variant]
                current_block_end0 = variant_end0

        flush_block()

    finally:
        writer.close()
        fasta.close()
        vcf.close()

    elapsed = time.time() - start_time

    stats = {
        "chrom": chrom,
        "worker_id": worker_id,
        "n_input_records": n_input_records,
        "n_supported_records": n_supported_records,
        "n_skipped_records": n_skipped_records,
        "n_skipped_snps": n_skipped_snps,
        "n_blocks": n_blocks,
        "n_allele_sources": n_allele_sources,
        "n_haplotype_sources": n_haplotype_sources,
        "n_unique_probes": writer.unique_probe_count,
        "elapsed": elapsed,
    }

    print(f"[Worker {worker_id}] {chrom} complete in {elapsed:.1f}s: "
          f"{n_blocks:,} blocks, {writer.unique_probe_count:,} unique probes",
          file=sys.stderr, flush=True)

    return temp_fasta, temp_metadata, stats


def fast_concatenate_files(
        temp_files: List[Tuple[str, str]],
        output_fasta: str,
        output_metadata: str,
        chromosome_order: List[str],
) -> Tuple[int, int]:
    """
    Ultra-fast file concatenation using binary I/O.

    Returns: (n_probes_approx, n_metadata_rows)
    """
    print("\nFast concatenation with streaming compression...", file=sys.stderr)
    concat_start = time.time()

    # Sequential processing and starmap both preserve the submitted order.
    # Deriving a contig name from a file name loses scaffolds with underscores.
    if len(temp_files) != len(chromosome_order) or len(set(chromosome_order)) != len(chromosome_order):
        raise ValueError("Mismatched chromosome list and worker outputs")
    temp_by_chrom = dict(zip(chromosome_order, temp_files))

    n_fasta_bytes = 0
    n_metadata_rows = 0

    # FASTA concatenation with optional gzip
    if output_fasta.endswith(".gz"):
        fasta_out = gzip.open(output_fasta, "wb", compresslevel=6)
    else:
        fasta_out = open(output_fasta, "wb")

    try:
        for chrom in chromosome_order:
            fasta_path, _ = temp_by_chrom[chrom]
            print(f"  FASTA {chrom}...", file=sys.stderr, flush=True)

            with open(fasta_path, "rb") as f_in:
                while True:
                    chunk = f_in.read(1024 * 1024 * 8)  # 8MB chunks
                    if not chunk:
                        break
                    fasta_out.write(chunk)
                    n_fasta_bytes += len(chunk)
    finally:
        fasta_out.close()

    # Metadata concatenation with optional gzip
    HEADER = (
        b"probe_id\tprobe_type\tsequence_digest\tchrom\tprobe_start\t"
        b"probe_end\tvariant_start\tvariant_end\tsample\thaplotype\t"
        b"allele_ids\tvariant_count\tvariant_list\tsequence_length\t"
        b"variant_region_start\tvariant_region_end\talt_spans\n"
    )

    if output_metadata.endswith(".gz"):
        meta_out = gzip.open(output_metadata, "wb", compresslevel=6)
    else:
        meta_out = open(output_metadata, "wb")

    try:
        meta_out.write(HEADER)

        for chrom in chromosome_order:
            _, metadata_path = temp_by_chrom[chrom]
            print(f"  Metadata {chrom}...", file=sys.stderr, flush=True)

            with open(metadata_path, "rb") as f_in:
                # Skip header line
                f_in.readline()

                while True:
                    chunk = f_in.read(1024 * 1024 * 8)
                    if not chunk:
                        break
                    meta_out.write(chunk)
                    n_metadata_rows += chunk.count(b"\n")
    finally:
        meta_out.close()

    elapsed = time.time() - concat_start
    print(f"Concatenation complete in {elapsed:.1f}s", file=sys.stderr)
    print(f"  FASTA: {n_fasta_bytes / (1024 ** 2):.1f} MB", file=sys.stderr)
    print(f"  Metadata: {n_metadata_rows:,} rows", file=sys.stderr)

    return n_fasta_bytes // 200, n_metadata_rows


def resolve_samples(
        all_samples: Sequence[str],
        requested_samples: Optional[Sequence[str]],
        excluded_sample_args: Sequence[str],
) -> List[str]:
    """
    Select processing samples after validating --samples and --exclude-sample.
    """
    all_sample_set = set(all_samples)

    if requested_samples is None:
        selected_samples = list(all_samples)
    else:
        requested_set = set(requested_samples)
        missing_requested = sorted(requested_set - all_sample_set)

        if missing_requested:
            raise ValueError(
                "Requested samples not found in VCF: "
                + ",".join(missing_requested)
            )

        selected_samples = [
            sample
            for sample in all_samples
            if sample in requested_set
        ]

    excluded_samples = set()

    for raw_item in excluded_sample_args:
        for sample in raw_item.split(","):
            sample = sample.strip()

            if sample:
                excluded_samples.add(sample)

    missing_excluded = sorted(excluded_samples - all_sample_set)

    if missing_excluded:
        raise ValueError(
            "Excluded samples not found in VCF: "
            + ",".join(missing_excluded)
        )

    result = [
        sample
        for sample in selected_samples
        if sample not in excluded_samples
    ]

    if not result:
        raise ValueError(
            "No samples remain after applying --samples and --exclude-sample"
        )

    return result


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Build non-reference allele and phased-haplotype FASTA probes "
            "from a VCF for FCS-GX (ultra-optimized version)."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "reference",
        help="Reference FASTA file. Must have a .fai index.",
    )

    parser.add_argument(
        "vcf",
        help="VCF or BCF input. bgzip + tabix indexed VCF is required.",
    )

    parser.add_argument(
        "-o",
        "--output-fasta",
        default="pangenome_fcs_gx_probes.fa.gz",
        help="Output FASTA probe file. Use .gz for gzip compression.",
    )

    parser.add_argument(
        "-m",
        "--metadata",
        default="pangenome_fcs_gx_probes.tsv.gz",
        help="Output metadata TSV file. Use .gz for gzip compression.",
    )

    parser.add_argument(
        "--mode",
        choices=("allele", "haplotype", "both"),
        default="allele",
        help="Type of probes to generate.",
    )

    parser.add_argument(
        "--flank",
        type=int,
        default=2000,
        help="Reference bases retained on each side of each probe.",
    )

    parser.add_argument(
        "--block-gap",
        type=int,
        default=1000,
        help=(
            "Merge nearby variants into the same block when the distance from "
            "the current block end is at most this value."
        ),
    )

    parser.add_argument(
        "--max-block-span",
        type=int,
        default=10000,
        help=(
            "Maximum reference-coordinate span of one variant block. "
            "A new block begins if merging would exceed this span."
        ),
    )

    parser.add_argument(
        "--include-ref",
        action="store_true",
        help=(
            "In allele or both mode, emit REF allele probes as controls. "
            "Default: only ALT allele probes."
        ),
    )

    parser.add_argument(
        "--include-reference-haplotypes",
        action="store_true",
        help=(
            "Emit haplotype probes whose alleles are all REF in the current "
            "block. Default: skip them to avoid reference-path probes."
        ),
    )

    parser.add_argument(
        "--require-phased",
        action="store_true",
        help=(
            "Fail when a non-missing genotype is unphased in haplotype mode. "
            "Recommended for true haplotype reconstruction."
        ),
    )

    parser.add_argument(
        "--skip-snps",
        action="store_true",
        help=(
            "Skip single nucleotide polymorphisms (SNPs) to speed up processing. "
            "Only variants with length changes (insertions, deletions, MNPs) "
            "will be processed."
        ),
    )

    parser.add_argument(
        "--samples",
        nargs="*",
        default=None,
        metavar="SAMPLE",
        help=(
            "Only process these samples. Default: all VCF samples except "
            "those given by --exclude-sample."
        ),
    )

    parser.add_argument(
        "--exclude-sample",
        action="append",
        default=[],
        metavar="SAMPLE",
        help=(
            "Exclude a sample from all probe generation. May be used multiple "
            "times. Comma-separated names are also accepted. Example: "
            "--exclude-sample GRCh38 --exclude-sample CHM13."
        ),
    )

    parser.add_argument(
        "--pass-only",
        action="store_true",
        help="Only process VCF records whose FILTER is PASS or empty.",
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help=(
            "Number of parallel worker processes. Set to number of chromosomes "
            "or CPU cores for best performance."
        ),
    )

    parser.add_argument(
        "--progress-every",
        type=int,
        default=100000,
        help="Report progress every N input VCF records (unused in parallel mode).",
    )

    return parser.parse_args()


def main() -> int:
    args = parse_args()

    if args.flank < 0:
        raise ValueError("--flank must be >= 0")
    if args.block_gap < 0:
        raise ValueError("--block-gap must be >= 0")
    if args.max_block_span <= 0:
        raise ValueError("--max-block-span must be > 0")
    if args.threads < 1:
        raise ValueError("--threads must be >= 1")

    vcf = pysam.VariantFile(args.vcf)
    all_samples = list(vcf.header.samples)
    vcf.close()

    if not all_samples:
        raise ValueError("VCF contains no sample columns")

    samples = resolve_samples(
        all_samples=all_samples,
        requested_samples=args.samples,
        excluded_sample_args=args.exclude_sample,
    )

    excluded_samples = [s for s in all_samples if s not in samples]

    print("=" * 80, file=sys.stderr)
    print("VCF to FCS-GX Probes (Ultra-Fast Mode)", file=sys.stderr)
    print("=" * 80, file=sys.stderr)
    print(f"VCF samples: {len(all_samples)}", file=sys.stderr)
    print(f"Samples used for probes: {len(samples)}", file=sys.stderr)

    if excluded_samples:
        print(
            "Samples excluded: " + ",".join(excluded_samples[:10]) +
            (f" ... (+{len(excluded_samples) - 10} more)"
             if len(excluded_samples) > 10 else ""),
            file=sys.stderr,
        )

    print(f"Mode: {args.mode}", file=sys.stderr)
    print(f"Flank: {args.flank}", file=sys.stderr)
    print(f"Block gap: {args.block_gap}", file=sys.stderr)
    print(f"Maximum block span: {args.max_block_span}", file=sys.stderr)
    print(f"Skip SNPs: {args.skip_snps}", file=sys.stderr)
    print(f"Worker threads: {args.threads}", file=sys.stderr)
    print("=" * 80, file=sys.stderr)

    overall_start = time.time()

    chromosome_regions = scan_chromosomes(args.vcf)

    if not chromosome_regions:
        raise ValueError("No variants found in VCF")

    n_workers = min(args.threads, len(chromosome_regions))
    print(f"\nUsing {n_workers} worker processes for {len(chromosome_regions)} chromosomes",
          file=sys.stderr)

    # Pre-allocate ID ranges per chromosome to avoid global renumbering at merge.
    # Each worker writes its own ID space; merge is a simple concatenation.
    # This is only a reservation. Verify each range before concatenation.
    id_offsets = []
    current_offset = 1
    for region in chromosome_regions:
        id_offsets.append(current_offset)
        estimated = region.n_records * len(samples) * 3 + 10000
        current_offset += estimated

    temp_dir = tempfile.mkdtemp(prefix="vcf_to_probes_fast_")
    print(f"Temporary directory: {temp_dir}", file=sys.stderr)

    try:
        if n_workers == 1:
            print("\nProcessing chromosomes sequentially...", file=sys.stderr)
            temp_files = []
            all_stats = []

            for idx, region in enumerate(chromosome_regions):
                fasta_path, metadata_path, stats = process_chromosome(
                    reference_path=args.reference,
                    vcf_path=args.vcf,
                    chrom=region.chrom,
                    samples=samples,
                    args=args,
                    temp_dir=temp_dir,
                    worker_id=idx,
                    id_offset=id_offsets[idx],
                )
                temp_files.append((fasta_path, metadata_path))
                all_stats.append(stats)
        else:
            print(f"\nProcessing chromosomes in parallel with {n_workers} workers...",
                  file=sys.stderr)

            tasks = [
                (
                    args.reference,
                    args.vcf,
                    region.chrom,
                    samples,
                    args,
                    temp_dir,
                    idx,
                    id_offsets[idx],
                )
                for idx, region in enumerate(chromosome_regions)
            ]
            try:
                pool = mp.Pool(processes=n_workers)
            except PermissionError:
                print("Worker pool unavailable. Processing chromosomes sequentially.", file=sys.stderr)
                results = [process_chromosome(*task) for task in tasks]
            else:
                with pool:
                    results = pool.starmap(process_chromosome, tasks)

            temp_files = [(fa, md) for fa, md, _ in results]
            all_stats = [st for _, _, st in results]

        for i, st in enumerate(all_stats):
            if st["chrom"] != chromosome_regions[i].chrom:
                raise ValueError("Unexpected chromosome in worker output")
            if i + 1 < len(id_offsets) and id_offsets[i] + st["n_unique_probes"] > id_offsets[i + 1]:
                raise ValueError(f"Probe ID range exhausted on {st['chrom']}")
        # Aggregate statistics
        total_input_records = sum(s["n_input_records"] for s in all_stats)
        total_supported_records = sum(s["n_supported_records"] for s in all_stats)
        total_skipped_records = sum(s["n_skipped_records"] for s in all_stats)
        total_skipped_snps = sum(s["n_skipped_snps"] for s in all_stats)
        total_blocks = sum(s["n_blocks"] for s in all_stats)
        total_allele_sources = sum(s["n_allele_sources"] for s in all_stats)
        total_haplotype_sources = sum(s["n_haplotype_sources"] for s in all_stats)
        total_local_probes = sum(s["n_unique_probes"] for s in all_stats)

        print("\n" + "=" * 80, file=sys.stderr)
        print("Parallel Processing Complete", file=sys.stderr)
        print("=" * 80, file=sys.stderr)

        for stats in all_stats:
            print(
                f"{stats['chrom']:>10}: "
                f"{stats['n_blocks']:>6,} blocks, "
                f"{stats['n_unique_probes']:>8,} probes, "
                f"{stats['elapsed']:>5.1f}s",
                file=sys.stderr,
            )

        print("-" * 80, file=sys.stderr)
        print(f"Total input records:      {total_input_records:,}", file=sys.stderr)
        print(f"Total supported records:  {total_supported_records:,}", file=sys.stderr)
        print(f"Total skipped records:    {total_skipped_records:,}", file=sys.stderr)
        if args.skip_snps:
            print(f"  - Skipped SNPs:         {total_skipped_snps:,}", file=sys.stderr)
        print(f"Total variant blocks:     {total_blocks:,}", file=sys.stderr)
        print(f"Total allele sources:     {total_allele_sources:,}", file=sys.stderr)
        print(f"Total haplotype sources:  {total_haplotype_sources:,}", file=sys.stderr)
        print(f"Local unique probes:      {total_local_probes:,}", file=sys.stderr)

        # Fast merge: simple concatenation, no global renumbering or digest recompute.
        # Because each chromosome got a non-overlapping ID range above, probe IDs
        # are already globally unique — no remapping is needed.
        print("\nConcatenating outputs (no ID remapping)...", file=sys.stderr)

        chromosome_order = [region.chrom for region in chromosome_regions]

        _, n_metadata = fast_concatenate_files(
            temp_files=temp_files,
            output_fasta=args.output_fasta,
            output_metadata=args.metadata,
            chromosome_order=chromosome_order,
        )

        if n_metadata != total_local_probes or n_metadata != total_allele_sources + total_haplotype_sources:
            raise ValueError("FASTA and carrier metadata counts disagree")
        overall_elapsed = time.time() - overall_start

        print("\n" + "=" * 80, file=sys.stderr)
        print("All Processing Complete", file=sys.stderr)
        print("=" * 80, file=sys.stderr)
        print(f"Total time:               {overall_elapsed:.1f}s", file=sys.stderr)
        print(f"Local unique probes:      {total_local_probes:,}", file=sys.stderr)
        print(f"Metadata rows written:    {n_metadata:,}", file=sys.stderr)
        print(f"FASTA output:             {args.output_fasta}", file=sys.stderr)
        print(f"Metadata output:          {args.metadata}", file=sys.stderr)
        print("=" * 80, file=sys.stderr)

    finally:
        print(f"\nCleaning up temporary directory: {temp_dir}", file=sys.stderr)
        import shutil
        try:
            shutil.rmtree(temp_dir)
        except Exception as e:
            print(f"Warning: Could not remove temp directory: {e}", file=sys.stderr)

    return 0


if __name__ == "__main__":
    sys.exit(main())
