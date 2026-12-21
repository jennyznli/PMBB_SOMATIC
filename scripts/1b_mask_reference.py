#!/usr/bin/env python3
"""
Mask regions in a FASTA file by replacing with N bases.
Equivalent to bedtools maskfasta but portable.
"""

import sys
from pathlib import Path

def mask_fasta(fasta_in, bed_file, fasta_out):
    """Mask regions specified in BED file with N bases."""

    # Parse BED file
    regions_to_mask = []
    with open(bed_file) as f:
        for line_no, line in enumerate(f, 1):
            if line.startswith('#') or not line.strip():
                continue
            parts = line.strip().split()
            if len(parts) < 3:
                print(f"Warning: line {line_no} has <3 columns: {line.strip()}")
                continue
            try:
                chrom = parts[0]
                start = int(parts[1])  # 0-based
                end = int(parts[2])    # half-open
                regions_to_mask.append((chrom, start, end))
            except ValueError as e:
                print(f"Error parsing line {line_no}: {line.strip()}")
                raise

    print(f"Masking {len(regions_to_mask)} regions from {bed_file}")

    # Read FASTA, mask regions, write output
    with open(fasta_in) as fin, open(fasta_out, 'w') as fout:
        current_chrom = None
        current_seq = []
        seq_start = 0  # Position in genome

        for line in fin:
            line = line.rstrip()

            if line.startswith('>'):
                # Write previous sequence (with masking applied)
                if current_seq:
                    masked_seq = apply_masking(
                        ''.join(current_seq),
                        current_chrom,
                        seq_start,
                        regions_to_mask
                    )
                    # Write in 80-char lines
                    for i in range(0, len(masked_seq), 80):
                        fout.write(masked_seq[i:i+80] + '\n')

                # New sequence
                current_chrom = line[1:].split()[0]  # Header without '>'
                current_seq = []
                seq_start = 0
                fout.write(line + '\n')
            else:
                current_seq.append(line)

        # Write final sequence
        if current_seq:
            masked_seq = apply_masking(
                ''.join(current_seq),
                current_chrom,
                seq_start,
                regions_to_mask
            )
            for i in range(0, len(masked_seq), 80):
                fout.write(masked_seq[i:i+80] + '\n')

    print(f"Wrote masked FASTA to {fasta_out}")

def apply_masking(seq, chrom, seq_start, regions):
    """Apply masking to sequence."""
    seq = list(seq)

    for region_chrom, region_start, region_end in regions:
        if region_chrom != chrom:
            continue

        # Find overlap between region and this sequence
        overlap_start = max(0, region_start - seq_start)
        overlap_end = min(len(seq), region_end - seq_start)

        # Mask overlapping bases
        for i in range(overlap_start, overlap_end):
            seq[i] = 'N'

    return ''.join(seq)

if __name__ == '__main__':
    if len(sys.argv) != 4:
        print("Usage: python3 scripts/1b_mask_reference.py <input.fa> <regions.bed> <output.fa>")
        sys.exit(1)

    fasta_in = sys.argv[1]
    bed_file = sys.argv[2]
    fasta_out = sys.argv[3]

    if not Path(fasta_in).exists():
        print(f"Error: {fasta_in} not found")
        sys.exit(1)

    if not Path(bed_file).exists():
        print(f"Error: {bed_file} not found")
        sys.exit(1)

    mask_fasta(fasta_in, bed_file, fasta_out)
