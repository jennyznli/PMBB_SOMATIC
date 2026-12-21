#!/bin/bash
# QC: assess U2AF1 mapping quality issues
# Compares coverage at real locus vs duplicate locus, MAPQ≥20 vs MAPQ≥0

set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: bash qc_u2af1_mapq.sh <sample_id> <cram_file> <output_dir>"
    exit 1
fi

SAMPLE=$1
CRAM=$2
OUTDIR=$3

mkdir -p "$OUTDIR"

# U2AF1 loci
REAL_LOCUS="chr21:43092356-43108170"      # Real U2AF1
DUP_LOCUS="chr21:6484023-6499848"         # Duplicated locus (p-arm)

echo "Assessing $SAMPLE U2AF1 mapping quality"
echo "Real locus: $REAL_LOCUS"
echo "Duplicate locus: $DUP_LOCUS"
echo ""

# Function to run mosdepth and extract stats
assess_locus() {
    local name=$1
    local locus=$2
    local mapq=$3
    local out_prefix="${OUTDIR}/${SAMPLE}_${name}_mapq${mapq}"

    echo "Running mosdepth: $name, MAPQ≥$mapq"

    # samtools view + mosdepth with MAPQ filter
    samtools view -h -q "$mapq" "$CRAM" "$locus" | \
        mosdepth -n -t 1 --include-bases - "${out_prefix}" 2>/dev/null

    # Extract summary stats
    if [[ -f "${out_prefix}.mosdepth.summary.txt" ]]; then
        cat "${out_prefix}.mosdepth.summary.txt"
    fi
}

# Assess real locus: MAPQ≥0 and MAPQ≥20
echo "=== REAL LOCUS (chr21:43092356-43108170) ==="
assess_locus "u2af1_real" "$REAL_LOCUS" 0
echo ""
assess_locus "u2af1_real" "$REAL_LOCUS" 20
echo ""

# Assess duplicate locus: MAPQ≥0 and MAPQ≥20
echo "=== DUPLICATE LOCUS (chr21:6484023-6499848) ==="
assess_locus "u2af1_dup" "$DUP_LOCUS" 0
echo ""
assess_locus "u2af1_dup" "$DUP_LOCUS" 20
echo ""

# Summary comparison
echo "=== SUMMARY ==="
echo "If real locus drops significantly from MAPQ≥0 to MAPQ≥20:"
echo "  → Many reads are low-quality (MAPQ=0)"
echo "  → Likely misplaced due to duplicate region"
echo ""
echo "If duplicate locus has reads at MAPQ≥0:"
echo "  → Reads are being misaligned to the wrong location"
echo ""
echo "Outputs in: $OUTDIR"
