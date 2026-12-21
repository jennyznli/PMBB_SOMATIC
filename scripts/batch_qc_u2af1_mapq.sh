#!/bin/bash
# Batch QC: assess U2AF1 mapping quality across all samples
# Outputs: summary TSV with sample, locus, mean_depth_mapq0, mean_depth_mapq20, mapq_flag

set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: bash batch_qc_u2af1_mapq.sh <manifest> <output_dir> [mapq_drop_threshold]"
    echo ""
    echo "manifest: TSV with sample_id and cram_path"
    echo "output_dir: directory for intermediate and summary files"
    echo "mapq_drop_threshold: flag samples with >X% coverage drop from MAPQ0 to MAPQ20 (default: 20)"
    exit 1
fi

MANIFEST=$1
OUTDIR=$2
MAPQ_THRESHOLD=${3:-20}

# mosdepth binary and reference
MOSDEPTH="/home/jennyzli/software/mosdepth"
REF_FASTA="/home/jennyzli/resources/Genomes/Human/hg38/fa/Homo_sapiens_assembly38.fasta"

# Check if mosdepth is available
if [[ ! -f "$MOSDEPTH" ]]; then
    echo "Error: mosdepth not found at $MOSDEPTH"
    exit 1
fi

if [[ ! -f "$REF_FASTA" ]]; then
    echo "Error: reference FASTA not found at $REF_FASTA"
    exit 1
fi

mkdir -p "$OUTDIR"

# U2AF1 loci
REAL_LOCUS="chr21:43092356-43108170"
DUP_LOCUS="chr21:6484023-6499848"

# Output files
SUMMARY="${OUTDIR}/u2af1_mapq_summary.tsv"
DETAILED="${OUTDIR}/u2af1_mapq_detailed.tsv"

# Write headers
echo -e "sample_id\tlocus\tmean_depth_mapq0\tmean_depth_mapq20\tdepth_pct_retained\tmapq_flag" > "$SUMMARY"
echo -e "sample_id\tlocus\tmapq\tmean_depth\tmin_depth\tmax_depth" > "$DETAILED"

# Function to extract depth stats from mosdepth summary (total_region row)
get_depth_stats() {
    local summary_file=$1
    if [[ -f "$summary_file" ]]; then
        # Extract mean, min, max from total_region row
        awk '$1 == "total_region" {printf "%.2f\t%d\t%d", $4, $5, $6}' "$summary_file"
    else
        echo "NA\tNA\tNA"
    fi
}

# Function to assess one sample
assess_sample() {
    local sample_id=$1
    local cram=$2

    if [[ ! -f "$cram" ]]; then
        echo "Warning: CRAM not found: $cram"
        return
    fi

    local sample_outdir="${OUTDIR}/${sample_id}"
    mkdir -p "$sample_outdir"

    echo "Processing $sample_id"

    # Assess each locus with both MAPQ filters
    for locus_name in "real" "dup"; do
        if [[ "$locus_name" == "real" ]]; then
            locus="$REAL_LOCUS"
        else
            locus="$DUP_LOCUS"
        fi

        for mapq in 0 20; do
            local out_prefix="${sample_outdir}/${sample_id}_u2af1_${locus_name}_mapq${mapq}"

            # Create temp BED file for this locus
            local locus_chr=$(echo "$locus" | cut -d':' -f1)
            local locus_start=$(echo "$locus" | cut -d':' -f2 | cut -d'-' -f1)
            local locus_end=$(echo "$locus" | cut -d':' -f2 | cut -d'-' -f2)
            echo -e "$locus_chr\t$locus_start\t$locus_end" > "${out_prefix}.bed"

            # Run mosdepth with MAPQ filter
            "$MOSDEPTH" --no-per-base --fasta "$REF_FASTA" --mapq "$mapq" --by "${out_prefix}.bed" \
                "$out_prefix" "$cram" 2>/dev/null || true

            rm -f "${out_prefix}.bed"

            # Extract stats (mean, min, max from total_region row)
            local stats=$(get_depth_stats "${out_prefix}.mosdepth.summary.txt")

            echo -e "${sample_id}\t${locus_name}\t${mapq}\t${stats}" >> "$DETAILED"
        done
    done
}

# Main loop through manifest
tail -n +2 "$MANIFEST" | grep -v '^$' | while read -r sample_id cram_path rest; do
    [[ -z "$sample_id" || "$sample_id" =~ ^# ]] && continue
    assess_sample "$sample_id" "$cram_path"
done

# Post-process: calculate flags and write summary
echo "Processing results with R..."
Rscript - "$DETAILED" "$SUMMARY" "$MAPQ_THRESHOLD" <<'RSCRIPT'
library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)
detailed_file <- args[1]
summary_file <- args[2]
mapq_threshold <- as.numeric(args[3])

if (!file.exists(detailed_file)) {
    cat(sprintf("Error: %s not found\n", detailed_file))
    quit(status = 1)
}

detailed <- read_tsv(detailed_file, col_types=cols(
    sample_id=col_character(),
    locus=col_character(),
    mapq=col_integer(),
    mean_depth=col_double(),
    median_depth=col_double(),
    stddev_depth=col_double()
), show_col_types = FALSE)

summary <- detailed %>%
    pivot_wider(
        names_from=mapq,
        values_from=mean_depth,
        names_prefix="mapq"
    ) %>%
    rename(mean_depth_mapq0 = mapq0, mean_depth_mapq20 = mapq20) %>%
    mutate(
        depth_pct_retained = if_else(
            mean_depth_mapq0 > 0,
            (mean_depth_mapq20 / mean_depth_mapq0) * 100,
            NA_real_
        ),
        mapq_flag = if_else(
            depth_pct_retained < (100 - mapq_threshold),
            "LOW_MAPQ_DROP",
            "OK"
        )
    ) %>%
    select(sample_id, locus, mean_depth_mapq0, mean_depth_mapq20, depth_pct_retained, mapq_flag)

write_tsv(summary, summary_file)
cat(sprintf("Summary written to %s\n", summary_file))
RSCRIPT

echo ""
echo "QC complete."
echo "Summary: $SUMMARY"
echo "Detailed: $DETAILED"
echo ""
echo "Flagged samples (MAPQ drop > ${MAPQ_THRESHOLD}%):"
grep "LOW_MAPQ_DROP" "$SUMMARY" || echo "  (none)"
