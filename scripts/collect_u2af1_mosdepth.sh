#!/bin/bash
# Collect all mosdepth summary files and aggregate into single summary
# Usage: bash collect_u2af1_mosdepth.sh <outdir> [mapq_threshold]

set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: bash collect_u2af1_mosdepth.sh <outdir> [mapq_threshold]"
    echo ""
    echo "outdir: directory containing sample subdirectories with mosdepth.summary.txt files"
    echo "mapq_threshold: flag samples with >X% coverage drop (default: 20)"
    exit 1
fi

OUTDIR=$1
MAPQ_THRESHOLD=${2:-20}

DETAILED="${OUTDIR}/u2af1_mapq_detailed.tsv"
SUMMARY="${OUTDIR}/u2af1_mapq_summary.tsv"

# Write header to detailed file
echo -e "sample_id\tlocus\tmapq\tmean_depth\tmin_depth\tmax_depth" > "$DETAILED"

# Find all mosdepth.summary.txt files and extract stats
find "$OUTDIR" -name "*.mosdepth.summary.txt" | while read summary_file; do
    # Parse filename to get sample_id, locus, mapq
    # Format: ${OUTDIR}/${sample_id}/${sample_id}_u2af1_${locus_name}_mapq${mapq}.mosdepth.summary.txt

    filename=$(basename "$summary_file" .mosdepth.summary.txt)
    # Remove sample_id prefix: SAMPLE_ID_u2af1_LOCUS_mapqMAPQ -> u2af1_LOCUS_mapqMAPQ
    suffix="${filename#*_u2af1_}"

    # Extract locus name and mapq: LOCUS_mapqMAPQ
    locus_name="${suffix%_mapq*}"
    mapq="${suffix##*mapq}"

    # Get sample_id from directory name
    sample_id=$(basename "$(dirname "$summary_file")")

    # Extract mean, min, max from total_region row
    stats=$(awk '$1 == "total_region" {printf "%.2f\t%d\t%d", $4, $5, $6}' "$summary_file")

    echo -e "${sample_id}\t${locus_name}\t${mapq}\t${stats}" >> "$DETAILED"
done

echo "Wrote detailed results to $DETAILED"
echo ""

# Now aggregate with R
Rscript - "$DETAILED" "$SUMMARY" "$MAPQ_THRESHOLD" <<'RSCRIPT'
library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)
detailed_file <- args[1]
summary_file <- args[2]
mapq_threshold <- as.numeric(args[3])

detailed <- read_tsv(
    detailed_file,
    col_types = cols(
        sample_id = col_character(),
        locus = col_character(),
        mapq = col_integer(),
        mean_depth = col_double(),
        min_depth = col_double(),
        max_depth = col_double()
    ),
    show_col_types = FALSE
)

summary <- detailed %>%
    pivot_wider(
        names_from = mapq,
        values_from = c(mean_depth, min_depth, max_depth),
        names_sep = "_mapq"
    ) %>%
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
    select(
        sample_id, locus,
        mean_depth_mapq0, mean_depth_mapq20, depth_pct_retained,
        min_depth_mapq0, min_depth_mapq20,
        max_depth_mapq0, max_depth_mapq20,
        mapq_flag
    )

write_tsv(summary, summary_file)
cat(sprintf("Aggregated %d sample×locus combinations\n", nrow(summary)))
cat(sprintf("Flagged (>%d%% drop): %d\n", mapq_threshold, sum(summary$mapq_flag == "LOW_MAPQ_DROP")))
cat(sprintf("Output: %s\n", summary_file))
RSCRIPT
