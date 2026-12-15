#!/bin/bash
set -euo pipefail
# ========================
# Per sample coverage metrics over gene regions
# ========================

# inputs
MANIFEST="/home/jennyzli/jenny/00-pmbb/input/20261214_brad_manifest.tsv"
REGIONS="/home/jennyzli/jenny/00-pmbb/input/pmbb_somatic_genes.gencode_v50.hg38.cds.capture.pad0.bed"
REF_FASTA="/home/jennyzli/resources/Genomes/Human/hg38/fa/Homo_sapiens_assembly38.fasta"
OUTDIR="/home/jennyzli/jenny/00-pmbb/qc/coverage"
THRESHOLDS="1,20,30,50,75,100"
MAPQ=20        # matches Mutect2 
FLAG=3844      # exclude unmapped, not in primary alignment, QC-fail, PCR/duplicate, supplementary reads
THREADS=4
MOSDEPTH="/home/jennyzli/software/mosdepth"

# ---------------------

MODE="${1:?usage: $0 <row> | aggregate}"
mkdir -p "$OUTDIR/per_sample"

if [[ "$MODE" == "aggregate" ]]; then
  out="$OUTDIR/all_samples.summary.tsv"
  first=$(ls "$OUTDIR"/per_sample/*/*."summary".tsv | head -1)
  head -1 "$first" > "$out"
  for f in "$OUTDIR"/per_sample/*/*."summary".tsv; do tail -n +2 "$f"; done >> "$out"
  echo "$out: $(($(wc -l < "$out") - 1)) samples"
  exit 0
fi

# single sample mode
ROW="${1:?row number}"
IFS=$'\t' read -r SAMPLE ALN FREEZE < <(grep -v '^#' "$MANIFEST" | sed -n "${ROW}p")
[[ -n "${SAMPLE:-}" && -n "${ALN:-}" ]] || { echo "no manifest row $ROW"; exit 1; }

SDIR="$OUTDIR/per_sample/$SAMPLE"
mkdir -p "$SDIR"
PREFIX="$SDIR/$SAMPLE"
echo "[$(date)] $SAMPLE"

# ---- mosdepth ----
IFS=',' read -r -a TH <<< "$THRESHOLDS"
th_cols=$(printf "pct_ge_%sx\t" "${TH[@]:1}"); th_cols=${th_cols%$'\t'}

"$MOSDEPTH" --threads "$THREADS" --fasta "$REF_FASTA" --no-per-base \
  --mapq "$MAPQ" --flag "$FLAG" --by "$REGIONS" --thresholds "$THRESHOLDS" \
  "$PREFIX" "$ALN"

# extract summary metrics from mosdepth output
{
  printf "sample\tfile\tmethod\ttarget_bp\tbp_0x\tmean_depth\tmedian_depth\t%s\n" "$th_cols"

  # mean from mosdepth.summary.txt (total_region row, column 4)
  md=$(awk '$1 == "total_region" {print $4}' "$PREFIX.mosdepth.summary.txt")
  # median from region.dist.txt (cumulative fraction >= 0.5)
  med=$(awk '$1 == "total" && $3 >= 0.5 {print $2; exit}' "$PREFIX.mosdepth.region.dist.txt")

  # coverage % from region.dist.txt (cumulative fractions at thresholds: 10,20,30,50,75,100)
  pct=$(awk '$1=="total" {d[$2]=$4*100} END {printf "%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f", (10 in d?d[10]:"NA"), (20 in d?d[20]:"NA"), (30 in d?d[30]:"NA"), (50 in d?d[50]:"NA"), (75 in d?d[75]:"NA"), (100 in d?d[100]:"NA")}' "$PREFIX.mosdepth.region.dist.txt")

  printf "%s\t%s\tmosdepth\t%s\t%s\t%s\n" "$SAMPLE" "$ALN" "$md" "$med" "$pct"
} > "$PREFIX.summary.tsv"

# cleanup intermediate files
# rm -f "$PREFIX.regions.bed.gz" "$PREFIX.thresholds.bed.gz"

cat "$PREFIX.summary.tsv"
echo "[$(date)] done"
