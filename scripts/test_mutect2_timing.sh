#!/bin/bash
# One-off test (not part of the pipeline): Mutect2 runtime on one sample, target BED (-L, as in 1a) vs whole CRAM.
# Same Mutect2 arguments as 1a_mutect2.smk (no PoN). Submit both modes as separate jobs, e.g.:
#   for m in region whole; do
#     bsub -J m2time_$m -n 4 -M 6000 -q knmkln_normal -o logs/m2time_$m.%J.o -e logs/m2time_$m.%J.e \
#       bash scripts/test_mutect2_timing.sh $m 1
#   done
# Args: mode (region|whole), manifest row (1 = first sample after the header; default 1)
set -euo pipefail

MODE=$1; ROW=${2:-1}
MANIFEST=/home/jennyzli/jenny/00-pmbb/input/20261214_brad_manifest.tsv
REF=/home/jennyzli/resources/Genomes/Human/GRCh38_PMBB/GRCh38_full_analysis_set_plus_decoy_hla.fa
BED=/home/jennyzli/jenny/00-pmbb/input/pmbb_somatic_genes.gencode_v50.hg38.gene_body.capture.pad100.bed
GNOMAD=/home/jennyzli/software/mutect2/af-only-gnomad.hg38.vcf.gz
OUT=test/mutect2_timing

read -r S CRAM < <(awk -F'\t' -v n="$ROW" '!/^#/ && NF && ++i == n {print $1, $2}' "$MANIFEST")
case $MODE in region) L="-L $BED" ;; whole) L="" ;; *) echo "mode: region|whole" >&2; exit 1 ;; esac
command -v gatk >/dev/null || { echo "gatk not on PATH" >&2; exit 1; }

mkdir -p "$OUT"
P=$OUT/$S.$MODE
t0=$(date +%s)
gatk --java-options "-Xmx5g" Mutect2 -R "$REF" -I "$CRAM" $L \
    --germline-resource "$GNOMAD" --f1r2-tar-gz "$P.f1r2.tar.gz" -O "$P.unfiltered.vcf.gz"
t1=$(date +%s)

# calls inside the BED in both modes, to check whole-CRAM finds the same in-target calls
n_all=$(bcftools view -H "$P.unfiltered.vcf.gz" | wc -l)
n_bed=$(bcftools view -H -R "$BED" "$P.unfiltered.vcf.gz" | wc -l)
printf 'sample\tmode\thost\tseconds\tn_calls\tn_calls_in_bed\n%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$S" "$MODE" "$(hostname)" $((t1 - t0)) "$n_all" "$n_bed" | tee "$P.timing.tsv"
