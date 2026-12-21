#!/bin/bash
# U2AF1 realignment rescue for one sample
# Env vars (set by 1b_u2af1.smk from config/u2af1.yaml): REF MASKED GNOMAD M2 TRUE_LOCUS DUP_LOCUS [PON]
set -euo pipefail
export PATH=/appl/samtools-1.21/bin:$PATH

S=$1; CRAM=$2; OUT=$3; T=${4:-4}
: "${REF:?}" "${MASKED:?}" "${GNOMAD:?}" "${M2:?}" "${TRUE_LOCUS:?}" "${DUP_LOCUS:?}"
PON=${PON:-}  # optional panel of normals

for f in "$CRAM" "$MASKED.bwt" "$GNOMAD" "$M2.contamination.table" "$M2.segments.table" "$M2.artifact-priors.tar.gz" ${PON:+"$PON"}; do
    [[ -s $f ]] || { echo "Missing: $f" >&2; exit 1; }
done
for tool in bwa gatk; do command -v $tool >/dev/null || { echo "$tool not on PATH" >&2; exit 1; }; done

mkdir -p "$OUT"
P=$OUT/$S.u2af1
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# Keep the CRAM's read groups: same SM as 1a, so FilterMutectCalls matches the contamination /
# segmentation / orientation priors by sample name; per-lane RGs kept for markdup
samtools view -H "$CRAM" | grep '^@RG' > "$TMP/rg.txt" || { echo "No @RG in $CRAM" >&2; exit 1; }
echo -e "cram_sm\t$(grep -o 'SM:[^[:space:]]*' "$TMP/rg.txt" | sort -u | tr '\n' ' ')"

# 1. Reads at either locus plus their mates; primary alignments only so each read is emitted once.
#    -T RG writes each read's RG tag into the FASTQ comment
samtools view -u -P -F 0x900 -T "$REF" "$CRAM" "$TRUE_LOCUS" "$DUP_LOCUS" \
    | samtools collate -u -O -T "$TMP/collate" - \
    | samtools fastq -T RG -n -1 "$TMP/r1.fq.gz" -2 "$TMP/r2.fq.gz" -0 /dev/null -s /dev/null -

# 2. Realign to the masked reference (-C: RG tag from the FASTQ comment, -H: original @RG lines), mark duplicates
bwa mem -t "$T" -C -H "$TMP/rg.txt" "$MASKED" "$TMP/r1.fq.gz" "$TMP/r2.fq.gz" \
    | samtools fixmate -u -m - - \
    | samtools sort -u -@ "$T" -T "$TMP/sort" - \
    | samtools markdup -@ "$T" - "$P.bam"
samtools index "$P.bam"

# 3. Call over the true locus (same contigs as REF, so REF is used for calling)
gatk --java-options -Xmx4g Mutect2 -R "$REF" -I "$P.bam" -L "$TRUE_LOCUS" \
    --germline-resource "$GNOMAD" ${PON:+-pon "$PON"} -O "$P.unfiltered.vcf.gz"
gatk --java-options -Xmx4g FilterMutectCalls -R "$REF" -V "$P.unfiltered.vcf.gz" -O "$P.filtered.vcf.gz" \
    --contamination-table "$M2.contamination.table" \
    --tumor-segmentation "$M2.segments.table" \
    --ob-priors "$M2.artifact-priors.tar.gz"

# Checks: bam_sm / vcf_sample / contamination_sample should all equal cram_sm;
# MAPQ>=20 reads at the true locus before vs after realignment
echo -e "bam_sm\t$(samtools view -H "$P.bam" | grep -o 'SM:[^[:space:]]*' | sort -u | tr '\n' ' ')"
echo -e "vcf_sample\t$(zcat "$P.filtered.vcf.gz" | grep -m1 '^#CHROM' | cut -f10)"
echo -e "contamination_sample\t$(awk 'NR==2{print $1}' "$M2.contamination.table")"
echo -e "mapq20_reads_before\t$(samtools view -c -q 20 -F 0xF04 -T "$REF" "$CRAM" "$TRUE_LOCUS")"
echo -e "mapq20_reads_after\t$(samtools view -c -q 20 -F 0xF04 "$P.bam" "$TRUE_LOCUS")"
