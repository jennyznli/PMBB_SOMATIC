#!/bin/bash
set -euo pipefail
# ========================
# PMBB somatic QC coverage - pilot version
# Includes both sample-level and per-gene metrics
# ========================

# inputs
MANIFEST="/home/jennyzli/jenny/00-pmbb/input/20261214_brad_manifest.tsv"
REGIONS="/home/jennyzli/jenny/00-pmbb/input/pmbb_somatic_genes.gencode_v50.hg38.cds.capture.pad0.bed"
REF_FASTA="/home/jennyzli/resources/Genomes/Human/hg38/fa/Homo_sapiens_assembly38.fasta"
OUTDIR="/home/jennyzli/jenny/00-pmbb/qc/coverage_pilot"
THRESHOLDS="1,20,30,50,75,100"
MAPQ=20        # matches Mutect2 
FLAG=3844      # exclude unmapped, not in primary alignment, QC-fail, PCR/duplicate, supplementary reads
THREADS=4
MOSDEPTH="/home/jennyzli/software/mosdepth"

# ---------------------

MODE="${1:?usage: $0 <row> | aggregate}"
mkdir -p "$OUTDIR/per_sample"

if [[ "$MODE" == "aggregate" ]]; then
  for kind in summary per_gene; do
    out="$OUTDIR/all_samples.${kind}.tsv"
    first=$(ls "$OUTDIR"/per_sample/*/*."${kind}".tsv | head -1)
    head -1 "$first" > "$out"
    for f in "$OUTDIR"/per_sample/*/*."${kind}".tsv; do tail -n +2 "$f"; done >> "$out"
    echo "$out: $(($(wc -l < "$out") - 1)) rows"
  done

  # per gene cohort summary (mean depth by gene across samples + by freeze)
  out="$OUTDIR/per_gene.cohort.tsv"
  awk -F'\t' -v OFS='\t' '
    FNR == 1 { f++ }
    f == 1 { if ($0 !~ /^#/) fr[$1] = ($3 == "" ? "NA" : $3); next }
    FNR == 1 { nf = NF; next }
    {
      g = $2; genes[g]; bp[g] = $3
      fz = (($1 in fr) ? fr[$1] : "NA"); freezes[fz]
      key[1] = "ALL" SUBSEP g; key[2] = fz SUBSEP g
      for (k = 1; k <= 2; k++) { i = ++n[key[k]]; msum[key[k]] += $4 }
    }
    END {
      nfz = 0; for (z in freezes) fl[++nfz] = z
      for (i = 2; i <= nfz; i++) { x = fl[i]; for (j = i - 1; j >= 1 && fl[j] > x; j--) fl[j+1] = fl[j]; fl[j+1] = x }
      hdr = "gene" OFS "n_samples" OFS "target_bp" OFS "mean_depth_mean"
      for (i = 1; i <= nfz; i++) { z = fl[i]; gsub(/[^A-Za-z0-9]+/, "_", z); hdr = hdr OFS z "_mean_depth_mean" }
      print hdr
      cmd = "sort -t \"\t\" -k1,1"
      for (g in genes) {
        a = "ALL" SUBSEP g
        line = g OFS n[a] OFS bp[g] OFS sprintf("%.2f", msum[a]/n[a])
        for (i = 1; i <= nfz; i++) {
          k = fl[i] SUBSEP g
          line = line OFS ((k in n) ? sprintf("%.2f", msum[k]/n[k]) : "NA")
        }
        print line | cmd
      }
      close(cmd)
    }' "$MANIFEST" "$OUTDIR/all_samples.per_gene.tsv" > "$out"
  echo "$out: $(($(wc -l < "$out") - 1)) genes"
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

# ---- timing ----
if [[ "$(date +%N)" == "N" ]]; then now() { date +%s; }; else now() { date +%s.%N; }; fi

# ---- mosdepth ----
IFS=',' read -r -a TH <<< "$THRESHOLDS"
th_cols=$(printf "pct_ge_%sx\t" "${TH[@]:1}"); th_cols=${th_cols%$'\t'}

t_start=$(now)
"$MOSDEPTH" --threads "$THREADS" --fasta "$REF_FASTA" --no-per-base \
  --mapq "$MAPQ" --flag "$FLAG" --by "$REGIONS" --thresholds "$THRESHOLDS" \
  "$PREFIX" "$ALN"
t_end=$(now)
mosdepth_sec=$(awk -v a="$t_end" -v b="$t_start" 'BEGIN{printf "%.2f", a-b}')

# extract summary metrics from mosdepth output
{
  printf "sample\tfile\tmethod\tmean_depth\tmedian_depth\tmosdepth_sec\t%s\n" "$th_cols"

  # mean from mosdepth.summary.txt (total_region row, column 4)
  md=$(awk '$1 == "total_region" {print $4}' "$PREFIX.mosdepth.summary.txt") || md="NA"
  [[ -n "$md" ]] || md="NA"
  # median from region.dist.txt (cumulative fraction >= 0.5)
  med=$(awk '$1 == "total" && $3 >= 0.5 {print $2; exit}' "$PREFIX.mosdepth.region.dist.txt") || med="NA"
  [[ -n "$med" ]] || med="NA"
  # coverage % from region.dist.txt (cumulative fractions at thresholds)
  pct=$(awk -v thresholds="${TH[*]:1}" '$1=="total" {d[$2]=$3} END {
    n=split(thresholds, arr)
    for(i=1; i<=n; i++) {
      if(i>1) printf "\t"
      printf "%.2f", (arr[i] in d ? d[arr[i]]*100 : 0)
    }
  }' "$PREFIX.mosdepth.region.dist.txt") || pct="NA"
  [[ -n "$pct" ]] || pct="NA"
  [[ -n "$mosdepth_sec" ]] || mosdepth_sec="NA"

  printf "%s\t%s\tmosdepth\t%s\t%s\t%s\t%s\t%s\n" "$SAMPLE" "$ALN" "$md" "$med" "$mosdepth_sec" "$pct"
} > "$PREFIX.summary.tsv"

# per gene metrics (sample × gene breakdown)
{
  printf "sample\tgene\ttarget_bp\tmean_depth\t%s\n" "$th_cols"
  awk -F'\t' -v OFS='\t' -v n="${#TH[@]}" -v s="$SAMPLE" '
    FNR==1 {f++}     
    /^#/ {next}
    f==1 { k=$1":"$2; md[k]=$NF; next }               # for regions, lookup table for mean depth for each region 
    # for thresholds, accumulate 
    {
      k=$1":"$2; len=$3-$2; m=split($4, g, ",")
      for (j=1; j<=m; j++) {
        bp[g[j]] += len;                              # total bp 
        dsum[g[j]] += len*md[k]                       # weighted depth 
        for (i=1; i<=n; i++) c[g[j], i] += $(4+i)     # threshold coverages
      }
    }
    END {
      for (gene in bp) {
        # divides to get averages  
        line = s OFS gene OFS bp[gene] OFS sprintf("%.2f", dsum[gene]/bp[gene])           # weighted mean depth
        for (i=2; i<=n; i++) line = line OFS sprintf("%.2f", 100*c[gene,i]/bp[gene])      # coverage fraction
        print line
      }
    }' <(gzip -dc "$PREFIX.regions.bed.gz") <(gzip -dc "$PREFIX.thresholds.bed.gz") | sort -k2,2
} > "$PREFIX.per_gene.tsv"

# cleanup intermediate files
# rm -f "$PREFIX.regions.bed.gz" "$PREFIX.thresholds.bed.gz"

cat "$PREFIX.summary.tsv"
echo "[$(date)] done"
