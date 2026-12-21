#!/bin/bash
set -euo pipefail
# ========================
# Make BED regions for somatic calling 
# ========================

PREFIX="pmbb_somatic_genes.gencode_v50.hg38"
GENES="/home/jennyzli/jenny/00-pmbb/whitelist/20261214_somatic_genes.txt"
GTF="/home/jennyzli/jenny/00-pmbb/ref/gencode.v50.annotation.gtf.gz"
GTF_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz"
REF_FASTA="/home/jennyzli/resources/Genomes/Human/hg38/fa/Homo_sapiens_assembly38.fasta"
REF_FAI="${REF_FASTA}.fai"
REF_DICT="${REF_FASTA%.fasta}.dict"
# brad's input
CAPTURE_BED="/home/jennyzli/jenny/00-pmbb/input/twist_xgen_comp_intersect.merge50.slop10.hg38.bed"
PAD_BP=100   
OUTDIR="/home/jennyzli/jenny/00-pmbb/input"
# ---------------------

mkdir -p "$OUTDIR" "$(dirname "$GTF")"

LOGBASE="$OUTDIR/${PREFIX}.make_gene_bed.$(date +%Y%m%d_%H%M%S)"
exec > >(tee -a "${LOGBASE}.o") 2> >(tee -a "${LOGBASE}.e" >&2)
echo "Logging -> ${LOGBASE}.o / .e"

GENOME="$OUTDIR/hg38.genome"
awk '{print $1"\t"$2}' "$REF_FAI" > "$GENOME"

report () {
  # $1 = label, $2 = bed file
  local n_rows total_bp
  # counts non header lines 
  n_rows=$(grep -vc '^#' "$2" || true)
  # subtract start from end to get the length of each interval
  total_bp=$(awk '!/^#/{sum+=$3-$2} END{print sum+0}' "$2")
  printf "%-36s rows=%-8s total_bp=%s\n" "$1" "$n_rows" "$total_bp"
}

# checks if contig names in BED file exist in the reference FASTA index
check_contigs () {
  local missing
  missing=$(comm -23 <(cut -f1 "$1" | sort -u) <(cut -f1 "$REF_FAI" | sort -u))
  if [[ -n "$missing" ]]; then
    echo "WARNING: contigs in $(basename "$1") but not in reference:"; echo "$missing"
  else
    echo "OK: all contigs in $(basename "$1") found in reference"
  fi
}

# totals BED intervals by gene name 
bp_per_gene () {
  awk -F'\t' '{n=split($4,g,","); for(i=1;i<=n;i++) bp[g[i]]+=$3-$2} END{for(k in bp) print k"\t"bp[k]}' "$1" | sort -k1,1
}

# sort + merge keeping gene names
sort_merge () { bedtools sort -g "$REF_FAI" -i - | bedtools merge -i - -c 4 -o distinct; }

echo "genes in list: $(grep -cv '^\s*$' "$GENES")  ($(basename "$GENES"))"

echo
echo "##### 1. GENCODE gene + protein_coding CDS #####"
BODY="$OUTDIR/${PREFIX}.gene_body.bed" # entire gene (exons + UTRs + introns)
CDS="$OUTDIR/${PREFIX}.cds.bed" # coding exons of protein_coding transcripts
GENE_INFO="$OUTDIR/${PREFIX}.gene_records.tsv" # gene metadata 

zcat "$GTF" | awk -F'\t' -v OFS='\t' -v genes="$GENES" -v body="$BODY" -v cds="$CDS" -v info="$GENE_INFO" '
  BEGIN { while ((getline g < genes) > 0) { gsub(/[ \t\r]/, "", g); if (g != "") want[g] = 1 }
          print "gene_name", "gene_id", "gene_type", "chrom", "start", "end" > info }
  /^#/ { next }
  $3 != "gene" && $3 != "CDS" { next }
  {
    match($9, /gene_name "[^"]+"/); name = substr($9, RSTART + 11, RLENGTH - 12)
    if (!(name in want)) next
    if ($3 == "gene") { # gene body BED for all gene types
      match($9, /gene_id "[^"]+"/);   gid  = substr($9, RSTART + 9,  RLENGTH - 10)
      match($9, /gene_type "[^"]+"/); gtyp = substr($9, RSTART + 11, RLENGTH - 12)
      print $1, $4 - 1, $5, name > body                  # GTF 1-based closed -> BED 0-based half-open
      print name, gid, gtyp, $1, $4 - 1, $5 > info
    } else if ($9 ~ /transcript_type "protein_coding"/) { # CDS of protein_coding transcripts
      print $1, $4 - 1, $5, name > cds
    }
  }'
touch "$CDS"
report "gene bodies" "$BODY"
report "CDS (unmerged)" "$CDS"

# finds genes not found in the gene body BED
MISSING="$OUTDIR/${PREFIX}.genes_not_found.txt"
comm -23 <(grep -v '^\s*$' "$GENES" | tr -d ' \t\r' | sort -u) <(cut -f4 "$BODY" | sort -u) > "$MISSING"
if [[ -s "$MISSING" ]]; then
  echo "WARNING: $(wc -l < "$MISSING") gene(s) not in GENCODE by gene_name:"
  cat "$MISSING"
else
  echo "OK: every gene in the list found"
fi

# summarizes gene type distributions and finds those with >1 records
echo "gene_type of matched genes:"
awk -F'\t' 'NR>1{print $3}' "$GENE_INFO" | sort | uniq -c | sort -rn
echo "gene names with >1 gene record (PAR_Y copies / duplicated names; all loci kept):"
awk -F'\t' 'NR>1{n[$1]++; loc[$1]=loc[$1]" "$2"@"$4} END{for(g in n) if(n[g]>1) print "  "g":"loc[g]}' "$GENE_INFO"

echo
echo "##### 2. capture BED: drop headers, sort, merge #####"
[[ -s "$CAPTURE_BED" ]] || { echo "ERROR: CAPTURE_BED not found: $CAPTURE_BED"; exit 1; }
report "capture raw" "$CAPTURE_BED"
CAPTURE="$OUTDIR/$(basename "${CAPTURE_BED%.bed}").sorted.merged.bed"
awk -v OFS='\t' '/^#|^track|^browser/{next} {print $1,$2,$3}' "$CAPTURE_BED" \
  | bedtools sort -g "$REF_FAI" -i - | bedtools merge -i - > "$CAPTURE"
report "capture merged" "$CAPTURE"
check_contigs "$CAPTURE"

echo
echo "##### 3. unpadded GTF regions intersect w/ capture #####"
CDS_MERGED="$OUTDIR/${PREFIX}.cds.merged.bed"
BODY_MERGED="$OUTDIR/${PREFIX}.gene_body.merged.bed"
sort_merge < "$CDS"  > "$CDS_MERGED"
sort_merge < "$BODY" > "$BODY_MERGED"
report "CDS merged (unpadded)" "$CDS_MERGED"
report "gene bodies merged (unpadded)" "$BODY_MERGED"

OUT_BEDS=()

# CDS x capture pad0 (for QC metrics and per-gene report)
CDS_PAD0="$OUTDIR/${PREFIX}.cds.capture.pad0.bed"
bedtools intersect -a "$CDS_MERGED" -b "$CAPTURE" | sort_merge > "$CDS_PAD0"
[[ -s "$CDS_PAD0" ]] || { echo "ERROR: no overlap between CDS and capture -- contig naming / build?"; exit 1; }
report "CDS x capture pad0 (QC)" "$CDS_PAD0"
check_contigs "$CDS_PAD0"
OUT_BEDS+=("$CDS_PAD0")

# gene_body x capture pad0 (for per-gene report only)
BODY_PAD0_TEMP="$OUTDIR/${PREFIX}.gene_body.capture.pad0.bed"
bedtools intersect -a "$BODY_MERGED" -b "$CAPTURE" | sort_merge > "$BODY_PAD0_TEMP"
[[ -s "$BODY_PAD0_TEMP" ]] || { echo "ERROR: no overlap between gene_body and capture -- contig naming / build?"; exit 1; }
report "gene_body x capture pad0 (for reporting)" "$BODY_PAD0_TEMP"
check_contigs "$BODY_PAD0_TEMP"

# gene_body x capture pad100 (for calling)
BODY_PAD100="$OUTDIR/${PREFIX}.gene_body.capture.pad${PAD_BP}.bed"
bedtools intersect -a "$BODY_MERGED" -b "$CAPTURE" | bedtools slop -b "$PAD_BP" -g "$GENOME" -i - | sort_merge > "$BODY_PAD100"
[[ -s "$BODY_PAD100" ]] || { echo "ERROR: no overlap between gene_body and capture -- contig naming / build?"; exit 1; }
report "gene_body x capture pad${PAD_BP} (calling)" "$BODY_PAD100"
check_contigs "$BODY_PAD100"
OUT_BEDS+=("$BODY_PAD100")

echo
echo "##### 4. overlap between CDS/gene_body and capture per gene #####"
PER_GENE="$OUTDIR/${PREFIX}.per_gene.tsv"

join -t $'\t' -a 1 -e 0 -o 0,2.2 <(cut -f4 "$BODY" | sort -u) <(bp_per_gene "$CDS_MERGED") \
  | join -t $'\t' -a 1 -e 0 -o 0,1.2,2.2 - <(bp_per_gene "$CDS_PAD0") \
  | join -t $'\t' -a 1 -e 0 -o 0,1.2,1.3,2.2 - <(bp_per_gene "$BODY_MERGED") \
  | join -t $'\t' -a 1 -e 0 -o 0,1.2,1.3,1.4,2.2 - <(bp_per_gene "$BODY_PAD0_TEMP") \
  | awk -F'\t' -v OFS='\t' 'BEGIN{print "gene","cds_bp","cds_bp_in_capture","pct_cds_in_capture","body_bp","body_bp_in_capture","pct_body_in_capture"}
                            {print $1,$2,$3,($2 ? sprintf("%.1f",100*$3/$2) : "NA"),$4,$5,($4 ? sprintf("%.1f",100*$5/$4) : "NA")}' > "$PER_GENE"

echo "per gene table: $(basename "$PER_GENE")"
echo "CDS coverage stats:"
awk -F'\t' 'NR>1 && $2>0{n++; s+=$2; c+=$3} END{printf "  all coding genes: %.1f%% (%d genes)\n", (s ? 100*c/s : 0), n}' "$PER_GENE"
echo "  genes with 0% CDS captured:"
awk -F'\t' 'NR>1 && $2>0 && $3==0{print "    "$1}' "$PER_GENE" || echo "    (none)"
echo "  genes with <90% CDS captured:"
awk -F'\t' 'NR>1 && $2>0 && $4<90{print "    "$1" ("$4"%)"}' "$PER_GENE" | sort -t $'\t' -k4,4n || true

echo
echo "gene_body coverage stats (for calling):"
awk -F'\t' 'NR>1 && $5>0{n++; s+=$5; c+=$6} END{printf "  all genes: %.1f%% (%d genes)\n", (s ? 100*c/s : 0), n}' "$PER_GENE"
echo "  genes with 0% body captured:"
awk -F'\t' 'NR>1 && $5>0 && $6==0{print "    "$1}' "$PER_GENE" || echo "    (none)"
echo "  genes with <90% body captured:"
awk -F'\t' 'NR>1 && $5>0 && $7<90{print "    "$1" ("$7"%)"}' "$PER_GENE" | sort -t $'\t' -k7,7n || true

echo
echo "##### 4. interval_lists #####"
for b in "${OUT_BEDS[@]}"; do
  gatk BedToIntervalList -I "$b" -O "${b%.bed}.interval_list" -SD "$REF_DICT"
done

echo
echo "DONE. Output BEDs (+ matching .interval_list):"
printf '  %s\n' "${OUT_BEDS[@]}"
echo
echo "Usage:"
echo "  QC / depth: ${PREFIX}.cds.capture.pad0.bed"
echo "  Calling: ${PREFIX}.gene_body.capture.pad${PAD_BP}.bed"
