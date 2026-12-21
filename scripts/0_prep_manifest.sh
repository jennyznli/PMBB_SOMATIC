#!/bin/bash
set -euo pipefail
# ========================
# Build the manifest for 20261213_qc_coverage.sh from CRAMs in a read-only folder.
#   1. find every *.cram under CRAM_DIR (nothing is copied, moved or written there)
#   2. sample name per CRAM: file name minus .cram, matched to rgc_sample_name in the flag file;
#      if that fails, the first dot-separated piece of the name, then the @RG SM: tag in the header
#   3. write the manifest keyed by PMBB_ID (so every QC output is named by PMBB_ID):
#        qc_manifest.tsv           PMBB_ID <tab> cram path <tab> Freeze   (what the QC script reads)
#        qc_manifest.details.tsv   + rgc_sample_name, how it matched, crai found
#        qc_manifest.unmatched.tsv CRAMs with no match in the flag file
# Only aggregate counts are printed; IDs stay in the files.
#
# Usage: bash 20261214_make_qc_manifest.sh            (all CRAMs)
#        MAX_N=5 bash 20261214_make_qc_manifest.sh    (first 5 matched, for a test run)
# ========================

# inputs
CRAM_DIR="/project/knathans_shared/bwubb/019-PMBB/CHIP/downloads"   # read only
FLAG_FILE="/home/jennyzli/jenny/00-pmbb/ref/rgcname_pmbbid_metadata_flags_freeze4.csv"  
OUTDIR="/home/jennyzli/jenny/00-pmbb/input"
MAX_N="${MAX_N:-0}"   # 0 = all
# ---------------------

[[ -s "$FLAG_FILE" ]] || { echo "ERROR: FLAG_FILE not found: $FLAG_FILE"; exit 1; }
[[ -d "$CRAM_DIR" ]]  || { echo "ERROR: CRAM_DIR not found: $CRAM_DIR"; exit 1; }
mkdir -p "$OUTDIR"

MANIFEST="$OUTDIR/20261214_brad_manifest.tsv"
DETAILS="$OUTDIR/20261214_brad_manifest.details.tsv"
UNMATCHED="$OUTDIR/20261214_brad_manifest.unmatched.tsv"
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

# ---- 1. CRAMs ----
find -L "$CRAM_DIR" -type f -name '*.cram' 2>/dev/null | sort > "$TMP/crams.txt"
echo "CRAMs found: $(wc -l < "$TMP/crams.txt")  (in $CRAM_DIR)"
[[ -s "$TMP/crams.txt" ]] || { echo "ERROR: no .cram files"; exit 1; }

# ---- 2. flag file -> rgc_sample_name <tab> PMBB_ID <tab> Freeze (columns found by header name) ----
awk -F',' -v OFS='\t' '
  { sub(/\r$/, ""); for (i = 1; i <= NF; i++) gsub(/^"|"$/, "", $i) }
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i
            if (!("rgc_sample_name" in col) || !("PMBB_ID" in col)) { print "missing rgc_sample_name / PMBB_ID column" > "/dev/stderr"; exit 1 }
            next }
  $col["rgc_sample_name"] != "" { print $col["rgc_sample_name"], $col["PMBB_ID"], (("Freeze" in col) ? $col["Freeze"] : "NA") }
' "$FLAG_FILE" | sort -t $'\t' -k1,1 > "$TMP/flags.tsv"
echo "flag file rows with rgc_sample_name: $(wc -l < "$TMP/flags.tsv")"
dup_rgc=$(cut -f1 "$TMP/flags.tsv" | uniq -d | wc -l)
[[ "$dup_rgc" -eq 0 ]] || echo "WARNING: $dup_rgc rgc_sample_name(s) appear more than once in the flag file (first row used)"

# lookup: rgc_sample_name -> PMBB_ID, Freeze
lookup () {  # $1 = candidate name; prints "PMBB_ID<tab>Freeze" or nothing
  awk -F'\t' -v k="$1" '$1 == k { print $2"\t"$3; exit }' "$TMP/flags.tsv"
}

# ---- 3. match each CRAM ----
printf "PMBB_ID\tcram\tFreeze\n" > "$TMP/manifest.tsv"
printf "PMBB_ID\tcram\tFreeze\trgc_sample_name\tmatched_by\tcrai_found\n" > "$TMP/details.tsv"
printf "cram\ttried\n" > "$TMP/unmatched.tsv"
n_ok=0
while IFS= read -r cram; do
  base=$(basename "$cram" .cram)
  hit=""; name=""; how=""
  for cand in "$base" "${base%%.*}"; do
    hit=$(lookup "$cand"); [[ -n "$hit" ]] && { name="$cand"; how=$([[ "$cand" == "$base" ]] && echo filename || echo filename_prefix); break; }
  done
  if [[ -z "$hit" ]] && command -v samtools >/dev/null; then
    sm=$(samtools view -H "$cram" 2>/dev/null | grep -m1 '^@RG' | tr '\t' '\n' | sed -n 's/^SM://p' || true)
    if [[ -n "$sm" ]]; then hit=$(lookup "$sm"); [[ -n "$hit" ]] && { name="$sm"; how="header_SM"; }; fi
  fi
  if [[ -z "$hit" ]]; then
    printf "%s\t%s\n" "$cram" "$base,${base%%.*}${sm:+,SM=$sm}" >> "$TMP/unmatched.tsv"
    sm=""; continue
  fi
  sm=""
  [[ -e "${cram}.crai" || -e "${cram%.cram}.crai" ]] && crai=TRUE || crai=FALSE
  IFS=$'\t' read -r pmbb freeze <<< "$hit"
  printf "%s\t%s\t%s\n" "$pmbb" "$cram" "$freeze" >> "$TMP/manifest.tsv"
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$pmbb" "$cram" "$freeze" "$name" "$how" "$crai" >> "$TMP/details.tsv"
  n_ok=$((n_ok + 1))
  [[ "$MAX_N" -gt 0 && "$n_ok" -ge "$MAX_N" ]] && { echo "stopping at MAX_N=$MAX_N"; break; }
done < "$TMP/crams.txt"

# header line commented out so the QC script (which skips '#') sees only data rows
sed '1s/^/#/' "$TMP/manifest.tsv" > "$MANIFEST"
cp "$TMP/details.tsv" "$DETAILS"
cp "$TMP/unmatched.tsv" "$UNMATCHED"

# ---- summary (counts only) ----
echo
echo "matched: $n_ok   unmatched: $(($(wc -l < "$UNMATCHED") - 1))"
echo "matched by:"; awk -F'\t' 'NR>1{print $5}' "$DETAILS" | sort | uniq -c
echo "crai found:"; awk -F'\t' 'NR>1{print $6}' "$DETAILS" | sort | uniq -c
echo "by Freeze:";  awk -F'\t' 'NR>1{print $3}' "$DETAILS" | sort | uniq -c
dup_pmbb=$(awk -F'\t' 'NR>1{print $1}' "$DETAILS" | sort | uniq -d | wc -l)
[[ "$dup_pmbb" -eq 0 ]] || echo "WARNING: $dup_pmbb PMBB_ID(s) with more than one CRAM -- outputs would collide; check $DETAILS"
echo
echo "wrote $MANIFEST ($(grep -vc '^#' "$MANIFEST") samples)"
echo "      $DETAILS"
echo "      $UNMATCHED"
echo "next: N=\$(grep -vc '^#' $MANIFEST); bsub -J \"pmbbqc[1-\${N}]%50\" ... (see 20261213_qc_coverage.sh)"
