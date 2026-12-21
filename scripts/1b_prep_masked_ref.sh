#!/bin/bash
# Record (one-time, not part of the pipeline run): how the U2AF1-masked GRCh38 used by 1b was built.
# N-masks the GRCh38 false duplicate of U2AF1 on chr21p so realigned reads map uniquely to the true locus (chr21q).
# Contig names/lengths are unchanged, so Mutect2 in 1b still uses the unmasked REF.
#
#   bash scripts/1b_prep_masked_ref.sh          # build + bwa index (LSF: bsub -n 4 -M 8000)
#   bash scripts/1b_prep_masked_ref.sh check    # verify the existing masked FASTA
set -euo pipefail
export PATH=/appl/samtools-1.21/bin:$PATH

DIR=/home/jennyzli/resources/Genomes/Human/GRCh38_PMBB
REF=$DIR/GRCh38_full_analysis_set_plus_decoy_hla.fa
MASKED=$DIR/GRCh38_full_analysis_set_plus_decoy_hla.u2af1_mask.fa
DUP_LOCUS=chr21:6484023-6499848  # = dup_locus in config/u2af1.yaml (1-based, inclusive)

chrom=${DUP_LOCUS%%:*}; span=${DUP_LOCUS#*:}; start=${span%-*}; end=${span#*-}

if [[ ${1:-} == check ]]; then
    [[ -s $MASKED.fai ]] || samtools faidx "$MASKED"
    seq() { samtools faidx "$1" "$2" | grep -v '^>' | tr -d '\n'; }
    echo -e "non_N_in_dup_locus\t$(seq "$MASKED" "$DUP_LOCUS" | tr -d 'Nn' | wc -c)  (expect 0)"
    for r in $chrom:$((start-1))-$((start-1)) $chrom:$((end+1))-$((end+1)); do
        echo -e "flank_$r\tmasked=$(seq "$MASKED" "$r") ref=$(seq "$REF" "$r")  (expect equal, not N)"
    done
    echo -e "same_contigs_lengths\t$(cmp -s <(cut -f1,2 "$REF.fai") <(cut -f1,2 "$MASKED.fai") && echo yes || echo NO)"
    ls -l "$MASKED".{amb,ann,bwt,pac,sa}
    exit 0
fi

BED=$(mktemp); trap 'rm -f "$BED"' EXIT
printf '%s\t%d\t%d\n' "$chrom" $((start-1)) "$end" > "$BED"  # BED: 0-based, half-open
python3 scripts/1b_mask_reference.py "$REF" "$BED" "$MASKED"
samtools faidx "$MASKED"
bwa index "$MASKED"
