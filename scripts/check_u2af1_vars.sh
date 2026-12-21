#!/bin/bash
# Annotate a U2AF1 hotspot list (aa_change chr pos ref alt) with the same VEP command as
# rules/3_annotate.smk vep_annotate (settings from config/annotate.yaml), print one row per transcript.
# Usage (from somatic/): bash scripts/check_u2af1_vars.sh [input/20261221_u2af1_vars.txt] [u2af1/vep_check]
set -euo pipefail

VARS=${1:-input/20261221_u2af1_vars.txt}
OUT=${2:-u2af1/vep_check}
NAME=$(basename "$VARS" .txt)
VCF=$OUT/$NAME.vcf
VEP_VCF=$OUT/$NAME.vep.vcf
mkdir -p "$OUT"

# container, cache, fasta, plugins, custom exactly as annotate.yaml / 3_annotate.smk
eval "$(python3 - <<'EOF'
import shlex
try:
    from yaml import safe_load
except ImportError:  # conda base always has ruamel.yaml
    from ruamel.yaml import YAML
    safe_load = YAML(typ='safe').load
v = safe_load(open('config/annotate.yaml'))['vep']
plugins = ' '.join(f'--plugin {k},{a}' if a else f'--plugin {k}' for k, a in (v.get('plugins') or {}).items())
custom = ' '.join(f'--custom {a}' for a in (v.get('custom') or {}).values())
# FASTA as seen in the container: resources_dir is bound at /opt/vep/resources
fasta = v['fasta'].replace(v['resources_dir'].rstrip('/'), '/opt/vep/resources', 1)
for k, x in dict(CONTAINER=v['container'], VEP_DIR=v['vep_dir'], RES_DIR=v['resources_dir'], FASTA=fasta, HOST_FASTA=v['fasta'],
                 CACHE_VERSION=v['cache_version'], PLUGINS=plugins, CUSTOM=custom).items():
    print(f'{k}={shlex.quote(str(x))}')
EOF
)"

# vars -> sites VCF (ID = aa_change|locus so the true and duplicate rows stay distinguishable)
{
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr21>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    awk -F'\t' -v OFS='\t' 'NR>1 {print $2, $3, $1"|"($3>40000000?"true":"dup"), $4, $5, ".", "PASS", "."}' "$VARS" | sort -k2,2n
} > "$VCF"

if [ -w /scratch ]; then SCR=/scratch/$(id -un); else SCR=${TMPDIR:-/tmp}/$(id -un); fi
export SINGULARITY_TMPDIR=$SCR/sing_tmp SINGULARITY_CACHEDIR=$SCR/sing_cache
export SINGULARITYENV_PERL5LIB=/opt/vep/.vep/Plugins APPTAINERENV_PERL5LIB=/opt/vep/.vep/Plugins
mkdir -p $SINGULARITY_TMPDIR $SINGULARITY_CACHEDIR

singularity run --pwd "$PWD" -B "$PWD":"$PWD" -H "$PWD":"$PWD" \
    --bind $RES_DIR:/opt/vep/resources \
    --bind $VEP_DIR:/opt/vep/.vep \
    -e \
    $CONTAINER vep \
    --dir /opt/vep/.vep \
    -i $PWD/$VCF \
    -o $PWD/$VEP_VCF \
    --fork 1 \
    --force_overwrite --offline --cache --cache_version $CACHE_VERSION \
    --format vcf --vcf --everything --canonical --mane --flag_pick_allele_gene \
    --assembly GRCh38 --species homo_sapiens \
    --fasta $FASTA \
    --vcf_info_field ANN \
    $PLUGINS \
    $CUSTOM

# All ANN fields, one row per transcript -> TSV; short view printed
TSV=$OUT/$NAME.vep.tsv
bcftools +split-vep -d -H -A tab -a ANN -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%ANN\n' "$VEP_VCF" \
    | sed '1s/^# *//; 1s/\[[0-9]*\]//g; 1s/ANN://g' > "$TSV"
echo "Saved $TSV ($(($(wc -l < "$TSV") - 1)) rows x $(head -1 "$TSV" | awk -F'\t' '{print NF}') columns)"

F='ID SYMBOL Feature MANE_SELECT CANONICAL BIOTYPE Consequence Codons Amino_acids Protein_position HGVSc HGVSp'
awk -F'\t' -v OFS='\t' -v f="$F" 'NR==1 {n = split(f, w, " "); for (i = 1; i <= NF; i++) c[$i] = i}
    {line = ""; for (j = 1; j <= n; j++) line = line (j > 1 ? OFS : "") $(c[w[j]]); print line}' "$TSV" \
    | column -t -s $'\t'

# Duplicate copy has no Ensembl gene (intergenic), so check it against the genome instead:
# REF matches the FASTA at both copies, and the +-10 bp context of each dup row equals its true-locus partner
echo; echo "== true vs duplicate copy (+-10 bp context)"
export PATH=/appl/samtools-1.21/bin:$PATH
ctx() { samtools faidx "$HOST_FASTA" "$1:$(($2 - 10))-$(($2 + ${#3} + 9))" | tail -n +2 | tr -d '\n' | tr a-z A-Z; }
awk -F'\t' 'NR>1 {k = $1 FS $4 FS $5; if ($3 > 40000000) t[k] = $2 FS $3; else d[k] = $3}
    END {for (k in t) print k FS t[k] FS d[k]}' "$VARS" | sort -k5,5n \
| while IFS=$'\t' read -r aa ref alt chr tp dp; do
    a=$(ctx "$chr" "$tp" "$ref"); b=$(ctx "$chr" "$dp" "$ref")
    echo -e "$aa\t$ref>$alt\t$tp\t$dp\tref_true=$([ "${a:10:${#ref}}" = "$ref" ] && echo OK || echo NO)\tref_dup=$([ "${b:10:${#ref}}" = "$ref" ] && echo OK || echo NO)\tsame_context=$([ "$a" = "$b" ] && echo YES || echo "NO $a $b")"
done | column -t -s $'\t'
