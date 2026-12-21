"""
Light filtering: normalize and flag low-quality variants
"""

import os
import re

# ---------------------------------------------------------------------------
# Config and paths
# ---------------------------------------------------------------------------

ANALYSIS_LABEL = config["analysis"]["label"]
TUMOR_DIR = f"mutect2/calls/{ANALYSIS_LABEL}"
OUT_DIR = config.get("outdir", "filter")
RELEASE_PREFIX = config.get("release_prefix", "output")

REF_FASTA = config["reference"]["fasta"]
REF_FAI = REF_FASTA + ".fai"
REF_DICT = REF_FASTA.rsplit(".", 1)[0] + ".dict"

# Filtering thresholds
MIN_DP = config["filtering"].get("min_dp", 20)
MIN_ALT_AD = config["filtering"].get("min_alt_ad", 3)
MIN_VAF = config["filtering"].get("min_vaf", 0.02)

# Load tumor samples from manifest
def _load_tumor_samples():
    samples = {}
    cases_tsv = config["samples"].get("cases_tsv")
    if cases_tsv and os.path.exists(cases_tsv):
        with open(cases_tsv) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) >= 1:
                    sample_id = parts[0].strip()
                    samples[sample_id] = True
    return samples

TUMOR_SAMPLES = _load_tumor_samples()

if not TUMOR_SAMPLES:
    raise ValueError("No tumor samples loaded from config['samples']['cases_tsv']")

TUMOR_SAMPLE_PATTERN = "|".join(re.escape(s) for s in TUMOR_SAMPLES) if TUMOR_SAMPLES else "NOMATCH"

# Candidate batches (same manifest order and batch_size as 3_annotate.smk)
SAMPLE_LIST = list(TUMOR_SAMPLES)
BATCH_SIZE = config.get("batch_size", 1000)
BATCHES = [f"{i:02d}" for i in range((len(SAMPLE_LIST) + BATCH_SIZE - 1) // BATCH_SIZE)]
# U2AF1: realigned calls (1b) replace main Mutect2 calls in these regions
U2AF1_IN = config["u2af1"]["realign_dir"]
U2AF1_DIR = f"{OUT_DIR}/u2af1"
U2AF1_REGIONS = ",".join(config["u2af1"]["replace_regions"])

def batch_samples(w):
    i = int(w.batch) * BATCH_SIZE
    return SAMPLE_LIST[i:i + BATCH_SIZE]


# ---------------------------------------------------------------------------
# Top-level target
# ---------------------------------------------------------------------------

def all_targets(wildcards):
    return expand(f"{OUT_DIR}/{RELEASE_PREFIX}.{{sample}}.vcf.gz", sample=TUMOR_SAMPLES) + \
        expand(f"{U2AF1_DIR}/{RELEASE_PREFIX}.{{sample}}.u2af1.vcf.gz", sample=TUMOR_SAMPLES) + \
        expand(f"{OUT_DIR}/candidates/batch_{{batch}}.tsv.gz", batch=BATCHES)


rule all:
    input:
        all_targets


# ---------------------------------------------------------------------------
# Normalize VCF and add quality flags
# ---------------------------------------------------------------------------

# VAF/TOTAL_AD before split, normalize, set variant_id, add INFO/SEQ_QC (FILTER untouched).
# Shared by the main Mutect2 VCFs and the U2AF1 realigned VCFs.
SEQ_QC_SHELL = r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {params.tmp})
        bcftools +fill-tags {input.vcf} -Ou -- -t 'FORMAT/VAF,FORMAT/TOTAL_AD:1=int(smpl_sum(FORMAT/AD))' \
        | bcftools norm -f {input.ref} -m -any --old-rec-tag ORIG -Ou \
        | bcftools annotate --set-id '%CHROM\_%POS\_%REF\_%FIRST_ALT' -Oz -o {params.tmp}.norm.vcf.gz
        bcftools index -t {params.tmp}.norm.vcf.gz

        # SEQ_QC per record: every applicable failure; Missing if any required value absent
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AF\t%DP\t%AD{{1}}\t%VAF\t%F1R2{{1}}\t%F2R1{{1}}]\n' {params.tmp}.norm.vcf.gz \
        | awk -F'\t' -v OFS='\t' -v dp={params.min_dp} -v ad={params.min_alt_ad} -v vaf={params.min_vaf} '
            function ok(x) {{ return x!="." && x!="nan" }}
            {{ f=""; for(i=5;i<=10;i++) if(!ok($i)) {{ f=",Missing"; break }}
            if(ok($6) && $6<dp) f=f",LowDP20"; if(ok($7) && $7<ad) f=f",LowAD3"; if(ok($8) && $8<vaf) f=f",LowVAF"
            if((ok($9) && $9<1) || (ok($10) && $10<1)) f=f",ReadOrientation"
            print $1,$2,$3,$4,(f==""?"PASS":substr(f,2)) }}' \
        | bgzip -c > {params.tmp}.seqqc.tsv.gz
        tabix -s1 -b2 -e2 {params.tmp}.seqqc.tsv.gz

        bcftools annotate -a {params.tmp}.seqqc.tsv.gz -c CHROM,POS,REF,ALT,INFO/SEQ_QC \
            -H '##INFO=<ID=SEQ_QC,Number=.,Type=String,Description="PMBB baseline sequence QC: PASS or failed criteria (LowDP20,LowAD3,LowVAF,ReadOrientation,Missing)">' \
            -Oz -o {output.vcf} {params.tmp}.norm.vcf.gz
        tabix -p vcf {output.vcf}
        rm -f {params.tmp}.*
        """


rule filter_normalize:
    """VAF/TOTAL_AD before split, normalize, set variant_id, add INFO/SEQ_QC (FILTER untouched)"""
    wildcard_constraints:
        sample=TUMOR_SAMPLE_PATTERN,
    input:
        vcf=f"{TUMOR_DIR}/{{sample}}/{{sample}}.{ANALYSIS_LABEL}.filtered.vcf.gz",
        ref=REF_FASTA,
    output:
        vcf=f"{OUT_DIR}/{RELEASE_PREFIX}.{{sample}}.vcf.gz",
        idx=f"{OUT_DIR}/{RELEASE_PREFIX}.{{sample}}.vcf.gz.tbi",
    log:
        f"{OUT_DIR}/logs/{{sample}}.filter_normalize.log",
    params:
        min_dp=MIN_DP,
        min_alt_ad=MIN_ALT_AD,
        min_vaf=MIN_VAF,
        tmp=lambda w: f"{OUT_DIR}/tmp/{w.sample}",
    shell:
        SEQ_QC_SHELL


rule filter_normalize_u2af1:
    """Same normalization and SEQ_QC for the U2AF1 realigned calls"""
    wildcard_constraints:
        sample=TUMOR_SAMPLE_PATTERN,
    input:
        vcf=f"{U2AF1_IN}/{{sample}}.u2af1.filtered.vcf.gz",
        ref=REF_FASTA,
    output:
        vcf=f"{U2AF1_DIR}/{RELEASE_PREFIX}.{{sample}}.u2af1.vcf.gz",
        idx=f"{U2AF1_DIR}/{RELEASE_PREFIX}.{{sample}}.u2af1.vcf.gz.tbi",
    log:
        f"{OUT_DIR}/logs/{{sample}}.filter_normalize_u2af1.log",
    params:
        min_dp=MIN_DP,
        min_alt_ad=MIN_ALT_AD,
        min_vaf=MIN_VAF,
        tmp=lambda w: f"{OUT_DIR}/tmp/{w.sample}.u2af1",
    shell:
        SEQ_QC_SHELL


# ---------------------------------------------------------------------------
# Candidate table per batch: SEQ_QC-PASS Mutect2 calls + U2AF1 rescue
# ---------------------------------------------------------------------------

rule build_candidates:
    """SEQ_QC-PASS calls; in the U2AF1 regions from the realigned VCFs only"""
    wildcard_constraints:
        batch=r"\d+",
    input:
        vcfs=lambda w: [f"{OUT_DIR}/{RELEASE_PREFIX}.{s}.vcf.gz" for s in batch_samples(w)],
        u2af1=lambda w: [f"{U2AF1_DIR}/{RELEASE_PREFIX}.{s}.u2af1.vcf.gz" for s in batch_samples(w)],
        script="scripts/2_extract_candidates.py",
    output:
        f"{OUT_DIR}/candidates/batch_{{batch}}.tsv.gz",
    log:
        f"{OUT_DIR}/logs/candidates_{{batch}}.log",
    params:
        samples=lambda w: ",".join(batch_samples(w)),
        prefix=f"{OUT_DIR}/{RELEASE_PREFIX}",
        u2af1_prefix=f"{U2AF1_DIR}/{RELEASE_PREFIX}",
    shell:
        "python3 {input.script} -s {params.samples} -p {params.prefix} -u {params.u2af1_prefix} "
        "-r {U2AF1_REGIONS} -o {output} > {log} 2>&1"
