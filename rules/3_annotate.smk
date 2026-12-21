"""
VEP annotation of unique candidate sites per chromosome

Workflow:
1. Unique sites (chr, pos, ref, alt) across all step 2 candidate batches
   (SEQ_QC-PASS Mutect2 calls, any Mutect2 FILTER, + U2AF1 rescue alleles)
2. For each chromosome: sites-only VCF
3. Run VEP per chromosome
4. Parse VEP output to TSV
5. Add OncoKB
6. Merge chromosomes into one genome-wide table
"""

import os

# ---------------------------------------------------------------------------
# Config and paths
# ---------------------------------------------------------------------------

OUT = config["outdir"]
CANDIDATES_DIR = config["candidates_dir"]
BATCH_SIZE = config.get("batch_size", 1000)
# no target genes on chrY / chrM
CHROMOSOMES = config.get("chromosomes", [f"chr{i}" for i in range(1, 23)] + ["chrX"])

REF_FASTA = config["reference"]["fasta"]
REF_FAI = REF_FASTA + ".fai"

VEP = config["vep"]
VEP_PLUGINS = " ".join(f"--plugin {k},{v}" if v else f"--plugin {k}" for k, v in VEP.get("plugins", {}).items())
VEP_CUSTOM = " ".join(f"--custom {v}" for v in VEP.get("custom", {}).values())

# Batches as in 2_filter.smk (same manifest, same batch_size)
with open(config["samples"]["cases_tsv"]) as f:
    N_SAMPLES = sum(1 for l in f if l.strip() and not l.startswith("#"))
if not N_SAMPLES:
    raise ValueError("No samples loaded from manifest")
BATCHES = [f"{i:02d}" for i in range((N_SAMPLES + BATCH_SIZE - 1) // BATCH_SIZE)]

# ---------------------------------------------------------------------------
# Top-level target
# ---------------------------------------------------------------------------

rule all:
    input:
        f"{OUT}/annotations.tsv.gz",

# ---------------------------------------------------------------------------
# Step 1: Unique sites across all candidate batches
# ---------------------------------------------------------------------------

rule unique_sites:
    input:
        expand(f"{CANDIDATES_DIR}/batch_{{batch}}.tsv.gz", batch=BATCHES),
    output:
        f"{OUT}/sites/unique_sites.tsv",
    shell:
        r"""
        gzip -dc {input} \
            | awk -F '\t' -v OFS='\t' '$1 != "sample_id" {{print $3, $4, $5, $6}}' \
            | LC_ALL=C sort -u > {output}
        """

# ---------------------------------------------------------------------------
# Step 2: Sites-only VCF per chromosome (ID = chr_pos_ref_alt, as in step 2)
# ---------------------------------------------------------------------------

rule tsv_to_vcf:
    input:
        sites=f"{OUT}/sites/unique_sites.tsv",
        ref_fai=REF_FAI,
    output:
        vcf=f"{OUT}/sites_vcf/{{chr}}.sites.vcf.gz",
        idx=f"{OUT}/sites_vcf/{{chr}}.sites.vcf.gz.tbi",
    log:
        f"{OUT}/logs/tsv_to_vcf_{{chr}}.log",
    shell:
        r"""
        exec > {log} 2>&1
        {{
            printf '##fileformat=VCFv4.2\n'
            awk -F '\t' '$1 == "{wildcards.chr}" {{printf "##contig=<ID=%s,length=%s>\n", $1, $2}}' {input.ref_fai}
            printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
            awk -F '\t' -v OFS='\t' '$1 == "{wildcards.chr}" {{print $1, $2, $1"_"$2"_"$3"_"$4, $3, $4, ".", "PASS", "."}}' {input.sites} \
                | LC_ALL=C sort -k2,2n -k4,4 -k5,5
        }} | bgzip -c > {output.vcf}
        tabix -p vcf {output.vcf}
        """

# ---------------------------------------------------------------------------
# Step 3: Run VEP per chromosome
# ---------------------------------------------------------------------------

rule vep_annotate:
    input:
        vcf=f"{OUT}/sites_vcf/{{chr}}.sites.vcf.gz",
    output:
        vcf=f"{OUT}/vep/{{chr}}.sites.vep.vcf",
    log:
        f"{OUT}/logs/vep_{{chr}}.log",
    threads: 8
    resources:
        mem_mb=24000,
    params:
        container=VEP["container"],
        vep_dir=VEP["vep_dir"],
        resources_dir=VEP["resources_dir"],
        # container path: resources_dir is bound at /opt/vep/resources ($HOME is not mounted with -H)
        fasta=VEP["fasta"].replace(VEP["resources_dir"].rstrip("/"), "/opt/vep/resources", 1),
        cache_version=VEP["cache_version"],
        plugins_str=VEP_PLUGINS,
        custom_str=VEP_CUSTOM,
    shell:
        r"""
        exec > {log} 2>&1
        if [ -w /scratch ]; then SCR=/scratch/$(id -un); else SCR=${{TMPDIR:-/tmp}}/$(id -un); fi
        export SINGULARITY_TMPDIR=$SCR/sing_tmp SINGULARITY_CACHEDIR=$SCR/sing_cache
        # -e (cleanenv) drops host env; only *ENV_-prefixed vars reach the container (LoF.pm needs this)
        export SINGULARITYENV_PERL5LIB=/opt/vep/.vep/Plugins APPTAINERENV_PERL5LIB=/opt/vep/.vep/Plugins
        mkdir -p $SINGULARITY_TMPDIR $SINGULARITY_CACHEDIR

        singularity run --pwd "$PWD" -B "$PWD":"$PWD" -H "$PWD":"$PWD" \
            --bind {params.resources_dir}:/opt/vep/resources \
            --bind {params.vep_dir}:/opt/vep/.vep \
            -e \
            {params.container} vep \
            --dir /opt/vep/.vep \
            -i $PWD/{input.vcf} \
            -o $PWD/{output.vcf} \
            --fork {threads} \
            --force_overwrite --offline --cache --cache_version {params.cache_version} \
            --format vcf --vcf --everything --canonical --mane --flag_pick_allele_gene \
            --assembly GRCh38 --species homo_sapiens \
            --fasta {params.fasta} \
            --vcf_info_field ANN \
            {params.plugins_str} \
            {params.custom_str}
        """

# ---------------------------------------------------------------------------
# Step 4: Parse VEP output to TSV
# ---------------------------------------------------------------------------

rule parse_vep:
    input:
        vcf=f"{OUT}/vep/{{chr}}.sites.vep.vcf",
        script="scripts/3_vep_vcf_parser.py",
        genes=config["gene_list"],
        mapping=config["column_mapping"],
    output:
        tsv=f"{OUT}/vep_parsed/{{chr}}.vep.tsv",
    log:
        f"{OUT}/logs/parse_vep_{{chr}}.log",
    params:
        env=config.get("parser_env", "vep_parser"),
    resources:
        mem_mb=8000,
    shell:
        r"""
        exec > {log} 2>&1
        source $(conda info --base)/etc/profile.d/conda.sh
        conda activate {params.env}
        mkdir -p $(dirname {output.tsv})
        python {input.script} -i {input.vcf} -o {output.tsv} -g {input.genes} -m {input.mapping}
        """

# ---------------------------------------------------------------------------
# Step 5: OncoKB annotation (optional, requires API token)
# ---------------------------------------------------------------------------

rule annotate_oncokb:
    input:
        tsv=f"{OUT}/vep_parsed/{{chr}}.vep.tsv",
        script="scripts/3_oncokb.py",
    output:
        tsv=f"{OUT}/annotations/{{chr}}.annotations.tsv",
    log:
        f"{OUT}/logs/oncokb_{{chr}}.log",
    params:
        cache_dir=f"{OUT}/oncokb_cache",
        tumor_type=config.get("oncokb", {}).get("tumor_type", ""),
        token_file=config.get("oncokb", {}).get("token_file", "~/.oncokb_token"),
    resources:
        mem_mb=4000,
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p {params.cache_dir}

        cmd="python {input.script} -i {input.tsv} -o {output.tsv} --cache {params.cache_dir}/{wildcards.chr}.oncokb_cache.tsv"

        if [[ -n "{params.tumor_type}" ]]; then
            cmd="$cmd --tumor-type {params.tumor_type}"
        fi

        if [[ -n "{params.token_file}" ]]; then
            cmd="$cmd --token-file {params.token_file}"
        fi

        eval "$cmd"
        """

# ---------------------------------------------------------------------------
# Step 6: Genome-wide table (one header; chromosome headers must match)
# ---------------------------------------------------------------------------

rule merge_annotations:
    input:
        expand(f"{OUT}/annotations/{{chr}}.annotations.tsv", chr=CHROMOSOMES),
    output:
        f"{OUT}/annotations.tsv.gz",
    shell:
        r"""
        awk 'FNR==1 {{ if (NR==1) {{ h=$0; print }} else if ($0 != h) {{ print "header differs: " FILENAME > "/dev/stderr"; exit 1 }}; next }} 1' {input} \
            | gzip -c > {output}
        """
