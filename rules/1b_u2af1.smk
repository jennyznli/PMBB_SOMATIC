"""
U2AF1 realignment rescue. 
"""

C = config
OUTDIR = C["outdir"]
LABEL = C["mutect2_label"]
M2 = f"mutect2/calls/{LABEL}/{{sample}}/{{sample}}.{LABEL}"

SAMPLES = {}
with open(C["manifest"]) as f:
    for line in f:
        if line.strip() and not line.startswith("#"):
            sample_id, cram = line.rstrip("\n").split("\t")[:2]
            SAMPLES[sample_id] = cram

localrules: u2af1_all

rule u2af1_all:
    input:
        expand(f"{OUTDIR}/realign/{{sample}}.u2af1.filtered.vcf.gz", sample=SAMPLES),

rule u2af1_realign:
    input:
        cram=lambda w: SAMPLES[w.sample],
        masked_bwt=C["masked_fasta"] + ".bwt",
        contamination=f"{M2}.contamination.table",
        segments=f"{M2}.segments.table",
        priors=f"{M2}.artifact-priors.tar.gz",
        script="scripts/1b_realign_u2af1.sh",
        pon=[C["pon_vcf"]] if C.get("pon_vcf") else [],
    output:
        vcf=f"{OUTDIR}/realign/{{sample}}.u2af1.filtered.vcf.gz",
        bam=f"{OUTDIR}/realign/{{sample}}.u2af1.bam",
    log:
        f"{OUTDIR}/logs/{{sample}}.realign.log",
    threads: 4
    resources:
        mem_mb=10000,  # bwa index of the full masked genome
    params:
        outdir=f"{OUTDIR}/realign",
        m2=M2,  # 1a output prefix for this sample
        pon=C.get("pon_vcf") or "",
    shell:
        """
        REF={C[reference_fasta]} MASKED={C[masked_fasta]} GNOMAD={C[gnomad]} \
        M2={params.m2} TRUE_LOCUS={C[true_locus]} DUP_LOCUS={C[dup_locus]} PON="{params.pon}" \
        bash {input.script} {wildcards.sample} {input.cram} {params.outdir} {threads} > {log} 2>&1
        """
