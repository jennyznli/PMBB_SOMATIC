"""
Release tables.

    snakemake -s scripts/aggregate.smk --configfile config/somatic.yaml
    (needs qc.smk, mutect2.smk, filter.smk, annotate.smk outputs already built)

  somatic_variants/somatic_variants.{chrom}.csv.gz   one row per sample x variant, NO annotation:
        Sample.ID variant_id Chr Start REF ALT FILTER SOMQC Sample.Depth Sample.AltDepth Sample.AltFrac
        Sample.AF Sample.F1R2 Sample.F2R1        (join to the catalog on variant_id == ID)
  variant_catalog/variant_catalog.{chrom}.csv.gz     one row per variant x canonical gene: full VEP parser
        columns + n_carriers / n_filter_pass / n_somqc_pass / n_both_pass / carrier_freq / AltFrac + depth
  sample_qc.csv                                      qc.smk metrics + contamination + call counts + sample_flags
"""

include: "common.smk"

AGG = config["aggregate"]
AGG_DIR = f"aggregate/{LABEL}"

localrules: aggregate_all, aggregate_manifests

rule aggregate_all:
    input:
        expand(SOMATIC_VARIANTS, chrom=CHROMS),
        expand(VARIANT_CATALOG, chrom=CHROMS),
        SAMPLE_QC,


rule aggregate_manifests:
    input:
        calls=expand(CALLS_TSV, sample=SAMPLES),
        stats=expand(FLAG_STATS, sample=SAMPLES),
        contam=expand(M2_CONTAM, sample=SAMPLES),
    output:
        calls=f"{AGG_DIR}/manifests/calls.txt",
        stats=f"{AGG_DIR}/manifests/flag_stats.txt",
        contam=f"{AGG_DIR}/manifests/contamination.txt",
    run:
        write_manifest(input.calls, output.calls)
        write_manifest(input.stats, output.stats)
        # sample_id<TAB>path: the table's own sample column is the read-group SM, not necessarily sample_id
        write_manifest([f"{s}\t{M2_CONTAM.format(sample=s)}" for s in SAMPLES], output.contam)


rule gather_calls:
    input:
        manifest=rules.aggregate_manifests.output.calls,
        script="scripts/gather_calls.py",
    output:
        expand(SOMATIC_VARIANTS, chrom=CHROMS),
    log:
        f"{AGG_DIR}/logs/gather_calls.log",
    params:
        chroms=" ".join(CHROMS),
        pattern=SOMATIC_VARIANTS,      # literal '{chrom}' -- params are not wildcard-formatted
    resources:
        mem_mb=4000,
    shell:
        r"""
        {PY} {input.script} --manifest {input.manifest} --chroms {params.chroms} \
            --out-pattern '{params.pattern}' > {log} 2>&1
        """


rule variant_catalog:
    input:
        calls=SOMATIC_VARIANTS,
        sites=SITES_CSV,
        script="scripts/variant_catalog.py",
    output:
        VARIANT_CATALOG,
    log:
        f"{AGG_DIR}/logs/{{chrom}}.variant_catalog.log",
    params:
        n=len(SAMPLES),
    resources:
        mem_mb=16000,      # one counter list per unique variant on the chromosome
    shell:
        r"""
        {PY} {input.script} --calls {input.calls} --sites {input.sites} --n-samples {params.n} \
            -o {output} > {log} 2>&1
        """


rule sample_qc:
    input:
        qc=QC_TSV,
        stats=rules.aggregate_manifests.output.stats,
        contam=rules.aggregate_manifests.output.contam,
        samples=config["samples"]["cases_tsv"],
        script="scripts/sample_qc.py",
    output:
        SAMPLE_QC,
    log:
        f"{AGG_DIR}/logs/sample_qc.log",
    params:
        max_contam=AGG["max_contamination"],
        batch=f"--batch {AGG['batch_tsv']}" if AGG.get("batch_tsv") else "",
    shell:
        r"""
        {PY} {input.script} --qc {input.qc} --contam-manifest {input.contam} \
            --stats-manifest {input.stats} --samples {input.samples} \
            --max-contamination {params.max_contam} {params.batch} -o {output} > {log} 2>&1
        """
