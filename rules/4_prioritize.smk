"""
4. Annotation-based prioritization of unique variant annotations

    snakemake -s rules/4_prioritize.smk --configfile config/prioritize.yaml

  4a functional_tier  filter (target gene, protein_coding, MANE) + functional_tier / tier_reason
  4b chip_whitelist   CH whitelist flags, functional_candidate, candidate subset
"""

C = config
OUT = C["outdir"]
PY = C.get("python", "python3")
CHROMS = C.get("chromosomes", [f"chr{i}" for i in range(1, 23)] + ["chrX"])  # no target genes on chrY / chrM
CANDIDATES = f"{OUT}/{C['release_prefix']}.functional_candidate_annotations.tsv"

localrules: all


rule all:
    input:
        CANDIDATES,


rule functional_tier:
    input:
        tsv=expand(f"{C['annotate_dir']}/annotations/{{chr}}.annotations.tsv", chr=CHROMS),
        genes=C["gene_list"],
        script="scripts/4a_functional.py",
    output:
        f"{OUT}/annotations.functional.tsv",
    log:
        f"{OUT}/logs/4a_functional.log",
    shell:
        "{PY} {input.script} -i {input.tsv} -g {input.genes} -o {output} > {log} 2>&1"


rule chip_whitelist:
    input:
        tsv=rules.functional_tier.output[0],
        script="scripts/4b_chip_whitelist.py",
    output:
        all=f"{OUT}/annotations.prioritized.tsv",
        candidates=CANDIDATES,
    log:
        f"{OUT}/logs/4b_chip_whitelist.log",
    shell:
        "{PY} {input.script} -i {input.tsv} -o {output.all} -c {output.candidates} "
        "--whitelist-dir {C[whitelist_dir]} > {log} 2>&1"
