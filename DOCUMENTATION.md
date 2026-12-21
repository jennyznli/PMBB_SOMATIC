# Penn Medicine BioBank (PMBB) Release 4.0 | Somatic Data Report

## Overview

Proposed data specification for the PMBB Release 4.0 somatic small-variant resource, generated from 70,925 whole-exome sequencing (WES) samples across 192 targeted CH and rheumatology-associated genes. Final numbers of unique people, successfully processed specimens and QC-eligible specimens will be reported in the release manifest.

The resource comprises all emitted Mutect2 candidates, dedicated U2AF1 hotspot rescue evidence, broad sequence-QC-passing candidates, a functionally prioritized curated somatic subset, and curated CH driver calls with a research CHIP phenotype.

## Methods

Somatic SNVs and small indels are called against GRCh38 using Mutect2 in tumor-only mode, a PMBB-specific panel of normals, a gnomAD germline resource, read orientation modeling and contamination assessment. Calling intervals are derived from 192 target gene bodies intersected with shared IDT xGen/Twist capture targets and padded by 100 bp. Coverage QC uses shared unpadded CDS regions; reportable intervals and locus callability are defined separately.

A dual-locus pileup workflow rescues prespecified U2AF1 hotspots affected by the erroneous GRCh38 duplication. Normalized calls are annotated once per unique allele with VEP, functional and disease-specific evidence, population allele frequencies and sequence-context annotations. Germline-origin assessment, recurrence, freeze enrichment, CH age association and manual review inform final curation.

See the companion [README.md](README.md) for the full pipeline. Exact versions, final thresholds, exception rules, benchmark results and output counts should be recorded in the release metadata before distribution. This document describes the intended release, not completed validation.

## Release data model and naming conventions

All **aggregate release column names use lowercase snake_case**, including columns derived from uppercase VCF annotations. The original VCF field names and filter IDs are retained in the VCFs. Identifiers and allele values are not lowercased.

Sample-level calls are keyed by sample_id and normalized variant_id, with person_id retained for participant linkage. Genomic coordinates are 1-based GRCh38 VCF coordinates; variant_id is chr_pos_ref_alt after left normalization and multiallelic splitting. BED resources use 0-based, half-open coordinates. Fractions such as vaf, mutect2_af and carrier_freq are on a 0–1 scale; pct_ge_*x coverage metrics use 0–100 percentages. Lists of flags or genes use a documented consistent representation. Use null for unavailable/not applicable evidence, not an apparent negative or zero.

### 1. Raw and lightly filtered calls

Per-sample normalized, bgzip-compressed and indexed VCF files:

`raw_vcf/{freeze}/{batch}/{prefix}.{sample_id}.mutect2.vcf.gz`

These contain **all emitted Mutect2 variants**, including calls failing Mutect2 or custom PMBB QC. They do not contain every allele present in the original CRAM and are not an all-sites genotype resource.

- FILTER: original Mutect2 record-level filter status; retain allele-specific filtering evidence where available, particularly for originally multiallelic records.
- INFO/SEQ_QC: independent PMBB baseline sequence QC status; PASS or one or more failure flags.
- FORMAT/AF: original Mutect2 estimated allele fraction.
- FORMAT/VAF: calculated alternate allele fraction from original allelic depths.
- FORMAT/TOTAL_AD: sum of all original allelic depths before multiallelic splitting.
- Original AD, DP, TLOD, F1R2/F2R1 and other Mutect2 evidence are retained with their corresponding allele/record definitions.

| VCF field / flag | Failure criterion or meaning |
|---|---|
| SEQ_QC=PASS | All applicable baseline sequence requirements met |
| LowDP20 | FORMAT/DP <20 |
| LowAD3 | ALT_AD <3 |
| LowVAF | Calculated VAF <0.02 |
| ReadOrientation | F1R2_alt <1 OR F2R1_alt <1 |
| Missing | Required AF, DP, AD, VAF or orientation evidence missing or invalid |

Mutect2 FILTER=PASS and SEQ_QC=PASS are independent. A call's presence in the raw VCF does not imply that either filter assessment passed.

#### VAF definition

`vaf = alt_ad / total_ad`

For ordinary biallelic calls, total_ad = ref_ad + alt_ad. At originally multiallelic records, total_ad is the sum of all original allele depths before splitting. Mutect2 AF can differ from the calculated VAF. Neither should be described as ALT_AD/DP unless DP equals the total allelic depth.

#### U2AF1 rescue

`raw_u2af1/{prefix}.hotspot_pileups.parquet` contains prespecified hotspot results, per-locus counts, harmonized evidence, QC and coverage/callability information. This includes pileup evidence at assessed hotspots even when no variant was detected.

The rescue uses method-specific depth and QC rules to account for the reference duplication. Harmonized depths may be fractional if averaged; original integer per-locus counts are retained. Mutect2-specific fields unavailable for rescue calls are null (not zero or PASS). Normalized U2AF1 candidates are incorporated into the somatic tables with call_method = u2af1.

### 2. Somatic resource

#### Candidate and curated call sets

| Dataset | Grain | Inclusion criteria |
|---|---|---|
| somatic/candidates/chr={N}/part-{batch}.parquet | QC-eligible sample × normalized variant | Passes applicable PMBB baseline sequence QC, irrespective of Mutect2 FILTER, functional tier, whitelist or germline/artifact flags |
| somatic/curated/chr={N}/part-{batch}.parquet | QC-eligible sample × normalized variant | Candidate plus functional Tier 1/2 OR positive disease-specific whitelist, and passing final technical/somatic-origin review and validated stricter criteria |

The curated set is **functionally prioritized**, not an exhaustive set of all technically credible somatic variants. Synonymous/passenger variants, candidates with uncertain function and calls with unresolved origin or artifact concerns remain accessible in the broader candidate resource when they pass baseline sequence QC.

A germline review flag is a warning and does not automatically establish inherited origin. Curated calls must satisfy the final documented curation decision; likely germline, likely artifactual and unresolved calls are not promoted. A biological hotspot alone does not override technical evidence.

#### Call-table schema (shared columns)

| Column(s) | Meaning |
|---|---|
| person_id, sample_id, freeze, batch | Participant, sequenced specimen and technical grouping identifiers |
| variant_id, chrom, pos, ref, alt | Normalized GRCh38 allele |
| gene | Target-gene annotation(s); detailed gene/transcript evidence in annotations |
| call_method | mutect2 or u2af1 |
| dp, ref_ad, alt_ad, total_ad | Caller depth, reference depth, allele-specific ALT depth and original total allele depth (method-specific for U2AF1) |
| mutect2_af, vaf | Original Mutect2 AF and calculated VAF |
| tlod, f1r2_alt, f2r1_alt | Mutect2 evidence, if applicable |
| mutect2_filter, mutect2_allele_filter, mutect2_pass | Original record FILTER, allele-specific status where available, and applicable pass indicator |
| sequence_qc_flags, sequence_qc_pass | PMBB baseline flags/pass status |
| germline_binom_p, germline_binom, germline_m2, germline_gnomad, germline_vaf, germline_geno | Germline evidence attached to the call |
| germline_flags, flag_germline | Positive germline evidence flags and any-flag indicator |
| functional_tier, functional_candidate | Functional prioritization summary; detailed evidence in annotations |
| artifact_flags | Systematic or call-specific artifact/batch flags |
| origin_status, curation_status | Final somatic-origin/curation assessment (as available) |
| manual_review | Review status/decision; detailed reasons and provenance in review table |
| Somatic burden | # Somatic variants found |

Unreviewed candidates have an unassessed curation status, distinct from rejected candidates. For overlapping U2AF1 rescue/Mutect2 evidence, apply the documented deduplication policy and retain original evidence in raw resources. Candidate and curated tables use the same core columns for easy filtering and joins.

#### Variant annotations and cohort summaries

| Table | One row per | Contents |
|---|---|---|
| somatic/annotations.parquet | Unique normalized emitted variant | variant_id, chrom, pos, ref, alt, gene, mane_transcript, hgvsc, hgvsp, consequence, alternate gene/transcript evidence, VEP annotations, oncokb_oncogenicity, clinvar_significance, autogvp_classification, gnomad_max_af and ancestry-specific AF, homopolymer_length, simple_repeat, low_complexity, segmental_duplication, low_mappability, reportable_region, functional_tier, functional_candidate, ch_mis, ch_lof, ch_splice, ch_exception, ch_rule, ch_manualreview, rh_mis, whitelist |
| somatic/variant_summary.parquet | Candidate variant | Overall carrier, coverage, sequencing, germline and batch summaries (schema below) |
| somatic/variant_freeze_summary.parquet | Candidate variant × freeze | Corresponding carrier, coverage, frequency and evidence summaries for each freeze, including callable freezes with zero detected carriers |
| somatic/review_decisions.parquet | Review decision (variant, call or freeze-specific scope) | review_scope, variant_id, sample_id/freeze if applicable, manual_review, review_reason, review_version and final curation_status |

Join annotations to sample × variant tables using variant_id. The summary annotation has one row per variant, with alternate eligible gene/transcript evidence retained so that a join does not multiply sample-level calls.

Core variant-summary fields (the freeze table uses the same applicable fields plus freeze):

| Column(s) | Meaning |
|---|---|
| variant_id | Normalized allele |
| n_raw_calls, n_carriers, n_callable, carrier_freq | Pre-baseline-QC detections, eligible baseline-QC-passing carriers, eligible callable people, and observed carrier frequency |
| median_vaf, iqr_vaf, median_dp, median_ad, max_ad, frac_low_ad | Carrier sequencing summaries |
| frac_m2_pass, frac_m2_pon | Fractions among assessable carriers passing Mutect2 or flagged by the PoN, respectively |
| frac_germline_vaf, frac_germline_binom, frac_germline_m2, frac_germline_geno, frac_germline_any | Fractions of assessable carriers meeting germline evidence criteria |
| n_m2_pass_assessed, n_m2_pon_assessed, n_germline_vaf_assessed, n_germline_binom_assessed, n_germline_m2_assessed, n_germline_geno_assessed, n_germline_any_assessed | Corresponding evidence denominators |
| n_freezes_detected, n_freezes_callable | Overall freeze detection and callability counts |
| batch_p, batch_q, batch_p_adj, batch_q_adj | Unadjusted and covariate-adjusted batch p-values and corresponding BH-adjusted q-values |
| flag_batch, flag_recurrent | Prespecified batch/recurrence review flags |

Cohort summaries use a prespecified representative eligible specimen per person overall and per freeze rather than counting repeated samples as independent people. Carrier frequency is the number of detected baseline-QC-passing carriers among the locus-depth-eligible participants divided by the number of such eligible participants. It is an observed detection frequency, not a true clone prevalence corrected for detection sensitivity. Missing or zero denominator yields null. Fractions use the relevant assessable carrier subset.

### 3. CH / CHIP resource

CH calls are the curated somatic subset meeting CH-specific biological criteria and applicable technical requirements. The research CHIP definition uses a qualifying CH driver at observed VAF ≥2%, together with documented clinical eligibility criteria where available (e.g., absence of established hematological neoplasm at biospecimen collection). Persistent unexplained cytopenia information, where available, should be retained separately to distinguish conventional CHIP from possible CCUS; unavailable clinical history is not proof of eligibility.

Do not equate a genetically qualifying mutation with a confirmed clinical diagnosis of CHIP.

| Table | One row per | Contents |
|---|---|---|
| chip/calls.parquet | Sample × qualifying CH variant | Shared curated call columns, ch_mis, ch_lof, ch_splice, ch_exception, ch_rule, ch_manualreview, whitelist, age_n_carriers, age_n_callable, age_or_10yr, age_ci_lower, age_ci_upper, age_p, age_q, age_status, known_hotspot, manual_review |
| chip/variants.parquet | CH-relevant candidate variant evaluated for curation | variant_id, chrom, pos, ref, alt, gene, n_carriers, n_callable, median_vaf, max_vaf, age_n_carriers, age_n_callable, age_or_10yr, age_ci_lower, age_ci_upper, age_p, age_q, age_status, CH evidence/rules, known_hotspot, manual_review, curation_status |
| chip/samples.parquet | Sample | person_id, sample_id, freeze, batch, age_at_collection (where permitted), hematologic_neoplasm_prior, unexplained_cytopenia, sample_qc_pass, ch_detected, chip_status, n_chip_variants, n_chip_genes, max_chip_vaf, large_chip_ge10, dta_chip, ddr_chip, chip_genes, mean_depth, callable_cds_fraction |

Sample table includes specimens without detected CH/CHIP and unassessable specimens. Use the release manifest's prespecified representative-sample rule for participant-level analyses.

| Phenotype column | Definition |
|---|---|
| ch_detected | true / false / null (unassessable) |
| chip_status | detected_eligible, detected_excluded, detected_eligibility_unknown, not_detected, or unassessable |
| n_chip_variants | Number of qualifying CH driver calls at VAF ≥2% before clinical eligibility exclusions |
| n_chip_genes | Number of distinct genes represented by those qualifying calls |
| max_chip_vaf | Maximum qualifying variant VAF; null if no qualifying call or unassessable |
| large_chip_ge10 | At least one qualifying variant at VAF ≥0.10 |
| dta_chip | Qualifying driver in DNMT3A, TET2 or ASXL1 |
| ddr_chip | Qualifying driver in the versioned DDR CH gene set specified in gene_list.tsv |
| chip_genes | List of mutated CH driver genes |

Set counts to zero and detection flags to false only for assessable specimens with no qualifying detected calls; use null/unassessable as appropriate for inadequate data. Even adequate WES does not exclude small clones below its detection limit.

### 4. QC and callability

| Table | One row per | Contents |
|---|---|---|
| qc/samples.parquet | Sample | person_id, sample_id, freeze, batch, sample_qc_pass, sample_qc_flags, contamination, mean_depth, median_depth, pct_ge_20x, pct_ge_30x, pct_ge_50x, pct_ge_75x, pct_ge_100x, n_raw_calls, n_candidate_calls, processing_status; existing PMBB QC where available |
| qc/sample_gene_coverage.parquet | Sample × gene | sample_id, gene, target_bp, mean_depth, pct_ge_20x, pct_ge_30x, pct_ge_50x, pct_ge_75x, pct_ge_100x; planned full-cohort extension of pilot |
| qc/cohort_gene_coverage.parquet | Gene × freeze or overall | gene, freeze, n_samples, full_cds_bp, target_bp, captured_cds_fraction, mean_depth, median_depth, pct_ge_20x, pct_ge_30x, pct_ge_50x, pct_ge_75x, pct_ge_100x |
| qc/locus_coverage.parquet | Candidate or hotspot variant × freeze or overall | variant_id, freeze, chrom, pos, ref, alt, callability_method, n_assessed, n_callable_ge20, n_callable_ge30, n_callable_ge50 |
| qc/locus_eligibility/ | Sample × locus or compact equivalent | Planned sample-level callable/depth resource permitting identification of locus-eligible noncarriers; record explicit missing/unassessable states |
| qc/filtering_summary.tsv | Processing stage × relevant stratum | stage, freeze, gene, variant_type, n_samples, n_calls, n_variants, n_hotspot_calls; overall and relevant stratified counts |

Depth-based callability uses documented read filters and a minimum locus depth of 20× for the primary summary, with additional 30×/50× strata. U2AF1 uses the rescue-specific depth metric. Appropriate allele/span coverage for indels is specified in the final callability definition. These measures do not establish the probability of correctly discovering a variant; observed VAF, allele depth, mapping and caller-specific limitations affect sensitivity.

## Release format

```
Somatic/
├── metadata/
│   ├── README.md
│   ├── DOCUMENTATION.md
│   ├── data_dictionary.tsv
│   ├── release_manifest.tsv
│   ├── pipeline_versions.yaml
│   └── gene_list.tsv
├── resources/
│   ├── calling_regions.bed
│   ├── shared_capture_cds.bed
│   ├── reportable_regions.bed
│   └── whitelist/
│       └── [pinned lists and rules]
├── raw_vcf/
│   └── {freeze}/{batch}/
│       ├── {prefix}.{sample_id}.mutect2.vcf.gz
│       └── {prefix}.{sample_id}.mutect2.vcf.gz.tbi
├── raw_u2af1/
│   └── {prefix}.hotspot_pileups.parquet
├── somatic/
│   ├── candidates/
│   │   └── chr={N}/part-{batch}.parquet
│   ├── curated/
│   │   └── chr={N}/part-{batch}.parquet
│   ├── annotations.parquet
│   ├── variant_summary.parquet
│   ├── variant_freeze_summary.parquet
│   └── review_decisions.parquet
├── chip/
│   ├── calls.parquet
│   ├── variants.parquet
│   └── samples.parquet
└── qc/
    ├── samples.parquet
    ├── sample_gene_coverage.parquet
    ├── cohort_gene_coverage.parquet
    ├── locus_coverage.parquet
    ├── locus_eligibility/
    └── filtering_summary.tsv
```

Use TBI or CSI indexing as appropriate. Chromosome partitions and batch part files avoid excessively large aggregate call tables. The release manifest records the file layout, version, representative specimen per analysis and processing/QC status. Internal TSV/CSV intermediates are not required delivery components. Planned callability and full-cohort per-gene outputs must be confirmed before publication; if unavailable, disclose the missing resource and do not publish denominators inferred only from detected carriers.

## Which data should I use?

| Research question | Recommended resource |
|---|---|
| Inspect original Mutect2 evidence or change QC cutoffs | Raw VCFs; dedicated U2AF1 rescue evidence for the rescue locus |
| Identify variants using alternative functional or artifact filters | Somatic candidates joined to annotations and cohort summaries |
| Study functionally prioritized curated somatic variants | Somatic curated |
| Study CH drivers and research CHIP status | CHIP calls, variants and samples |
| Compare detection frequency or define eligible noncarriers | QC locus eligibility and coverage, together with the relevant call set |

This is a tumor-only, targeted WES research resource, not a clinical assay. No detected call does not mean homozygous reference, no CH, or no somatic alteration. Use locus/sample eligibility and the resource's validated technical limitations when making carrier/noncarrier comparisons.
