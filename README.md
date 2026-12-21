# PMBB somatic + CHIP pipeline

Workflow for calling somatic SNVs and small indels from whole-exome sequencing (WES) CRAMs, curating functionally relevant somatic variants, and characterizing clonal hematopoiesis (CH) in the Penn Medicine BioBank (PMBB).

- Cohort: 70,925 WES samples (confirm the number of unique eligible participants for the release).
- Target: 192 genes (CH and rheumatology-associated genes).

## Layout

```
config/      one YAML per rule; release-specific thresholds and resource versions
rules/       Snakemake rule files
scripts/     helper scripts
whitelist/   versioned somatic gene lists, hotspot lists and gene-specific rules
```

Use a manifest linking person_id, sample_id, freeze, batch, CRAM.

## 0. QC assessment

### 0a. BED file construction (`0a_prep_bed.sh`)

1. Extract gene bodies and coding sequences (CDS) for the 192 genes from GENCODE v50.
2. Intersect with the shared capture targets of the IDT xGen and Twist Comprehensive Exome panels.
3. Create:
   - `{prefix}.cds.capture.pad0.bed`: CDS intersected with shared capture targets, w/o padding, for coverage and reporting intervals. 
   - `{prefix}.gene_body.capture.pad100.bed`: gene bodies intersected with shared capture targets, padded by 100 bp for Mutect2 calling. Merge overlaps and avoid duplicate interval padding in Mutect2.
4. Calculate per-gene CDS and gene-body overlap with the capture design. Merge within each gene and across genes for cohort-wide coverage calculations. 

### Sample QC metrics

| QC | Tool | Description / status |
|---|---|---|
| Genetic sex concordance | Existing PMBB QC | Reuse|
| Exome coverage | Existing PMBB QC | Reuse, 80% at >20× |
| Contamination | Existing PMBB QC | Reuse, ≥5% flag |
| Duplicate fraction | Existing PMBB QC | Reuse |
| Sample identity and duplication | Existing PMBB QC / manifest | Reuse |
| CRAM integrity | `samtools quickcheck` | Basic header/EOF integrity check; validate reference compatibility, index and readability separately |
| Target coverage | `mosdepth` | Mean, median and depth-threshold coverage of the shared CDS regions |
| Mapped / properly paired fraction | `flagstat` or existing QC | Reuse |
| Median insert size | `Picard CollectInsertSizeMetrics` | Optional |

### 0b. Coverage assessment (`0b_coverage.sh`; entire cohort)

Calculate mean depth, median depth and percentage of bases at ≥20×, 30×, 50×, 75× and 100× over `{prefix}.cds.capture.pad0.bed` per sample using mosdepth.

- Exclude alignments with mapping quality (MAPQ) <20 and unmapped, secondary, supplementary, QC-failed and duplicate reads with flag mask 3844. This approximates Mutect2 read filters but doesn't reproduce its base-quality, assembly or allele-informative read criteria.
- Calculate cohort-wide means and threshold fractions over merged, nonoverlapping target bases. Calculate the median over target-base depths. 

Per-sample calculation, submitted through LSF arrays in manifest chunks, then aggregated after all jobs complete.

### 0c. Coverage pilot (`0c_coverage_pilot.sh`, `0c_coverage_plots.R`)

Extend sample-level metrics to evaluate per-gene coverage, per-freeze differences and mosdepth runtime.

Pilot outputs:

- `all_samples.summary.tsv`: sample_id, mean_depth, median_depth, mosdepth_sec, pct_ge_20x/30x/50x/75x/100x.
- `all_samples.per_gene.tsv`: sample_id × gene, mean_depth and depth-threshold fractions.
- `per_gene.cohort.tsv`: gene × freeze (plus overall), n_samples, target_bp and depth summaries.

Plot overall and freeze-stratified coverage, absolute per-gene depth and per-gene depth normalized to sample mean. Use normalized depth for diagnosing relative capture performance, not for determining whether a site has sufficient absolute sequencing depth.

> Extend per-sample/per-gene coverage to the full cohort for the planned release if pilot throughput and storage are acceptable.

## 1. Somatic variant calling

### 1a. Mutect2 (`1a_mutect2.smk`)

Follow GATK somatic short-variant best practices in tumor-only mode.

**Panel of normals (PoN).** Sample selection, technical representation, sample counts and PoN construction parameters are specified in the separate PoN documentation. Use normal tumor-only Mutect2 discovery callsets for GenomicsDBImport and CreateSomaticPanelOfNormals. 

**Calling.** Mutect2 assembles reads in active regions and evaluates candidate SNVs and small indels using read likelihoods; the gnomAD germline resource and PoN supply additional evidence for germline and artifact handling. TLOD represents the tumor log-odds evidence for the alternate allele; it does not itself establish acquired rather than germline origin. 

**Orientation artifact model.** Collect F1R2/F2R1 allele-support annotations and the F1R2 metrics used by LearnReadOrientationModel. The latter estimates sample-specific orientation artifact priors, such as those associated with oxidative damage or deamination. Read orientation is distinct from forward/reverse strand support.

**Contamination.** Run GetPileupSummaries at suitable common SNPs and CalculateContamination to estimate cross-sample contamination and generate the segmentation file. Gather contamination estimates into the sample QC table.

**Filtering.** Run FilterMutectCalls with the corresponding Mutect2 stats, contamination table, segmentation and orientation priors. Keep all emitted records and their FILTER/allele-specific annotations; do not restrict the output to Mutect2 PASS.

### 1b. U2AF1 realignment rescue (`1b_u2af1.smk`)

A false duplication of the U2AF1 locus (chr21:43092356-43108170) was duplicated to on the p-arm of chr21 (chr21:6484023-6499848) in GRCh38, resulting in reads split between the two loci. Standard Mutect2 calling misses most of these reads due to the low mapping quality scores. Inspired by FixItFelix (Behera et al. 2023), we implemented a realignment version restricted to this U2AF1 loci (`scripts/1b_realign_u2af1.sh`). 

1. Prepare a version of the GRCh38 reference genome masking the duplicate U2AF1 region (`GRCh38_full_analysis_set_plus_decoy_hla.u2af1_mask.fa`). One-time; recorded in `scripts/1b_prep_masked_ref.sh`: replace the false duplicate (chr21:6484023-6499848) with N (`scripts/1b_mask_reference.py`), then `samtools faidx` and `bwa index`. Contig names and lengths are unchanged, so Mutect2 calls against the original reference.
2. Extract all primary reads at the true and duplicate  loci, including those with MAPQ 0, with their mates (`samtools view -P`).
3. Convert to paired FASTQ and realign with `bwa mem` to the masked GRCh38. 
4. `samtools fixmate`, sort, `markdup`, index.
5. Call Mutect2 over the true locus, then FilterMutectCalls reusing the sample's contamination table, tumor segmentation and orientation priors. 

The output `u2af1/realign/{sample}.u2af1.filtered.vcf.gz` goes through the same step 2 normalization and SEQ_QC as the main calls and replaces all main-run Mutect2 calls in both U2AF1 regions.

## 2. Lightly filtered somatic variants (`2_filter.smk`)

### Normalization and allelic fraction

For each per-sample Mutect2 VCF:

1. Retain the original Mutect2's FORMAT/AF, FORMAT/AD and FORMAT/DP. Before splitting multiallelic records, calculate FORMAT/VAF for each ALT as its AD divided by the sum of all original allele depths (REF + all ALTs). Retain FORMAT/TOTAL_AD (sum of original AD). If required counts are missing or TOTAL_AD is zero, set VAF to missing.
2. Normalize and split multiallelic records with `bcftools norm`. Retain the original record/allele index (e.g., `--old-rec-tag ORIG`). Test that allele-specific AF, VAF, AD, F1R2, F2R1 and Mutect2 allele-specific filters are assigned to the correct ALT. Do not redistribute other ALT reads into REF_AD.
3. Set `variant_id` (VCF ID; variant_id in aggregate tables) to `chr_pos_ref_alt` using normalized GRCh38 coordinates and alleles. Preserve the original caller FILTER/status, noting that the record-level FILTER may not reflect every individual ALT at an originally multiallelic site. Retain and correctly parse the allele-specific status when available.

```vcf
##FORMAT=<ID=VAF,Number=A,Type=Float,Description="ALT AD divided by sum of all original allelic depths before multiallelic splitting">
##FORMAT=<ID=TOTAL_AD,Number=1,Type=Integer,Description="Sum of original REF and all ALT allelic depths">
##INFO=<ID=SEQ_QC,Number=.,Type=String,Description="PMBB baseline sequence QC status: PASS or failed criteria">
```

> Mutect2 AF is an estimated allele fraction. The directly calculated VAF for biallelic records is ALT_AD/(REF_AD + ALT_AD), and for multiallelic records is ALT_AD/TOTAL_AD. DP is retained separately and need not equal TOTAL_AD.

### Baseline sequence QC 

Preserve the original Mutect2 FILTER column. Add INFO/SEQ_QC after normalization; record PASS only when all applicable baseline requirements are met.

| INFO/SEQ_QC flag | Failure criterion |
|---|---|
| LowDP20 | FORMAT/DP <20 |
| LowAD3 | AD for the specific ALT <3 |
| LowVAF | Calculated VAF <0.02 |
| ReadOrientation | F1R2_alt <1 OR F2R1_alt <1 |
| Missing | Required AF, DP, AD, VAF or allele-specific F1R2/F2R1 evidence is missing or invalid |

Flags are cumulative: Missing is reported alongside any threshold failures measurable from the available values (e.g., `Missing,LowAD3`).

> The final curated/CHIP AD threshold can be stricter after pilot assessment.

U2AF1 realigned calls are Mutect2 calls and get the same normalization and SEQ_QC. In the candidate table they replace all main-run Mutect2 calls in the true and false-duplicate U2AF1 regions (`source` = `u2af1_realign`).

Outputs:

- `raw_vcf/{freeze}/{batch}/{prefix}.{sample_id}.mutect2.vcf.gz` and index: normalized, lightly flagged VCF of all emitted Mutect2 records, including failed calls.
- `raw_u2af1/{prefix}.{sample_id}.u2af1.vcf.gz` and index: normalized, lightly flagged VCF of the U2AF1 realigned Mutect2 calls.
- `somatic/candidates/chr={N}/part-{batch}.parquet`: one row per sample × variant passing applicable baseline sequence QC in sample-QC-eligible specimens. Keep Mutect2 FILTER/allele-specific status and all sequencing evidence; no requirement for Mutect2 PASS; U2AF1 calls from the realigned VCFs only.

The candidate table is not restricted by any flag. Retain failed-call counts from the raw outputs for QC summaries.

## 3. Annotation (`3_annotate.smk`)

- Process sample VCFs in batches of approximately 1,000. Collect unique normalized variant IDs/alleles from the candidate tables (which include U2AF1 realigned calls), deduplicate across batches and create a sites-only VCF.
- Annotate all unique emitted variants in the target calling resource; remove padding/out-of-scope annotations and input to a separate file. 
- Run VEP 116 once per unique allele with the matching GRCh38 cache/resources. 
   - VEP plugins/resources: CADD, REVEL, SpliceAI, AlphaMissense, MaveDB, LOFTEE, UTRAnnotator and NMD. 
- `--flag_pick_allele_gene`: Retain all transcript consequences, but flags one selected consequence per variant allele and per gene in specified [order](https://jun2026.archive.ensembl.org/info/docs/tools/vep/script/vep_other.html#pick). 
- Annotate OncoKB somatic oncogenicity via the API in a tumor-type-agnostic manner, caching unique queries.

`3_vep_vcf_parser.py` flattens annotations to one row per consequence, keeps target genes and MANE Select / MANE Plus Clinical / PICK consequences, renames columns to lowercase snake_case per `input/vep_column_mapping.tsv` (editable; `keep = no` drops a column; blank `old_name` = derived column) and adds `spliceai_ds_max` and `gnomade_max_af` (max gnomAD exome AF across AFR, AMR, EAS, NFE, SAS).

Output: `annotate/annotations.tsv.gz`, genome-wide (per-chromosome tables in `annotate/annotations/`); one row per variant × retained consequence (MANE Select / MANE Plus Clinical / PICK) with OncoKB columns.

## 4. Annotation-based prioritization (`4_prioritize.smk`)

Performed on the unique variant annotations; does not remove sites or calls from the general candidate resource.

### 4a. Functional significance prioritization (`4a_functional.py`)

| Step | Criteria |
|---|---|
| Target gene | In target gene |
| Protein-coding | `BIOTYPE == protein_coding`|
| Transcript eligibility | MANE Select or MANE Plus Clinical |
| Population frequency | gnomAD maximum AF across prespecified main genetic ancestry group |

| Tier | Name | Rule (assign in order: 1, 4, 2, 3) |
|---|---|---|
| 1 | Classified functional relevance | At least one of ClinVar germline P/LP, AutoGVP P/LP, OncoKB somatic oncogenic/likely oncogenic |
| 4 | Benign evidence | Not Tier 1; ClinVar or AutoGVP B/LB|
| 2 | Predicted functional impact | Not Tier 1/4; LOFTEE HC, AlphaMissense likely pathogenic, or maximum SpliceAI delta score ≥0.5 |
| 3 | Other / uncertain | Does not meet the other tier definitions |


### 4b. Disease-specific driver evidence (`4b_chip_whitelist.py`)

Compare variants with the pinned lists and gene-specific rules in `whitelist/`. Use the transcript accession/version appropriate for protein-level rules and preserve all matching rules.

| Flag | Meaning |
|---|---|
| ch_mis | Matches CH missense whitelist |
| ch_lof | Matches gene-specific CH loss-of-function criteria (e.g., eligible nonsense/frameshift) |
| ch_splice | Matches CH splice criteria |
| ch_exception | Matches a gene-specific CH exception |
| ch_rule | List of matching rule identifiers |
| ch_manualreview | Candidate requires CH manual review |
| rh_mis | Matches rheumatology-associated missense whitelist |
| whitelist | Meets any of the prior flags |

A functional_candidate is one whose functional_tier is 1/2 OR has a disease-specific whitelist match. A manual-review flag alone is not a positive driver match.

Output: `{prefix}.functional_candidate_annotations.tsv` (intermediate functional subset for downstream curation). 

## 5. Germline assessment (`5_germline.py`)

Evaluate potential germline origin using allelic balance, population frequency, Mutect2 evidence and existing PMBB germline genotypes where available. Join gnomAD/variant annotations by normalized `variant_id` and PMBB germline genotype evidence by sample/person and normalized allele.

Apply this assessment to all baseline sequence-QC-passing candidates, not only the functional subset.

For applicable original biallelic calls in diploid regions with reliable integer counts, perform a one-sided exact binomial test:

```r
binom.test(
    x = ALT_AD,
    n = REF_AD + ALT_AD,
    p = 0.5,
    alternative = "less"
)$p.value
```

A small p-value supports an allele fraction below 0.5. A nonsignificant p-value is compatible with heterozygous germline origin, but is not proof of germline origin. The denominator is allelic depth, not DP. Do not apply this test to non-diploid loci or ambiguous original multiallelic records with competing ALT support; record those tests as not assessable.

| Flag/metric | Level | Rule |
|---|---|---|
| germline_binom_p | Call | One-sided binomial p-value; null if not assessable |
| germline_binom | Call | Binomial p ≥0.01 when testable |
| germline_m2 | Call | Mutect2 `germline` filter |
| germline_gnomad | Variant | Max ancestry-group gnomAD AF >0.005 |
| germline_vaf | Call | Calculated VAF >0.45 |
| germline_geno | Call | Corresponding ALT supported by available PMBB germline genotype |
| germline_flags | Call | List of positive germline evidence flags |
| flag_germline | Call | At least one positive germline evidence flag |

Distinguish false from null/not assessed; a negative or missing flag is not confirmation of acquired origin. 

PMBB genotypes derived from the same blood DNA may classify true large CH clones as heterozygous; treat concordance as supporting evidence. Retain ambiguous cases and allow a variant to be germline in one individual but somatic in another.

## 6. Cohort-level assessment

### 6a. Locus callability (planned full-cohort calculation)

Collect unique normalized candidate loci and prespecified CH hotspots. Obtain locus-specific usable depths across all QC-eligible samples, including noncarriers, using region-restricted depth extraction or a retained compressed depth resource. Include non-CDS candidate loci from the calling intervals, rather than deriving their denominators from CDS-only coverage.

- Primary depth eligibility: locus depth ≥20 with the documented MAPQ/read filters; use additional 30× and 50× thresholds for sensitivity assessment.
- Count coverage at the relevant allele/locus (including adequate anchor/span coverage for indels as defined by the final implementation).
- U2AF1 callability uses depth in the realigned U2AF1 BAM.
- Distinguish no coverage, inadequate coverage, missing assessment and adequate coverage without a detected variant.
- These are depth-based eligibility proxies, not a guarantee of variant detection, particularly at low VAF. At WES depth, a 2% clone often has insufficient ALT read support to be emitted.

Retain sample-level locus eligibility in a compact target-restricted format (e.g., compressed depth/eligibility masks or locus-partitioned data) so users can identify eligible controls. Aggregate overall and by freeze. Do not report carrier_freq or run a locus-specific association if the required denominator has not been calculated.

### 6b. Cohort summary (`6a_cohort_summary.py`)

Aggregate all QC-passing somatic candidates, not only functional candidates, across the cohort and separately for each sequencing freeze. 

| Metric | Description |
|---|---|
| variant_id | Normalized variant ID |
| n_raw_calls | Number of people with an emitted call before custom sequence QC in the selected sample set (includes rescue evidence where applicable) |
| n_carriers | Number of people with baseline-QC-passing calls AND meeting the same locus-depth eligibility used for n_callable |
| n_callable | Number of selected, sample-QC-eligible people meeting locus-specific depth requirements |
| carrier_freq | n_carriers/n_callable; null if denominator is zero or unavailable |
| median_vaf | Median carrier VAF |
| iqr_vaf | Interquartile range of carrier VAF |
| median_dp | Median carrier depth |
| median_ad | Median ALT depth |
| max_ad | Maximum ALT depth |
| frac_low_ad | Fraction of carriers with ALT_AD <5 (among baseline AD ≥3) |
| frac_m2_pass | Fraction of assessable carriers passing Mutect2 filters |
| frac_m2_pon | Fraction of assessable carriers with Mutect2 PoN flag |
| frac_germline_vaf | Fraction of carriers with VAF >0.45 |
| frac_germline_binom | Fraction of tested carriers with binomial p ≥0.01 |
| frac_germline_m2 | Fraction of assessable carriers with Mutect2 germline flag |
| frac_germline_geno | Fraction of genotyped carriers with a corresponding germline ALT |
| frac_germline_any | Fraction of carriers with at least one positive germline evidence flag |
| n_freezes_detected | Number of freezes with eligible detected carriers (overall summary) |
| n_freezes_callable | Number of freezes with eligible callable participants (overall summary) |

Carrier summaries use the same eligible detected-carrier set as n_carriers. Fractions with unavailable measurements use the assessable subset as the denominator; when no observations are assessable, report null. Use n_m2_pass_assessed, n_m2_pon_assessed, n_germline_vaf_assessed, n_germline_binom_assessed, n_germline_m2_assessed, n_germline_geno_assessed and n_germline_any_assessed for the corresponding evidence denominators. For germline_any, assessability means at least one germline evidence source was evaluable; absence of positive observed evidence is not proof of somatic origin. For allele-specific Mutect2 PASS and PoN summaries use the appropriate ALT status when available; do not treat U2AF1 rescue as Mutect2 PASS.

### 6c. Batch enrichment testing (`6c_batch_testing.R`)

- Screen recurrent candidates using carrier/noncarrier counts among eligible callable people in each freeze. Use a Fisher exact test where possible, and freeze-specific comparisons when warranted.
- For sufficiently recurrent variants, fit logistic regression/Firth logistic regression, with freeze as a categorical predictor and age at blood collection, sex, ancestry PCs and locus-specific depth as covariates. 
- Report freeze association and freeze-specific effect sizes
- Apply BH correction across variants within each prespecified test family. Record untestable variants as null rather than nonsignificant. Define the minimum carrier count, recurrence threshold and significance criteria explicitly in the release config.
- This is not an automatic exclusion; known hotspots can be recurrent and technical or clinical differences may explain freeze enrichment.

```r
carrier ~ freeze + sample_age + sex + PC1 + ... + PC10 + locus_depth
```

| Metric | Description |
|---|---|
| batch_p | Unadjusted freeze association p-value |
| batch_q | BH-adjusted unadjusted-test p-value |
| batch_p_adj | Covariate-adjusted freeze association p-value |
| batch_q_adj | BH-adjusted covariate-adjusted-test p-value |
| flag_batch | Significant freeze enrichment |
| flag_recurrent | Meets prespecified recurrence threshold overall or in a freeze |

Use the adjusted association as the primary test where estimable; document the policy for sparse variants for which it is not estimable. 

Outputs:

- `somatic/variant_summary.parquet`: one row per variant, including cohort-level associations and flags.
- `somatic/variant_freeze_summary.parquet`: one row per variant × freeze (including zero-carrier callable freezes).
- `qc/locus_coverage.parquet`: depth-based overall/by-freeze denominators at candidate and hotspot loci.
- `qc/locus_eligibility/`: planned compact sample-level depth/eligibility resource.

### 6d. CH age testing (`6d_chip_age_testing.R`)

Evaluate age association for CH-relevant variants with sufficient eligible carrier counts after initial germline-origin and technical review (exclude likely germline/artifactual calls). Use age at sample collection, adjusting for freeze/batch, sex, ancestry PCs and locus-specific depth. Use Firth logistic regression for sparse events/separation.

Record age_n_carriers, age_n_callable, age_or_10yr, age_ci_lower, age_ci_upper, age_p, age_q and age_status (positive, negative, not_significant or not_testable). Record known_hotspot and explicit exceptions. 

Lack of age association is not evidence that a rare mutation is an artifact; age is supportive CH evidence and is not a universal filter for non-CH somatic variants.

### 6e. Artifact and manual review

Combine germline, cohort-level, sequence-context, CH evidence and manual decisions. Distinguish variant-level systematic artifacts from individual call quality or origin. Record decisions, reason, scope (variant, sample × variant, or freeze-specific), reviewer and version; do not overwrite the underlying evidence.

- `somatic_artifact.csv`: internal variant-level review table.
- `somatic_calls.artifact.csv`: internal sample × variant review table joined to germline and variant evidence.

These are review/intermediate files, not the primary public-facing tables.

## 7. Final release (`7_finalize.py`)

Finalize separate resources (see DOCUMENTATION.md):

1. Raw, lightly flagged Mutect2 VCFs and dedicated U2AF1 hotspot evidence.
2. Broad somatic candidates passing baseline sequence QC, regardless of functional significance or Mutect2 PASS.
3. Curated functionally prioritized somatic calls: functional Tier 1/2 OR positive disease-specific whitelist, plus final technical and somatic-origin assessment. Exclude calls judged likely germline or artifactual; unresolved cases remain in candidates. Apply any additional AD/indel thresholds or documented exceptions determined by the pilot. 
4. Curated CH driver calls within the curated somatic set, with gene-specific rules and observed VAF ≥2%; provide the sample-level research CHIP phenotype in chip/samples.parquet (ch_detected, chip_status, n_chip_variants, n_chip_genes, max_chip_vaf, large_chip_ge10, dta_chip, ddr_chip, chip_genes), with hematologic_neoplasm_prior and unexplained_cytopenia documented separately.
5. Variant annotations, cohort statistics, review provenance and QC/callability resources, including somatic/review_decisions.parquet, qc/samples.parquet, qc/sample_gene_coverage.parquet, qc/cohort_gene_coverage.parquet, qc/locus_coverage.parquet, qc/locus_eligibility/ and qc/filtering_summary.tsv.

Use a single consistent release schema: bgzip/indexed per-sample VCFs, Parquet for cohort-wide tables (partition call tables by chromosome, with batch part files), and TSV/YAML/BED for manifests, compact reference tables and metadata. Intermediate TSV/CSV files are acceptable.

### Release naming convention

All aggregate column names use lowercase snake_case; original VCF field names and flag IDs are preserved. Use the same names in candidate, curated and CHIP call tables. Do not lowercase allele values, variant identifiers or caller filter values.

| VCF source | Aggregate column |
|---|---|
| CHROM, POS, REF, ALT | chrom, pos, ref, alt |
| FORMAT/DP | dp |
| FORMAT/AD (REF and selected ALT) | ref_ad, alt_ad |
| FORMAT/TOTAL_AD | total_ad |
| FORMAT/AF | mutect2_af |
| FORMAT/VAF | vaf |
| INFO/TLOD (selected ALT) | tlod |
| FORMAT/F1R2, FORMAT/F2R1 (selected ALT) | f1r2_alt, f2r1_alt |
| FILTER | mutect2_filter |
| Allele-specific Mutect2 filter evidence | mutect2_allele_filter |
| Applicable Mutect2 PASS status | mutect2_pass |
| INFO/SEQ_QC | sequence_qc_flags, sequence_qc_pass |

Retain person_id, sample_id, freeze, batch, variant_id, gene and call_method on each aggregate call. Germline and curation fields use the names in Sections 5–6, including artifact_flags, origin_status, curation_status and manual_review. The full release column lists, file paths and phenotype definitions are in DOCUMENTATION.md. Use vaf, mutect2_af and carrier_freq as 0–1 fractions, and pct_ge_*x as 0–100 percentages. Release VCF coordinates are 1-based; BED is 0-based, half-open.

## Method references

- [GATK Mutect2 somatic calling workflow](https://gatk.broadinstitute.org/hc/en-us/articles/360035531132--How-to-Call-somatic-mutations-using-GATK4-Mutect2)
- [Vlasschaert et al., A practical approach to curate clonal hematopoiesis of indeterminate potential in human genetic data sets](https://pmc.ncbi.nlm.nih.gov/articles/PMC10273159/)
