# ========================
# PMBB COVERAGE QC: BATCH (FREEZE) DIFFERENCES
# Inputs: aggregate output of somatic/scripts/0_qc_coverage_pilot.sh + the QC manifest (Freeze = col 3)
#   1. per sample : mean depth and % target >= Nx by Freeze
#   2. per gene   : mean depth per sample, by Freeze (genes ordered by overall median)
#   3. per gene   : same, normalized to each sample's overall mean depth
#                   -> removes "this batch is just sequenced deeper"; what is left is gene-specific
#                      (capture / GC) differences between batches
#   4. per gene   : log2(Freeze median / all-sample median) of normalized depth, outliers labelled
# ========================
library(here)
library(data.table)
library(dplyr)
library(ggplot2)
library(ggrepel)

qc_dir   <- here("Projects", "00-pmbb", "somatic", "qc", "coverage_pilot")
manifest <- here("Projects", "00-pmbb", "somatic", "input", "20261214_brad_manifest.tsv")
plot_dir <- here("Projects", "00-pmbb", "somatic", "figures", "qc")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
date_tag <- "20261215"

LOG2_FLAG <- 0.5   # label genes whose Freeze median is >= ~1.4x off the all-sample median

# ---- data ----
freeze <- read.delim(manifest, header = FALSE, comment.char = "#",
                     col.names = c("sample", "cram", "Freeze"), colClasses = "character") |>
  select(sample, Freeze) |>
  mutate(Freeze = if_else(is.na(Freeze) | Freeze == "", "NA", Freeze))

smry <- read_tsv(file.path(qc_dir, "all_samples.summary.tsv")) |>
  left_join(freeze, by = "sample")

gene <- fread(file.path(qc_dir, "all_samples.per_gene.tsv")) |>
  left_join(freeze, by = "sample") |>
  left_join(select(smry, sample, sample_mean_depth = mean_depth), by = "sample") |>
  # normalizes using mean sample length
  mutate(norm_depth = mean_depth / sample_mean_depth)

table(smry$Freeze, useNA = "ifany")
cat("samples with per-gene output:", n_distinct(gene$sample), " genes:", n_distinct(gene$gene), "\n")

pct_cols <- grep("^pct_ge_", names(smry), value = TRUE)

# genes ordered by overall median depth (lowest at the bottom of the plot)
gene_order <- gene |> group_by(gene) |> summarise(m = median(mean_depth)) |> arrange(m) |> pull(gene)
gene <- gene |> mutate(gene = factor(gene, levels = gene_order))

n_genes  <- length(gene_order)
n_freeze <- n_distinct(gene$Freeze)
tall     <- max(8, n_genes * 0.03 * (n_freeze + 1))   # inches; one row per gene

# Freeze 1 Freeze 2 Freeze 3 
# 1        3       63 

# ---- 1. per sample ----
# runtime 
summary(smry$mosdepth_sec)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 44.18   69.64   72.87   72.96   77.82   90.03 

summary(smry$mean_depth)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 34.35   46.15   51.85   51.98   56.94   72.84 

summary(smry$median_depth)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 34.00   45.50   51.00   51.24   56.00   72.00 

smry_long <- smry |>
  select(sample, Freeze, mean_depth, all_of(pct_cols)) |>
  tidyr::pivot_longer(-c(sample, Freeze), names_to = "metric") |>
  mutate(metric = factor(metric, levels = c("mean_depth", pct_cols))) |> 
  filter(metric != "mean_depth")

# % by coverage (all metrics in one plot)
p1 <- ggplot(smry_long, aes(x = metric, y = value, colour = metric)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  labs(x = NULL, y = "coverage %", title = "Per-sample coverage over CDS targets") +
  theme_bw() + theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(plot_dir, paste0(date_tag, "_sample_coverage.pdf")), p1, width = 6, height = 4)

# % by coverage, stratified by freeze
p1 <- ggplot(smry_long, aes(Freeze, value, colour = Freeze)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  facet_wrap(~metric, nrow = 1) +
  labs(x = NULL, y = NULL, title = "Per-sample coverage over CDS targets, by Freeze") +
  theme_bw() + theme(legend.position = "none")
ggsave(file.path(plot_dir, paste0(date_tag, "_sample_coverage_by_freeze.pdf")), p1, width = 1.5 * (length(pct_cols) + 1), height = 4)

# mean depth histogram with MAD-based outlier cutoff
mad_cutoff <- median(smry$mean_depth) - 3 * mad(smry$mean_depth)
p_hist <- ggplot(smry, aes(mean_depth)) +
  geom_histogram(bins = 20, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = mad_cutoff, linetype = 2, colour = "red", size = 1) +
  labs(x = "mean depth", y = "count",
       title = paste0("Mean depth distribution (MAD outlier cutoff = ", round(mad_cutoff, 2), ")")) +
  theme_bw()
ggsave(file.path(plot_dir, paste0(date_tag, "_mean_depth_histogram.pdf")), p_hist, width = 6, height = 4)

# ---- 2/3. per gene, raw and normalized ----
gene_box <- function(y, xlab, title, ref = NULL) {
  ggplot(gene, aes(x = .data[[y]], y = gene, fill = Freeze)) +
    { if (!is.null(ref)) geom_vline(xintercept = ref, linetype = 2, colour = "grey50") } +
    geom_boxplot(outlier.size = 0.3, linewidth = 0.2, position = position_dodge(preserve = "single")) +
    labs(x = xlab, y = NULL, title = title) +
    theme_bw() +
    theme(axis.text.y = element_text(size = 5), legend.position = "top")
}
ggsave(file.path(plot_dir, paste0(date_tag, "_gene_depth_by_freeze.pdf")),
       gene_box("mean_depth", "mean depth", "Per-gene mean depth per sample, by Freeze"),
       width = 8, height = tall, limitsize = FALSE)
ggsave(file.path(plot_dir, paste0(date_tag, "_gene_norm_depth_by_freeze.pdf")),
       gene_box("norm_depth", "gene mean depth / sample mean depth",
                "Per-gene depth relative to the sample's overall depth, by Freeze", ref = 1),
       width = 8, height = tall, limitsize = FALSE)

# ---- 4. gene-specific batch shift ----
# shift <- gene |>
#   group_by(gene) |> mutate(all_med = median(norm_depth, na.rm = TRUE)) |>
#   group_by(gene, Freeze, all_med) |>
#   summarise(n = n(), freeze_med = median(norm_depth, na.rm = TRUE), .groups = "drop") |>
#   mutate(log2_shift = log2(freeze_med / all_med))
# 
# p4 <- ggplot(shift, aes(gene, log2_shift, colour = Freeze)) +
#   geom_hline(yintercept = c(-LOG2_FLAG, 0, LOG2_FLAG), linetype = c(2, 1, 2), colour = "grey60") +
#   geom_point(size = 1, position = position_dodge(width = 0.6)) +
#   geom_text_repel(data = filter(shift, abs(log2_shift) >= LOG2_FLAG), aes(label = gene),
#                   position = position_dodge(width = 0.6), size = 2.5, max.overlaps = 30, show.legend = FALSE) +
#   labs(x = "gene (ordered by overall median depth)", y = "log2(Freeze median / all-sample median)",
#        title = "Gene-specific depth shift by Freeze (normalized depth)") +
#   theme_bw() +
#   theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top")
# ggsave(file.path(plot_dir, paste0(date_tag, "_gene_shift_by_freeze.pdf")), p4, width = 11, height = 5)
# 
# flagged <- shift |> filter(abs(log2_shift) >= LOG2_FLAG) |> arrange(desc(abs(log2_shift)))
# fwrite(shift, file.path(plot_dir, paste0(date_tag, "_gene_shift_by_freeze.tsv")), sep = "\t")
# cat("gene x Freeze with |log2 shift| >=", LOG2_FLAG, ":", nrow(flagged), "\n")
# print(flagged)

