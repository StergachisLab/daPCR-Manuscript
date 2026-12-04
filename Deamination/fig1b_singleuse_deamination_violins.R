# Figure 1b: per-read DddA deamination rate for single-use DddA replicates.
#
# Rates are the threshold-free, BAM-derived rates from bam_deamination_comparison.py;
# reads with no C->T / G->A mismatches are plotted as 0%.
#   left:  the five 1.6 nM replicates
#   right: all 15 replicates pooled by DddA concentration (1, 1.6, 2 nM)
# Dashed lines mark 1.5% and 5%; black bars mark medians.
#
# Usage: Rscript fig1b_singleuse_deamination_violins.R [results_dir] [out_dir]
#   results_dir: DAF-QC-SMK results directory containing the SingleUse_* samples,
#                after running run_bam_comparison.sh on each (default: results)

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "results"
out_dir <- if (length(args) >= 2) args[2] else "figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

condition_palette <- c("1 nM" = "#F4B6A8", "1.6 nM" = "#D95D41", "2 nM" = "#7F1D1D")
concentration_ids <- c("1 nM" = "1nM", "1.6 nM" = "1.6nM", "2 nM" = "2nM")

samples <- expand_grid(condition = names(concentration_ids), replicate = 1:5) |>
  mutate(sample = sprintf("SingleUse_%s_r%d_v2.3", concentration_ids[condition], replicate))

read_comparison <- function(sample) {
  path <- file.path(results_dir, sample, "qc", "reads", paste0(sample, ".bam_deamination_comparison.tbl.gz"))
  read_tsv(path, col_select = bam_all_deam_rate, col_types = cols(.default = "c"), progress = FALSE) |>
    mutate(
      bam_all_deam_rate = as.numeric(bam_all_deam_rate),
      rate_pct = if_else(is.na(bam_all_deam_rate), 0, bam_all_deam_rate * 100)
    )
}

reads <- samples |>
  mutate(data = map(sample, read_comparison)) |>
  unnest(data)

median_by <- function(df, group_col) {
  df |>
    group_by({{ group_col }}) |>
    summarise(median_rate_pct = median(rate_pct), .groups = "drop")
}

# Left: 1.6 nM replicates
reads_1p6 <- reads |>
  filter(condition == "1.6 nM") |>
  mutate(replicate = factor(paste0("1.6 nM r", replicate), levels = paste0("1.6 nM r", 1:5)))
median_1p6 <- median_by(reads_1p6, replicate)

plot_1p6 <- ggplot(reads_1p6, aes(x = replicate, y = rate_pct)) +
  geom_violin(fill = "#D95D41", alpha = 0.7, trim = FALSE, scale = "width", color = "grey20", linewidth = 0.35) +
  geom_crossbar(
    data = median_1p6,
    aes(x = replicate, y = median_rate_pct, ymin = median_rate_pct, ymax = median_rate_pct),
    inherit.aes = FALSE, width = 0.55, linewidth = 0.35, color = "black"
  ) +
  geom_hline(yintercept = c(1.5, 5), linetype = "dashed", linewidth = 0.6, color = "#9E2A2B") +
  labs(x = "1.6 nM replicates", y = "BAM-derived deamination rate per read (%)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave(file.path(out_dir, "singleUse_1p6nM_bam_derived_all_reads_violin.pdf"),
       plot_1p6, width = 9.5, height = 6, device = cairo_pdf)

# Right: all replicates pooled by concentration
reads_by_condition <- reads |>
  mutate(condition = factor(condition, levels = names(concentration_ids)))
median_by_condition <- median_by(reads_by_condition, condition)

plot_by_condition <- ggplot(reads_by_condition, aes(x = condition, y = rate_pct, fill = condition)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.7, color = "grey20", linewidth = 0.35) +
  geom_crossbar(
    data = median_by_condition,
    aes(x = condition, y = median_rate_pct, ymin = median_rate_pct, ymax = median_rate_pct),
    inherit.aes = FALSE, width = 0.45, linewidth = 0.35, color = "black"
  ) +
  geom_hline(yintercept = c(1.5, 5), linetype = "dashed", linewidth = 0.6, color = "#9E2A2B") +
  scale_fill_manual(values = condition_palette, drop = FALSE) +
  labs(x = NULL, y = "BAM-derived deamination rate per read (%)", fill = "Condition") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right")

ggsave(file.path(out_dir, "singleUse_by_condition_bam_derived_all_reads_violin.pdf"),
       plot_by_condition, width = 8.5, height = 6, device = cairo_pdf)
