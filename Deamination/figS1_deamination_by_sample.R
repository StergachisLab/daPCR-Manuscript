# Supplementary Figures 1a, 1b, 1d: per-sample DddA deamination rate and
# full-length read fraction for one DAF-QC-SMK run.
#
#   deamination_rate_by_sample_inclusive.pdf  (S1a: inhibitor test; S1d: water titration)
#     Per-read deamination rate (all_deam_rate) from DAF-QC-SMK. Reads without an
#     assigned strand (CT/GA) and without a rate are plotted as 0%.
#     Dashed lines mark 1.5% and 5%.
#   full_length_fraction_by_sample.pdf        (S1b: inhibitor test)
#     Full-length reads / total fibers, summed over targets, per sample.
#
# Usage: Rscript figS1_deamination_by_sample.R <results_dir> [out_dir] [experiment_name]
#   results_dir:     DAF-QC-SMK results directory (results/<sample>/qc/reads/...)
#   experiment_name: used in plot titles (default: name of the folder containing results_dir)

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript figS1_deamination_by_sample.R <results_dir> [out_dir] [experiment_name]")
results_dir <- args[1]
out_dir <- if (length(args) >= 2) args[2] else "figures"
experiment_name <- if (length(args) >= 3) args[3] else basename(dirname(normalizePath(results_dir)))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

metric_files <- sort(list.files(
  results_dir,
  pattern = "\\.detailed_seq_metrics\\.reads\\.tbl(\\.gz)?$",
  recursive = TRUE,
  full.names = TRUE
))
if (length(metric_files) == 0) stop("No detailed_seq_metrics.reads.tbl(.gz) files found in ", results_dir)

# Samples are ordered by their leading number (if any), then by name.
sample_info <- tibble(metric_file = metric_files) |>
  mutate(
    sample = basename(dirname(dirname(dirname(metric_file)))),
    sample_label = str_replace_all(sample, "_", " "),
    sample_order = suppressWarnings(as.integer(str_extract(sample, "^[0-9]+"))),
    summary_file = sub("\\.detailed_seq_metrics\\.reads\\.tbl(\\.gz)?$", ".summary_targeting_metrics.tbl", metric_file)
  )

sample_levels <- sample_info |>
  distinct(sample_label, sample_order) |>
  arrange(sample_order, sample_label) |>
  pull(sample_label) |>
  unique()

plot_palette <- setNames(scales::hue_pal()(length(sample_levels)), sample_levels)
plot_width <- max(9, 0.9 * length(sample_levels))

# Per-read deamination rate
reads <- sample_info |>
  mutate(data = map(metric_file, ~ read_tsv(
    .x, col_select = c(strand, all_deam_rate), col_types = cols(.default = "c"), progress = FALSE
  ))) |>
  select(sample_label, data) |>
  unnest(data) |>
  mutate(
    all_deam_rate = as.numeric(all_deam_rate),
    rate_pct = case_when(
      !(strand %in% c("CT", "GA")) & is.na(all_deam_rate) ~ 0,
      TRUE ~ all_deam_rate * 100
    ),
    sample_label = factor(sample_label, levels = sample_levels)
  ) |>
  filter(!is.na(rate_pct))

inclusive_plot <- ggplot(reads, aes(x = sample_label, y = rate_pct, fill = sample_label)) +
  geom_boxplot(width = 0.7, outlier.size = 0.5, alpha = 0.9, color = "grey20") +
  geom_hline(yintercept = c(1.5, 5), linetype = "dashed", linewidth = 0.6, color = "#9E2A2B") +
  scale_fill_manual(values = plot_palette, drop = FALSE) +
  labs(
    x = "Sample / condition",
    y = "Deamination rate per read (%)",
    fill = NULL,
    title = experiment_name
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave(file.path(out_dir, "deamination_rate_by_sample_inclusive.pdf"),
       inclusive_plot, width = plot_width, height = 6.2, device = cairo_pdf)

# Full-length read fraction
read_full_length_fraction <- function(path) {
  targets <- read_tsv(path, show_col_types = FALSE, progress = FALSE)
  full_length <- sum(as.numeric(targets[["#_full_length_reads"]]), na.rm = TRUE)
  total_fibers <- sum(as.numeric(targets[["total_fibers in bam(primary+unmapped)"]]), na.rm = TRUE)
  if (total_fibers > 0) full_length / total_fibers else NA_real_
}

targeting <- sample_info |>
  mutate(
    full_length_fraction = map_dbl(summary_file, read_full_length_fraction),
    sample_label = factor(sample_label, levels = sample_levels)
  )

full_length_fraction_plot <- ggplot(targeting, aes(x = sample_label, y = full_length_fraction, fill = sample_label)) +
  geom_col(width = 0.72, color = "grey20", alpha = 0.9, na.rm = TRUE) +
  scale_fill_manual(values = plot_palette, drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1), limits = c(0, 1)) +
  labs(
    x = "Sample / condition",
    y = "# full-length reads / total fibers",
    fill = NULL,
    title = experiment_name
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave(file.path(out_dir, "full_length_fraction_by_sample.pdf"),
       full_length_fraction_plot, width = plot_width, height = 5.8, device = cairo_pdf)
