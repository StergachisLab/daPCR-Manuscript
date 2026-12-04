# Supplementary Figure 1c: per-read DddA deamination rate by sample for the
# reaction-condition batch test (PIK3CA exon 9 / exon 20 amplicons).
#
# Rates are the threshold-free, BAM-derived rates from bam_deamination_comparison.py;
# reads with no C->T / G->A mismatches are plotted as 0%. Dashed lines mark 1.5% and 5%.
#
# Usage: Rscript figS1c_condition_batch_deamination_boxplot.R [results_dir] [out_dir]
#   results_dir: DAF-QC-SMK results directory for the condition batch test,
#                after running run_bam_comparison.sh on each sample (default: results)

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "results"
out_dir <- if (length(args) >= 2) args[2] else "figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

samples <- c(
  "10_Control_Ex20",
  "6_57_Water_Ex20",
  "6_57_Water_Ex9",
  "7_57_Wash_Ex20",
  "7_57_Wash_Ex9",
  "8_100_Water_Ex20",
  "8_100_Water_Ex9",
  "9_100_Wash_Ex9"
)

read_comparison <- function(sample) {
  path <- file.path(results_dir, sample, "qc", "reads", paste0(sample, ".bam_deamination_comparison.tbl.gz"))
  read_tsv(path, col_select = bam_all_deam_rate, col_types = cols(.default = "c"), progress = FALSE) |>
    mutate(sample = sample, bam_all_deam_rate = as.numeric(bam_all_deam_rate))
}

reads <- map_dfr(samples, read_comparison) |>
  mutate(
    sample = factor(sample, levels = samples),
    rate_pct = if_else(is.na(bam_all_deam_rate), 0, bam_all_deam_rate * 100)
  )

boxplot <- ggplot(reads, aes(x = sample, y = rate_pct, fill = sample)) +
  geom_boxplot(width = 0.7, outlier.size = 0.5, alpha = 0.9, color = "grey20") +
  geom_hline(yintercept = c(1.5, 5), linetype = "dashed", linewidth = 0.6, color = "#9E2A2B") +
  labs(x = "Sample", y = "BAM-derived deamination rate per read (%)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

ggsave(file.path(out_dir, "bam_derived_deamination_rate_all_reads_boxplot.pdf"),
       boxplot, width = 9.5, height = 6, device = cairo_pdf)
