# Supplementary Figure 2b (left): read count per library at each processing step
# of the sample-mixing experiment.
#
# Input: read_count_stats.tsv from 07_read_count_metrics.py
# Usage: Rscript figS2b_read_count_lineplot.R [read_count_stats.tsv] [out_dir]

suppressPackageStartupMessages({
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
})

args <- commandArgs(trailingOnly = TRUE)
read_stats_file <- if (length(args) >= 1) args[1] else "read_count_stats.tsv"
out_dir <- if (length(args) >= 2) args[2] else "figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_stats <- read_tsv(read_stats_file, show_col_types = FALSE)
read_stats_long <- read_stats |>
  pivot_longer(cols = "Raw":"MinDup3", names_to = "Group", values_to = "counts")

read_stats_line <- ggline(read_stats_long, "Group", "counts", color = "Library") +
  scale_y_continuous(trans = "log10", breaks = c(10**3, 10**4, 10**5, 10**6, 10**7), limits = c(10**3, 10**7)) +
  xlab("") +
  theme_bw()

ggsave(file.path(out_dir, "read_count_lineplot.pdf"), read_stats_line, width = 8, height = 5)
