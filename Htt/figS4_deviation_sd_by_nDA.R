# Supplementary Figure 4: within-group variability of HTT CAG repeat length
# versus the number of deaminated repeats (nDA) on the consensus read (expt6).
#
# For each duplicate group, the SD of (raw-read repeat bp - consensus repeat bp)
# across its raw reads is plotted against the consensus read's nDA (5 = 5 or more).
# Stars: one-sided Welch t-test that nDA = 0 has a larger SD than each nDA bin
# (**** p < 1e-4, *** p < 1e-3, ** p < 0.01, * p < 0.05).
# The y-axis is fixed to [-1, 22].
#
# Inputs (in input_dir; produced by the Htt scripts):
#   htt_repeat_counts_Consensus_Humanized.tsv
#   htt_repeat_deamination_counts.tsv
#   group_bp_deviations_humanized.tsv
#   duplicate_groups_to_filter.txt
#
# Usage: Rscript figS4_deviation_sd_by_nDA.R [input_dir] [out_dir]

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[1] else "."
fig_dir <- if (length(args) >= 2) args[2] else "figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cons <- read_tsv(file.path(input_dir, "htt_repeat_counts_Consensus_Humanized.tsv"), show_col_types = FALSE)
filter_tbl <- read_csv(file.path(input_dir, "duplicate_groups_to_filter.txt"), col_names = "zmw", show_col_types = FALSE)
deviations <- read_tsv(file.path(input_dir, "group_bp_deviations_humanized.tsv"), show_col_types = FALSE)
deamination <- read_tsv(file.path(input_dir, "htt_repeat_deamination_counts.tsv"), show_col_types = FALSE)

cons <- cons %>% filter(!zmw %in% filter_tbl$zmw)
deamination <- deamination %>% filter(!zmw %in% filter_tbl$zmw)

# bp_deviation in the source table is raw_bp - consensus_bp.
deviation_sd <- deviations %>%
  group_by(consensus_name) %>%
  summarise(consensus_deviation_sd = sd(bp_deviation), .groups = "drop")

cons$nDA_repeats <- deamination$nDA_repeats[match(cons$zmw, deamination$zmw)]
cons$consensus_deviation_sd <- deviation_sd$consensus_deviation_sd[match(cons$zmw, deviation_sd$consensus_name)]
cons$nDA_repeats[cons$nDA_repeats > 5] <- 5
cons$nDA_repeats <- factor(cons$nDA_repeats)

y_min <- -1
y_max <- 22

# Significance stars
comparisons <- list(c("0", "1"), c("0", "2"), c("0", "3"), c("0", "4"), c("0", "5"))
nda_levels <- levels(cons$nDA_repeats)

p_to_stars <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 5e-2) return("*")
  "ns"
}

star_y <- seq(from = y_max - 0.8, by = -0.5, length.out = length(comparisons))

annot_df <- bind_rows(lapply(seq_along(comparisons), function(i) {
  pair <- comparisons[[i]]
  x_vals <- cons$consensus_deviation_sd[cons$nDA_repeats == pair[1]]
  y_vals <- cons$consensus_deviation_sd[cons$nDA_repeats == pair[2]]
  x_vals <- x_vals[is.finite(x_vals)]
  y_vals <- y_vals[is.finite(y_vals)]
  p_val <- if (length(x_vals) > 1 && length(y_vals) > 1) {
    t.test(x_vals, y_vals, alternative = "greater")$p.value
  } else {
    NA_real_
  }
  data.frame(
    group1 = pair[1],
    group2 = pair[2],
    x_star = match(pair[2], nda_levels),
    y = star_y[i],
    p_value = p_val,
    star_label = p_to_stars(p_val)
  )
}))

violin_plot <- ggplot(cons, aes(x = nDA_repeats, y = consensus_deviation_sd, fill = nDA_repeats)) +
  geom_violin(trim = FALSE, color = "black", linewidth = 0.25, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.55, color = "black") +
  geom_text(data = annot_df, aes(x = x_star, y = y, label = star_label),
            inherit.aes = FALSE, size = 3.2, fontface = "bold") +
  scale_y_continuous(limits = c(y_min, y_max)) +
  scale_fill_manual(values = c("#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1", "#6F99AD")) +
  ggtitle("Duplicate group repeat length SD from consensus (bp)") +
  theme_bw(10) +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1))

ggsave(file.path(fig_dir, "human_deviation_nDA_consensus_sd_violin_star_hardY.pdf"),
       violin_plot, width = 7, height = 7, bg = "transparent")

print(annot_df[, c("group1", "group2", "p_value", "star_label")])
