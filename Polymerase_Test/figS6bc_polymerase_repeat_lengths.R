# HTT CAG repeat length by PCR polymerase (RepliQa, Q5U, KOD; expt5):
#
#   Supplementary Figure 6b: range (max - min) of raw-read repeat length (bp)
#     within each duplicate group with >= 3 reads, capped at 75 bp
#     (PolymeraseTest_raw_read_range_bp_distribution_minDup3_capped75_flipped.pdf).
#   Supplementary Figure 6c: raw-read vs consensus-read repeat number per polymerase
#     (PolymeraseTest_htt_copy_histograms_ConsVsRaw_SideBySide_OutlinedCapped300.pdf).
#     Separate y-axes (left raw, right consensus); values > 300 repeats are
#     binned at 300; dashed line at 113 repeats.
#
# Inputs (in input_dir; produced by htt_repeat_length_Polymerase.py):
#   htt_repeat_counts_Consensus_Humanized.tsv
#   htt_repeat_counts_RawReads_Humanized.tsv
#   group_bp_deviations_humanized.tsv
#
# Usage: Rscript figS6bc_polymerase_repeat_lengths.R [input_dir] [out_dir]

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[1] else "."
fig_dir <- if (length(args) >= 2) args[2] else "figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

rename_samples <- function(df) {
  df %>% mutate(
    sample = case_when(
      sample == "HTT_m12Liv_daPCR_RepliQa_bc2094" ~ "RepliQa",
      sample == "HTT_m12Liv_daPCR_Q5U_bc2095" ~ "Q5U",
      sample == "HTT_m12Liv_daPCR_KOD_bc2096" ~ "KOD",
      TRUE ~ sample
    )
  )
}

cons <- rename_samples(read_tsv(file.path(input_dir, "htt_repeat_counts_Consensus_Humanized.tsv"), show_col_types = FALSE))
raw <- rename_samples(read_tsv(file.path(input_dir, "htt_repeat_counts_RawReads_Humanized.tsv"), show_col_types = FALSE))
deviations <- rename_samples(read_tsv(file.path(input_dir, "group_bp_deviations_humanized.tsv"), show_col_types = FALSE))

sample_order <- c("RepliQa", "Q5U", "KOD")
x_min <- 0
binwidth <- 3
cap_repeat <- 300
vline_x <- 113

# Supplementary Figure 6b ----------------------------------------------------

range_plot_df <- deviations %>%
  group_by(sample, consensus_name) %>%
  summarise(
    n_raw = n(),
    range_group_bp = max(raw_bp, na.rm = TRUE) - min(raw_bp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n_raw >= 3, is.finite(range_group_bp)) %>%
  mutate(
    sample = factor(sample, levels = sample_order),
    range_group_bp_capped75 = pmin(range_group_bp, 75)
  )

range_plot <- ggplot(range_plot_df, aes(x = range_group_bp_capped75)) +
  geom_histogram(binwidth = 1, boundary = 0, fill = "#7b8cde", color = "white") +
  facet_wrap(~sample, ncol = 3, scales = "free_y", as.table = TRUE) +
  coord_flip() +
  theme_bw(base_size = 10) +
  labs(
    title = "Raw-read repeat length range within duplicate groups",
    x = "Within-group raw repeat length range (bp, capped at 75)",
    y = "Consensus group count"
  )

ggsave(file.path(fig_dir, "PolymeraseTest_raw_read_range_bp_distribution_minDup3_capped75_flipped.pdf"),
       range_plot, width = 8, height = 5, bg = "white")

# Supplementary Figure 6c ----------------------------------------------------

plot_hist_overlay_capped <- function(sample_name) {
  raw_vals <- pmin(raw %>% filter(sample == sample_name) %>% pull(repeat_number), cap_repeat)
  cons_vals <- pmin(cons %>% filter(sample == sample_name) %>% pull(repeat_number), cap_repeat)

  # Scale consensus counts so both histograms share the same maximum height.
  breaks <- seq(x_min, cap_repeat + binwidth, by = binwidth)
  max_raw <- max(hist(raw_vals, breaks = breaks, plot = FALSE)$counts)
  max_cons <- max(hist(cons_vals, breaks = breaks, plot = FALSE)$counts)
  scale_factor <- if (max_cons > 0) max_raw / max_cons else 1

  raw_dat <- data.frame(value = raw_vals)
  cons_dat <- data.frame(value = cons_vals)

  ggplot() +
    geom_histogram(data = raw_dat, aes(x = value, fill = "Raw"),
                   binwidth = binwidth, boundary = x_min, alpha = 0.15, color = NA) +
    geom_histogram(data = cons_dat, aes(x = value, y = after_stat(count * scale_factor), fill = "Consensus"),
                   binwidth = binwidth, boundary = x_min, alpha = 0.15, color = NA) +
    stat_bin(data = raw_dat, aes(x = value, y = after_stat(count), color = "Raw"),
             binwidth = binwidth, boundary = x_min, geom = "step", linewidth = 0.45, alpha = 0.95) +
    stat_bin(data = cons_dat, aes(x = value, y = after_stat(count * scale_factor), color = "Consensus"),
             binwidth = binwidth, boundary = x_min, geom = "step", linewidth = 0.45, alpha = 0.95) +
    geom_vline(xintercept = vline_x, color = "red", linetype = "dashed", linewidth = 0.4) +
    scale_x_continuous(limits = c(x_min, cap_repeat), expand = expansion(mult = c(0, 0.01))) +
    scale_color_manual(values = c("Raw" = "#1f78b4", "Consensus" = "#33a02c")) +
    scale_fill_manual(values = c("Raw" = "#1f78b4", "Consensus" = "#33a02c")) +
    scale_y_continuous(name = "Raw count", sec.axis = sec_axis(~ . / scale_factor, name = "Consensus count")) +
    labs(
      title = sample_name,
      subtitle = paste0("Values > ", cap_repeat, " binned at ", cap_repeat),
      x = "Repeat number"
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.title = element_text(size = 9),
      plot.subtitle = element_text(size = 8),
      aspect.ratio = 1
    )
}

hist_plots <- lapply(sample_order, plot_hist_overlay_capped)

pdf(file.path(fig_dir, "PolymeraseTest_htt_copy_histograms_ConsVsRaw_SideBySide_OutlinedCapped300.pdf"),
    width = 9, height = 13, bg = "white")
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = length(hist_plots), ncol = 1)))
for (i in seq_along(hist_plots)) {
  print(hist_plots[[i]], vp = viewport(layout.pos.row = i, layout.pos.col = 1))
}
invisible(dev.off())
