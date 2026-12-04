# HTT CAG repeat length in humanized mouse striatum (expt6):
#
#   Figure 2b: raw-read vs consensus-read repeat number for two samples
#     (human_cons_vs_raw_overlay_histogram_2samples_outlined_capped300.pdf).
#     Separate y-axes (left raw, right consensus); values > 300 repeats are
#     binned at 300; dashed line at 113 repeats.
#   Supplementary Figure 5a-d: per raw read, repeat length (bp) minus the
#     repeat length of its duplicate group, for groups with >= 3 reads, using
#     four group baselines: (a) consensus read, (b) mean, (c) median,
#     (d) mode if any length occurs more than once in the group, otherwise median.
#   Supplementary Figure 5e: range (max - min) of raw-read repeat length within
#     each duplicate group with >= 3 reads, capped at 40 bp.
#
# Tables (groups with >= 3 raw reads):
#   minDup3_group_repeat_discordance.tsv  per group: raw reads differing in length
#                                         from the consensus, and raw length range
#   minDup3_repeat_discordance_summary.tsv  per sample and overall: % of groups with
#                                         any raw read differing from the consensus,
#                                         and the maximum within-group range
#
# Duplicate groups listed in duplicate_groups_to_filter.txt are excluded throughout.
#
# Inputs (in input_dir; produced by the Htt scripts):
#   htt_repeat_counts_Consensus_Humanized.tsv
#   htt_repeat_counts_RawReads_Humanized.tsv
#   group_bp_deviations_humanized.tsv
#   htt_group_repeat_lengths_Humanized.tsv
#   duplicate_groups_to_filter.txt
#
# Usage: Rscript fig2b_figS5_repeat_length_consensus_vs_raw.R [input_dir] [fig_dir] [table_dir]

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(stringr)
  library(purrr)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[1] else "."
fig_dir <- if (length(args) >= 2) args[2] else "figures"
table_dir <- if (length(args) >= 3) args[3] else "tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

samples_focus <- c("HTT_m2Stri_PS01783_2004", "HTT_m11Stri_PS01785_2006")
all_sample_order <- c(
  "HTT_m2Stri_PS01783_2004",
  "HTT_m3Stri_PS01784_2005",
  "HTT_m11Stri_PS01785_2006",
  "HTT_m12Stri_PS01786_2007"
)

x_min <- 0
binwidth <- 3
cap_repeat <- 300
vline_x <- 113

cons <- read_tsv(file.path(input_dir, "htt_repeat_counts_Consensus_Humanized.tsv"), show_col_types = FALSE)
raw <- read_tsv(file.path(input_dir, "htt_repeat_counts_RawReads_Humanized.tsv"), show_col_types = FALSE)
dev <- read_tsv(file.path(input_dir, "group_bp_deviations_humanized.tsv"), show_col_types = FALSE)
filter_tbl <- read_table(file.path(input_dir, "duplicate_groups_to_filter.txt"), col_names = "zmw", show_col_types = FALSE)
grp <- read_tsv(
  file.path(input_dir, "htt_group_repeat_lengths_Humanized.tsv"),
  col_types = cols(
    sample = col_character(),
    strand = col_character(),
    zmw = col_character(),
    nDups = col_double(),
    repeat_bp = col_double(),
    repeat_number = col_double(),
    group_bp = col_character(),
    group_zmws = col_character()
  )
)

# Figure 2b ------------------------------------------------------------------

# Consensus reads with a duplicate-group mode in the deviation table, excluding filtered groups.
cons <- cons %>%
  filter(!is.na(dev$Mode_Value[match(zmw, dev$consensus_name)])) %>%
  filter(!zmw %in% filter_tbl$zmw) %>%
  mutate(cons_repeat_number = repeat_bp / 3)

plot_hist_overlay_capped <- function(sample_name) {
  raw_vals <- pmin(raw %>% filter(sample == sample_name) %>% pull(repeat_number), cap_repeat)
  cons_vals <- pmin(cons %>% filter(sample == sample_name) %>% pull(cons_repeat_number), cap_repeat)

  # Scale consensus counts so both histograms share the same maximum height.
  breaks <- seq(x_min, cap_repeat + binwidth, by = binwidth)
  max_raw <- max(hist(raw_vals, breaks = breaks, plot = FALSE)$counts)
  max_cons <- max(hist(cons_vals, breaks = breaks, plot = FALSE)$counts)
  scale_factor <- if (max_cons > 0) max_raw / max_cons else 1

  raw_dat <- tibble(value = raw_vals)
  cons_dat <- tibble(value = cons_vals)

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

hist_plots <- lapply(samples_focus, plot_hist_overlay_capped)

pdf(file.path(fig_dir, "human_cons_vs_raw_overlay_histogram_2samples_outlined_capped300.pdf"),
    width = 10, height = 5, bg = "white")
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 1, ncol = 2)))
print(hist_plots[[1]], vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(hist_plots[[2]], vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
invisible(dev.off())

# Supplementary Figure 5a-d --------------------------------------------------

grp_filtered <- grp %>%
  filter(!zmw %in% filter_tbl$zmw) %>%
  mutate(raw_bp_list = map(str_split(group_bp, ","), as.numeric))

mode_lookup <- dev %>%
  transmute(zmw = consensus_name, mode_bp = Mode_Value) %>%
  distinct(zmw, .keep_all = TRUE)

baselines <- list(
  consensus = grp_filtered %>% mutate(baseline_bp = repeat_bp),
  mean = grp_filtered %>% mutate(baseline_bp = map_dbl(raw_bp_list, ~ mean(.x, na.rm = TRUE))),
  median = grp_filtered %>% mutate(baseline_bp = map_dbl(raw_bp_list, ~ median(.x, na.rm = TRUE))),
  mode_or_median = grp_filtered %>%
    left_join(mode_lookup, by = "zmw") %>%
    mutate(
      has_true_mode = map_lgl(raw_bp_list, ~ {
        vals <- .x[is.finite(.x)]
        length(vals) > 0 && max(table(vals)) > 1
      }),
      median_group_bp = map_dbl(raw_bp_list, ~ median(.x, na.rm = TRUE)),
      baseline_bp = ifelse(has_true_mode, mode_bp, median_group_bp)
    )
)

plot_delta_distribution <- function(groups, output_stub, plot_title, x_label, color_fill) {
  delta <- groups %>%
    filter(nDups >= 3, is.finite(baseline_bp)) %>%
    mutate(delta_bp = map2(raw_bp_list, baseline_bp, ~ .x - .y)) %>%
    select(sample, delta_bp) %>%
    tidyr::unnest(delta_bp) %>%
    mutate(sample = factor(sample, levels = all_sample_order)) %>%
    filter(is.finite(delta_bp)) %>%
    filter(delta_bp >= -300, delta_bp <= 300)

  delta_plot <- ggplot(delta, aes(x = delta_bp)) +
    geom_histogram(binwidth = 1, fill = color_fill, color = "white") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 0.4) +
    facet_wrap(~ sample, ncol = 2, scales = "free_y", as.table = TRUE) +
    theme_bw(base_size = 10) +
    labs(title = plot_title, x = x_label, y = "Raw read count")

  ggsave(file.path(fig_dir, paste0(output_stub, ".pdf")), delta_plot, width = 8, height = 5, bg = "white")
}

plot_delta_distribution(
  baselines$consensus, "raw_minus_consensus_bp_distribution_filtered_minDup3",
  "Raw minus consensus repeat length", "Raw - consensus (bp)", "#6baed6"
)
plot_delta_distribution(
  baselines$mean, "raw_minus_mean_bp_distribution_filtered_minDup3",
  "Raw minus group mean repeat length", "Raw - mean (bp)", "#8da0cb"
)
plot_delta_distribution(
  baselines$median, "raw_minus_median_bp_distribution_filtered_minDup3",
  "Raw minus group median repeat length", "Raw - median (bp)", "#66c2a5"
)
plot_delta_distribution(
  baselines$mode_or_median, "raw_minus_mode_or_median_bp_distribution_filtered_minDup3",
  "Raw minus group mode (or median) repeat length", "Raw - mode-or-median (bp)", "#e78ac3"
)

# Per-group raw vs consensus repeat length (groups with >= 3 raw reads) --------

consensus_groups <- baselines$consensus %>%
  filter(nDups >= 3, is.finite(baseline_bp)) %>%
  mutate(
    n_raw = lengths(raw_bp_list),
    n_raw_differing = map2_int(raw_bp_list, baseline_bp, ~ sum(.x != .y, na.rm = TRUE)),
    any_raw_differing = n_raw_differing > 0,
    min_group_bp = map_dbl(raw_bp_list, ~ min(.x, na.rm = TRUE)),
    max_group_bp = map_dbl(raw_bp_list, ~ max(.x, na.rm = TRUE)),
    range_group_bp = max_group_bp - min_group_bp
  )

write_tsv(
  consensus_groups %>%
    select(sample, zmw, nDups, consensus_repeat_bp = repeat_bp, n_raw, n_raw_differing,
           any_raw_differing, min_group_bp, max_group_bp, range_group_bp),
  file.path(table_dir, "minDup3_group_repeat_discordance.tsv")
)

summarise_discordance <- function(df) {
  df %>% summarise(
    n_groups = n(),
    n_groups_any_raw_differing = sum(any_raw_differing),
    pct_groups_any_raw_differing = 100 * n_groups_any_raw_differing / n_groups,
    max_range_group_bp = max(range_group_bp[is.finite(range_group_bp)]),
    .groups = "drop"
  )
}

discordance_summary <- bind_rows(
  consensus_groups %>% summarise_discordance() %>% mutate(sample = "all_samples", .before = 1),
  consensus_groups %>% group_by(sample) %>% summarise_discordance()
)
write_tsv(discordance_summary, file.path(table_dir, "minDup3_repeat_discordance_summary.tsv"))

# Supplementary Figure 5e ----------------------------------------------------

range_plot_df <- consensus_groups %>%
  distinct(sample, zmw, range_group_bp) %>%
  filter(is.finite(range_group_bp)) %>%
  mutate(
    sample = factor(sample, levels = all_sample_order),
    range_group_bp_capped = pmin(range_group_bp, 40)
  )

range_plot <- ggplot(range_plot_df, aes(x = range_group_bp_capped)) +
  geom_histogram(binwidth = 1, boundary = 0, fill = "#7b8cde", color = "white") +
  scale_x_continuous(limits = c(0, 40), expand = expansion(mult = c(0, 0.01))) +
  facet_wrap(~ sample, ncol = 2, scales = "free_y", as.table = TRUE) +
  theme_bw(base_size = 10) +
  labs(
    title = "Raw-read repeat length range within duplicate groups",
    x = "Within-group raw repeat length range (bp, capped at 40)",
    y = "Consensus group count"
  )

ggsave(file.path(fig_dir, "raw_read_range_bp_distribution_filtered_minDup3_capped40.pdf"),
       range_plot, width = 8, height = 5, bg = "white")
