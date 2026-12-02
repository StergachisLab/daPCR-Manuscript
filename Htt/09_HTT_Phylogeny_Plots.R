library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(cowplot)
library(RColorBrewer)
library(ggpubr)
library(rstatix)
library(glue)
library(data.table)
library(tools)
library(ggrepel)
library(ggbeeswarm)

library("ggsci")


my_ggsave <- function(file, ...){
  file = glue(file)
  print(file)
  ext = file_ext(file)
  file_without_ext = tools::file_path_sans_ext(file)
  tbldir = paste0(dirname(file), "/Tables/")
  tblfile = paste0(tbldir, basename(file_without_ext), ".tbl.gz")
  ggsave(glue("{file}"), bg='transparent', ...)
  cmd = glue("cp {file} tmp.{ext}")
  fwrite(last_plot()$data, tblfile, sep="\t")
  print(cmd)
  system(cmd)
}


# Htt phylogenies ------------------------------------------------
tree_calls_all <- read_csv("phylogeny_HTT_batch2_TreeCalls_DF.csv")

# mode_group_bp is the true mode, and max_group_bp_count is the number of raw reads in that duplicate group sharing the most common bp value (i.e. count of the mode)
# "filtered_duplicate_groups_removed" for the true mode table. Filtered should remove the groups in the duplicate_groups_to_filter.txt (bad duplicate collapsing)
true_mode_calls <- read_tsv('minDup3_groups_with_true_mode_humanized.tsv')
true_mode_calls_filt <- true_mode_calls %>% filter(filter_status == "filtered_duplicate_groups_removed")

# Add mode median repeat bp
tree_calls <- tree_calls_all %>% filter(consensus_read %in% true_mode_calls_filt$zmw)
tree_calls$mode_group_bp <- true_mode_calls_filt$mode_group_bp[match(tree_calls$consensus_read, true_mode_calls_filt$zmw)] # Groups with a true mode for the OVERALL group

# find mode of ROUNDED repeat unit number
tree_calls$repeat_units_rounded <- round(tree_calls$raw_repeat_bp/3)

# Mode by level of each group, regardless of individual tree node
tree_level_modes_rounded <- tree_calls %>%
                                group_by(sample, consensus_read, tree_depth) %>%
                                reframe(count = n(), mode_units_rounded = get_mode(repeat_units_rounded))

tree_level_modes_rounded <- tree_level_modes_rounded[!is.na(tree_level_modes_rounded$mode_units_rounded),]

mode_comparison <- tree_level_modes_rounded %>%
  group_by(sample, consensus_read) %>%
  filter(all(c(0, 1) %in% tree_depth)) %>%
  summarise(
    mode_0 = mode_units_rounded[tree_depth == 0][1],
    mode_1 = mode_units_rounded[tree_depth == 1][1],
    count_0 = count[tree_depth == 0][1],
    count_1 = count[tree_depth == 1][1],
    change = mode_1 - mode_0,
    percent_change = (change / mode_0) * 100,
    .groups = "drop"
  )

mode_comparison$sample <- factor(mode_comparison$sample, levels=c('HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'))


# Compare the spread of each individual tree node rather than by tree level
unique_node_modes_rounded <- tree_calls %>%
                                group_by(sample, consensus_read, tree_depth, unique_node) %>%
                                reframe(count = n(), mode_units_rounded = get_mode(repeat_units_rounded))

unique_node_modes_rounded <- unique_node_modes_rounded[!is.na(unique_node_modes_rounded$mode_units_rounded),]
raw_reads_withMode_filtered <- tree_calls %>% filter(unique_node %in% unique_node_modes_rounded$unique_node)

spread_by_node <- tree_calls %>%
                      group_by(sample, consensus_read, tree_depth, unique_node, unique_parent_node) %>%
                      summarise(
                        n = n(),
                        median = median(repeat_units_rounded),
                        sd = sd(repeat_units_rounded, na.rm = TRUE),
                        min = min(repeat_units_rounded, na.rm = TRUE),
                        max = max(repeat_units_rounded, na.rm = TRUE),
                        .groups = "drop"
                      )

# Require at least 3 reads per node
spread_by_node <- spread_by_node %>% filter(n >= 3)
spread_by_level <- spread_by_node %>% group_by(tree_depth) %>% summarise(n = n(), level_mean_SD = mean(sd), level_median_SD = median(sd))

spread_by_node_l0 <- spread_by_node %>% filter(tree_depth == 0)
spread_by_node_l1 <- spread_by_node %>% filter(tree_depth == 1)

t.test(spread_by_node_l0$sd, spread_by_node_l1$sd, alternative = "two.sided")

# Histograms of spread by tree depth (0 vs. 1)
spread_by_node_PLOTTING <- spread_by_node %>% filter(tree_depth <= 1)
spread_by_node_PLOTTING$tree_depth <- factor(spread_by_node_PLOTTING$tree_depth, levels = c(0,1))

# Add proportion of level1 reads out of total duplicate group reads (all tree depths)
spread_by_node <- spread_by_node %>%
  group_by(consensus_read) %>%
  mutate(
    total_reads = sum(n, na.rm = TRUE)
  ) %>%
  ungroup()

spread_by_node$prop_node_reads <- spread_by_node$n / spread_by_node$total_reads

level0 <- spread_by_node %>%
  filter(tree_depth == 0) %>%
  select(sample, consensus_read,
         parent_group = unique_node,
         SD_0 = sd,
         prop_node_reads_0 = prop_node_reads)

level1 <- spread_by_node %>%
  filter(tree_depth == 1, !is.na(unique_parent_node)) %>%
  select(sample, consensus_read,
         parent_group = unique_parent_node,
         group_1 = unique_node,
         SD_1 = sd,
         prop_node_reads_1 = prop_node_reads)

spread_comparison <- level1 %>%
  left_join(level0, by = c("sample", "consensus_read", "parent_group")) %>%
  mutate(
    SD_change = SD_1 - SD_0,
    SD_ratio = SD_1 / SD_0
  )


# Stratify by level 1 / total read proportion
spread_comparison$read_prop_bin <- "Low level_1 prop"
spread_comparison[spread_comparison$prop_node_reads_1 > 0.375,]$read_prop_bin <- "High level_1 prop"
spread_comparison$read_prop_bin <- factor(spread_comparison$read_prop_bin, levels = c("Low level_1 prop", "High level_1 prop"))

# SD difference between all 0 --> 1 tree edges
t.test(spread_comparison$SD_0, spread_comparison$SD_1, paired = TRUE, alternative = "greater")

# By read prop bin
read_prop_1 <- spread_comparison %>% filter(read_prop_bin == "Low level_1 prop")
read_prop_2 <- spread_comparison %>% filter(read_prop_bin == "High level_1 prop")
t.test(read_prop_1$SD_change, read_prop_2$SD_change, alternative = "less")


# Statified by read prop
spread_tree_edges_SD_Density_ReadProp <- ggplot(data=spread_comparison, aes(x = SD_change, group = read_prop_bin, fill = read_prop_bin)) +
                                    geom_density(adjust=1.5, alpha=.4) +
                                    theme_bw(10) +
                                    ggtitle("Standard Deviation of tree edges (0 --> 1)")
my_ggsave('figures/spread_tree_edges_SD_Density_ByReadProp.pdf', spread_tree_edges_SD_Density_ReadProp)

