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


# Plot CAG counts per consensus read by sample -------------------------------------------------------
htt_counts_cons_human <- read_tsv("htt_repeat_counts_Consensus_Humanized.tsv")

# Filter out consensus reads with high PCR error rates (putative incorrect pbmarkdup groupings)
human_filt_cons <- read_csv("duplicate_groups_to_filter.txt", col_names =c('zmw')) # Filter human consensus ZMWs based on identified mutation count in the duplicate reads
htt_counts_cons_human <- htt_counts_cons_human %>% filter(!zmw %in% human_filt_cons$zmw)
htt_counts_cons_mm10 <- read_tsv("htt_repeat_counts_Consensus_mm10.tsv")
htt_counts_cons_human$sample <- factor(htt_counts_cons_human$sample, levels=c('HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'))


# USING MODE FOR REPEAT LENGTHS
deviation_df_humanized <- read_tsv('group_bp_deviations_humanized.tsv')
deviation_df_humanized$mode_bp_deviation <- deviation_df_humanized$raw_bp - deviation_df_humanized$Mode_Value
deviation_df_humanized$sample <- factor(deviation_df_humanized$sample, levels=c('HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'))

deviation_df_mm10 <- read_tsv('group_bp_deviations_mm10.tsv')
deviation_df_mm10$mode_bp_deviation <- deviation_df_mm10$raw_bp - deviation_df_mm10$Mode_Value
deviation_df_mm10$sample <- factor(deviation_df_mm10$sample, levels=c('HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'))

htt_counts_cons_human$mode_repeat_bp <- deviation_df_humanized$Mode_Value[match(htt_counts_cons_human$zmw, deviation_df_humanized$consensus_name)]
htt_counts_cons_human$mode_repeat_number <- htt_counts_cons_human$mode_repeat_bp / 3
htt_counts_cons_mm10$mode_repeat_bp <- deviation_df_mm10$Mode_Value[match(htt_counts_cons_mm10$zmw, deviation_df_mm10$consensus_name)]
htt_counts_cons_mm10$mode_repeat_number <- htt_counts_cons_mm10$mode_repeat_bp / 3


# Comparison of distribution of consensus reads to that for raw reads
htt_counts_raw_human <- read_tsv("htt_repeat_counts_RawReads_Humanized.tsv")
htt_counts_raw_human$sample <- factor(htt_counts_raw_human$sample, levels=c('HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'))
htt_counts_raw_mm10 <- read_tsv("htt_repeat_counts_RawReads_mm10.tsv")
htt_counts_raw_mm10$sample <- factor(htt_counts_raw_mm10$sample, levels=c('HTT_m2Stri_PS01783_2004','HTT_m3Stri_PS01784_2005','HTT_m11Stri_PS01785_2006','HTT_m12Stri_PS01786_2007'))

htt_nCopies_RAW_human_histograms_NoLegend <- ggplot(htt_counts_raw_human, aes(x=repeat_number, fill=sample)) +
                                    geom_histogram(binwidth = 3) +
                                    geom_vline(xintercept = 113, color = "red", linetype = "dashed", linewidth = 0.5) +
                                    xlim(0,600) +
                                    facet_wrap(~sample, nrow=4, scales="free_y") +
                                    theme_bw(10) +
                                    scale_fill_nejm() +
                                    theme(legend.position = "none")


htt_nCopies_human_histograms_SHARED <- ggplot(htt_counts_cons_human, aes(x=mode_repeat_number, fill=sample)) +
                                    geom_histogram(binwidth = 3) +
                                    geom_vline(xintercept = 113, color = "red", linetype = "dashed", linewidth = 0.5) +
                                    xlim(0,600) +
                                    facet_wrap(~sample, nrow=4, scales="free_y") +
                                    theme_bw(10) +
                                    scale_fill_nejm() +
                                    theme(legend.position = "none")

histogram_grid <- plot_grid(htt_nCopies_human_histograms_SHARED, htt_nCopies_RAW_human_histograms_NoLegend, labels=c("Consensus","Raw"))

my_ggsave("figures/human_cons_vs_raw_histograms_grid.pdf", histogram_grid, width=10, height=5)


# Spread of raw dup reads around consensus reads -----------------------------------------------------
bp_mode_dev_histogram <- ggplot(deviation_df_humanized, aes(x = mode_bp_deviation)) + 
                      geom_histogram(binwidth=1, fill="#69b3a2") +
                      xlim(-60,60) +
                      theme_bw(10) +
                      ggtitle("bp deviation from raw read mode") +
                      facet_wrap(~sample)
my_ggsave('figures/bp_mode_dev_histogram_humanized.pdf', bp_mode_dev_histogram)


# Htt Contractions -------------------------------------------------
all_consensus_Gln_Pro <- read_tsv('Gln_Pro_htt_repeat_counts.tsv')
contraction_consensus <- read_tsv('Contraction_Htt_consensus_reads.tsv')
contraction_raw <- read_tsv('Contraction_Htt_raw_reads.tsv')

contraction_consensus <- contraction_consensus %>% mutate(Pro_contraction = ifelse(type == "proline", "Yes", "No"))
all_consensus_Gln_Pro$age <- factor(all_consensus_Gln_Pro$age, levels = c('m3','m6','m9','m12'))
all_consensus_Gln_Pro$age_bin <- ifelse(all_consensus_Gln_Pro$age %in% c("m3","m6"), 1, 2) # Over / Under 6 months

cons_gln_zmws <- contraction_consensus %>% filter(type == "glutamine")
write_lines(cons_gln_zmws$zmw, "gln_contraction_consensus_zmws.txt")

    
# Simple Scatter Plot of Gln vs. Pro repeat length
consensus_Gln_vs_Pro <- ggplot(contraction_consensus, aes(x=gln_AA_length, y=pro_AA_length, fill=type)) +
                          geom_point(size = 2.5, shape = 21, color = "black") +
                          scale_fill_manual(values = c("glutamine" = "#00AFBB", "proline" = "#E7B800")) +
                          geom_hline(yintercept = 38, color = "red", linetype = "dashed", linewidth = 0.5) +
                          geom_vline(xintercept = 113, color = "red", linetype = "dashed", linewidth = 0.5) +
                          theme_bw(10) +
                          theme(legend.position = "none") +
                          ylim(0,50) +
                          xlim(0,260) +
                          xlab('Glutamine Repeat Length (AA)') + ylab('Proline Repeat Length (AA)')
my_ggsave('figures/consensus_Gln_vs_Pro.pdf', consensus_Gln_vs_Pro, height = 4, width = 8)    


# Group Raw Reads by consensus Gln length ----------------------------------------
gln_order <- contraction_raw %>% select(consensus, cons_gln_AA) %>% unique() %>% arrange(cons_gln_AA)
gln_order$gln_rank <- 1:nrow(gln_order)
contraction_raw$gln_rank <- gln_order$gln_rank[match(contraction_raw$consensus, gln_order$consensus)]
contraction_raw$type <- contraction_consensus$type[match(contraction_raw$consensus, contraction_consensus$zmw)]


# Split into Gln and Pro contractions
contraction_raw_Gln <- contraction_raw %>% filter(type == "glutamine")
contraction_raw_Pro <- contraction_raw %>% filter(type == "proline")

# Stratify by age 
# Over / Under 6 months
contraction_raw_Gln$age_bin <- ifelse(contraction_raw_Gln$age %in% c("m3","m6"), 1, 2)
contraction_raw_Gln$age_bin <- factor(contraction_raw_Gln$age_bin)


# Arrange order by Age Bin
young_Gln <- contraction_raw_Gln %>% filter(age_bin == 1)
old_Gln <- contraction_raw_Gln %>% filter(age_bin == 2)
gln_order_young <- young_Gln %>% select(consensus, cons_gln_AA) %>% unique() %>% arrange(cons_gln_AA)
gln_order_young$gln_rank_2 <- 1:nrow(gln_order_young)
gln_order_old <- old_Gln %>% select(consensus, cons_gln_AA) %>% unique() %>% arrange(cons_gln_AA)
old_start <- nrow(gln_order_young)
gln_order_old$gln_rank_2 <- old_start:(nrow(gln_order_old)+old_start-1)

# put bin 1 on top and bin 2 on bottom
gln_order_old$gln_rank_3 <- 1:nrow(gln_order_old)
young_start <- nrow(gln_order_old)
gln_order_young$gln_rank_3 <- young_start:(nrow(gln_order_young)+young_start-1)
young_Gln$gln_rank_3 <- gln_order_young$gln_rank_3[match(young_Gln$consensus, gln_order_young$consensus)]
old_Gln$gln_rank_3 <- gln_order_old$gln_rank_3[match(old_Gln$consensus, gln_order_old$consensus)]
contraction_raw_Gln_Reorder <- rbind(young_Gln, old_Gln)

contraction_raw_Gln_Reorder$age <- factor(contraction_raw_Gln_Reorder$age, levels = c('m3','m6','m9','m12'))

raw_Gln_scatter_age_bin_Regrouped <- ggplot(contraction_raw_Gln_Reorder, aes(x=gln_AA_length, y=gln_rank_3, color=age_bin)) + 
                                        geom_point() +
                                        scale_color_nejm() +
                                        geom_vline(xintercept = 113, color = "red", linetype = "dashed", linewidth = 0.5) +
                                        theme_bw(10) +
                                        xlim(0,120) +
                                        scale_y_continuous(minor_breaks = seq(1, nrow(contraction_raw_Gln), by = 1), guide = guide_axis(minor.ticks = TRUE)) +
                                        xlab('Raw read glutamine repeat length (AA)') + ylab('Duplicate Group')
my_ggsave('figures/contration_raw_Gln_scatter_age_bin_Regrouped.pdf', raw_Gln_scatter_age_bin_Regrouped)


# Barplot of the proportion of all reads from the bin that are contractions
all_consensus_Gln_Pro$gln_contraction <- ifelse(all_consensus_Gln_Pro$zmw %in% unique(contraction_raw_Gln_Reorder$consensus), "Yes", "No")
gln_prop_by_age_bin <- all_consensus_Gln_Pro %>% group_by(age_bin) %>% summarize(proportion = mean(gln_contraction == "Yes", na.rm = TRUE))
gln_prop_by_age_bin$age_bin <- factor(gln_prop_by_age_bin$age_bin)

all_consensus_Gln_Pro$gln_contraction_binary <- ifelse(all_consensus_Gln_Pro$zmw %in% unique(contraction_raw_Gln_Reorder$consensus), 1, 0)
gln_counts <- tapply(all_consensus_Gln_Pro$gln_contraction_binary, all_consensus_Gln_Pro$age_bin, sum)
n_gln <- table(all_consensus_Gln_Pro$age_bin)

# Two-proportion test
prop.test(x = gln_counts, n = n_gln, correct = FALSE, alternative = "greater")


gln_contraction_prop_barplot <- ggplot(gln_prop_by_age_bin, aes(x=age_bin, y=proportion, fill=age_bin)) + 
                                  geom_bar(stat = "identity") +
                                  scale_fill_nejm() +
                                  theme_classic(10) +
                                  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 0.005)) +
                                  ylab("Consensus Reads with PolyQ Contraction (%)") + xlab("Mouse Age")
my_ggsave('figures/proportion_gln_contration_barplot.pdf', gln_contraction_prop_barplot, width = 3, height = 4.5)


# All reads, with or without Pro contraction -------------------------------------------------------
pro_contractions_consensus <- contraction_consensus %>% filter(Pro_contraction == "Yes")
all_consensus_Gln_Pro$Pro_contraction <- ifelse(all_consensus_Gln_Pro$zmw %in% pro_contractions_consensus$zmw, "Yes", "No")

pro_prop_by_age_bin <- all_consensus_Gln_Pro %>% group_by(age_bin) %>% summarize(proportion = mean(Pro_contraction == "Yes", na.rm = TRUE))
pro_prop_by_age_bin$age_bin <- factor(pro_prop_by_age_bin$age_bin)

all_consensus_Gln_Pro$pro_contraction_binary <- ifelse(all_consensus_Gln_Pro$Pro_contraction == "Yes", 1, 0)
pro_counts <- tapply(all_consensus_Gln_Pro$pro_contraction_binary, all_consensus_Gln_Pro$age_bin, sum)
n_pro <- table(all_consensus_Gln_Pro$age_bin)

# Two-proportion test
prop.test(x = pro_counts, n = n_pro, correct = FALSE, alternative = "less")


pro_contraction_prop_barplot <- ggplot(pro_prop_by_age_bin, aes(x=age_bin, y=proportion, fill=age_bin)) + 
                                  geom_bar(stat = "identity") +
                                  scale_fill_nejm() +
                                  theme_classic(10) +
                                  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 0.005)) +
                                  ylab("Consensus Reads with PolyP Contraction (%)") + xlab("Mouse Age")
my_ggsave('figures/proportion_pro_contration_barplot.pdf', pro_contraction_prop_barplot, width = 3, height = 4.5)


consensus_Gln_Boxplots_all_by_Age_Binned <- ggplot(all_consensus_Gln_Pro, aes(y=gln_AA_length, x = Pro_contraction, fill=Pro_contraction)) +
                                    geom_boxplot() +
                                    geom_hline(yintercept = 113, color = "red", linetype = "dashed", linewidth = 0.5) +
                                    ylim(0,350) +
                                    stat_compare_means(method = "t.test", aes(label = after_stat(p.format)), label.x = 1.5) +
                                    facet_wrap(~age_bin, nrow=1) +
                                    theme_bw(10) +
                                    scale_fill_nejm() +
                                    ylab('Consensus glutamine repeat length (AA)') +
                                    xlab('Proline contraction?') +
                                    theme(legend.position = "none")
my_ggsave('figures/consensus_Gln_Boxplots_all_by_Pro_by_Age_Binned.pdf', consensus_Gln_Boxplots_all_by_Age_Binned, width = 6, height = 4)

