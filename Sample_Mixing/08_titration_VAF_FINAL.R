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
library(precrec)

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


# Min 3 duplicates consensus sequences ----------------------------------------------------------------

counts_minDup <- read_tsv("titration_VAF_obs_vs_exp_minDup-3.tsv")
counts_minDup$MIX <- as.factor(counts_minDup$MIX)

# convert raw counts to vaf percentages
counts_minDup$ref_sum_strandCounts <- rowSums(counts_minDup[, c("REF_OBS_TOP_SUM", "REF_OBS_BOT_SUM")], na.rm = TRUE)
counts_minDup$alt_sum_strandCounts <- rowSums(counts_minDup[, c("ALT_OBS_TOP_SUM", "ALT_OBS_BOT_SUM")], na.rm = TRUE)
counts_minDup$vaf_sum_strandCounts <- counts_minDup$alt_sum_strandCounts / (counts_minDup$alt_sum_strandCounts + counts_minDup$ref_sum_strandCounts)
counts_minDup$ref_sum_strandCounts <- counts_minDup$ref_sum_strandCounts / (counts_minDup$alt_sum_strandCounts + counts_minDup$ref_sum_strandCounts)


# RAW Reads ----------------------------------------------------
counts_Raw <- read_tsv("titration_VAF_obs_vs_exp_rawAligned.tsv")
counts_Raw$MIX <- as.factor(counts_Raw$MIX)

# convert raw counts to vaf percentages
counts_Raw$ref_sum_strandCounts <- rowSums(counts_Raw[, c("REF_OBS_TOP_SUM", "REF_OBS_BOT_SUM")], na.rm = TRUE)
counts_Raw$alt_sum_strandCounts <- rowSums(counts_Raw[, c("ALT_OBS_TOP_SUM", "ALT_OBS_BOT_SUM")], na.rm = TRUE)
counts_Raw$vaf_sum_strandCounts <- counts_Raw$alt_sum_strandCounts / (counts_Raw$alt_sum_strandCounts + counts_Raw$ref_sum_strandCounts)
counts_Raw$ref_sum_strandCounts <- counts_Raw$ref_sum_strandCounts / (counts_Raw$alt_sum_strandCounts + counts_Raw$ref_sum_strandCounts)


# Grid of Obs vs. Exp for lower frequency variant ----------------------------------------------

min_freq_obs <- c()
min_freq_exp <- c()
for (i in 1:nrow(counts_Raw)){
  if (counts_Raw[i,]$REF_EXP < counts_Raw[i,]$ALT_EXP){
    min_freq_exp <- c(min_freq_exp, counts_Raw[i,]$REF_EXP)
    min_freq_obs <- c(min_freq_obs, counts_Raw[i,]$ref_sum_strandCounts)
  } else if (counts_Raw[i,]$REF_EXP >= counts_Raw[i,]$ALT_EXP){
    min_freq_exp <- c(min_freq_exp, counts_Raw[i,]$ALT_EXP)
    min_freq_obs <- c(min_freq_obs, counts_Raw[i,]$vaf_sum_strandCounts)
  }
}
counts_Raw$min_freq_obs <- min_freq_obs
counts_Raw$min_freq_exp <- min_freq_exp

min_freq_obs <- c()
min_freq_exp <- c()
for (i in 1:nrow(counts_minDup)){
  if (counts_minDup[i,]$REF_EXP < counts_minDup[i,]$ALT_EXP){
    min_freq_exp <- c(min_freq_exp, counts_minDup[i,]$REF_EXP)
    min_freq_obs <- c(min_freq_obs, counts_minDup[i,]$ref_sum_strandCounts)
  } else if (counts_minDup[i,]$REF_EXP >= counts_minDup[i,]$ALT_EXP){
    min_freq_exp <- c(min_freq_exp, counts_minDup[i,]$ALT_EXP)
    min_freq_obs <- c(min_freq_obs, counts_minDup[i,]$vaf_sum_strandCounts)
  }
}
counts_minDup$min_freq_obs <- min_freq_obs
counts_minDup$min_freq_exp <- min_freq_exp

minFreq_Raw_obs_vs_exp_sum_VAF_log10 <- ggplot(counts_Raw, aes(x = min_freq_exp, y = min_freq_obs, color = MIX)) +
                                  geom_abline(intercept = 0, slope = 1, color = "red") +
                                  geom_point(aes(color = MIX), size = 3) +
                                  xlab("Expected base frequency") + ylab("Observed base frequency") + ggtitle("Raw read base frequency counts by strand (log10)") +
                                  xlim(0,1) + ylim(0,1) +
                                  scale_y_continuous(trans='log10', limits=c(0.00001,1)) + scale_x_continuous(trans='log10', limits=c(0.00001,1)) +
                                  scale_color_nejm() +
                                  theme_bw() +
                                  coord_fixed(ratio = 1)
minFreq_MinDup_obs_vs_exp_sum_VAF_log10 <- ggplot(counts_minDup, aes(x = min_freq_exp, y = min_freq_obs, color = MIX)) +
                                  geom_abline(intercept = 0, slope = 1, color = "red") +
                                  geom_point(aes(color = MIX), size = 3) +
                                  xlim(0,1) + ylim(0,1) +
                                  xlab("Expected base frequency") + ylab("Observed base frequency") + ggtitle("Min 3 duplicate consensus read base frequency counts by strand (log10)") +
                                  scale_y_continuous(trans='log10', limits=c(0.00001,1)) + scale_x_continuous(trans='log10', limits=c(0.00001,1)) +
                                  scale_color_nejm() +
                                  theme_bw() +
                                  coord_fixed(ratio = 1)

my_ggsave('figures/minFreq_Raw_obs_vs_exp_sum_VAF_log10.pdf', minFreq_Raw_obs_vs_exp_sum_VAF_log10)
my_ggsave('figures/minFreq_MinDup_obs_vs_exp_sum_VAF_log10.pdf', minFreq_MinDup_obs_vs_exp_sum_VAF_log10)


# Correlation coefficients
cor.test(counts_Raw$min_freq_exp, counts_Raw$min_freq_obs)
cor.test(counts$min_freq_exp, counts$min_freq_obs)
cor.test(counts_minDup$min_freq_exp, counts_minDup$min_freq_obs)


# For 1:10k mix, find number of variants with >= 10 reads, downsample by coverage -----------------------------
cov_cutoff <- 100

# Counts of top2 most common basecalls at each position
top2_Raw <- read_tsv("titration_all_positions_top2_variants_rawAligned.tsv")
top2_Raw$MIX <- factor(top2_Raw$MIX, levels=c(2,10,100,1000,'10K'))
top2_Raw <- top2_Raw %>% filter((obs1+obs2) >= cov_cutoff)
top2_MinDup <- read_tsv("titration_all_positions_top2_variants_minDup-3.tsv")
top2_MinDup$MIX <- factor(top2_MinDup$MIX, levels=c(2,10,100,1000,'10K'))
top2_MinDup <- top2_MinDup %>% filter((obs1+obs2) >= cov_cutoff)

# convert raw counts to vaf of total valid basecalls (strand aware)
top2_Raw$first_prop <- top2_Raw$obs1 / top2_Raw$total_valid_basecalls
top2_Raw$second_prop <- top2_Raw$obs2 / top2_Raw$total_valid_basecalls
top2_MinDup$first_prop <- top2_MinDup$obs1 / top2_MinDup$total_valid_basecalls
top2_MinDup$second_prop <- top2_MinDup$obs2 / top2_MinDup$total_valid_basecalls


# Precision Recall curves ----------------------------------

theme_size = 8
count_cutoff_upper <- 20

# MinDup 3 Counts --------------------------------------------------
labels <- ifelse(top2_MinDup$Exp_Var == TRUE, 1, 0)
scores_list <- list()
i = 1
while(i <= count_cutoff_upper) {
    scores_list[[i]] <- ifelse(top2_MinDup$obs2 >= i, 1, 0)
    i <- i + 1
}
model_names <- as.character(1:count_cutoff_upper)

msmdat <- mmdata(scores = scores_list, labels = rep(list(labels), length(scores_list)), modnames = model_names) # Prepare the data for multiple models
mscurves <- evalmod(msmdat) # Compute precision-recall curves

eval_res <- evalmod(msmdat, mode = "rocprc")
auc_values <- auc(eval_res)
pr_auc <- auc_values[auc_values$curvetype == "PRC", ]
pr_auc$type = "Consensus"
pr_auc_df <- as.data.frame(pr_auc)


# Raw Read Counts ------------------------------
labels_Raw <- ifelse(top2_Raw$Exp_Var == TRUE, 1, 0)
scores_list_Raw <- list()
i = 1
while(i <= count_cutoff_upper) {
    scores_list_Raw[[i]] <- ifelse(top2_Raw$obs2 >= i, 1, 0)
    i <- i + 1
}
model_names_Raw <- as.character(1:count_cutoff_upper)

msmdat <- mmdata(scores = scores_list_Raw, labels = rep(list(labels_Raw), length(scores_list_Raw)), modnames = model_names_Raw) # Prepare the data for multiple models
mscurves <- evalmod(msmdat) # Compute precision-recall curves

eval_res <- evalmod(msmdat, mode = "rocprc")
auc_values <- auc(eval_res)
pr_auc <- auc_values[auc_values$curvetype == "PRC", ]
pr_auc$type = "Raw_counts"
pr_auc_df <- rbind(pr_auc_df, as.data.frame(pr_auc))


# MinDup 3 NO HOMOPOLYMER Counts --------------------------------------------------
top2_MinDup_noHP <- top2_MinDup %>% filter(Homopolymer_FIRST == FALSE, Homopolymer_SECOND == FALSE)
labels_noHP <- ifelse(top2_MinDup_noHP$Exp_Var == TRUE, 1, 0)
scores_list_noHP <- list()
i = 1
while(i <= count_cutoff_upper) {
    scores_list_noHP[[i]] <- ifelse(top2_MinDup_noHP$obs2 >= i, 1, 0)
    i <- i + 1
}
model_names_noHP <- as.character(1:count_cutoff_upper)

msmdat <- mmdata(scores = scores_list_noHP, labels = rep(list(labels_noHP), length(scores_list_noHP)), modnames = model_names_noHP) # Prepare the data for multiple models
mscurves <- evalmod(msmdat) # Compute precision-recall curves

eval_res <- evalmod(msmdat, mode = "rocprc")
auc_values <- auc(eval_res)
pr_auc <- auc_values[auc_values$curvetype == "PRC", ]
pr_auc$type = "Consensus_no_HP"
pr_auc_df <- rbind(pr_auc_df, as.data.frame(pr_auc))


# noHP FOR RAW READS --------------------------------------------------
top2_Raw_noHP <- top2_Raw %>% filter(Homopolymer_FIRST == FALSE, Homopolymer_SECOND == FALSE)
labels_Raw_noHP <- ifelse(top2_Raw_noHP$Exp_Var == TRUE, 1, 0)
scores_list_Raw_noHP <- list()
i = 1
while(i <= count_cutoff_upper) {
    scores_list_Raw_noHP[[i]] <- ifelse(top2_Raw_noHP$obs2 >= i, 1, 0)
    i <- i + 1
}
model_names_Raw_noHP <- as.character(1:count_cutoff_upper)

msmdat <- mmdata(scores = scores_list_Raw_noHP, labels = rep(list(labels_Raw_noHP), length(scores_list_Raw_noHP)), modnames = model_names_Raw_noHP) # Prepare the data for multiple models
mscurves <- evalmod(msmdat) # Compute precision-recall curves

eval_res <- evalmod(msmdat, mode = "rocprc")
auc_values <- auc(eval_res)
pr_auc <- auc_values[auc_values$curvetype == "PRC", ]
pr_auc$type = "Raw_counts_noHP"
pr_auc_df <- rbind(pr_auc_df, as.data.frame(pr_auc))


# Plot AUC as N counts increases
pr_auc_df$modnames <- as.numeric(pr_auc_df$modnames)

pr_auc_point <- ggplot(pr_auc_df, aes(x=modnames, y=aucs, color = type)) +
                    geom_point(size = 2) +
                    ylim(0,1) +
                    theme_bw(theme_size) +
                    theme(legend.position = "top") +
                    scale_color_nejm() +
                    ylab("Precision-recall AUC") + xlab("Count cutoff")
my_ggsave("figures/PRAUC_point.pdf", pr_auc_point, width = 4, height = 5)



# Positive predictive value & Sensitivity -----------------------------

# Positive predictive value = True Positives / (True Positives + False Positives)
# Sensitivity = True Positives / (True Positives + False Negatives)

ppv_by_cutoff <- c()
sens_by_cutoff <- c()
i = 1
while(i <= count_cutoff_upper) {
  exp_df <- top2_MinDup %>% filter(Exp_Var == TRUE)
  exp_scores <- ifelse(exp_df$obs2 >= i, 1, 0)
  unexp_df <- top2_MinDup %>% filter(Exp_Var == FALSE)
  unexp_scores <- ifelse(unexp_df$obs2 >= i, 1, 0)
  FN <- length(exp_scores[exp_scores == 0])
  TP <- length(exp_scores[exp_scores == 1])
  TN <- length(unexp_scores[unexp_scores == 0])
  FP <- length(unexp_scores[unexp_scores == 1])
  PPV <- TP / (TP + FP)
  sensitivity <- TP / (TP + FN)
  ppv_by_cutoff <- c(ppv_by_cutoff, PPV)
  sens_by_cutoff <- c(sens_by_cutoff, sensitivity)
  i <- i + 1
}
ppv_sens_df_by_cutoff_Cons <- data.frame(cutoff = 1:count_cutoff_upper, ppv = ppv_by_cutoff, sensitivity = sens_by_cutoff)
ppv_sens_df_by_cutoff_Cons$type <- "Consensus"

ppv_by_cutoff <- c()
sens_by_cutoff <- c()
i = 1
while(i <= count_cutoff_upper) {
  exp_df <- top2_Raw %>% filter(Exp_Var == TRUE)
  exp_scores <- ifelse(exp_df$obs2 >= i, 1, 0)
  unexp_df <- top2_Raw %>% filter(Exp_Var == FALSE)
  unexp_scores <- ifelse(unexp_df$obs2 >= i, 1, 0)
  FN <- length(exp_scores[exp_scores == 0])
  TP <- length(exp_scores[exp_scores == 1])
  TN <- length(unexp_scores[unexp_scores == 0])
  FP <- length(unexp_scores[unexp_scores == 1])
  PPV <- TP / (TP + FP)
  sensitivity <- TP / (TP + FN)
  ppv_by_cutoff <- c(ppv_by_cutoff, PPV)
  sens_by_cutoff <- c(sens_by_cutoff, sensitivity)
  i <- i + 1
}
ppv_sens_df_by_cutoff_Raw <- data.frame(cutoff = 1:count_cutoff_upper, ppv = ppv_by_cutoff, sensitivity = sens_by_cutoff)
ppv_sens_df_by_cutoff_Raw$type <- "Raw"

ppv_sens_df_by_cutoff <- rbind(ppv_sens_df_by_cutoff_Cons, ppv_sens_df_by_cutoff_Raw)


ppv_cons_point <- ggplot(ppv_sens_df_by_cutoff, aes(x=cutoff, y=ppv, color = type)) +
                    geom_point(size = 2) +
                    ylim(0,1) +
                    theme_bw(theme_size) +
                    theme(legend.position = "top") +
                    scale_color_nejm() +
                    ylab("Positive predictive value (PPV)") + xlab("Count cutoff") +
                    coord_fixed(ratio = count_cutoff_upper)

sens_cons_point <- ggplot(ppv_sens_df_by_cutoff, aes(x=cutoff, y=sensitivity, color = type)) +
                    geom_point(size = 2) +
                    ylim(0,1) +
                    theme_bw(theme_size) +
                    theme(legend.position = "top") +
                    scale_color_nejm() +
                    ylab("Sensitivity") + xlab("Count cutoff") +
                    coord_fixed(ratio = count_cutoff_upper)

my_ggsave("figures/ppv_point.pdf", ppv_cons_point)
my_ggsave("figures/sensitivity_point.pdf", sens_cons_point)

ppv_sens_grid <- plot_grid(ppv_cons_point, sens_cons_point, nrow = 1)
my_ggsave("figures/ppv_sensitivity_point.pdf", ppv_sens_grid)

