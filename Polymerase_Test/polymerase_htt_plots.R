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
htt_counts_cons_human[htt_counts_cons_human$sample == "HTT_m12Liv_daPCR_RepliQa_bc2094",]$sample = "RepliQa"
htt_counts_cons_human[htt_counts_cons_human$sample == "HTT_m12Liv_daPCR_Q5U_bc2095",]$sample = "Q5U"
htt_counts_cons_human[htt_counts_cons_human$sample == "HTT_m12Liv_daPCR_KOD_bc2096",]$sample = "KOD"

deviation_df_humanized <- read_tsv('group_bp_deviations_humanized.tsv')

# Deviations of Raw vs Consensus reads for each polymerase ------------------------------------
deviation_df_humanized[deviation_df_humanized$sample == "HTT_m12Liv_daPCR_RepliQa_bc2094",]$sample = "RepliQa"
deviation_df_humanized[deviation_df_humanized$sample == "HTT_m12Liv_daPCR_Q5U_bc2095",]$sample = "Q5U"
deviation_df_humanized[deviation_df_humanized$sample == "HTT_m12Liv_daPCR_KOD_bc2096",]$sample = "KOD"


# Reads per duplicate group ------------------------------------
human_nDups <- deviation_df_humanized %>% group_by(consensus_name) %>% summarize(nDups = n())
htt_counts_cons_human$nDups <- human_nDups$nDups[match(htt_counts_cons_human$zmw, human_nDups$consensus_name)]

nDup_boxplots_log <- ggplot(htt_counts_cons_human, aes(y=log2(nDups), x=sample, fill=sample)) +
                        geom_boxplot() +
                        ylim(0,12) +
                        theme_bw(20) +
                        scale_fill_nejm() +
                        theme(legend.position = "none")

my_ggsave('figures/PolymeraseTest_nDups_log2_Boxplots.pdf', nDup_boxplots_log)

