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

results <- read_csv('expt3_PIK3CA_patient_results.csv')
results$Exon <- factor(results$Exon)

scatter_obs_vs_exp_sum_VAF <- ggplot(results, aes(x = ddPCR_VAF, y = daPCR_VAF, color = Exon)) +
                                  geom_abline(intercept = 0, slope = 1, color = "red") +
                                  geom_point(size = 3) +
                                  xlim(0,0.15) + ylim(0,0.15) +
                                  xlab("ddPCR VAF") + ylab("daPCR VAF") + ggtitle("") +
                                  scale_color_nejm() +
                                  theme_bw()
my_ggsave('figures/patient_daPCR_variants_obs_vs_exp_scatter.pdf', scatter_obs_vs_exp_sum_VAF)

