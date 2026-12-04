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


chimera_rates <- read_csv("chimera_counts.csv")
chimera_rates$prop_chimera <- chimera_rates$undetermined / chimera_rates$on_target
chimera_rates$category <- "30 cycles"
chimera_rates[chimera_rates$sample == "PIK3CA_2_v2106042_chimera_PS01782_2003",]$category <- "40 cycles"


rate_barplot <- ggplot(chimera_rates, aes(x = sample, y = prop_chimera, fill = category)) +
                    geom_col() +
                    scale_fill_nejm() +
                    theme_bw() +
                    ylim(0,0.5) +
                    coord_flip()

my_ggsave('figures/chimera_rate_barplot.pdf', rate_barplot)

