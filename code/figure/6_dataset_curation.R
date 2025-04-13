remotes::install_version("ggplot2", version = "3.4.4", repos = "http://cran.us.r-project.org")
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)

library(ComplexHeatmap)

# install.packages("sjPlot")
library(sjPlot)


setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")


# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")


# split neurons to excitatory neurons and inhibitory neurons

d <- read.csv("data/figure_data/6_dataset_curation/7_celltype_RNA_count_meta_information.csv")

neural_transcriptome_meta_figures(d)

ggsave("figure/6_dataset_curation/7_celltype_UMI_population_violin_box.pdf",
       width = 12.5, height = 3)
ggsave("figure/6_dataset_curation/7_celltype_UMI_population_violin_box.png",
       width = 12.5, height = 3)



d <- read.csv("data/figure_data/6_dataset_curation/7_celltype_median_sctype_score.csv")
g1 <- sctype_violin(d)

d <- read.csv("data/figure_data/6_dataset_curation/7_pseudocount_marker_genes.csv")
d <- subset(d, Celltype %in% c("Microglial cells", "Astrocytes", "Oligodendrocytes"))
d$Cell <- c("MG", "AST", "ODC")[match(d$Cell, c("Microglial cells", "Astrocytes", "Oligodendrocytes"))]
d$Celltype <- c("MG", "AST", "ODC")[match(d$Celltype, c("Microglial cells", "Astrocytes", "Oligodendrocytes"))]
g2 <- marker_violin(d)


g3 <- (g2 / plot_spacer()) + plot_layout(heights = c(50, 0.5))
g4 <- (g1 / plot_spacer()) + plot_layout(heights = c(50, 1.5))
(g4 | g3) + plot_layout(widths = c(1, 1.25))

ggsave("figure/6_dataset_curation/7_celltype_sctype_score_marker_gene_violin.pdf",
       width = 12, height = 4.8)
ggsave("figure/6_dataset_curation/7_celltype_sctype_score_marker_gene_violin.png",
       width = 12, height = 4.8)





