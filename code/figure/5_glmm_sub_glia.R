
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)



hp <- read.csv("data/metadata/5_glmm_sub_glia/0_HPA_target_gene_dataframe.csv")

gene.levels <- subset(hp, Cells == "Ast")
gene.levels <- gene.levels$Genes[order(gene.levels$scaled_TPM)]

hp <- hp %>% group_by(Genes) %>% mutate(scaled_TPM = (nTPM - min(nTPM)) / (max(nTPM) - min(nTPM)))

hp$Genes <- factor(hp$Genes, gene.levels)

ggplot(hp, aes(reorder(Cells, -scaled_TPM), 
                     Genes, 
                     fill = scaled_TPM)) +
  geom_tile() +
  scale_fill_viridis_c(option = "E", breaks = c(0, 1), label = c("Min", "Max"), name = "Scale") +
  theme_minimal() +
  scale_x_discrete(position = "top", name = "Celltype") +
  ylab("Min-max scaled normalized TPM in Brain region of Human Protein Atlas")


ggsave("figure/5_glmm_sub_glia/0_GFAP-low_HPA_heatmap.pdf",
       width = 3.8, height = 6.4)
