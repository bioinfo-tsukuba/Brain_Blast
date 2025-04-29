remotes::install_version("ggplot2", version = "3.4.4", repos = "http://cran.us.r-project.org")
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)

library(ComplexHeatmap)

# install.packages("sjPlot")
library(sjPlot)

install.packages("UpSetR")　
library(UpSetR)
install.packages("ComplexUpset")
library(ComplexUpset)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"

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



STEP <- 14

d1 <- read.csv("data/figure_data/6_dataset_curation/8_DAM1_microglia_RNA_count_meta_information.csv")

colnames(d1)[1] <- "Celltype"
d1$Celltype[d1$Celltype == "Stress_response/anti-inflammatory"] <- "Stress_response/\nanti-inflammatory"

subtype_sctype_summary(d1, target.glia = "microglia", target.subglia = "DAM1")


ggsave(paste0("figure/6_dataset_curation/", "8_DAM1_microglia_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/6_dataset_curation/", "8_DAM1_microglia_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)


# astrocyte
d1 <- read.csv("data/figure_data/6_dataset_curation/8_GFAP-low_astrocyte_RNA_count_meta_information.csv")
colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "astrocyte", target.subglia = "GFAP-low")

ggsave(paste0("figure/6_dataset_curation/", "8_GFAP-low_astrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/6_dataset_curation/", "8_GFAP-low_astrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)


d1 <- read.csv("data/figure_data/6_dataset_curation/8_Int1_astrocyte_RNA_count_meta_information.csv")
colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "astrocyte", target.subglia = "Int.1")

ggsave(paste0("figure/6_dataset_curation/", "8_Int1_astrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/6_dataset_curation/", "8_Int1_astrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)



# oligodendrocyte
d1 <- read.csv("data/figure_data/6_dataset_curation/8_Int1_oligodendrocyte_RNA_count_meta_information.csv")

colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "oligodendrocyte", target.subglia = "Int.1")

ggsave(paste0("figure/6_dataset_curation/", "8_Int1_oligodendrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/6_dataset_curation/", "8_Int1_oligodendrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)



# Subtype proportion AD vs WT

list <- readRDS("data/figure_data/6_dataset_curation/13_GFAP-low_astrocyte_proportion_change_over_time.rds")
g1 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/6_dataset_curation/13_DAM1_microglia_proportion_change_over_time.rds")
g2 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/6_dataset_curation/13_Int1_oligodendrocyte_proportion_change_over_time.rds")
g3 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/6_dataset_curation/13_Int1_astrocyte_proportion_change_over_time.rds")
g4 <- plot_predict(list, print.summary = F)

g1 | g4 | g2 | g3

ggsave(paste0("figure/6_dataset_curation/", "13_subglia_proportion_GLMM.pdf"),
       width = 15, height = 2.4)
ggsave(paste0("figure/6_dataset_curation/", "13_subglia_proportion_GLMM.png"),
       width = 15, height = 2.4)



df <- read.csv(paste0("data/figure_data/", sub.project, "/15_median_pseudobulk_of_astrocyte_specific_genes_cortex.csv"))
stat.df <- read.csv(paste0("data/figure_data/", sub.project, "/15_median_pseudobulk_statistics_astrocyte_specific_genes_cortex.csv"))
stat.df <- stat.df %>% group_by(Gene) %>% mutate(order = str_length(paste(star, collapse = "")))
gene.order <- unique(stat.df$Gene[order(-stat.df$order)])

df$Gene <- factor(df$Gene, gene.order)
stat.df$Gene <- factor(stat.df$Gene, gene.order)

df$Celltype <- factor(df$Celltype, levels = c("AST", "EN", "IN", "OPC", "MG", "ODC", "EC"))
stat.df$Celltype <- factor(stat.df$Celltype, levels = c("AST", "EN", "IN", "OPC", "MG", "ODC", "EC"))
stat.df$Cell <- factor(stat.df$Cell, levels = c("AST", "EN", "IN", "OPC", "MG", "ODC", "EC"))

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

ggplot(df, aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x - 0.03, 1.5, label = star, color = Cell), stat.df, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(1, 2, 3, 5, 6, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 1, 2, 3, 5, 6, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(x = "Celltype", y = "Min-max scaled normalized median pseudobulk count of cortical astrocyte")

ggsave("figure/6_dataset_curation/15_cortical_astrocyte_specific_violin.pdf", width = 6, height = 18)
ggsave("figure/6_dataset_curation/15_cortical_astrocyte_specific_violin.png", width = 6, height = 18)



df <- read.csv(paste0("data/figure_data/", sub.project, "/15_median_pseudobulk_of_astrocyte_specific_genes_hipp.csv"))
stat.df <- read.csv(paste0("data/figure_data/", sub.project, "/15_median_pseudobulk_statistics_astrocyte_specific_genes_hipp.csv"))

df$Gene <- factor(df$Gene, gene.order)
stat.df$Gene <- factor(stat.df$Gene, gene.order)

df$Celltype <- factor(df$Celltype, levels = c("AST", "EN", "IN", "OPC", "MG", "ODC", "EC"))
stat.df$Celltype <- factor(stat.df$Celltype, levels = c("AST", "EN", "IN", "OPC", "MG", "ODC", "EC"))
stat.df$Cell <- factor(stat.df$Cell, levels = c("AST", "EN", "IN", "OPC", "MG", "ODC", "EC"))

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

ggplot(df, aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x - 0.03, 1.5, label = star, color = Cell), stat.df, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(1, 2, 3, 5, 6, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 1, 2, 3, 5, 6, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(x = "Celltype", y = "Min-max scaled normalized median pseudobulk count of hippocampal astrocyte")

ggsave("figure/6_dataset_curation/15_hippocampal_astrocyte_specific_violin.pdf", width = 6, height = 18)
ggsave("figure/6_dataset_curation/15_hippocampal_astrocyte_specific_violin.png", width = 6, height = 18)


new.label <- c("Detected in CTX", "Detected in HIP", "Tested in CTX", "Tested in HIP", "Sig. in HIP", "Sig. in CTX")
upset_two_data(new.label = new.label)

ggsave(paste0("figure/6_dataset_curation/", "11_GFAP-low_CTX_HIP_upset.pdf"),
       width = 7, height = 3)
ggsave(paste0("figure/6_dataset_curation/", "11_GFAP-low_CTX_HIP_upset.png"),
       width = 7, height = 3)


target_genes <- c("Rfx4", "Tcf7l2", "Bmpr1b", "Id4", "Rapgef3", "Vcl", "Egfr", "Znrf3", "Tox", "Sox5", "Ncoa1", "Sik3")
new.label <- c("Detected in CTX", "Detected in HIP", "Tested in CTX", "Tested in HIP", "Sig. in HIP", "Sig. in CTX")
upset_two_data(new.label = new.label, taeget_genes = target_genes)

ggsave(paste0("figure/6_dataset_curation/", "11_GFAP-low_CTX_HIP_upset_with_genes.pdf"),
       width = 8, height = 5.4)
ggsave(paste0("figure/6_dataset_curation/", "11_GFAP-low_CTX_HIP_upset_with_genes.png"),
       width = 8, height = 5.4)



gfap_expression <- read.csv(paste0("data/figure_data/", sub.project, "/16_cortex_GFAP-low_astrocyte_target_gene_pseudobulk.csv"))
gfap_glmm_stat <- read.csv(paste0("data/figure_data/", sub.project, "/16_cortex_GFAP-low_astrocyte_target_gene_predicted.csv"))
g1 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(fill = Model, ymin = Low_CI, ymax = High_CI), gfap_glmm_stat, alpha = 0.15) +
  geom_line(aes(color = Model), gfap_glmm_stat, size = 1) +
  geom_point(aes(color = Model), gfap_expression, size = 0.5) +
  theme_minimal() +
  facet_wrap(~Stat, scales = "free_y", nrow = 1) +
  theme(
    strip.text.x = element_text(
      size = 7,  # 小さめのフォントサイズ
      hjust = 0  # 左揃え
    )
  ) + labs(x = "Age (weeks)", y = "Cortex log2 FC")


gfap_expression <- read.csv(paste0("data/figure_data/", sub.project, "/16_hippocampus_GFAP-low_astrocyte_target_gene_pseudobulk.csv"))
gfap_glmm_stat <- read.csv(paste0("data/figure_data/", sub.project, "/16_hippocampus_GFAP-low_astrocyte_target_gene_predicted.csv"))
g2 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(fill = Model, ymin = Low_CI, ymax = High_CI), gfap_glmm_stat, alpha = 0.15) +
  geom_line(aes(color = Model), gfap_glmm_stat, size = 1) +
  geom_point(aes(color = Model), gfap_expression, size = 0.5) +
  theme_minimal() +
  facet_wrap(~Stat, scales = "free_y", nrow = 1) +
  theme(
    strip.text.x = element_text(
      size = 7,  # 小さめのフォントサイズ
      hjust = 0  # 左揃え
    )
  ) + labs(x = "Age (weeks)", y = "Hippocampus log2 FC")

g1 / g2

ggsave(paste0("figure/", sub.project, "/16_GFAP-low_GO_gene_ctx_hip.pdf"), 
       width = 20, height = 4.4)
ggsave(paste0("figure/", sub.project, "/16_GFAP-low_GO_gene_ctx_hip.png"),
       width = 20, height = 4.4)


