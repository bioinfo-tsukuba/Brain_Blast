library(ggforce)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
library(igraph)

sub.project <- "5_glmm_sub_glia"

setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")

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


ggsave("figure/5_glmm_sub_glia/0_GFAP-low_HPA_heatmap.pdf", width = 3.8, height = 6.4)
ggsave("figure/5_glmm_sub_glia/0_GFAP-low_HPA_heatmap.png", width = 3.8, height = 6.4)





result <- readRDS("data/processed_data/5_glmm_sub_glia/5_GFAP-low_astrocyte_FC_model_GO_ricci_flow_community_list.rds")
node.df <- read.csv("data/figure_data/5_glmm_sub_glia/5_GFAP-low_FC_GO_node.csv")
edge.df <- read.csv("data/figure_data/5_glmm_sub_glia/5_GFAP-low_FC_GO_edge.csv")


node.df <- subset(node.df, Iteration == "111")
edge.df <- subset(edge.df, Iteration == "111")


ego <- readRDS(paste0("data/processed_data/", sub.project, "/4_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))
go.result <- subset(ego@result, pvalue < 0.01)

test.node <- node.df
test.edge <- edge.df

commu <- result[["community"]][["500"]]
graph <- graph_from_adjacency_matrix(commu, "undirected", weighted = T)  # 無向グラフを作成
commu <- components(graph)

test.node$Community <- commu$membership
test.node$Qvalue <- go.result$qvalue < 0.07
test.node$Desc <- go.result$Description


test.label <- subset(test.node, Qvalue)
test.label <- subset(test.node, Community %in% unique(test.label$Community))
test.label$Group <- c("", "", "Tissue development", "", "Wnt signaling", "", "")[
  match(test.label$Community, unique(test.label$Community))
]
test.label <- subset(test.label, Group != "")

test.node$x[test.node$Community == 2] <- test.node$x[test.node$Community == 2] + 1
test.edge$x[test.edge$from %in% test.node$Node[test.node$Community == 2]] <- test.edge$x[test.edge$from %in% test.node$Node[test.node$Community == 2]] + 1
test.edge$xend[test.edge$from %in% test.node$Node[test.node$Community == 2]] <- test.edge$xend[test.edge$from %in% test.node$Node[test.node$Community == 2]] + 1
test.label$x[test.label$Community == 2] <- test.label$x[test.label$Community == 2] + 1


ggplot(mapping = aes(x, y)) + 
  geom_segment(aes(xend = xend, yend = yend, color = weight), 
               test.edge, alpha = 0.75) + 
  geom_point(aes(fill = Qvalue), test.node, shape = 21, size = 3) +
  geom_mark_hull(aes(group = Group), 
                 test.label, alpha = 0, expand = 0.0225) +
  geom_text(aes(c(3.7, -3.7), c(5.5, 2.6), label = Group), 
            test.label[!duplicated(test.label$Group), ], size = 4) +
  scale_color_gradient(high = "red", low = "gray95", name = "Jaccard\nsimilarity") +
  scale_fill_manual(values = c("white", "black"), name = element_blank(), label = c("Q > 0.07", "Q < 0.07")) +
  theme_void() +
  theme(plot.margin= unit(c(1, 1, 1, 1), "lines"))

ggsave("figure/5_glmm_sub_glia/5_GFAP-low_astrocyte_GO_network.pdf", width = 5.3, height = 4.3)
ggsave("figure/5_glmm_sub_glia/5_GFAP-low_astrocyte_GO_network.png", width = 5.3, height = 4.3)




df <- read.csv(paste0("data/figure_data/", sub.project, "/6_median_pseudobulk_of_astrocyte_specific_genes.csv"))
stat.df <- read.csv(paste0("data/figure_data/", sub.project, "/6_median_pseudobulk_statistics_astrocyte_specific_genes.csv"))
stat.df <- stat.df %>% group_by(Gene) %>% mutate(filter = sum(star != "") >= 5) %>% filter(filter == TRUE)

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

ggplot(df, aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x, 1.5, label = star, color = Cell), stat.df, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(3, 2, 1, 6, 5, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 3, 2, 1, 6, 5, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(x = "Celltype", y = "Min-max scaled normalized median pseudobulk count")

ggsave("figure/5_glmm_sub_glia/6_GHAP-low_GO_gene_astrocyte_specific_violin.pdf", width = 4.6, height = 4.2)
ggsave("figure/5_glmm_sub_glia/6_GHAP-low_GO_gene_astrocyte_specific_violin.png", width = 4.6, height = 4.2)





gfap_expression <- read.csv(paste0("data/figure_data/", sub.project, 
                                   "/7_GFAP-low_astrocyte_target_gene_pseudobulk.csv"))
gfap_glmm_stat <- read.csv(paste0("data/figure_data/", sub.project, 
                                  "/7_GFAP-low_astrocyte_target_gene_predicted.csv"))


ggplot(mapping = aes(Age, Count)) +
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
  ) + labs(x = "Age (weeks)", y = "log2 FC")

ggsave("figure/5_glmm_sub_glia/7_GFAP-low_GO_gene_expression.pdf", 
       width = 12, height = 2)
ggsave("figure/5_glmm_sub_glia/7_GFAP-low_GO_gene_expression.png",
       width = 12, height = 2)




gfap_expression <- read.csv(paste0("data/figure_data/", sub.project, 
                                   "/7_Int1_astrocyte_target_gene_pseudobulk.csv"))
gfap_glmm_stat <- read.csv(paste0("data/figure_data/", sub.project, 
                                  "/7_Int1_astrocyte_target_gene_predicted.csv"))


ggplot(mapping = aes(Age, Count)) +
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
  ) + labs(x = "Age (weeks)", y = "log2 FC")

ggsave("figure/5_glmm_sub_glia/7_Int1_GO_gene_expression.pdf", 
       width = 12, height = 2)
ggsave("figure/5_glmm_sub_glia/7_Int1_GO_gene_expression.png",
       width = 12, height = 2)




