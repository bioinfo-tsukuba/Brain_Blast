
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


node.df <- subset(node.df, Iteration == "104")
edge.df <- subset(edge.df, Iteration == "104")


ego <- readRDS(paste0("data/processed_data/", sub.project, "/4_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))
go.result <- subset(ego@result, pvalue < 0.01)


test.node <- node.df
test.edge <- edge.df

commu <- result[["community"]][["470"]]
graph <- graph_from_adjacency_matrix(commu, "undirected", weighted = T)  # 無向グラフを作成
commu <- components(graph)

test.node$Community <- commu$membership
test.node$Qvalue <- go.result$qvalue < 0.05
test.node$Desc <- go.result$Description


test.label <- subset(test.node, Qvalue)
test.label <- subset(test.node, Community %in% unique(test.label$Community))
test.label$Group <- c("Peptide secretion", "Tissue development", "Wnt signaling")[
  match(test.label$Community, unique(test.label$Community))
]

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
  geom_text(aes(c(1.7, 3.7, -3.7), c(2.4, 5.5, 2.6), label = Group), 
            test.label[!duplicated(test.label$Group), ], size = 4) +
  scale_color_gradient(high = "red", low = "gray95", name = "Jaccard\nsimilarity") +
  scale_fill_manual(values = c("white", "black"), name = element_blank(), label = c("Q > 0.05", "Q < 0.05")) +
  theme_void() +
  theme(plot.margin= unit(c(1, 1, 1, 1), "lines"))

ggsave("figure/5_glmm_sub_glia/5_GFAP-low_astrocyte_GO_network.pdf", width = 5.3, height = 4.3)
ggsave("figure/5_glmm_sub_glia/5_GFAP-low_astrocyte_GO_network.png", width = 5.3, height = 4.3)
