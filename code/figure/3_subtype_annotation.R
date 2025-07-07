library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)



sub.project <- "3_subtype_annotation"

setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")



d1 <- read.csv("data/figure_data/3_subtype_annotation/1_DAM1_microglia_RNA_count_meta_information.csv")

colnames(d1)[1] <- "Celltype"
d1$Celltype[d1$Celltype == "Stress_response/anti-inflammatory"] <- "Stress_response/\nanti-inflammatory"

subtype_sctype_summary(d1, target.glia = "microglia", target.subglia = "DAM1")


ggsave(paste0("figure/3_subtype_annotation/", "1_DAM1_microglia_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_DAM1_microglia_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)


# astrocyte
d1 <- read.csv("data/figure_data/3_subtype_annotation/1_GFAP-low_astrocyte_RNA_count_meta_information.csv")
colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "astrocyte", target.subglia = "GFAP-low")

ggsave(paste0("figure/3_subtype_annotation/", "1_GFAP-low_astrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_GFAP-low_astrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)


d1 <- read.csv("data/figure_data/3_subtype_annotation/1_Int1_astrocyte_RNA_count_meta_information.csv")
colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "astrocyte", target.subglia = "Int.1")

ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_astrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_astrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)



# oligodendrocyte
d1 <- read.csv("data/figure_data/3_subtype_annotation/1_Int1_oligodendrocyte_RNA_count_meta_information.csv")

colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "oligodendrocyte", target.subglia = "Int.1")

ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_oligodendrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_oligodendrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)





ad_gene <- read.csv("data/original_data/2_semi_automated_celltype_annotation/0_human_AD_associated_genes.csv")

df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_AST_GFAP-low.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_AST_GFAP-low_glmm_upset.pdf",
       width = 6.2, height = 4.4)
ggsave("figure/3_subtype_annotation/3_AST_GFAP-low_glmm_upset.png",
       width = 6.2, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_AST_Int1.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_AST_Int1_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/3_subtype_annotation/3_AST_Int1_glmm_upset.png",
       width = 3.8, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_MG_DAM1.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene) # "Apoe"   "Blnk"   "Cox7c"  "Ctsb"   "Picalm" "Sec61g" "Trem2"  "Bin1"  
GoI <- c("Apoe", "Ctsb", "Trem2")
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_MG_DAM1_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/3_subtype_annotation/3_MG_DAM1_glmm_upset.png",
       width = 3.8, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_ODC_Int1.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_ODC_Int1_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/3_subtype_annotation/3_ODC_Int1_glmm_upset.png",
       width = 3.8, height = 4.4)



list <- readRDS("data/processed_data/3_subtype_annotation/3_GLMM_distirbution_count_DAM1_MG.rds")
list <- list[names(list) %in% ad_gene$Mouse]
df <- subset(do.call(rbind, list[c(1,4,7)]), Type == "Actual")
df$Gene <- factor(df$Gene, unique(df$Gene))
stat.df <- get_stat_df(df)
set.seed(42)
ggplot(df, aes(scsn, Count, fill = Model)) +
  geom_violin(scale = "width") +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.25) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) + theme_minimal() + ylab("z score of log normalized count") +
  geom_label(aes(scsn, max_count + 0.2 * adj, label = q_value), subset(stat.df, Model == "WT"), color = NA, fill = "white") +
  geom_text(aes(scsn, max_count + 0.2 * adj, label = q_value), subset(stat.df, Model == "WT"), size = 3) +
  geom_line(aes(x, max_count + 0.1 * adj, group = scsn), stat.df)

ggsave("figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.pdf",
       width = 6, height = 2.7)
ggsave("figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.png",
       width = 6, height = 2.7)



list <- readRDS("data/processed_data/3_subtype_annotation/3_GLMM_distirbution_count_GFAP-low_AST.rds")
df1 <- subset(do.call(rbind, list), Type == "Actual")
df2 <- subset(do.call(rbind, list), Type == "Predicted")

ggplot(df2, aes(Age, Count, ymin = lower, ymax = upper)) +
  geom_ribbon(aes(fill = Model), alpha = 0.2) + geom_line(aes(color = Model)) + 
  geom_point(aes(color = Model), df1) +
  facet_grid(scsn ~ Gene) + theme_minimal() 

df$Gene <- factor(df$Gene, unique(df$Gene))
stat.df <- get_stat_df(df)
set.seed(42)
ggplot(df, aes(scsn, Count, fill = Model)) +
  geom_violin(scale = "width") +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.25) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) + theme_minimal() + ylab("z score of log normalized count") +
  geom_label(aes(scsn, max_count + 0.2 * adj, label = q_value), subset(stat.df, Model == "WT"), color = NA, fill = "white") +
  geom_text(aes(scsn, max_count + 0.2 * adj, label = q_value), subset(stat.df, Model == "WT"), size = 3) +
  geom_line(aes(x, max_count + 0.1 * adj, group = scsn), stat.df)

ggsave("figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.pdf",
       width = 6, height = 2.7)
ggsave("figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.png",
       width = 6, height = 2.7)



