install.packages("lme4")
library(lme4)
install.packages("glmmTMB") # version 1.1.11
library(glmmTMB)
library(dplyr)
library(tidyverse)
library(clusterProfiler)
library(org.Mm.eg.db)
library(foreach)
library(doParallel)
install.packages("ggeffects")
library(ggeffects)
install.packages("UpSetR")
library(UpSetR)
library(patchwork)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "2_semi_automated_celltype_annotation"
STEP <- 3


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_AST.csv", row.names = 1)
d_norm <- log10(d)
norm <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))
target <- names(norm)[rank(-norm) < 1001]
d_scale <- t(apply(d_norm[target, ], 1, scale))
colnames(d_scale) <- colnames(d_norm)
s <- d_scale

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- scale(as.numeric(metadata$Age))
metadata <- subset(metadata, GSM %in% colnames(s))
metadata <- metadata[match(colnames(s), metadata$GSM), ]

result_ast <- perform_glmm(s, metadata)
saveRDS(result_ast, "data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_AST.rds")


d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_MG.csv", row.names = 1)
d_norm <- log10(d)
norm <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))
target <- names(norm)[rank(-norm) < 1001]
d_scale <- t(apply(d_norm[target, ], 1, scale))
colnames(d_scale) <- colnames(d_norm)
s <- d_scale

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- scale(as.numeric(metadata$Age))
metadata <- subset(metadata, GSM %in% colnames(s))
metadata <- metadata[match(colnames(s), metadata$GSM), ]

result_mg <- perform_glmm(s, metadata)
saveRDS(result_mg, "data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_MG.rds")


d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_ODC.csv", row.names = 1)
d_norm <- log10(d)
norm <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))
target <- names(norm)[rank(-norm) < 1001]
d_scale <- t(apply(d_norm[target, ], 1, scale))
colnames(d_scale) <- colnames(d_norm)
s <- d_scale

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- scale(as.numeric(metadata$Age))
metadata <- subset(metadata, GSM %in% colnames(s))
metadata <- metadata[match(colnames(s), metadata$GSM), ]

result_odc <- perform_glmm(s, metadata)
saveRDS(result_odc, "data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_ODC.rds")



list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_AST.rds")

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_AST_gene_list_upset.csv"), row.names = F)


list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_MG.rds")

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_MG_gene_list_upset.csv"), row.names = F)


list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_ODC.rds")

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_ODC_gene_list_upset.csv"), row.names = F)



# prepare for plot gene counts
# Microglia

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_MG.csv", row.names = 1)
d_norm <- log10(d)
norm <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))
target <- names(norm)[rank(-norm) < 1001]
d_scale <- t(apply(d_norm[target, ], 1, scale))
colnames(d_scale) <- colnames(d_norm)
s <- d_scale[target, ]

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- scale(as.numeric(metadata$Age))
metadata <- subset(metadata, GSM %in% colnames(s))
metadata <- metadata[match(colnames(s), metadata$GSM), ]


list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_MG.rds")

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

ad_gene <- read.csv("data/original_data/2_semi_automated_celltype_annotation/0_human_AD_associated_genes.csv")
sub.df <- subset(df, Gene %in% ad_gene$Mouse | (q_Model < 0.05 & q_Age < 0.05))

out.list <- list()
for (i in unique(sub.df$Gene)) {
  print(i)
  pred_df <- get_mean_95CI(s, list, metadata, gene = i)
  pred_df$scsn_with_n <- pred_df$Type[1:2][match(pred_df$scsn, pred_df$scsn[1:2])]
  out.list[[i]] <- pred_df
}

saveRDS(out.list, "data/figure_data/2_semi_automated_celltype_annotation/3_MG_distirbution_count.rds")


# Astrocytes

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_AST.csv", row.names = 1)
d_norm <- log10(d)
norm <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))
target <- names(norm)[rank(-norm) < 1001]
d_scale <- t(apply(d_norm[target, ], 1, scale))
colnames(d_scale) <- colnames(d_norm)
s <- d_scale[target, ]

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- scale(as.numeric(metadata$Age))
metadata <- subset(metadata, GSM %in% colnames(s))
metadata <- metadata[match(colnames(s), metadata$GSM), ]



list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_AST.rds")

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

ad_gene <- read.csv("data/original_data/2_semi_automated_celltype_annotation/0_human_AD_associated_genes.csv")
sub.df <- subset(df, Gene %in% ad_gene$Mouse | `q_Age:Model` < 0.05)

out.list <- list()
for (i in unique(sub.df$Gene)) {
  print(i)
  pred_df <- get_mean_95CI(s, list, metadata, gene = i)
  pred_df$scsn_with_n <- pred_df$Type[1:2][match(pred_df$scsn, pred_df$scsn[1:2])]
  out.list[[i]] <- pred_df
}

saveRDS(out.list, "data/figure_data/2_semi_automated_celltype_annotation/3_AST_distirbution_count.rds")


# Oligodendrocytes

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_ODC.csv", row.names = 1)
d_norm <- log10(d)
norm <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))
target <- names(norm)[rank(-norm) < 1001]
d_scale <- t(apply(d_norm[target, ], 1, scale))
colnames(d_scale) <- colnames(d_norm)
s <- d_scale[target, ]

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- scale(as.numeric(metadata$Age))
metadata <- subset(metadata, GSM %in% colnames(s))
metadata <- metadata[match(colnames(s), metadata$GSM), ]



list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_ODC.rds")

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

ad_gene <- read.csv("data/original_data/2_semi_automated_celltype_annotation/0_human_AD_associated_genes.csv")
sub.df <- subset(df, Gene %in% ad_gene$Mouse | (q_Model < 0.05 & q_Age < 0.05))

out.list <- list()
for (i in unique(sub.df$Gene)) {
  print(i)
  pred_df <- get_mean_95CI(s, list, metadata, gene = i)
  pred_df$scsn_with_n <- pred_df$Type[1:2][match(pred_df$scsn, pred_df$scsn[1:2])]
  out.list[[i]] <- pred_df
}

saveRDS(out.list, "data/figure_data/2_semi_automated_celltype_annotation/3_ODC_distirbution_count.rds")




d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_AST.csv", row.names = 1)
d_norm <- log10(d)
norm_ast <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_MG.csv", row.names = 1)
d_norm <- log10(d)
norm_mg <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/median_pseudobulk_ODC.csv", row.names = 1)
d_norm <- log10(d)
norm_odc <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))

df <- data.frame(Celltype = rep(c("AST", "MG", "ODC"), each = length(norm_ast)),
                 Normalized_count = c(-sort(-norm_ast), -sort(-norm_mg), -sort(-norm_odc)),
                 Normalized_cumsum = c(cumsum(-sort(-norm_ast)), cumsum(-sort(-norm_mg)), cumsum(-sort(-norm_odc))),
                 Genes = names(c(-sort(-norm_ast), -sort(-norm_mg), -sort(-norm_odc))),
                 Index = rep(1 : length(norm_ast), 3))

write.csv(df, "data/figure_data/2_semi_automated_celltype_annotation/3_top1000_count_info.csv", row.names = F)




result_ast <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_AST.rds")
result_mg <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_MG.rds")
result_odc <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/GLMM_ODC.rds")

df_ast <- subset(result_ast$Significant_genes, `q_Age:Model` < 0.05)[, c(1,4,7,8)]
df_mg <- subset(result_mg$Significant_genes, `q_Age:Model` < 0.05)[, c(1,4,7,8)]
df_odc <- subset(result_odc$Significant_genes, `q_Age:Model` < 0.05)[, c(1,4,7,8)]

df_ast$Celltype <- "AST"
df_mg$Celltype <- "MG"
df_odc$Celltype <- "ODC"

df_age_ad <- rbind(df_ast, df_mg, df_odc)

write.csv(df_age_ad, "data/figure_data/2_semi_automated_celltype_annotation/3_age_ad_related_genes_glmm.csv", row.names = F)
