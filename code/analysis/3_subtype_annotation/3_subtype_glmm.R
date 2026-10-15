library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)
install.packages("glmmTMB")
library(glmmTMB)
library(foreach)
library(doParallel)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "3_subtype_annotation"
STEP <- 3


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
genes <- unique(target_genes$x)

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata$Age <- scale(metadata$Age)


# for microglia
d <- readRDS("data/processed_data/3_subtype_annotation/1_DAM1_microglia_median_count.rds")

pm <- do.call(cbind, lapply(d, function(x) if ("DAM1" %in% colnames(x)) x[, "DAM1", drop = F]))
colnames(pm) <- names(unlist(lapply(d, function(x) if ("DAM1" %in% colnames(x)) "a")))

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_DAM1_MG.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_DAM1_MG.rds"))



pm <- do.call(cbind, lapply(d, function(x) if ("non DAM1" %in% colnames(x)) x[, "non DAM1", drop = F]))
colnames(pm) <- names(unlist(lapply(d, function(x) if ("non DAM1" %in% colnames(x)) "a")))

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_non_DAM1_MG.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_non_DAM1_MG.rds"))




# for Astrocyte
d <- readRDS("data/processed_data/3_subtype_annotation/1_GFAP-low_astrocyte_median_count.rds")

pm <- do.call(cbind, lapply(d, function(x) if ("GFAP-low" %in% colnames(x)) x[, "GFAP-low", drop = F]))
colnames(pm) <- names(unlist(lapply(d, function(x) if ("GFAP-low" %in% colnames(x)) "a")))

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_GFAP-low_AST.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_GFAP-low_AST.rds"))



pm <- do.call(cbind, lapply(d, function(x) if ("non GFAP-low" %in% colnames(x)) x[, "non GFAP-low", drop = F]))
colnames(pm) <- names(unlist(lapply(d, function(x) if ("non GFAP-low" %in% colnames(x)) "a")))

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_non_GFAP-low_AST.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_non_GFAP-low_AST.rds"))




# for oligodendrocyte
d <- readRDS("data/processed_data/3_subtype_annotation/1_Int1_oligodendrocyte_median_count.rds")

pm <- do.call(cbind, lapply(d, function(x) if ("Int.1" %in% colnames(x)) x[, "Int.1", drop = F]))
colnames(pm) <- names(unlist(lapply(d, function(x) if ("Int.1" %in% colnames(x)) "a")))

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_Int1_ODC.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_ODC.rds"))



pm <- do.call(cbind, lapply(d, function(x) if ("non Int.1" %in% colnames(x)) x[, "non Int.1", drop = F]))
colnames(pm) <- names(unlist(lapply(d, function(x) if ("non Int.1" %in% colnames(x)) "a")))

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_non_Int1_ODC.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_non_Int1_ODC.rds"))




# for upset
list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_GFAP-low_AST.rds"))

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_gene_list_upset_AST_GFAP-low.csv"), row.names = F)


list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_AST.rds"))

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_gene_list_upset_AST_Int1.csv"), row.names = F)


list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_DAM1_MG.rds"))

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_gene_list_upset_MG_DAM1.csv"), row.names = F)


list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_ODC.rds"))

df <- list$Significant_genes
df <- subset(df, Convergence == 1 & Gradient < 0.001)

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_gene_list_upset_ODC_Int1.csv"), row.names = F)



# prepare for plot gene counts
# Microglia


target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
genes <- unique(target_genes$x)

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata$Age <- scale(metadata$Age)


d <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_DAM1_MG.csv"), row.names = 1)

pm <- log(d)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
s <- t(scale(t(pm[target.genes, ])))


list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_DAM1_MG.rds"))
gen <- c("Apoe", "Ctsb", "Trem2", "Abi3", "Maf")
out.list <- list()
for (i in gen) {
  print(i)
  pred_df <- get_mean_95CI(s, list, metadata[match(colnames(s), metadata$GSM), ], gene = i)
  pred_df$scsn_with_n <- pred_df$Type[1:2][match(pred_df$scsn, pred_df$scsn[1:2])]
  out.list[[i]] <- pred_df
}

saveRDS(out.list, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_distirbution_count_DAM1_MG.rds"))




d <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_GFAP-low_AST.csv"), row.names = 1)

pm <- log(d)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
s <- t(scale(t(pm[target.genes, ])))


list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_GFAP-low_AST.rds"))
gen <- subset(list$Significant_genes, `q_Age:Model` < 0.05)$Gene
out.list <- list()
for (i in gen) {
  print(i)
  pred_df <- get_mean_95CI(s, list, metadata[match(colnames(s), metadata$GSM), ], gene = i)
  pred_df$scsn_with_n <- pred_df$Type[1:2][match(pred_df$scsn, pred_df$scsn[1:2])]
  out.list[[i]] <- pred_df
}

saveRDS(out.list, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_distirbution_count_GFAP-low_AST.rds"))



d <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_Int1_ODC.csv"), row.names = 1)

pm <- log(d)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
s <- t(scale(t(pm[target.genes, ])))


list <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_ODC.rds"))
gen <- list$Significant_genes$Gene
out.list <- list()
for (i in gen) {
  print(i)
  pred_df <- get_mean_95CI(s, list, metadata[match(colnames(s), metadata$GSM), ], gene = i)
  pred_df$scsn_with_n <- pred_df$Type[1:2][match(pred_df$scsn, pred_df$scsn[1:2])]
  out.list[[i]] <- pred_df
}

saveRDS(out.list, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_distirbution_count_Int1_ODC.rds"))



d <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_DAM1_MG.csv"), row.names = 1)
d_norm <- log10(d)
norm_mg <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))

d <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_GFAP-low_AST.csv"), row.names = 1)
d_norm <- log10(d)
norm_ast <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))

d <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_pseudobulk_list_Int1_ODC.csv"), row.names = 1)
d_norm <- log10(d)
norm_odc <- apply(d_norm, 1, function(x) mean(as.numeric(x), na.rm = T))

df <- data.frame(Celltype = rep(c("GFAP-low", "DAM1", "Int.1"), each = length(norm_ast)),
                 Normalized_count = c(-sort(-norm_ast), -sort(-norm_mg), -sort(-norm_odc)),
                 Normalized_cumsum = c(cumsum(-sort(-norm_ast)), cumsum(-sort(-norm_mg)), cumsum(-sort(-norm_odc))),
                 Genes = names(c(-sort(-norm_ast), -sort(-norm_mg), -sort(-norm_odc))),
                 Index = rep(1 : length(norm_ast), 3))

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_top1000_count_info.csv"), row.names = F)


df1 <- read.csv("data/figure_data/2_semi_automated_celltype_annotation/3_top1000_count_info.csv")
df2 <- read.csv("data/figure_data/3_subtype_annotation/3_top1000_count_info.csv")
df1 <- df1 %>% group_by(Celltype) %>% mutate(Cumsum_density = Normalized_cumsum / max(Normalized_cumsum))
df2 <- df2 %>% group_by(Celltype) %>% mutate(Cumsum_density = Normalized_cumsum / max(Normalized_cumsum))
df1 <- subset(df1, Index == 1000)
df2 <- subset(df2, Index == 1000)
df <- rbind(df1, df2)
mean(df$Cumsum_density) # 0.7946215
sd(df$Cumsum_density) # 0.0452528




result_ast <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_GFAP-low_AST.rds"))
result_mg <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_DAM1_MG.rds"))
result_odc <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_ODC.rds"))

df_ast <- subset(result_ast$Significant_genes, `q_Age:Model` < 0.05)[, c(1,4,7,8)]
df_mg <- subset(result_mg$Significant_genes, `q_Age:Model` < 0.05)[, c(1,4,7,8)]
df_odc <- subset(result_odc$Significant_genes, `q_Age:Model` < 0.05)[, c(1,4,7,8)]

df_ast$Celltype <- "GFAP-low"
df_mg$Celltype <- "DAM1"
df_odc$Celltype <- "Int.1"

df_age_ad <- rbind(df_ast, df_mg, df_odc)

write.csv(df_age_ad, "data/figure_data/3_subtype_annotation/3_age_ad_related_genes_glmm.csv", row.names = F)


