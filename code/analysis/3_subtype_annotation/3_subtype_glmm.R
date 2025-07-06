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

pm <- do.call(cbind, lapply(d, function(x) x[, "DAM1", drop = F]))
colnames(pm) <- names(d)

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_DAM1_MG_pseudobulk_list.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_DAM1_MG.rds"))



# for Astrocyte
d <- readRDS("data/processed_data/3_subtype_annotation/1_GFAP-low_astrocyte_median_count.rds")

pm <- do.call(cbind, lapply(d, function(x) x[, "GFAP-low", drop = F]))
colnames(pm) <- names(d)

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_AST_pseudobulk_list.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_GFAP-low_AST.rds"))



d <- readRDS("data/processed_data/3_subtype_annotation/1_Int1_astrocyte_median_count.rds")

pm <- do.call(cbind, lapply(d, function(x) x[, "Int.1", drop = F]))
colnames(pm) <- names(d)

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_AST_pseudobulk_list.csv"))


pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_AST.rds"))




# for oligodendrocyte
d <- readRDS("data/processed_data/3_subtype_annotation/1_Int1_oligodendrocyte_median_count.rds")

pm <- do.call(cbind, lapply(d, function(x) x[, "Int.1", drop = F]))
colnames(pm) <- names(d)

write.csv(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_ODC_pseudobulk_list.csv"))

pm <- log(pm)
norm <- apply(pm, 1, function(x) {
  x <- x[!is.na(x)]
  mean(abs(x))
})

target.genes <- names(norm)[rank(-norm) < 1001]
pm <- t(scale(t(pm[target.genes, ])))
result_dam1 <- perform_glmm(pm, metadata[match(colnames(pm), metadata$GSM), ])

saveRDS(result_dam1, paste0("data/processed_data/", sub.project, "/", STEP, "_GLMM_Int1_ODC.rds"))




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


