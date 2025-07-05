library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "3_subtype_annotation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
target_genes <- unique(target_genes$x)

metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)

log_file <- read.csv(paste0("data/processed_data/2_semi_automated_celltype_annotation/1_log/250616_142947.csv"))

# for microglia
target_gsm <- log_file$GSM[grepl(" MG", log_file$Comment)]
list <- create_pseudobulk_summary_list(subset(metadata, GSM %in% target_gsm), glia = "Microglial cells", target_subtype = "DAM1", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_DAM1_microglia_median_count.rds"))

df <- read.csv(paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_median_sctype_score.csv"))
target <- "DAM1"
df1 <- df %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df2 <- df %>% filter(Cell == target, Celltype != target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df3 <- df %>% filter(Cell != target, Celltype == target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df <- rbind(df1, df2, df3)
colnames(df)[2:3] <- c("Celltype", "Cell")
df$Celltype <- ifelse(df$Celltype, "DAM1", "non-DAM1")
df$Cell <- ifelse(df$Cell, "DAM1", "non-DAM1")
p <- pairwise.wilcox.test(x = df$Score,　g = interaction(df$Celltype, df$Cell),　p.adjust.method = "BH")
# > p$p.value
#                       DAM1.DAM1 non-DAM1.DAM1 DAM1.non-DAM1
# non-DAM1.DAM1     1.692368e-168            NA            NA
# DAM1.non-DAM1     1.044366e-141  1.604253e-02            NA
# non-DAM1.non-DAM1  5.295839e-22 3.013953e-149 1.764884e-127


# for astrocyte
target_gsm <- log_file$GSM[grepl(" Ast", log_file$Comment)]
list <- create_pseudobulk_summary_list(subset(metadata, GSM %in% target_gsm), glia = "Astrocytes", target_subtype = "GFAP-low", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_count.rds"))

df <- read.csv(paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_sctype_score.csv"))
target <- "GFAP-low"
df1 <- df %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df2 <- df %>% filter(Cell == target, Celltype != target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df3 <- df %>% filter(Cell != target, Celltype == target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df <- rbind(df1, df2, df3)
colnames(df)[2:3] <- c("Celltype", "Cell")
df$Celltype <- ifelse(df$Celltype, "GFAP-low", "non-GFAP-low")
df$Cell <- ifelse(df$Cell, "GFAP-low", "non-GFAP-low")
p <- pairwise.wilcox.test(x = df$Score,　g = interaction(df$Celltype, df$Cell),　p.adjust.method = "BH")
# > p$p.value
# GFAP-low.GFAP-low non-GFAP-low.GFAP-low GFAP-low.non-GFAP-low
# non-GFAP-low.GFAP-low         4.538086e-203                    NA                    NA
# GFAP-low.non-GFAP-low         7.809169e-181           2.90880e-34                    NA
# non-GFAP-low.non-GFAP-low      3.473780e-06          4.48225e-206         1.920237e-175


list <- create_pseudobulk_summary_list(subset(metadata, GSM %in% target_gsm), glia = "Astrocytes", target_subtype = "Int.1", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_count.rds"))


df <- read.csv(paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_sctype_score.csv"))
target <- "Int.1"
df1 <- df %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df2 <- df %>% filter(Cell == target, Celltype != target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df3 <- df %>% filter(Cell != target, Celltype == target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df <- rbind(df1, df2, df3)
colnames(df)[2:3] <- c("Celltype", "Cell")
df$Celltype <- ifelse(df$Celltype, "Int.1", "non-Int.1")
df$Cell <- ifelse(df$Cell, "Int.1", "non-Int.1")
p <- pairwise.wilcox.test(x = df$Score,　g = interaction(df$Celltype, df$Cell),　p.adjust.method = "BH")
# > p$p.value
# Int.1.Int.1 non-Int.1.Int.1 Int.1.non-Int.1
# non-Int.1.Int.1     3.737482e-163              NA              NA
# Int.1.non-Int.1     8.440813e-133    5.070073e-16              NA
# non-Int.1.non-Int.1  1.222744e-09   2.342634e-207   2.181926e-160


# for oligodendrocyte
target_gsm <- log_file$GSM[grepl(" Olg", log_file$Comment)]
list <- create_pseudobulk_summary_list(subset(metadata, GSM %in% target_gsm), glia = "Oligodendrocytes", target_subtype = "Int.1", target_genes)

write.csv(list$Proportion_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_RNA_count_meta_information.csv"), row.names = F)
write.csv(list$Pseudobulk_marker_median_expression_df, 
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_pseudocount_marker_genes.csv"), row.names = F)
write.csv(list$ScType_score_df,
          paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_sctype_score.csv"), row.names = F)
saveRDS(list$Median_pseudobulk_list, 
        paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_count.rds"))


df <- read.csv(paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_sctype_score.csv"))
target <- "Int.1"
df1 <- df %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df2 <- df %>% filter(Cell == target, Celltype != target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df3 <- df %>% filter(Cell != target, Celltype == target) %>% group_by(GSM, Celltype == target, Cell == target) %>% summarize(Score = mean(ScType_score))
df <- rbind(df1, df2, df3)
colnames(df)[2:3] <- c("Celltype", "Cell")
df$Celltype <- ifelse(df$Celltype, "Int.1", "non-Int.1")
df$Cell <- ifelse(df$Cell, "Int.1", "non-Int.1")
p <- pairwise.wilcox.test(x = df$Score,　g = interaction(df$Celltype, df$Cell),　p.adjust.method = "BH")
# > p$p.value
# Int.1.Int.1 non-Int.1.Int.1 Int.1.non-Int.1
# non-Int.1.Int.1     4.833303e-131              NA              NA
# Int.1.non-Int.1      1.913037e-97    8.991959e-05              NA
# non-Int.1.non-Int.1  1.068902e-04   6.548690e-147    3.36747e-108

