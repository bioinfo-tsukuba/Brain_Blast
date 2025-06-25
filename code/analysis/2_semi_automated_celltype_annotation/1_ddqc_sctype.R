library(Seurat)
library(openxlsx)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggforce)

# install.packages("doFuture")
library(foreach); library(future); library(doFuture); library(progressr); library(filelock)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "2_semi_automated_celltype_annotation"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")


# 2025 June 16
metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age >= 2)

Systematic_annotation_v2(metadata, exclude.existed.annotated.GSM = F, n_core = 16, add_log_to_latest = F)


df <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_log/", "250616_142947.csv"))
df <- subset(df, Comment != "Data is not a count data")
df$GSE <- metadata$GSE[match(df$GSM, metadata$GSM)]
mean((df$n_cell_before_DDQC - df$n_cell_after_DDQC) / df$n_cell_before_DDQC) # 0.271967
sd((df$n_cell_before_DDQC - df$n_cell_after_DDQC) / df$n_cell_before_DDQC) # 0.08081873
sum(df$n_cell_before_DDQC) # 9324774
sum(df$n_cell_after_DDQC) # 6598076


df_long <- df %>%
  separate_rows(detected_celltypes, detected_celltypes_num, sep = ";") %>%
  rename(Celltype = detected_celltypes, Cell_num = detected_celltypes_num) %>%
  group_by(Celltype) %>% summarise(n_GSM = length(unique(GSM)), n_Cell = sum(as.numeric(Cell_num)))

df_long <- df_long[order(-df_long$n_GSM), ]

write.csv(df_long, "data/figure_data/2_semi_automated_celltype_annotation/1_dataset_num_including_others.csv", row.names = F)


df <- read.csv(paste0("data/processed_data/", sub.project, "/", STEP, "_log/", "250616_142947.csv"))
df <- subset(df, Comment != "Data is not a count data")

list <- list(EN = df$GSM[grepl("Glutama", df$detected_celltypes)],
             IN = df$GSM[grepl("GABA", df$detected_celltypes)],
             OPC = df$GSM[grepl("precursor", df$detected_celltypes)],
             AST = df$GSM[grepl("Astro", df$detected_celltypes)],
             MG = df$GSM[grepl("Micro", df$detected_celltypes)],
             ODC = df$GSM[grepl("Oligodendrocytes", df$detected_celltypes)],
             EC = df$GSM[grepl("Endot", df$detected_celltypes)])
saveRDS(list, "data/figure_data/2_semi_automated_celltype_annotation/1_GSM_upset.rds")





# 2025 May 18
metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age >= 2)

Systematic_annotation_v2(metadata, exclude.existed.annotated.GSM = F, n_core = 4, add_log_to_latest = T)



# 2025 April 30


########################### example data for sanity check

f <- "GSE175546_GSM5341444_original.rds"
data <- readRDS(paste0("~/brain_blast/All_seurat_object/", f))

if (data@version == "5.0.1") {
  data[["RNA"]] <- as(object = data[["RNA"]], Class = "Assay")
}

marker_gene_table <- read.xlsx("data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx")
database = "Brain"
source_db = "ScType"
gene_set_list <- F0.get_gene_list(marker_gene_table, database, source_db)

d <- DDQC.ScType(data, gene_set_list)
saveRDS(d, paste0("data/figure_data/", sub.project, "/", STEP, "_GSE175546_GSM5341444_Before_DDQC.rds"))

d@images <- list()
d <- DDQC.ScType(subset(d, DDQC == "Pass"), gene_set_list, run.DDQC = F, annotation = "After_DDQC_")

saveRDS(d, paste0("data/figure_data/", sub.project, "/", STEP, "_GSE175546_GSM5341444_After_DDQC.rds"))



metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250430.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata <- subset(metadata, Age >= 2)

Systematic_annotation(metadata, exclude.existed.annotated.GSM = F)




