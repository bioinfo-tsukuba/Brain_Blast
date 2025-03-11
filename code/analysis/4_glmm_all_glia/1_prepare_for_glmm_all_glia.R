
# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "4_glmm_all_glia"
STEP <- 1


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

target_genes <- read.csv(paste0("data/metadata/0_reference_genes.csv"))
genes <- unique(target_genes$x)


metadata <- read.csv(paste0("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv"))
metadata$weeks_old <- as.numeric(metadata$weeks_old)
metadata$sex[metadata$sex == "unspecified"] <- "Unknown"



d <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_all_celltype_median_count.rds")

# for microglia
pm <- pseudo.bulk.list(d, "Microglial cells", genes, metadata)
pa <- pseudo.bulk.list(d, "Astrocytes", genes, metadata)
po <- pseudo.bulk.list(d, "Oligodendrocytes", genes, metadata)


saveRDS(pm, paste0("data/processed_data/", sub.project, "/", STEP, "_microglia_pseudobulk_list.rds"))
saveRDS(pa, paste0("data/processed_data/", sub.project, "/", STEP, "_astrocyte_pseudobulk_list.rds"))
saveRDS(po, paste0("data/processed_data/", sub.project, "/", STEP, "_oligodendrocyte_pseudobulk_list.rds"))



