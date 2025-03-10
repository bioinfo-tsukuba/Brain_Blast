library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "2_semi_automated_celltype_annotation"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


metadata <- read.csv(paste0("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv"))
metadata$weeks_old <- as.numeric(metadata$weeks_old)


# retrieve data of WT or AD in which mice weeks old is between 7 and 60
sctype.annotated.all.path <- "~/brain_blast/All_annotated"
f <- list.files(sctype.annotated.all.path)
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

m <- subset(metadata, GSM %in% gsm & generalized_model %in% c("WT", "AD"))
m <- subset(m, weeks_old < 60 & weeks_old > 7)

target.files <- f[gsm %in% m$GSM]

pseudobulk.list <- list()
metalist1 <- list()
metalist2 <- list()
metalist3 <- list()

MG.path <- "~/brain_blast/All_microglia"
Ast.path <- "~/brain_blast/All_astrocyte"
Olg.path <- "~/brain_blast/All_oligodendrocyte"


target.cells <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                  "Oligodendrocytes", "Endothelial cells", "GABAergic neurons", "Glutamatergic neurons")

target_genes <- read.csv(paste0("data/metadata/", sub.project, "/0_reference_genes.csv"))
target_genes <- unique(target_genes$x)

gsms <- unlist(lapply(strsplit(target.files, "_"), function(x) x[2]))


for (file in target.files[!(gsms %in% names(metalist1))]) {
  cat("import data... ")
  
  d <- readRDS(file.path(sctype.annotated.all.path, file))
  m <- d@meta.data
  
  # celltype-wise RNA count meta information
  m <- subset(m, After_DDQC_Brain %in% target.cells)
  
  if (nrow(m) > 1) {
    # summarize metadata
    m <- summarize_metadata(m, metadata)
    metalist1[[unique(m$GSM)]] <- m

    # glial cluster-wise sctype-score
    sctype.score <- summarize_sctype_score(d)
    metalist2[[unique(m$GSM)]] <- sctype.score

    # create median pseudobulk and its marker gene expression
    pseudo.list <- create_glial_median_pseudobulk_count_list(d, target.cells, target_genes)
    
    metalist3[[unique(m$GSM)]] <- pseudo.list$paseudpobulk_marker_gene
    pseudobulk.list[[unique(m$GSM)]] <- pseudo.list$pseudobulk_all_gene
  }
  cat(file, "\n")
}


meta1 <- do.call(rbind, metalist1)
meta3 <- do.call(rbind, metalist3)

write.csv(meta1, paste0("data/figure_data/", sub.project, "/", STEP, "_celltype_RNA_count_meta_information.csv"), row.names = F)
write.csv(meta3, paste0("data/figure_data/", sub.project, "/", STEP, "_pseudocount_marker_genes.csv"), row.names = F)


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
saveRDS(metalist2, paste0("data/processed_data/", sub.project, "/", STEP, "_celltype_median_sctype_score.rds"))
saveRDS(pseudobulk.list, paste0("data/processed_data/", sub.project, "/", STEP, "_celltype_median_count.rds"))


m <- readRDS(paste0("data/processed_data/", sub.project, "/", STEP, "_celltype_median_sctype_score.rds"))
m <- lapply(m, function(x) {
  x <- x[rownames(x) %in% target.cells, colnames(x) %in% target.cells, drop = F]
  data.frame(ScType_score = matrix(x, ncol = 1),
             Cell = rep(rownames(x), ncol(x)),
             Celltype = rep(colnames(x), each = nrow(x)))
})
df <- cbind(do.call(rbind, m))
df$GSM <- rep(names(m), unlist(lapply(m, nrow)))


write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_celltype_median_sctype_score.csv"), row.names = F)





