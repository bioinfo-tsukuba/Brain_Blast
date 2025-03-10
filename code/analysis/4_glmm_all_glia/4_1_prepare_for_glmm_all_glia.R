setwd("~/brain_blast/folder_for_paper/metadata")
genes <- read.csv("reference_genes.csv", row.names = 1)
genes <- genes$x


setwd("~/brain_blast/folder_for_paper/metadata")
metadata <- read.csv("3_all_criteria_true_datasets.csv")
metadata$weeks_old <- as.numeric(metadata$weeks_old)
metadata$sex[metadata$sex == "unspecified"] <- "Unknown"


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")

d <- readRDS("2_2_celltype_median_count.rds")

# for microglia
pm <- pseudo.bulk.list(d, "Microglial cells", genes, metadata)
pa <- pseudo.bulk.list(d, "Astrocytes", genes, metadata)
po <- pseudo.bulk.list(d, "Oligodendrocytes", genes, metadata)


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
saveRDS(pm, "4_1_microglia_pseudobulk_list.rds")
saveRDS(pa, "4_1_astrocyte_pseudobulk_list.rds")
saveRDS(po, "4_1_oligodendrocyte_pseudobulk_list.rds")





pseudo.bulk.list <- function(d, target.cells, genes, metadata) {
  l <- do.call(cbind, lapply(d, function(x) {
    if (target.cells %in% colnames(x)) {
      x <- x[rownames(x) %in% genes, target.cells, drop = F]
      
      mat_aligned <- matrix(NA, 
                            nrow = length(genes), 
                            ncol = ncol(x))
      rownames(mat_aligned) <- genes
      mat_aligned[rownames(x), ] <- x[, 1]
      return(mat_aligned)
    }
  }))
  
  colnames(l) <- colnames(do.call(cbind, lapply(d, function(x) {
    if (target.cells %in% colnames(x)) {
      return(1)
    }
  })))
  
  l <- l[!(apply(l, 1, function(x) mean(x, na.rm = T)) %in% c(1, NaN)), ]
  
  m <- metadata
  rownames(m) <- metadata$GSM
  m <- m[colnames(l), c("GSE", "GSM", "weeks_old", "sex", "cell_or_nuclei", "generalized_model")]
  colnames(m) <- c("GSE", "GSM", "weeks_old", "sex", "scsn", "Model")
  
  return(list(pseudo.count = l, metadata = m))
}


