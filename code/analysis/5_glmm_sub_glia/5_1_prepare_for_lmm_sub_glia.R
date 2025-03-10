setwd("~/brain_blast/folder_for_paper/metadata")
genes <- read.csv("reference_genes.csv", row.names = 1)
genes <- genes$x


setwd("~/brain_blast/folder_for_paper/metadata")
metadata <- read.csv("3_all_criteria_true_datasets.csv")
metadata$weeks_old <- as.numeric(metadata$weeks_old)
metadata$sex[metadata$sex == "unspecified"] <- "Unknown"



# for microglia

setwd("~/brain_blast/folder_for_paper/analysis/data/3_subtype_analysis")
d <- readRDS("3_1_sub_microglia_median_count.rds")

pm <- pseudo.bulk.list(d, "DAM1", genes, metadata)

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
saveRDS(pm, "5_1_DAM1_pseudobulk_list.rds")



# for astrocyte

setwd("~/brain_blast/folder_for_paper/analysis/data/3_subtype_analysis")
d <- readRDS("3_1_sub_astrocyte_median_count.rds")

pm <- pseudo.bulk.list(d, "GFAP-low", genes, metadata)

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
saveRDS(pm, "5_1_GFAP-low_pseudobulk_list.rds")



# for oligodendrocyte

setwd("~/brain_blast/folder_for_paper/analysis/data/3_subtype_analysis")
d <- readRDS("3_1_sub_oligodendrocyte_median_count.rds")

pm <- pseudo.bulk.list(d, "Int.1", genes, metadata)

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
saveRDS(pm, "5_1_Int.1_pseudobulk_list.rds")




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


