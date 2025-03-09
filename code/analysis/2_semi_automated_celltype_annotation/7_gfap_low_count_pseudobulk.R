### this is after analysis script 4_5 !!!!!!!

library(dplyr)
library(clusterProfiler)

setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
l <- readRDS("2_6_all_celltype_median_count.rds")

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
ego <- readRDS("5_7_GFAP-low_Weeks_old_enrich.rds")

result <- ego@result
result <- result[c(3,5), 8]

gene <- unique(unlist(strsplit(result, "/")))

df <- lapply(l, function(x){
  cell <- colnames(x)
  y <- x[gene, ]
  data.frame(Count = matrix(y, ncol = 1),
             Gene = rep(gene, length(cell)),
             Celltype = rep(cell, each = length(gene)))
})
id <- rep(names(l), unlist(lapply(df, nrow)))

df <- do.call(rbind, df)
df$GSM <- id


setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
df <- write.csv(df, "2_7_pseudocount_nb_GFAP-low_GO_genes.csv", row.names = F)





