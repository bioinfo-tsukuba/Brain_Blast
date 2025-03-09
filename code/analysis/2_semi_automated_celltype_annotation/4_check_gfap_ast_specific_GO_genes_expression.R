### this is after analysis script 5_7 !!!!!!!

library(clusterProfiler)
library(dplyr)
library(Seurat)
library(openxlsx)


setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
ego <- readRDS("5_7_GFAP-low_Weeks_old_FC_enrich.rds")

result <- ego@result
result <- subset(result, qvalue < 0.05)


genes <- result$geneID[c(7,9)] # genes in tissue development and wnt signal pathway
target_genes <- unique(unlist(strsplit(genes, "/")))




setwd("~/brain_blast/folder_for_paper/metadata")
metadata <- read.csv("3_all_criteria_true_datasets.csv")
metadata$weeks_old <- as.numeric(metadata$weeks_old)


# retrieve data of WT or AD in which mice weeks old is between 7 and 60
setwd("~/brain_blast/paper_scraping/10x_mouse_cortex_240911/annotated_all") # check existed GSM
f <- list.files()
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

m <- subset(metadata, GSM %in% gsm & generalized_model %in% c("WT", "AD"))
m <- subset(m, weeks_old < 60 & weeks_old > 7)


target.files <- f[gsm %in% m$GSM]
gsms <- unlist(lapply(strsplit(target.files, "_"), function(x) x[2]))

pseudobulk.list <- list()


for (file in target.files[!(gsms %in% names(pseudobulk.list))]) {
  setwd("~/brain_blast/paper_scraping/10x_mouse_cortex_240911/annotated_all") 
  
  
  d <- readRDS(file)
  d@images <- list()
  
  d$After_DDQC_Brain <- as.character(d$After_DDQC_Brain)
  d <- d[rownames(d) %in% target_genes, ]
  
  # celltype-wise RNA count meta information
  
  target_celltype <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                       "Oligodendrocytes", "Endothelial cells", "GABAergic neurons",
                       "Glutamatergic neurons")
  
  if (sum(target_celltype %in% d$After_DDQC_Brain) > 0) {
    
    s <- subset(d, After_DDQC_Brain %in% target_celltype)
    
    
    if (ncol(s) > 1) {
      celltype <- unique(s$After_DDQC_Brain)
      
      count <- 0
      for (cells in celltype) {
        ss <- subset(s, After_DDQC_Brain == cells)
        
        log.norm.count <- ss@assays[["RNA"]]@data
        pseudo.count <- apply(log.norm.count, 1, median)
        pseudo.count <- exp(pseudo.count)
        
        df <- data.frame(Gene = names(pseudo.count),
                         Count = pseudo.count,
                         Celltype = cells)
        
        if (count == 0) {
          pseudo.df <- df
        } else {
          pseudo.df <- rbind(pseudo.df, df)
        }
        count <- count + 1
      }
      
      pseudo.df$GSM <- unique(d$GSM)
      
      rownames(pseudo.df) <- 1:nrow(pseudo.df)
      
      pseudobulk.list[[unique(d$GSM)]] <- pseudo.df
    }
  }
  
  cat(file, "\n")
}


pl <- do.call(rbind, pseudobulk.list)

setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
write.csv(pl, "2_4_pseudocount_GFAP-low_GO_genes.csv", row.names = F)

