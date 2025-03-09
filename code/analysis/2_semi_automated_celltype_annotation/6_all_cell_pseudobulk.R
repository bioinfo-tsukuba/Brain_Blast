### this is after analysis script 4_5 !!!!!!!

library(dplyr)
library(Seurat)
library(openxlsx)

setwd("~/brain_blast/folder_for_paper/metadata")
df <- read.csv("reference_genes.csv")

target_genes <- unique(df$x)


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
      
      counter <- 0
      for (cells in celltype) {
        pseudo.count <- rep(NA, length(target_genes))
        names(pseudo.count) <- target_genes
        
        ss <- subset(s, After_DDQC_Brain == cells)
        
        log.norm.count <- ss@assays[["RNA"]]@data
        count <- apply(log.norm.count, 1, median)
        count <- exp(count)
        
        pseudo.count[names(count)] <- count
        
        df <- as.matrix(pseudo.count)
        colnames(df) <- cells
        
        if (counter == 0) {
          pseudo.df <- df
        } else {
          pseudo.df <- cbind(pseudo.df, df)
        }
        counter <- counter + 1
      }
      
      pseudobulk.list[[unique(d$GSM)]] <- pseudo.df
    }
  }
  
  cat(file, "\n")
}


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
saveRDS(pseudobulk.list, "2_6_all_celltype_median_count.rds")


l <- readRDS("2_6_all_celltype_median_count.rds")


















