library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)


Ast.path <- "~/BB/annotated_astrocyte"

# retrieve data of WT or AD in which mice weeks old is between 7 and 60
setwd(Ast.path) # check existed GSM
f <- list.files()
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))



setwd("~/BB/metadata")
metadata <- read.csv("3_all_criteria_true_datasets.csv")
metadata$weeks_old <- as.numeric(metadata$weeks_old)
m <- subset(metadata, GSM %in% gsm & generalized_model %in% c("WT", "AD"))
m <- subset(m, weeks_old < 60 & weeks_old > 7)


target.files <- f[gsm %in% m$GSM]

pseudobulk.list <- list()
metalist1 <- list()
metalist2 <- list()
metalist3 <- list()


gsms <- unlist(lapply(strsplit(target.files, "_"), function(x) x[2]))


for (file in target.files[!(gsms %in% names(metalist1))]) {
  setwd(Ast.path) 
  
  cat("1... ")
  
  d <- readRDS(file)
  m <- d@meta.data
  image <- d@images
  
  if (nrow(m) > 1) {
    # create median pseudobulk and its marker gene expression
    
    marker.genes <- image$`ScType_Astrocytes_geneset`
    marker.genes <- marker.genes[c("Int.1")]
    
    marker.genes <- data.frame(Gene = unlist(marker.genes),
                               Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))
    
    if ("Int.1" %in% m$GreenGS_Astrocytes) {
      cat("3... ")
      d@images <- list()
      
      
      # for GFAP-low
      
      d1 <- subset(d, GreenGS_Astrocytes == "Int.1")
      
      log.norm.count <- d1@assays[["RNA"]]@data
      pseudo.count <- apply(log.norm.count, 1, median)
      pseudo.count <- exp(pseudo.count)
      
      
      pseudo.df <- as.data.frame(pseudo.count)
      colnames(pseudo.df) <- "Int.1"
      
      pseudo.df.sub <- as.data.frame(pseudo.df[marker.genes$Gene, ])
      colnames(pseudo.df.sub) <- "Count"
      pseudo.df.sub <- cbind(pseudo.df.sub, marker.genes)
      rownames(pseudo.df.sub) <- 1:nrow(pseudo.df.sub)
      pseudo.df.sub$Celltype <- "Int.1"
      pseudo.df.sub$GSM <- unique(d$GSM)
      
      
      # for other than GFAP-low
      
      d2 <- subset(d, GreenGS_Astrocytes != "Int.1")
      
      log.norm.count <- d2@assays[["RNA"]]@data
      pseudo.count2 <- apply(log.norm.count, 1, median)
      pseudo.count2 <- exp(pseudo.count2)
      
      
      pseudo.df2 <- as.data.frame(pseudo.count2)
      colnames(pseudo.df2) <- "non Int.1"
      
      pseudo.df.sub2 <- as.data.frame(pseudo.df2[marker.genes$Gene, ])
      colnames(pseudo.df.sub2) <- "Count"
      pseudo.df.sub2 <- cbind(pseudo.df.sub2, marker.genes)
      rownames(pseudo.df.sub2) <- 1:nrow(pseudo.df.sub2)
      pseudo.df.sub2$Celltype <- "non Int.1"
      pseudo.df.sub2$GSM <- unique(d$GSM)
      
      
      # merge pseudo bulk data
      pseudo.df <- cbind(pseudo.df, pseudo.df2)
      pseudo.df.sub <- rbind(pseudo.df.sub, pseudo.df.sub2)
      
      pseudo.df.sub <- subset(pseudo.df.sub, !is.na(Count))
      
      
      metalist3[[unique(m$GSM)]] <- pseudo.df.sub
      pseudobulk.list[[unique(m$GSM)]] <- pseudo.df
    }
  }
  
  
  cat(file, "\n")
}


meta3 <- do.call(rbind, metalist3)

setwd("~/BB/while_repairing")
write.csv(meta3, "NASH_3_1_Int.1_astrocyte_pseudocount_marker_genes.csv", row.names = F)

saveRDS(pseudobulk.list, "NASH_3_1_Int.1_astrocyte_median_count.rds")












