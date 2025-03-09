library(Seurat)
library(openxlsx)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggforce)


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

pseudobulk.list <- list()
metalist1 <- list()
metalist2 <- list()
metalist3 <- list()


MG.path <- "~/brain_blast/paper_scraping/10x_mouse_cortex_240911/annotated_microglia"
Ast.path <- "~/brain_blast/paper_scraping/10x_mouse_cortex_240911/annotated_astrocyte"
Olg.path <- "~/brain_blast/paper_scraping/10x_mouse_cortex_240911/annotated_oligodendrocyte"


gsms <- unlist(lapply(strsplit(target.files, "_"), function(x) x[2]))


for (file in target.files[!(gsms %in% names(metalist1))]) {
  setwd("~/brain_blast/paper_scraping/10x_mouse_cortex_240911/annotated_all") 

  cat("1... ")
  
  d <- readRDS(file)
  m <- d@meta.data
  
  # celltype-wise RNA count meta information
  m <- subset(m, After_DDQC_Brain %in% c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                                         "Oligodendrocytes", "Endothelial cells", "Mature neurons", "GABAergic neurons",
                                         "Glutamatergic neurons", "Dopaminergic neurons", "Cholinergic neurons"))
  
  if (nrow(m) > 1) {
    m <- m %>% group_by(After_DDQC_Brain) %>%
      summarise(GSM = unique(GSM),
                GSE = unique(GSE),
                nCell = length(nCount_RNA),
                nCount_RNA = median(nCount_RNA),
                nFeature_RNA = median(nFeature_RNA),
                mt.percent = median(mt.percent),
                Rps.percent = median(Rps.percent),
                Rpl.percent = median(Rpl.percent))
    
    m$After_DDQC_Brain <- as.character(m$After_DDQC_Brain)
    m$weeks_old <- metadata$weeks_old[metadata$GSM == unique(m$GSM)]
    m$sex <- metadata$sex[metadata$GSM == unique(m$GSM)]
    m$model <- metadata$generalized_model[metadata$GSM == unique(m$GSM)]
    
    
    metalist1[[unique(m$GSM)]] <- m
    


    cat("2... ")

    # glial cluster-wise sctype-score
    image <- d@images
    sctype.score <- as.data.frame(t(image$ScType_Brain_by_cell_matrix))
    sctype.score <- do.call(cbind, lapply(split(sctype.score, d$After_DDQC_Brain), function(x) {
      apply(x, 2, median)
    }))


    metalist2[[unique(m$GSM)]] <- sctype.score



    # create median pseudobulk and its marker gene expression

    marker.genes <- d@images[["ScType_Brain_geneset"]]
    marker.genes <- marker.genes[c("Astrocytes", "Microglial cells", "Oligodendrocytes")]

    marker.genes <- data.frame(Gene = unlist(marker.genes),
                               Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))


    cat("3... ")

    count <- 0
    for (glia.file in c(MG.path, Ast.path, Olg.path)) {
      f <- list.files(glia.file)
      f <- f[grepl(gsub("_ScType.rds", "", file), f)]
      if (length(f) == 1) {
        setwd(glia.file)
        s <- readRDS(f)

        log.norm.count <- s@assays[["RNA"]]@data
        pseudo.count <- apply(log.norm.count, 1, median)
        pseudo.count <- exp(pseudo.count)

        celltype <- unique(s$After_DDQC_Brain)

        if (count == 0) {
          pseudo.df <- as.data.frame(pseudo.count)
          colnames(pseudo.df) <- celltype

          pseudo.df.sub <- as.data.frame(pseudo.df[marker.genes$Gene, ])
          colnames(pseudo.df.sub) <- "Count"
          pseudo.df.sub <- cbind(pseudo.df.sub, marker.genes)
          rownames(pseudo.df.sub) <- 1:nrow(pseudo.df.sub)
          pseudo.df.sub$Celltype <- celltype
          pseudo.df.sub$GSM <- unique(d$GSM)

        } else {
          pseudo.df2 <- as.data.frame(pseudo.count)
          colnames(pseudo.df2) <- celltype
          pseudo.df <- cbind(pseudo.df, pseudo.df2)

          pseudo.df.sub2 <- as.data.frame(pseudo.df2[marker.genes$Gene, ])
          colnames(pseudo.df.sub2) <- "Count"
          pseudo.df.sub2 <- cbind(pseudo.df.sub2, marker.genes)
          rownames(pseudo.df.sub2) <- 1:nrow(pseudo.df.sub2)
          pseudo.df.sub2$Celltype <- celltype
          pseudo.df.sub2$GSM <- unique(d$GSM)

          pseudo.df.sub <- rbind(pseudo.df.sub, pseudo.df.sub2)
        }
        count <- count + 1
      }
    }

    metalist3[[unique(m$GSM)]] <- pseudo.df.sub
    pseudobulk.list[[unique(m$GSM)]] <- pseudo.df
  }

  
  cat(file, "\n")
}


meta1 <- do.call(rbind, metalist1)
meta3 <- do.call(rbind, metalist3)

setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
write.csv(meta1, "2_2_celltype_RNA_count_meta_information.csv", row.names = F)
write.csv(meta3, "2_2_pseudocount_marker_genes.csv", row.names = F)


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
saveRDS(metalist2, "2_2_celltype_median_sctype_score.rds")
saveRDS(pseudobulk.list, "2_2_celltype_median_count.rds")





setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
m <- readRDS("2_2_celltype_median_sctype_score.rds")

target.cells <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                  "Oligodendrocytes", "Endothelial cells", "Mature neurons", "GABAergic neurons",
                  "Glutamatergic neurons", "Dopaminergic neurons", "Cholinergic neurons")

m <- lapply(m, function(x) {
  x <- x[rownames(x) %in% target.cells, colnames(x) %in% target.cells, drop = F]
  data.frame(ScType_score = matrix(x, ncol = 1),
             Cell = rep(rownames(x), ncol(x)),
             Celltype = rep(colnames(x), each = nrow(x)))
})
df <- cbind(do.call(rbind, m))
df$GSM <- rep(names(m), unlist(lapply(m, nrow)))


setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
write.csv(df, "2_2_celltype_median_sctype_score.csv", row.names = F)
