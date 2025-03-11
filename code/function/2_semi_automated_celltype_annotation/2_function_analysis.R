
summarize_metadata <- function(single.cell.metadata, dataset.metadata) {
  single.cell.metadata <- single.cell.metadata %>% group_by(After_DDQC_Brain) %>%
    summarise(GSM = unique(GSM),
              GSE = unique(GSE),
              nCell = length(nCount_RNA),
              nCount_RNA = median(nCount_RNA),
              nFeature_RNA = median(nFeature_RNA),
              mt.percent = median(mt.percent),
              Rps.percent = median(Rps.percent),
              Rpl.percent = median(Rpl.percent))
  
  single.cell.metadata$After_DDQC_Brain <- as.character(single.cell.metadata$After_DDQC_Brain)
  single.cell.metadata$weeks_old <- dataset.metadata$weeks_old[dataset.metadata$GSM == unique(single.cell.metadata$GSM)]
  single.cell.metadata$sex <- dataset.metadata$sex[dataset.metadata$GSM == unique(single.cell.metadata$GSM)]
  single.cell.metadata$model <- dataset.metadata$generalized_model[dataset.metadata$GSM == unique(single.cell.metadata$GSM)]
  
  
  return(single.cell.metadata)
}


summarize_sctype_score <- function(seurat_object) {
  image <- seurat_object@images
  sctype.score <- as.data.frame(t(image$ScType_Brain_by_cell_matrix))
  sctype.score <- do.call(cbind, lapply(split(sctype.score, seurat_object$After_DDQC_Brain), function(x) {
    apply(x, 2, median)
  }))
  
  return(sctype.score)
}


create_glial_median_pseudobulk_count_list <- function(seurat_object, target_celltype, target_genes) {
  marker.genes <- seurat_object@images[["ScType_Brain_geneset"]]
  marker.genes <- marker.genes[c("Astrocytes", "Microglial cells", "Oligodendrocytes")]
  marker.genes <- data.frame(Gene = unlist(marker.genes),
                             Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))
  marker.genes <- marker.genes[marker.genes$Gene %in% target_genes, ]
  
  
  seurat_object@images <- list()
  seurat_object$After_DDQC_Brain <- as.character(seurat_object$After_DDQC_Brain)
  seurat_object <- seurat_object[rownames(seurat_object) %in% target_genes, ]
  
  
  cat("create pseudobulk... ")
  
  if (sum(target_celltype %in% seurat_object$After_DDQC_Brain) > 0) {
    
    s <- subset(seurat_object, After_DDQC_Brain %in% target_celltype)
    
    
    if (ncol(s) > 1) {
      celltype <- unique(s$After_DDQC_Brain)
      
      counter <- 0
      for (cells in celltype) {
        pseudo.count <- rep(NA, length(target_genes))
        names(pseudo.count) <- target_genes
        
        ss <- subset(s, After_DDQC_Brain == cells)
        
        if (nrow(ss) > 30) { 
          log.norm.count <- ss@assays[["RNA"]]@data
          count <- apply(log.norm.count, 1, median)
          count <- exp(count)
          
          pseudo.count[names(count)] <- count
          
          df <- as.matrix(pseudo.count)
          colnames(df) <- cells
          
          df.sub <- as.data.frame(df[marker.genes$Gene, ])
          colnames(df.sub) <- "Count"
          df.sub <- cbind(df.sub, marker.genes)
          rownames(df.sub) <- 1:nrow(df.sub)
          df.sub$Celltype <- cells
          df.sub$GSM <- unique(seurat_object$GSM)
          
          if (counter == 0) {
            pseudo.df <- df
            pseudo.df.sub <- df.sub
          } else {
            pseudo.df <- cbind(pseudo.df, df)
            pseudo.df.sub <- rbind(pseudo.df.sub, df.sub)
          }
          counter <- counter + 1
        }
      }
    }
  }
  
  return(list(pseudobulk_all_gene = pseudo.df, paseudpobulk_marker_gene = pseudo.df.sub))
}






