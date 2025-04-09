

create_pseudobulk_summary_list <- function(metadata, glia = NULL, target_subtype = NULL, target_genes) {
  if (is.null(target_subtype)) {
    stop("specify glial subtype")
  }
  if (length(target_subtype) > 1) {
    stop("target sub glia should be one by one")
  }
  
  target_path <- return_target_glia_path(glia)
  
  f <- list.files(target_path)
  gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))
  
  
  target.files <- f[gsm %in% metadata$GSM]
  
  pseudobulk.list <- list()
  metalist1 <- list()
  metalist2 <- list()
  metalist3 <- list()
  
  
  gsms <- unlist(lapply(strsplit(target.files, "_"), function(x) x[2]))
  
  
  for (file in target.files) {
    cat("import seurat object ... ")
    
    d <- readRDS(file.path(target_path, file))
    m <- d@meta.data
    
    if (nrow(m) > 1) {
      m <- summarize_metadata(m, metadata, glia)
      metalist1[[unique(m$GSM)]] <- m
      
      # glial cluster-wise sctype-score
      sctype.score <- summarize_subglia_sctype_score(d, glia)
      metalist2[[unique(m$GSM)]] <- sctype.score
      
      # create median pseudobulk and its marker gene expression
      pseudo.list <- create_subglial_median_pseudobulk_count_list(d, glia, target_subtype, target_genes)
      
      if (!is.null(pseudo.list)) {
        metalist3[[unique(m$GSM)]] <- pseudo.list$paseudpobulk_marker_gene
        pseudobulk.list[[unique(m$GSM)]] <- pseudo.list$pseudobulk_all_gene
      }
    }
    cat(file, "\n")
  }
  
  proportion_matrix <- do.call(rbind, metalist1)
  marker_pseudobulk_matrix <- do.call(rbind, metalist3)
  
  sctype_score_matrix <- metalist2
  target.cells <- unique(unlist(lapply(sctype_score_matrix, colnames)))
  
  sctype_score_matrix <- lapply(sctype_score_matrix, function(x) {
    x <- x[rownames(x) %in% target.cells, colnames(x) %in% target.cells, drop = F]
    data.frame(ScType_score = matrix(x, ncol = 1),
               Cell = rep(rownames(x), ncol(x)),
               Celltype = rep(colnames(x), each = nrow(x)))
  })
  sctype_score_df <- cbind(do.call(rbind, sctype_score_matrix))
  sctype_score_df$GSM <- rep(names(sctype_score_matrix), unlist(lapply(sctype_score_matrix, nrow)))
  
  
  output.list <- list(Proportion_df = proportion_matrix,
                      ScType_score_df = sctype_score_df,
                      Pseudobulk_marker_median_expression_df = marker_pseudobulk_matrix,
                      Median_pseudobulk_list = pseudobulk.list)
  return(output.list)
}


return_target_glia_path <- function(glia = NULL) {
  if (is.null(glia)) {
    stop("specify glia")
  }
  path.list <- list(`Microglial cells` = "~/brain_blast/All_microglia",
                    Astrocytes = "~/brain_blast/All_astrocyte",
                    Oligodendrocytes = "~/brain_blast/All_oligodendrocyte")
  
  if (!(glia %in% names(path.list))) {
    stop(paste0("not correct glia name. it should be one of the followings: '", paste(names(path.list), collapse = "', '"), "'"))
  }
  
  return(path.list[[glia]])
}



summarize_metadata <- function(single.cell.metadata, dataset.metadata, glia) {
  annotation.column <- paste0("GreenGS_", gsub(" ", "_", glia))
  single.cell.metadata$Celltype <- single.cell.metadata[[annotation.column]]
  
  single.cell.metadata <- single.cell.metadata %>% group_by(Celltype) %>%
    summarise(GSM = unique(GSM),
              GSE = unique(GSE),
              nCell = length(nCount_RNA),
              nCount_RNA = median(nCount_RNA),
              nFeature_RNA = median(nFeature_RNA),
              mt.percent = median(mt.percent),
              Rps.percent = median(Rps.percent),
              Rpl.percent = median(Rpl.percent))
  
  single.cell.metadata$Celltype <- as.character(single.cell.metadata$Celltype)
  single.cell.metadata$weeks_old <- dataset.metadata$weeks_old[dataset.metadata$GSM == unique(single.cell.metadata$GSM)]
  single.cell.metadata$sex <- dataset.metadata$sex[dataset.metadata$GSM == unique(single.cell.metadata$GSM)]
  single.cell.metadata$model <- dataset.metadata$generalized_model[dataset.metadata$GSM == unique(single.cell.metadata$GSM)]
  
  return(single.cell.metadata)
}


summarize_subglia_sctype_score <- function(seurat_object, glia) {
  annotation.column <- paste0("GreenGS_", gsub(" ", "_", glia))
  
  target_name <- names(seurat_object@images)
  target_name <- target_name[grepl("by_cell_matrix", target_name)]
  
  image <- seurat_object@images
  sctype.score <- as.data.frame(t(image[[target_name]]))
  sctype.score <- do.call(cbind, lapply(split(sctype.score, seurat_object[[annotation.column]][, 1]), function(x) {
    apply(x, 2, median)
  }))
  
  return(sctype.score)
}


create_subglial_median_pseudobulk_count_list <- function(seurat_object, glia, target_celltype, target_genes) {
  annotation.label.column <- names(seurat_object@images)
  annotation.label.column <- annotation.label.column[grepl("_geneset", annotation.label.column)]
  
  marker.genes <- seurat_object@images[[annotation.label.column]]
  marker.genes <- marker.genes[c(target_celltype)]
  marker.genes <- data.frame(Gene = unlist(marker.genes),
                             Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))
  marker.genes <- marker.genes[marker.genes$Gene %in% target_genes, ]
  
  
  annotation.column <- paste0("GreenGS_", gsub(" ", "_", glia))
  
  
  seurat_object@images <- list()
  seurat_object[[annotation.column]] <- as.character(seurat_object[[annotation.column]][, 1])
  seurat_object <- seurat_object[rownames(seurat_object) %in% target_genes, ]
  
  
  if (target_celltype %in% seurat_object[[annotation.column]][, 1]) {
    cat("create pseudobulk ... ")
    
    pseudo.count <- rep(NA, length(target_genes))
    names(pseudo.count) <- target_genes
    pseudo.count2 <- rep(NA, length(target_genes))
    names(pseudo.count2) <- target_genes
    
    d1 <- seurat_object[, seurat_object[[annotation.column]][, 1] == target_celltype]
    d2 <- seurat_object[, seurat_object[[annotation.column]][, 1] != target_celltype] # for other sub glia
    
    if (nrow(d1) > 30 & nrow(d2) > 30) {
      log.norm.count <- d1@assays[["RNA"]]@data
      count <- apply(log.norm.count, 1, median)
      count <- exp(count)
      
      pseudo.count[names(count)] <- count
      
      pseudo.df <- as.matrix(pseudo.count)
      colnames(pseudo.df) <- target_celltype
      
      
      pseudo.df.sub <- as.data.frame(pseudo.df[marker.genes$Gene, ])
      colnames(pseudo.df.sub) <- "Count"
      pseudo.df.sub <- cbind(pseudo.df.sub, marker.genes)
      rownames(pseudo.df.sub) <- 1:nrow(pseudo.df.sub)
      pseudo.df.sub$Celltype <- target_celltype
      pseudo.df.sub$GSM <- unique(seurat_object$GSM)
      
      
      
      log.norm.count <- d2@assays[["RNA"]]@data
      count <- apply(log.norm.count, 1, median)
      count <- exp(count)
      
      pseudo.count2[names(count)] <- count
      
      pseudo.df2 <- as.matrix(pseudo.count2)
      colnames(pseudo.df2) <- paste0("non ", target_celltype)
      
      pseudo.df.sub2 <- as.data.frame(pseudo.df2[marker.genes$Gene, ])
      colnames(pseudo.df.sub2) <- "Count"
      pseudo.df.sub2 <- cbind(pseudo.df.sub2, marker.genes)
      rownames(pseudo.df.sub2) <- 1:nrow(pseudo.df.sub2)
      pseudo.df.sub2$Celltype <- paste0("non ", target_celltype)
      pseudo.df.sub2$GSM <- unique(seurat_object$GSM)
      
      
      # merge pseudo bulk data
      pseudo.df <- cbind(pseudo.df, pseudo.df2)
      pseudo.df.sub <- rbind(pseudo.df.sub, pseudo.df.sub2)
      
      pseudo.df.sub <- subset(pseudo.df.sub, !is.na(Count))
      
      return(list(pseudobulk_all_gene = pseudo.df, paseudpobulk_marker_gene = pseudo.df.sub))
    } else {
      return(NULL)
    }
  } else {
    return(NULL)
  }
}



