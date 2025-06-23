


get_pseudo_bulk_list_v2 <- function(log_file_path = NULL, metadata, sctype.annotated.all.path = "~/brain_blast/All_annotated") {
  
  if (is.null(log_file_path) | !file.exists(log_file_path)) {
    stop("Incorrect log file path")
  }
  
  if (length(log_file_path)) {
    target_data <- read.csv(log_file_path)
  } else {
    target_data <- do.call(rbind, lapply(log_file_path, function(x) read.csv(x)))
  }
  
  target_data <- target_data[grepl("Done", target_data$Comment), ]
  target_data <- subset(target_data, GSM %in% metadata$GSM)
  
  target_GSM <- target_data$GSM
  output_folder <- gsub(".csv", "", gsub("1_log/", paste0(STEP, "_"), log_file_path))
  
  if (!file.exists(output_folder)) {
    dir.create(output_folder)
  }
  
  
  target.cells <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                    "Oligodendrocytes", "Endothelial cells", "GABAergic neurons", "Glutamatergic neurons")
  target_genes <- get_reference_genes()
  target_genes <- target_genes[!duplicated(target_genes)]
  
  pseudobulk.list <- list()
  pseudobulk.list.mean <- list()
  
  files <- list.files(sctype.annotated.all.path)
  files <- files[unlist(lapply(strsplit(list.files(sctype.annotated.all.path), "_"), function(x) x[2])) %in% target_GSM]
  
  
  for (i in 1 : length(files)) {
    
    tryCatch({
      comment <- ""
      msg <- "No error"
      file <- files[i]
      
      # 進捗バーとファイル名を1行で出力
      pct <- round(i / length(files) * 100)
      bar_width <- 60
      filled <- floor(pct / 100 * bar_width)
      bar <- paste0(paste0(rep("=", filled), collapse = ""), paste0(rep(" ", bar_width - filled), collapse = ""))
      
      cat(sprintf("\r[%3d/%3d] |%s| %3d%% Processing: %s", i, length(files), bar, pct, file))
      flush.console()
      
      
      d <- readRDS(file.path(sctype.annotated.all.path, file))
      GSM <- unique(d$GSM)
      
      # 1. get sex chromosome genes information
      comment <- "Failed in extracting sex information"
      sex_df <- if(i == 1) F1_get_sex_info(d, metadata) else rbind(sex_df, F1_get_sex_info(d, metadata))
      sex_df_cellsexid <- if(i == 1) F1_get_sex_info_cellsexid(d, metadata) else rbind(sex_df_cellsexid, F1_get_sex_info_cellsexid(d, metadata))
      
      
      # 2. get single cell metadata summary for each celltype
      single.cell.metadata <- d@meta.data
      single.cell.metadata <- subset(single.cell.metadata, After_DDQC_Brain %in% target.cells)
      
      if (nrow(single.cell.metadata) == 0) {
        comment <- paste0("No ", paste(target.cells, collapse = "/"))
      } else {
        comment <- "Failed in summarizing metadata"
        meta_summary <- if(i == 1) F2_summarize_metadata(single.cell.metadata) else rbind(meta_summary, F2_summarize_metadata(single.cell.metadata))
        
        # 3. get sctype score
        comment <- "Failed in summarizing sctype score"
        sctype_score <- if(i == 1) F3_summarize_sctype_score(d, target.cells) else rbind(sctype_score, F3_summarize_sctype_score(d, target.cells))
        
        
        # # 4. get pseudobulk lists
        list <- F4_create_glial_median_pseudobulk_count_list_v2(d, target.cells, target_genes)
        comment <- "Failed in summarizing glial marker gene df"
        pb_marker_df <- if(i == 1) list$paseudpobulk_marker_gene else rbind(pb_marker_df, list$paseudpobulk_marker_gene)
        pb_marker_df_mean <- if(i == 1) list$paseudpobulk_marker_gene_mean else rbind(pb_marker_df_mean, list$paseudpobulk_marker_gene_mean)
        
        if (!is.null(list$pseudobulk_all_gene)) {
          pseudobulk.list[[GSM]] <- list$pseudobulk_all_gene
          pseudobulk.list.mean[[GSM]] <- list$pseudobulk_all_gene_mean
          comment <- "Done"
        } else {
          comment <- paste0("No ", paste(c("Astrocytes", "Microglial cells", "Oligodendrocytes"), collapse = "/"))
        }
      }
    }, error = function(e) {
      msg <- conditionMessage(e)
    })
    
    if (i == 1) {
      output.df <- data.frame(GSM = GSM, Comment = comment, Message = msg)
    } else {
      output.df <- rbind(output.df, data.frame(GSM = GSM, Comment = comment, Message = msg))
    }
    write.csv(output.df, file.path(output_folder, "log.csv"), row.names = F)
    
    if (i %in% round(seq(1, length(files), length.out = 11))[-1]) {
      write.csv(sex_df, file.path(output_folder, "sex_summary.csv"), row.names = F)
      write.csv(sex_df_cellsexid, file.path(output_folder, "sex_summary_cellsexid.csv"), row.names = F)
      write.csv(meta_summary, file.path(output_folder, "seq_metadata_summary.csv"), row.names = F)
      write.csv(sctype_score, file.path(output_folder, "sctype_score_summary.csv"), row.names = F)
      write.csv(pb_marker_df, file.path(output_folder, "glial_marker_median_pseudobulk_count.csv"), row.names = F)
      saveRDS(pseudobulk.list, file.path(output_folder, "all_celltype_median_pseudobulk_count.rds"))
      write.csv(pb_marker_df_mean, file.path(output_folder, "glial_marker_mean_pseudobulk_count.csv"), row.names = F)
      saveRDS(pseudobulk.list.mean, file.path(output_folder, "all_celltype_mean_pseudobulk_count.rds"))
    }
  }
  
  list <- pseudobulk_list_to_df(pseudobulk.list)
  
  for (name in names(list)) {
    df <- list[[name]]
    write.csv(df, file.path(output_folder, paste0("median_pseudobulk_", name, ".csv")))
  }
  
  return(list)
}


get_pseudo_bulk_list <- function(log_file_path = NULL, metadata, sctype.annotated.all.path = "~/brain_blast/All_annotated") {
  
  if (is.null(log_file_path) | !file.exists(log_file_path)) {
    stop("Incorrect log file path")
  }
  
  if (length(log_file_path)) {
    target_data <- read.csv(log_file_path)
  } else {
    target_data <- do.call(rbind, lapply(log_file_path, function(x) read.csv(x)))
  }
  
  target_data <- target_data[grepl("Done", target_data$Comment), ]
  
  target_GSM <- target_data$GSM
  output_folder <- gsub(".csv", "", gsub("1_log/", paste0(STEP, "_"), log_file_path))
  
  if (!file.exists(output_folder)) {
    dir.create(output_folder)
  }
  
  
  target.cells <- c("Astrocytes", "Microglial cells", "Oligodendrocyte precursor cells",
                    "Oligodendrocytes", "Endothelial cells", "GABAergic neurons", "Glutamatergic neurons")
  target_genes <- get_reference_genes()
  target_genes <- target_genes[!duplicated(target_genes)]
  
  pseudobulk.list <- list()
  
  files <- list.files(sctype.annotated.all.path)
  files <- files[unlist(lapply(strsplit(list.files(sctype.annotated.all.path), "_"), function(x) x[2])) %in% target_GSM]
  
  
  for (i in 1 : length(files)) {
    
    tryCatch({
      comment <- ""
      msg <- "No error"
      file <- files[i]
      
      # 進捗バーとファイル名を1行で出力
      pct <- round(i / length(files) * 100)
      bar_width <- 60
      filled <- floor(pct / 100 * bar_width)
      bar <- paste0(paste0(rep("=", filled), collapse = ""), paste0(rep(" ", bar_width - filled), collapse = ""))
      
      cat(sprintf("\r[%3d/%3d] |%s| %3d%% Processing: %s", i, length(files), bar, pct, file))
      flush.console()
      
      
      d <- readRDS(file.path(sctype.annotated.all.path, file))
      GSM <- unique(d$GSM)
      
      # 1. get sex chromosome genes information
      comment <- "Failed in extracting sex information"
      sex_df <- if(i == 1) F1_get_sex_info(d, metadata) else rbind(sex_df, F1_get_sex_info(d, metadata))
      sex_df_cellsexid <- if(i == 1) F1_get_sex_info_cellsexid(d, metadata) else rbind(sex_df_cellsexid, F1_get_sex_info_cellsexid(d, metadata))

      
      # 2. get single cell metadata summary for each celltype
      single.cell.metadata <- d@meta.data
      single.cell.metadata <- subset(single.cell.metadata, After_DDQC_Brain %in% target.cells)
      
      if (nrow(single.cell.metadata) == 0) {
        comment <- paste0("No ", paste(target.cells, collapse = "/"))
      } else {
        comment <- "Failed in summarizing metadata"
        meta_summary <- if(i == 1) F2_summarize_metadata(single.cell.metadata) else rbind(meta_summary, F2_summarize_metadata(single.cell.metadata))
        
        # 3. get sctype score
        comment <- "Failed in summarizing sctype score"
        sctype_score <- if(i == 1) F3_summarize_sctype_score(d, target.cells) else rbind(sctype_score, F3_summarize_sctype_score(d, target.cells))
        
        
        # # 4. get pseudobulk lists
        list <- F4_create_glial_median_pseudobulk_count_list(d, target.cells, target_genes)
        comment <- "Failed in summarizing glial marker gene df"
        pb_marker_df <- if(i == 1) list$paseudpobulk_marker_gene else rbind(pb_marker_df, list$paseudpobulk_marker_gene)

        if (!is.null(list$pseudobulk_all_gene)) {
          pseudobulk.list[[GSM]] <- list$pseudobulk_all_gene
          comment <- "Done"
        } else {
          comment <- paste0("No ", paste(c("Astrocytes", "Microglial cells", "Oligodendrocytes"), collapse = "/"))
        }
      }
    }, error = function(e) {
      msg <- conditionMessage(e)
    })
    
    if (i == 1) {
      output.df <- data.frame(GSM = GSM, Comment = comment, Message = msg)
    } else {
      output.df <- rbind(output.df, data.frame(GSM = GSM, Comment = comment, Message = msg))
    }
    write.csv(output.df, file.path(output_folder, "log.csv"), row.names = F)
    
    if (i %in% round(seq(1, length(files), length.out = 11))[-1]) {
      write.csv(sex_df, file.path(output_folder, "sex_summary.csv"), row.names = F)
      write.csv(sex_df_cellsexid, file.path(output_folder, "sex_summary_cellsexid.csv"), row.names = F)
      write.csv(meta_summary, file.path(output_folder, "seq_metadata_summary.csv"), row.names = F)
      write.csv(sctype_score, file.path(output_folder, "sctype_score_summary.csv"), row.names = F)
      write.csv(pb_marker_df, file.path(output_folder, "glial_marker_median_pseudobulk_count.csv"), row.names = F)
      saveRDS(pseudobulk.list, file.path(output_folder, "all_celltype_median_pseudobulk_count.rds"))
    }
  }
  
  list <- pseudobulk_list_to_df(pseudobulk.list)
  
  for (name in names(list)) {
    df <- list[[name]]
    write.csv(df, file.path(output_folder, paste0("median_pseudobulk_", name, ".csv")))
  }
  
  return(list)
}


create_seurat_object <- function(df) {
  s <- CreateSeuratObject(df)
  s <- NormalizeData(s)
  s <- FindVariableFeatures(s)
  s <- ScaleData(s)
  s <- RunPCA(s)
  
  s <- FindNeighbors(s, dims = 1:30)
  s <- FindClusters(s, resolution = 0.5)
  s <- RunUMAP(s, dims = 1:30)
  
  s$orig.ident <- NULL
  s$GSM <- colnames(s)
  
  return(s)
}


Attach_metadata <- function(s, metadata) {
  df <- s@meta.data
  df$GSE <- metadata$GSE[match(df$GSM, metadata$GSM)]
  df$Age <- as.numeric(metadata$Age[match(df$GSM, metadata$GSM)])
  df$Sex <- metadata$Sex[match(df$GSM, metadata$GSM)]
  df$scsn <- metadata$scsn[match(df$GSM, metadata$GSM)]
  df$Region <- metadata$Mesoregion[match(df$GSM, metadata$GSM)]
  df$UBERON <- metadata$UBERON_ID[match(df$GSM, metadata$GSM)]
  df$Model <- metadata$Model[match(df$GSM, metadata$GSM)]
  
  s@meta.data <- df
  
  return(s)
}



get_sex_reference_genes <- function() {
  if (!file.exists("data/metadata/0_sex_reference_genes.csv")) {
    ens <- biomaRt::useMart("ensembl", dataset = "mmusculus_gene_ensembl") # 2025 May 9
    
    cx <- biomaRt::getBM(attributes = c("external_gene_name", "ensembl_gene_id", "chromosome_name"),
                         filters = "chromosome_name", 
                         values = "X", mart = ens)
    cy <- biomaRt::getBM(attributes = c("external_gene_name", "ensembl_gene_id", "chromosome_name"),
                         filters = "chromosome_name", 
                         values = "Y", mart = ens)
    c <- rbind(cx, cy)
    gene_df <- c[c$external_gene_name != "", ]
    
    write.csv(gene_df, "data/metadata/0_sex_reference_genes.csv", row.names = F)
  } else {
    gene_df <- read.csv("data/metadata/0_sex_reference_genes.csv")
  }
  return(gene_df)
}


get_reference_genes <- function() {
  if (!file.exists("data/metadata/0_reference_genes.csv")) {
    h <- rvest::read_html("https://alleninstitute.github.io/abc_atlas_access/_downloads/e5de21874094520f9e487a226dd9f48b/gene_list.html") # 2025 May 9 last performance
    tx <- rvest::html_nodes(h, xpath = "/html/body/table/tbody") %>% 
      html_text()
    tx <- strsplit(tx, "ENSMUSG")[[1]][-1]
    tx <- unlist(lapply(strsplit(tx, "\n"), function(x) x[2]))
    genes <- gsub(" ", "", tx)
    
    write.csv(genes, "data/metadata/0_reference_genes.csv")
    
  } else {
    genes <- read.csv("data/metadata/0_reference_genes.csv", row.names = 1)$x
  }
  return(genes)
}

F1_get_sex_info <- function(d, metadata) {
  
  target_genes_xy <- get_sex_reference_genes()
  
  normalized_count <- d@assays$RNA@data
  normalized_count_x <- normalized_count[intersect(rownames(d), target_genes_xy$external_gene_name[target_genes_xy$chromosome_name == "X"]), , drop = F]
  normalized_count_y <- normalized_count[intersect(rownames(d), target_genes_xy$external_gene_name[target_genes_xy$chromosome_name == "Y"]), , drop = F]
  
  scale_factor_x <- apply(normalized_count_x, 2, function(x) sum(x > 0))
  scale_factor_y <- apply(normalized_count_y, 2, function(x) sum(x > 0))
  
  normalized_count_x <- apply(normalized_count_x, 2, sum)
  normalized_count_y <- apply(normalized_count_y, 2, sum)
  
  data.frame(GSM = unique(d$GSM), 
             Mean_sum_norm_count = c(mean(normalized_count_x), mean(normalized_count_y)),
             Mean_feature_count = c(mean(scale_factor_x), mean(scale_factor_y)),
             Chromosome = c("X", "Y"),
             Sex = metadata$Sex[metadata$GSM == unique(d$GSM)])
}


F1_get_sex_info_cellsexid <- function(d, metadata) {
  if (!file.exists("data/metadata/0_sex_reference_genes_CellSexID.csv")) {
    genes <- c("Xist", "Ddx3y", "Rn18s-rs5", "Eif2s3y", "Rps27rt", "Lars2",
               "Rpl35", "Rpl9-ps6", "Uba52", "Kdm5d", "Uty", "Rps27") # https://www.biorxiv.org/content/10.1101/2024.12.02.626449v1.full.pdf; Fig.2f
    ens <- biomaRt::useMart("ensembl", dataset = "mmusculus_gene_ensembl") # 2025 May 9
    
    results <- biomaRt::getBM(attributes = c("external_gene_name", "ensembl_gene_id", "chromosome_name"),
                              filters = "external_gene_name",
                              values = genes,
                              mart = ens)
    gene_df <- results[results$external_gene_name != "", ]
    gene_df <- gene_df[match(genes, gene_df$external_gene_name), ]
    gene_df$external_gene_name[gene_df$external_gene_name == "Rn18s-rs5"] <- "Gm42418"
    
    write.csv(gene_df, "data/metadata/0_sex_reference_genes_CellSexID.csv", row.names = F)
  } else {
    gene_df <- read.csv("data/metadata/0_sex_reference_genes_CellSexID.csv")
  }
  
  normalized_count <- d@assays$RNA@data
  normalized_count <- normalized_count[intersect(rownames(d), gene_df$external_gene_name), , drop = F]
  
  mc <- apply(normalized_count, 1, median)
  
  df <- data.frame(GSM = unique(d$GSM), 
                   Median_count = mc,
                   Genes = rownames(normalized_count),
                   Sex = metadata$Sex[metadata$GSM == unique(d$GSM)])
  
  return(df)
}


F2_summarize_metadata <- function(single.cell.metadata) {
  single.cell.metadata <- single.cell.metadata %>% group_by(After_DDQC_Brain) %>%
    summarise(GSM = unique(GSM),
              nCell = length(nCount_RNA),
              nCount_RNA = median(nCount_RNA),
              nFeature_RNA = median(nFeature_RNA),
              percent.mt = median(percent.mt),
              percent.rb = median(percent.rb))
  
  colnames(single.cell.metadata)[1] <- "Celltype"
  
  return(single.cell.metadata)
}


F3_summarize_sctype_score <- function(seurat_object, target.cells) {
  image <- seurat_object@images
  sctype.score <- as.data.frame(t(image$ScType_Brain_by_cell_matrix))
  sctype.score <- do.call(cbind, lapply(split(sctype.score, seurat_object$After_DDQC_Brain), function(x) {
    apply(x, 2, median)
  }))
  
  sctype.score <- as.data.frame(sctype.score) %>% 
    mutate(GSM = unique(seurat_object$GSM), Cell = rownames(.)) %>%
    filter(Cell %in% target.cells) %>%
    pivot_longer(!c(GSM, Cell), names_to = "Celltype", values_to = "Score") %>%
    filter(Celltype %in% target.cells)
  
  return(sctype.score)
}


F4_create_glial_median_pseudobulk_count_list_v2 <- function(seurat_object, target_celltype, target_genes) {
  marker.genes <- seurat_object@images[["ScType_Brain_geneset"]]
  marker.genes <- marker.genes[c("Astrocytes", "Microglial cells", "Oligodendrocytes")]
  marker.genes <- data.frame(Gene = unlist(marker.genes),
                             Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))
  marker.genes <- marker.genes[marker.genes$Gene %in% target_genes, ]
  
  
  seurat_object@images <- list()
  seurat_object$After_DDQC_Brain <- as.character(seurat_object$After_DDQC_Brain)
  seurat_object <- seurat_object[rownames(seurat_object) %in% target_genes, ]
  
  
  # cat("create pseudobulk... ")
  
  if (sum(target_celltype %in% seurat_object$After_DDQC_Brain) > 0) {
    
    s <- subset(seurat_object, After_DDQC_Brain %in% target_celltype)
    
    
    if (ncol(s) > 1) {
      celltype <- unique(s$After_DDQC_Brain)
      
      counter <- 0
      for (cells in celltype) {
        pseudo.count <- rep(NA, length(target_genes))
        names(pseudo.count) <- target_genes
        pseudo.count.mean <- rep(NA, length(target_genes))
        names(pseudo.count.mean) <- target_genes
        
        ss <- subset(s, After_DDQC_Brain == cells)
        
        if (nrow(ss) > 30) {
          log.norm.count <- ss@assays[["RNA"]]@data
          norm.count <- exp(log.norm.count)
          
          
          count <- apply(norm.count, 1, median)
          pseudo.count[names(count)] <- count
          df <- as.matrix(pseudo.count)
          colnames(df) <- cells
          df.sub <- as.data.frame(df[marker.genes$Gene, ])
          colnames(df.sub) <- "Count"
          df.sub <- cbind(df.sub, marker.genes)
          rownames(df.sub) <- 1:nrow(df.sub)
          df.sub$Celltype <- cells
          df.sub$GSM <- unique(seurat_object$GSM)
          
          
          count <- apply(norm.count, 1, mean)
          pseudo.count.mean[names(count)] <- count
          df.mean <- as.matrix(pseudo.count.mean)
          colnames(df.mean) <- cells
          df.sub.mean <- as.data.frame(df.mean[marker.genes$Gene, ])
          colnames(df.sub.mean) <- "Count"
          df.sub.mean <- cbind(df.sub.mean, marker.genes)
          rownames(df.sub.mean) <- 1:nrow(df.sub.mean)
          df.sub.mean$Celltype <- cells
          df.sub.mean$GSM <- unique(seurat_object$GSM)
          
          
          
          if (counter == 0) {
            pseudo.df <- df
            pseudo.df.sub <- df.sub
            pseudo.df.mean <- df.mean
            pseudo.df.sub.mean <- df.sub.mean
          } else {
            pseudo.df <- cbind(pseudo.df, df)
            pseudo.df.sub <- rbind(pseudo.df.sub, df.sub)
            pseudo.df.mean <- cbind(pseudo.df.mean, df.mean)
            pseudo.df.sub.mean <- rbind(pseudo.df.sub.mean, df.sub.mean)
          }
          counter <- counter + 1
        }
      }
    }
    return(list(pseudobulk_all_gene = pseudo.df, paseudpobulk_marker_gene = pseudo.df.sub, 
                pseudobulk_all_gene_mean = pseudo.df.mean, paseudpobulk_marker_gene_mean = pseudo.df.sub.mean))
  } else {
    return(list(pseudobulk_all_gene = NULL, paseudpobulk_marker_gene = NULL,
                pseudobulk_all_gene_mean = NULL, paseudpobulk_marker_gene_mean = NULL))
  }
}



F4_create_glial_median_pseudobulk_count_list <- function(seurat_object, target_celltype, target_genes) {
  marker.genes <- seurat_object@images[["ScType_Brain_geneset"]]
  marker.genes <- marker.genes[c("Astrocytes", "Microglial cells", "Oligodendrocytes")]
  marker.genes <- data.frame(Gene = unlist(marker.genes),
                             Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))
  marker.genes <- marker.genes[marker.genes$Gene %in% target_genes, ]
  
  
  seurat_object@images <- list()
  seurat_object$After_DDQC_Brain <- as.character(seurat_object$After_DDQC_Brain)
  seurat_object <- seurat_object[rownames(seurat_object) %in% target_genes, ]
  
  
  # cat("create pseudobulk... ")
  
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
    return(list(pseudobulk_all_gene = pseudo.df, paseudpobulk_marker_gene = pseudo.df.sub))
  } else {
    return(list(pseudobulk_all_gene = NULL, paseudpobulk_marker_gene = NULL))
  }
}


pseudobulk_list_to_df <- function(pseudobulk.list, 
                                  target.cells = c("Astrocytes", "Microglial cells", "Oligodendrocytes")) {
  target.cells.abb <- c("AST", "MG", "ODC")
  genes <- rownames(pseudobulk.list[[1]])
  output.list <- list()
  for (i in 1 : length(target.cells)) {
    cell <- target.cells[i]
    df <- lapply(pseudobulk.list, function(x) {
      if (cell %in% colnames(x)) {
        x[, cell, drop = F]
      } else {
        NULL
      }
    })
    name <- names(df)[!unlist(lapply(df, is.null))]
    df <- do.call(cbind, df)
    colnames(df) <- name
    rownames(df) <- genes
    
    output.list[[target.cells.abb[i]]] <- df
  }
  
  return(output.list)
}

