

Systematic_annotation_v2 <- function(metadata,
                                     inputpath = "~/brain_blast/All_seurat_object",
                                     all.outputpath = "~/brain_blast/All_annotated",
                                     exclude.existed.annotated.GSM = T,
                                     n_core = 4,
                                     add_log_to_latest = F) {
  
  if (!file.exists(file.path("data", "processed_data", sub.project, paste0(STEP, "_log")))) {
    dir.create(file.path("data", "processed_data", sub.project, paste0(STEP, "_log")))
  }
  if (!add_log_to_latest | length(list.files(file.path("data", "processed_data", sub.project, paste0(STEP, "_log")))) == 0) {
    time <- lubridate::now(tzone = "Asia/Tokyo")
    time <- format(time, "%y%m%d_%H%M%S")
    log_path <- file.path("data", "processed_data", sub.project, paste0(STEP, "_log"), paste0(time, ".csv"))
    dir.create(dirname(log_path), showWarnings = FALSE, recursive = TRUE)
    data.table::fwrite(data.frame(GSM = character(),
                                  Comment = character(),
                                  Message = character(),
                                  n_cell_before_DDQC = character(),
                                  n_cell_after_DDQC = character(),
                                  detected_celltypes = character(),
                                  detected_celltypes_num = character()),
                       log_path)
  } else {
    time <- list.files(file.path("data", "processed_data", sub.project, paste0(STEP, "_log")))
    time <- time[length(time)]
    time <- strsplit(time, ".csv")[[1]][1]
    log_path <- file.path("data", "processed_data", sub.project, paste0(STEP, "_log"), paste0(time, ".csv"))
  }
  
  options(Seurat.object.assay.version = "v4")
  
  marker_gene_table <- read.xlsx("data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx")
  
  existed_GSMs <- list.files(inputpath)
  existed_GSMs <- unlist(lapply(strsplit(existed_GSMs, "_"), function(x) x[2]))
  
  metadata <- subset(metadata, GSM %in% existed_GSMs)
  
  if (exclude.existed.annotated.GSM) {
    excluded_GSMs <- list.files(all.outputpath)
    excluded_GSMs <- unlist(lapply(strsplit(excluded_GSMs, "_"), function(x) x[2]))
    metadata <- subset(metadata, !(GSM %in% excluded_GSMs))
  }
  
  
  existed_GSMs <- list.files(inputpath)
  
  
  plan(multisession, workers = n_core)
  registerDoFuture()
  
  
  ## ── 並列ループ (for → foreach) ───────────────────────
  with_progress({
    p <- progressor(steps = nrow(metadata))      # ステップ数 = 行数
    
    result_list <- foreach(
      i_idx = seq_len(nrow(metadata)),
      .packages = c("Seurat", "openxlsx", "dplyr", "stringr"),  # 必要に応じて
      .errorhandling = "pass",    # エラーは握りつぶして最後にまとめる
      .combine = rbind,           # 各ワーカーの出力を 1 つの data.frame に束ねる
      .inorder = FALSE            # 順序は最後に整えるので気にしない
    ) %dopar% {
      
      ##----- ① 進捗バーを 1 ステップ進める ---------------------------
      i    <- metadata$GSM[i_idx]
      file <- existed_GSMs[grepl(i, existed_GSMs)][1]
      p(message = basename(file))               # ← これだけでバー更新
      ##---------------------------------------------------------------
      
      ##----- ② 元の for ループの処理をそのまま移植 -------------------
      d      <- readRDS(file.path(inputpath, file))
      if (d@version == "5.0.1") {
        suppressMessages(
          suppressWarnings({
            d[["RNA"]] <- as(d[["RNA"]], "Assay")
          })
        )
      }
      
      count   <- all(d@assays$RNA@counts[1, ] %% 1 == 0)
      comment <- "Data is not a count data"
      msg     <- "No error"
      
      n_cell_before_DDQC <- NA
      n_cell_after_DDQC <- NA
      detected_celltypes <- NA
      detected_celltypes_num <- NA
      
      if (count) {
        tryCatch({
          d <- subset(d, nCount_RNA > 100)
          
          if (ncol(d) > 30) {
            database      <- "Brain"
            source_db     <- "ScType"
            gene_set_list <- F0.get_gene_list(marker_gene_table, database, source_db)
            d             <- F1.Attach_metadata(d, metadata, GSM = i)
            
            comment <- "Failure in DDQC"
            d <- DDQC.ScType(d, gene_set_list, run.ScType = FALSE)
            
            n_cell_before_DDQC <- ncol(d)
            
            comment <- "Failure in ScType"
            d <- DDQC.ScType(subset(d, DDQC == "Pass"), gene_set_list,
                             run.DDQC = FALSE, annotation = "After_DDQC_")
            n_cell_after_DDQC <- ncol(d)
            detected_celltypes <- paste(unique(d$After_DDQC_Brain), collapse = ";")
            detected_celltypes <- sort(table(d$After_DDQC_Brain))
            detected_celltypes_num <- as.numeric(detected_celltypes)
            detected_celltypes <- names(detected_celltypes)
            
            name <- sub("original\\.rds$", "ScType.rds", file)
            saveRDS(d, file.path(all.outputpath, name))
            
            comment <- "Done"
            comment <- Subtype_annotation(d, comment, file)
          }
        }, error = function(e) {
          msg <<- conditionMessage(e)
        })
      }
      ##---------------------------------------------------------------
      
      ## ③ 1 行データフレーム
      out <- data.frame(GSM = i, 
                        Comment = comment,
                        Message = msg, 
                        n_cell_before_DDQC = n_cell_before_DDQC, 
                        n_cell_after_DDQC = n_cell_after_DDQC, 
                        detected_celltypes = paste(detected_celltypes, collapse = ";"),
                        detected_celltypes_num = paste(detected_celltypes_num, collapse = ";"))
      
      ## ④ ── ファイルロック付きで追記 ───────────────────
      lockfile <- paste0(log_path, ".lock")
      lk <- filelock::lock(lockfile, timeout = 10000)   # 10 秒待って取得
      on.exit(filelock::unlock(lk), add = TRUE)
      
      data.table::fwrite(out, log_path, append = TRUE)
      
      ## ⑤ 戻り値は不要なので NULL でも OK
      NULL
    }
  })  # ← プログレスバーはここで描画
  
  
  message("Finished!  Log → ", log_path)
  
  cat("\n")
}



Systematic_annotation <- function(metadata,
                                  inputpath = "~/brain_blast/All_seurat_object",
                                  all.outputpath = "~/brain_blast/All_annotated",
                                  exclude.existed.annotated.GSM = T) {
  
  time <- lubridate::now(tzone = "Asia/Tokyo")
  time <- format(time, "%y%m%d_%H%M%S")
  
  if (!file.exists(file.path("data", "processed_data", sub.project, paste0(STEP, "_log")))) {
    dir.create(file.path("data", "processed_data", sub.project, paste0(STEP, "_log")))
  }
  
  
  options(Seurat.object.assay.version = "v4")
  
  marker_gene_table <- read.xlsx("data/metadata/2_semi_automated_celltype_annotation/0_ScTypeDB_mouse_v3.xlsx")
  
  existed_GSMs <- list.files(inputpath)
  existed_GSMs <- unlist(lapply(strsplit(existed_GSMs, "_"), function(x) x[2]))
  
  metadata <- subset(metadata, GSM %in% existed_GSMs)
  
  if (exclude.existed.annotated.GSM) {
    excluded_GSMs <- list.files(all.outputpath)
    excluded_GSMs <- unlist(lapply(strsplit(excluded_GSMs, "_"), function(x) x[2]))
    metadata <- subset(metadata, !(GSM %in% excluded_GSMs))
  }
  
  
  existed_GSMs <- list.files(inputpath)
  
  
  for (i_idx in seq_along(metadata$GSM)) {
    i <- metadata$GSM[i_idx]
    
    file <- existed_GSMs[grepl(i, existed_GSMs)]
    # 進捗バーとファイル名を1行で出力
    pct <- round(i_idx / nrow(metadata) * 100)
    bar_width <- 60
    filled <- floor(pct / 100 * bar_width)
    bar <- paste0(paste0(rep("=", filled), collapse = ""), paste0(rep(" ", bar_width - filled), collapse = ""))
    
    cat(sprintf("\r[%3d/%3d] |%s| %3d%% Processing: %s", i_idx, nrow(metadata), bar, pct, file))
    flush.console()
    
    d <- readRDS(file.path(inputpath, file))
    if (d@version == "5.0.1") {
      suppressMessages(
        suppressWarnings({
          d[["RNA"]] <- as(object = d[["RNA"]], Class = "Assay")
        })
      )
    }
    # check if the data is count data or not
    count <- all(d@assays$RNA@counts[1, ] %% 1 == 0)
    comment <- "Data is not a count data"
    msg <- "No error"
    
    if (count) {
      tryCatch({
        d <- subset(d, nCount_RNA > 100)
        
        if (ncol(d) > 50) {
          database <- "Brain"
          source_db <- "ScType"
          gene_set_list <- F0.get_gene_list(marker_gene_table, database, source_db)
          d <- F1.Attach_metadata(d, metadata, GSM = i)
          
          comment <- "Failure in DDQC"
          d <- DDQC.ScType(d, gene_set_list, run.ScType = F) # perform DDQC
          
          comment <- "Failure in ScType"
          d <- DDQC.ScType(subset(d, DDQC == "Pass"), gene_set_list, run.DDQC = F, annotation = "After_DDQC_")
          
          name <- gsub("original.rds", "ScType.rds", file)
          saveRDS(d, file.path(all.outputpath, name))
          
          comment <- "Done"
          
          comment <- Subtype_annotation(d, comment, file)
        }
        
        # print(paste0(i, ": done"))
      }, error = function(e) {
        msg <- conditionMessage(e)
      })
    }
    
    if (i_idx == 1) {
      output.df <- data.frame(GSM = i, Comment = comment, Message = msg)
    } else {
      output.df <- rbind(output.df, data.frame(GSM = i, Comment = comment, Message = msg))
    }
    write.csv(output.df, file.path("data", "processed_data", sub.project, paste0(STEP, "_log"), paste0(time, ".csv")))
  }
  cat("\n")
}


Subtype_annotation <- function(d, comment, file) {
  d@images <- list()
  
  MG.path = "~/brain_blast/All_microglia"
  Ast.path = "~/brain_blast/All_astrocyte"
  Olg.path = "~/brain_blast/All_oligodendrocyte"
  
  # for microglia
  if ("Microglial cells" %in% unique(d$After_DDQC_Brain)) {
    mg <- subset(d, After_DDQC_Brain == "Microglial cells")
    if (ncol(mg) > 30) {
      # print("microglia")
      gene_set_list <- F0.get_gene_list(marker_gene_table, "Microglial cells", "GreenGS.2024")
      mg <- DDQC.ScType(mg, gene_set_list, run.DDQC = F, annotation = "GreenGS_")
      name <- gsub("original.rds", "microglia.rds", file)
      saveRDS(mg, file.path(MG.path, name))
      
      comment <- paste0(comment, " ", "MG")
    } else {
      comment <- paste0(comment, " ", "nMG < 30")
    }
  }
  
  # for astrocyte
  if ("Astrocytes" %in% unique(d$After_DDQC_Brain)) {
    mg <- subset(d, After_DDQC_Brain == "Astrocytes")
    if (ncol(mg) > 30) {
      # print("astrocyte")
      gene_set_list <- F0.get_gene_list(marker_gene_table, "Astrocytes", "GreenGS.2024")
      mg <- DDQC.ScType(mg, gene_set_list, run.DDQC = F, annotation = "GreenGS_")
      name <- gsub("original.rds", "astrocyte.rds", file)
      saveRDS(mg, file.path(Ast.path, name))
      
      comment <- paste0(comment, " ", "Ast")
    } else {
      comment <- paste0(comment, " ", "nAst < 30")
    }
  }
  
  # for oligodendrocyte
  if ("Oligodendrocytes" %in% unique(d$After_DDQC_Brain)) {
    mg <- subset(d, After_DDQC_Brain == "Oligodendrocytes")
    if (ncol(mg) > 30) {
      # print("oligodendrocyte")
      gene_set_list <- F0.get_gene_list(marker_gene_table, "Oligodendrocytes", "GreenGS.2024")
      mg <- DDQC.ScType(mg, gene_set_list, run.DDQC = F, annotation = "GreenGS_")
      name <- gsub("original.rds", "oligodendrocyte.rds", file)
      saveRDS(mg, file.path(Olg.path, name))
      
      comment <- paste0(comment, " ", "Olg")
    } else {
      comment <- paste0(comment, " ", "nODC < 30")
    }
  }
  
  return(comment)
}



DDQC.ScType <- function(data, gene_set_list,
                        database = "Brain",
                        annotation = "Before_DDQC_",
                        run.DDQC = T, run.ScType = T) {
  
  # 3. clustering for DDQC; ScType marker genes are intentionally added to HVG otherwise ScType socre cannot be calculated
  data <- F3.Clustering_data(data, gene_set_list)
  
  # 4. perform DDQC if necessary
  if (run.DDQC) {
    data <- F4.ddqc(data)
  }
  
  # 5. perform ScType if necessary
  if (run.ScType) {
    data <- F5.ScType(data, gene_set_list, annotation = annotation, database = database)
  }
  
  return(data)
}



F0.get_gene_list <- function(marker_gene_table, database = "Brain", source_db = "ScType") {
  xl <- subset(marker_gene_table, tissueType == database & databasename == source_db)
  
  gs_positive <- as.list(apply(xl, 1, function(x) strsplit(x[3], ",")[[1]]))
  num <- as.numeric(which(is.na(gs_positive)))
  for (i in num) {
    gs_positive[[i]] <- as.character(NULL)
  }
  names(gs_positive) <- xl$cellName
  
  gs_negative <- as.list(apply(xl, 1, function(x) strsplit(x[4], ",")[[1]]))
  num <- as.numeric(which(is.na(gs_negative)))
  for (i in num) {
    gs_negative[[i]] <- as.character(NULL)
  }
  names(gs_negative) <- xl$cellName
  
  gene_set_list <- list(gs_positive = gs_positive, 
                        gs_negative = gs_negative)
}

F1.Attach_metadata <- function(data, metadata, GSM = NULL) {
  if (is.null(GSM)) {
    stop("provide GSM ID")
  }
  if (!(GSM %in% metadata$GSM)) {
    stop("invalid GSM ID")
  }
  df <- data.frame(nCount_RNA = data$nCount_RNA,
                   nFeature_RNA = data$nFeature_RNA)
  # df$GSE <- metadata$GSE[metadata$GSM == GSM]
  df$GSM <- GSM
  # df$Age <- as.numeric(metadata$Age[metadata$GSM == GSM])
  # df$Sex <- metadata$Sex[metadata$GSM == GSM]
  # df$scsn <- metadata$scsn[metadata$GSM == GSM]
  # df$Region <- metadata$Region[metadata$GSM == GSM]
  # df$UBERON <- metadata$UBERON_ID[metadata$GSM == GSM]
  # df$Model <- metadata$Model[metadata$GSM == GSM]
  
  data@meta.data <- df
  
  return(data)
}

F3.Clustering_data <- function(data, gene_set_list, assay = "RNA", run.UMAP = FALSE) {
  DefaultAssay(data) <- assay
  # print("preprocessing...")
  data <- NormalizeData(data, verbose = F)
  hvg <- FindVariableFeatures(data,
                              selection.method = "vst",
                              nfeatures = 2000,
                              verbose = F)
  
  markers <- c(unique(unlist(gene_set_list$gs_positive)), unique(unlist(gene_set_list$gs_negative)))
  
  hvg <- c(hvg[[assay]]@var.features, markers)
  
  data[[assay]]@var.features <- intersect(rownames(data), unique(hvg))
  data <- ScaleData(data, verbose = F)
  
  # perform clustering and UMAP
  # print("Clustering and UMAP")

  data <- RunPCA(data,
                 features = VariableFeatures(object = data),
                 npcs = 30, 
                 verbose = F,
                 approx = FALSE) # use a standard svd
  data <- FindNeighbors(data, dims = 1:30, verbose = F)
  data <- FindClusters(data, resolution = 1, verbose = F)
  
  if (run.UMAP) {
    data <- RunUMAP(data, dims = 1:30, verbose = F)
  }
  
  return(data)
}

F4.ddqc <- function(data, threshold=2, do.counts=TRUE, do.genes=TRUE, do.mito=TRUE, do.ribo=TRUE) {
  data$percent.mt <- PercentageFeatureSet(data, pattern = "^mt-")
  data$percent.rb <- PercentageFeatureSet(data, pattern = "^Rps") + PercentageFeatureSet(data, pattern = "^Rpl")
  
  # print("ddqc ...")
  
  data <- F4_1.ddqc.metrics(data, threshold, do.counts, do.genes, do.mito, do.ribo)
  
  return(data)
}

F4_1.ddqc.metrics <- function(data, threshold=2, do.counts=TRUE, do.genes=TRUE, do.mito=TRUE, do.ribo=TRUE) {
  # https://github.com/ayshwaryas/ddqc_R/blob/master/R/ddqc.R
  
  data$DDQC <- "Filtered_out"
  
  df.qc <- data.frame("cluster_labels" = data$seurat_clusters, row.names = colnames(data))
  passed.qc <- TRUE
  
  if (do.counts) {
    df.qc <- F4_2.metricFilter(data, df.qc, threshold, "nCount_RNA", do.lower.co=TRUE, do.upper.co=TRUE)
    data$nCount_RNA_pass_ddqc <- df.qc$nCount_RNA.passed.qc
    passed.qc <- passed.qc & df.qc$nCount_RNA.passed.qc
  }
  if (do.genes) {
    df.qc <- F4_2.metricFilter(data, df.qc, threshold, "nFeature_RNA", do.lower.co=TRUE, do.upper.co=TRUE)
    data$nFeature_RNA_pass_ddqc <- df.qc$nFeature_RNA.passed.qc
    passed.qc <- passed.qc & df.qc$nFeature_RNA.passed.qc
  }
  if (do.mito) {
    df.qc <- F4_2.metricFilter(data, df.qc, threshold, "percent.mt", do.lower.co=TRUE, do.upper.co=TRUE)
    data$percent.mt_RNA_pass_ddqc <- df.qc$percent.mt.passed.qc
    passed.qc <- passed.qc & df.qc$percent.mt.passed.qc
  }
  if (do.ribo) {
    df.qc <- F4_2.metricFilter(data, df.qc, threshold, "percent.rb", do.lower.co=TRUE, do.upper.co=TRUE)
    data$percent.rb_RNA_pass_ddqc <- df.qc$percent.rb.passed.qc
    passed.qc <- passed.qc & df.qc$percent.rb.passed.qc
  }
  
  data$DDQC[passed.qc] <- "Pass"
  
  return(data)
}

F4_2.metricFilter <- function(data, df.qc, param=2, metric.name, do.upper.co=TRUE, do.lower.co=TRUE,
                              lower.bound=10E10, upper.bound=-10E10) {
  # https://github.com/ayshwaryas/ddqc_R/blob/master/R/ddqc.R
  
  passed.qc <- vector(mode="logical", length=length(colnames(data)))
  names(passed.qc) <- colnames(data)
  
  df.qc[[metric.name]] <- data[[metric.name]][[metric.name]]
  df.qc[[paste0(metric.name, ".upper.co")]] <- NaN
  df.qc[[paste0(metric.name, ".lower.co")]] <- NaN
  df.qc[[paste0(metric.name, ".passed.qc")]] <- FALSE
  
  for (cl in levels(data$seurat_clusters)) {
    idx <- data$seurat_clusters == cl
    values = data[ ,idx][[metric.name]][[metric.name]]
    
    median.v <- median(values)
    mad.v <- mad(values)
    lower.co <- min(median.v - param * mad.v, lower.bound)
    upper.co <- max(median.v + param * mad.v, upper.bound)
    
    qc.pass.cl <- vector(mode="logical", length=length(values))
    qc.pass.cl <- TRUE
    
    if (do.lower.co) {
      qc.pass.cl <- qc.pass.cl & (values >= lower.co)
      df.qc[idx, ][[paste0(metric.name, ".lower.co")]] <- lower.co
    }
    if (do.upper.co) {
      qc.pass.cl <- qc.pass.cl & (values <= upper.co)
      df.qc[idx, ][[paste0(metric.name, ".upper.co")]] <- upper.co
    }
    
    df.qc[idx, ][[paste0(metric.name, ".passed.qc")]] <- qc.pass.cl
    passed.qc[idx] <- qc.pass.cl
  }
  
  return(df.qc)
}

F5.ScType <- function(data, 
                      gene_set_list,
                      based.cluster = "seurat_clusters",
                      confidence.parameter = 4,
                      annotation = "Before_DDQC_",
                      database = "Brain") {
  # print("ScType ...")
  
  annotation.slot <- paste0(annotation, database)
  annotation.slot <- gsub(" ", "_", annotation.slot)
  
  if (length(data@images) == 0) {
    image.list <- list()
  } else {
    image.list <- data@images
    data@images <- list()
  }
  
  # calculate cell type score
  cell_type_score <- sctype_score(scRNAseqData = data[["RNA"]]@scale.data, 
                                  scaled = TRUE, 
                                  gs = gene_set_list$gs_positive, 
                                  gs2 = gene_set_list$gs_negative,
                                  gene_names_to_uppercase = FALSE)
  
  # put ScType score for each cell in latent space, in reduction slot
  image.list[[paste0("ScType_", database, "_by_cell_matrix")]] <- cell_type_score
  
  # print("ok1")
  
  # merge cell type score by cluster
  cell_type_score_list <- lapply(unique(data@meta.data[[based.cluster]]), function(each_cluster){
    cells_in_the_cluster <- colnames(data[, data[[based.cluster]] == as.character(each_cluster)])
    cell_type_score_cluster <- sort(rowSums(cell_type_score[, cells_in_the_cluster]), decreasing = TRUE)
    df <- data.frame(cluster = each_cluster, 
                     type = names(cell_type_score_cluster), 
                     scores = cell_type_score_cluster, 
                     ncells = length(cells_in_the_cluster))
    df[order(df$type), ]
  })
  
  # print("ok2")
  
  # merge by cluster
  sctype_resutls <- do.call("rbind", cell_type_score_list)
  sctype_scores <- sctype_resutls %>% 
    group_by(cluster) %>% 
    top_n(n = 1, wt = scores)
  
  # print("ok3")
  
  # set low-confident (low ScType score) clusters to "unknown"
  unknown_location <- which(as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells / confidence.parameter)
  sctype_scores$type[unknown_location] <- "Unknown"
  
  # make new meta data about sctype result
  data[[annotation.slot]] <- ""
  for(i in unique(sctype_scores$cluster)){
    cl_type <- sctype_scores[sctype_scores$cluster == i,]
    data[[annotation.slot]][data[[based.cluster]] == i] = as.character(cl_type$type[1])
  }
  
  data[[annotation.slot]] <- factor(data[[annotation.slot]][, 1],
                                    levels = sort(unique(data[[annotation.slot]][, 1])))
  
  sctype.score.list <- cell_type_score_list
  
  cluster.num <- unlist(lapply(sctype.score.list, function(x) unique(x$cluster)))
  names(sctype.score.list) <- cluster.num
  
  cluster.score <- lapply(sctype.score.list, function(x){
    y <- x$scores
    y[y < (unique(x$ncells) / confidence.parameter)] <- NA
    names(y) <- x$type
    return(y)
  })
  cluster.score <- do.call(rbind, cluster.score)
  
  cluster.score.all <- lapply(sctype.score.list, function(x){
    y <- x$scores
    names(y) <- x$type
    return(y)
  })
  cluster.score.all <- do.call(rbind, cluster.score.all)
  
  
  cluster.score.df <- data.frame(score = matrix(cluster.score, ncol = 1),
                                 cluster = rep(rownames(cluster.score), ncol(cluster.score)),
                                 celltype = rep(colnames(cluster.score), each = nrow(cluster.score)))
  cluster.score.all.df <- data.frame(score = matrix(cluster.score.all, ncol = 1),
                                     cluster = rep(rownames(cluster.score.all), ncol(cluster.score.all)),
                                     celltype = rep(colnames(cluster.score.all), each = nrow(cluster.score.all)))
  
  cluster.score.all.df$cluster <- factor(cluster.score.all.df$cluster,
                                         levels = levels(data[[based.cluster]][, 1]))
  cluster.score.all.df$celltype <- factor(cluster.score.all.df$celltype,
                                          levels = unique(cluster.score.all.df$celltype))
  cluster.score.df$cluster <- factor(cluster.score.df$cluster,
                                     levels = levels(data[[based.cluster]][, 1]))
  cluster.score.df$celltype <- factor(cluster.score.df$celltype,
                                      levels = unique(cluster.score.df$celltype))
  
  cell_type_score_list <- list(score = cluster.score.df,
                               all.score = cluster.score.all.df)
  
  list <- list(data, cell_type_score_list)
  
  data <- list[[1]]
  
  image.list[[paste0("ScType_", database, "_celltypescore")]] <- list[[2]]
  image.list[[paste0("ScType_", database, "_geneset")]] <- gene_set_list$gs_positive
  
  data@images <- image.list
  
  return(data)
}


