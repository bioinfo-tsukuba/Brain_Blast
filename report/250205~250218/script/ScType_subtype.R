library(ggplot2)
library(patchwork)
library(openxlsx)
library(dplyr)
library(tidyverse)

# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")



pseudobulk.list <- list()
metalist1 <- list()
metalist2 <- list()
metalist3 <- list()



for (i in list.files("~/BB/while_repairing/Habib/seurat_object/original")) {
  setwd("~/BB/while_repairing/Habib/seurat_object/original")
  s <- readRDS(i)
  
  print(i)
  
  
  d <- DDQC.ScType(s, SNN.resolution = 1, run.DDQC = F, annotation = "GreenGS_",
                    database.path = "~/BB/annotationdb/ScTypeDB_mouse_v3.xlsx",  
                    database = "Astrocytes", source_db = "GreenGS.2024")
  
  setwd("~/BB/while_repairing/Habib/seurat_object/annotated")
  name <- gsub("original.rds", "astrocyte.rds", i)
  saveRDS(d, name)
  
  
  # step 1
  
  m <- d@meta.data
  
  m <- m %>% group_by(GreenGS_Astrocytes) %>%
    summarise(GSM = unique(GSM),
              GSE = unique(GSE),
              nCell = length(nCount_RNA),
              nCount_RNA = median(nCount_RNA),
              nFeature_RNA = median(nFeature_RNA))
  
  m$GreenGS_Astrocytes <- as.character(m$GreenGS_Astrocytes)
  m$weeks_old <- metadata$weeks_old[metadata$GSM == unique(m$GSM)]
  m$sex <- metadata$sex[metadata$GSM == unique(m$GSM)]
  m$model <- metadata$generalized_model[metadata$GSM == unique(m$GSM)]
  
  metalist1[[unique(m$GSM)]] <- m
  
  
  
  # step 2
  
  # glial subtype-wise sctype-score
  image <- d@images
  sctype.score <- as.data.frame(t(image$`ScType_Astrocytes_by_cell_matrix`))
  sctype.score <- do.call(cbind, lapply(split(sctype.score, d$GreenGS_Astrocytes), function(x) {
    apply(x, 2, median)
  }))
  
  
  metalist2[[unique(m$GSM)]] <- sctype.score
  
  
  
  # step 3
  # create median pseudobulk and its marker gene expression
  
  marker.genes <- image$`ScType_Astrocytes_geneset`
  marker.genes <- marker.genes[c("GFAP-low")]
  
  marker.genes <- data.frame(Gene = unlist(marker.genes),
                             Cell = rep(names(marker.genes), unlist(lapply(marker.genes, length))))
  
  if ("GFAP-low" %in% m$GreenGS_Astrocytes) {
    d@images <- list()
    
    
    # for GFAP-low
    
    d1 <- subset(d, GreenGS_Astrocytes == "GFAP-low")
    
    log.norm.count <- d1@assays[["RNA"]]@data
    pseudo.count <- apply(log.norm.count, 1, median)
    pseudo.count <- exp(pseudo.count)
    
    
    pseudo.df <- as.data.frame(pseudo.count)
    colnames(pseudo.df) <- "GFAP-low"
    
    pseudo.df.sub <- as.data.frame(pseudo.df[marker.genes$Gene, ])
    colnames(pseudo.df.sub) <- "Count"
    pseudo.df.sub <- cbind(pseudo.df.sub, marker.genes)
    rownames(pseudo.df.sub) <- 1:nrow(pseudo.df.sub)
    pseudo.df.sub$Celltype <- "GFAP-low"
    pseudo.df.sub$GSM <- unique(d$GSM)
    
    
    # for other than GFAP-low
    
    d2 <- subset(d, GreenGS_Astrocytes != "GFAP-low")
    
    log.norm.count <- d2@assays[["RNA"]]@data
    pseudo.count2 <- apply(log.norm.count, 1, median)
    pseudo.count2 <- exp(pseudo.count2)
    
    
    pseudo.df2 <- as.data.frame(pseudo.count2)
    colnames(pseudo.df2) <- "non GFAP-low"
    
    pseudo.df.sub2 <- as.data.frame(pseudo.df2[marker.genes$Gene, ])
    colnames(pseudo.df.sub2) <- "Count"
    pseudo.df.sub2 <- cbind(pseudo.df.sub2, marker.genes)
    rownames(pseudo.df.sub2) <- 1:nrow(pseudo.df.sub2)
    pseudo.df.sub2$Celltype <- "non GFAP-low"
    pseudo.df.sub2$GSM <- unique(d$GSM)
    
    
    # merge pseudo bulk data
    pseudo.df <- cbind(pseudo.df, pseudo.df2)
    pseudo.df.sub <- rbind(pseudo.df.sub, pseudo.df.sub2)
    
    pseudo.df.sub <- subset(pseudo.df.sub, !is.na(Count))
    
    
    metalist3[[unique(m$GSM)]] <- pseudo.df.sub
    pseudobulk.list[[unique(m$GSM)]] <- pseudo.df
  }
}





meta1 <- do.call(rbind, metalist1)
meta3 <- do.call(rbind, metalist3)

setwd("~/BB/while_repairing/Habib/report/250218~250228/data")
write.csv(meta1, "sub_astrocyte_RNA_count_meta_information.csv", row.names = F)
write.csv(meta3, "sub_astrocyte_pseudocount_marker_genes.csv", row.names = F)

saveRDS(metalist2, "sub_astrocyte_median_sctype_score.rds")
saveRDS(pseudobulk.list, "sub_astrocyte_median_count.rds")



m <- metalist2

target.cells <- unique(unlist(lapply(m, colnames)))

m <- lapply(m, function(x) {
  x <- x[rownames(x) %in% target.cells, colnames(x) %in% target.cells, drop = F]
  data.frame(ScType_score = matrix(x, ncol = 1),
             Cell = rep(rownames(x), ncol(x)),
             Celltype = rep(colnames(x), each = nrow(x)))
})
df <- cbind(do.call(rbind, m))
df$GSM <- rep(names(m), unlist(lapply(m, nrow)))


write.csv(df, "sub_astrocyte_median_sctype_score.csv", row.names = F)







########## FUNCTIONS ##############

sanity.violin <- function(data, tissue = "Brain", group.by = "Before_DDQC_Brain") {
  set.name <- paste0("ScType_", tissue, "_geneset")
  geneset <- data@images[[set.name]]
  g <- lapply(geneset, function(x){
    x <- intersect(x, rownames(data))
    z <- unlist(lapply(x, function(y) {sum(data@assays$RNA@data[y, ]) > 0}))
    x <- x[z]
    
    if (length(x) > 1) {
      p <- VlnPlot(data, features = x, stack = T, flip = T, group.by = group.by)
    } else if (length(x) == 1) {
      p <- VlnPlot(data, features = x, group.by = group.by)
    } else {
      p <- NULL
    }
    return(p)
  })
  
  return(g)
}



plot.ggsankey <- function(data, 
                          ann1 = "Before_DDQC_ScType_Score",
                          ann2 = "After_DDQC_ScType_Score") {
  df <- data.frame(as.character(data[[ann1]][, 1]),
                   as.character(data[[ann2]][, 1]),
                   1)
  colnames(df) <- c("node1", "node2", "value")
  
  df <- df %>%
    group_by(node1, node2) %>%
    summarise(freq = n()) %>%
    ungroup()
  rownames(df) <- 1 : nrow(df)
  
  df <- df  %>%
    gather_set_data(1:2) %>%
    arrange(x, node1, desc(node2))
  
  df$x <- rep(c(ann1, ann2), each = nrow(df) / 2)
  df$x <- factor(df$x, levels = c(ann1, ann2))
  
  ggplot() +
    geom_parallel_sets(data = df,
                       mapping = aes(x = x, id = id, split = y, 
                                     value = freq, fill = node2), 
                       color = "gray70", linewidth = 0.1,
                       alpha = 0.5, axis.width = 0.05, n = 100, strength = 0.5) +
    geom_parallel_sets_axes(data = df,
                            mapping = aes(x = x, id = id, split = y, value = freq),
                            axis.width = 0.05, fill = "gray95",
                            color = "gray30", linewidth = 0.15) +
    geom_parallel_sets_labels(data = subset(df, x == ann1),
                              mapping = aes(x = x, id = id, split = y, value = freq),
                              colour = 'gray35', size = 3, angle = 0,
                              nudge_x = -0.05, hjust = 1) +
    geom_parallel_sets_labels(data = subset(df, x == ann2),
                              mapping = aes(x = x, id = id, split = y, value = freq),
                              colour = 'gray35', size = 3, angle = 0,
                              nudge_x = 0.05, hjust = 0) +
    theme_minimal() +
    theme(
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = 8, face = "bold"),
      axis.title.x  = element_blank()
    )
}



DDQC.ScType <- function(data,
                        annotation = "Before_DDQC_",
                        run.DDQC = TRUE,
                        filter.RNA.patterns = c("^mt-", "^Rps", "^Rpl"),
                        filter.range = 2,
                        hvg.method = "vst",
                        hvg.nfeatures = 2000,
                        SNN.resolution = 0.5,
                        by = "PCA",
                        database = "Brain",
                        database.path = "./annotationdb/ScTypeDB_mouse_v2.xlsx",
                        assay = "RNA",
                        db.gene.human = F,
                        confidence.parameter = 4,
                        source_db = "ScType") {
  
  if (length(data@images) == 0) {
    image.list <- list()
  } else {
    image.list <- data@images
    data@images <- list()
  }
  
  # refer Seurat tutorial
  # https://satijalab.org/seurat/articles/pbmc3k_tutorial
  
  annotation.slot <- paste0(annotation, database)
  annotation.slot <- gsub(" ", "_", annotation.slot)
  
  DefaultAssay(data) <- assay
  
  if ("DDQC" %in% colnames(data@meta.data)) {
    data <- subset(data, DDQC != T)
    data$DDQC <- NULL
  }
  
  print("preprocessing...")
  data <- NormalizeData(data, verbose = F)
  hvg <- FindVariableFeatures(data,
                              selection.method = hvg.method,
                              nfeatures = hvg.nfeatures,
                              verbose = F)
  
  
  # prepare gene sets
  
  # library(openxlsx)
  xl <- read.xlsx(database.path)
  xl <- subset(xl, tissueType == database & databasename == source_db)
  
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
  
  markers <- c(unique(unlist(gs_positive)), unique(unlist(gs_negative)))
  
  hvg <- c(hvg[[assay]]@var.features, markers)
  
  data[[assay]]@var.features <- intersect(rownames(data), unique(hvg))
  data <- ScaleData(data, verbose = F)
  
  # calculate cell type score
  cell_type_score <- sctype_score(scRNAseqData = data[[assay]]@scale.data, scaled = TRUE, 
                                  gs = gene_set_list$gs_positive, 
                                  gs2 = gene_set_list$gs_negative,
                                  gene_names_to_uppercase = db.gene.human)
  
  # put ScType score for each cell in latent space, in reduction slot
  image.list[[paste0("ScType_", database, "_by_cell_matrix")]] <- cell_type_score
  
  # perform clustering and UMAP
  print("Clustering and UMAP")
  
  data <- RunPCA(data,
                 features = VariableFeatures(object = data),
                 npcs = 30,
                 verbose = F)
  data <- FindNeighbors(data, dims = 1:30, verbose = F)
  data <- FindClusters(data, resolution = SNN.resolution, verbose = F)
  data <- RunUMAP(data, dims = 1:30, verbose = F)
  
  
  # perform DDQC based on the identified clusters
  
  if (run.DDQC) {
    data$DDQC <- 0
    rna <- gsub("[^a-zA-Z]", "", filter.RNA.patterns)
    
    for (i in 1 : length(filter.RNA.patterns)) {
      data <- ddqc(data, 
                   filter.RNA.patterns = filter.RNA.patterns[i],
                   filter.range = filter.range)
      
      filter.slot <- paste0(rna[i], ".filter")
      pct.slot <- paste0(rna[i], ".percentage")
      
      # embed TRUE if DDQC result of the cell is within the threshold
      data$DDQC[data[[filter.slot]][, 1]] <- 
        data$DDQC[data[[filter.slot]][, 1]] + 1
    }
    
    # make DDQC result logical
    # if a cell meets all metrics, it has TRUE, otherwise FALSE
    data$DDQC <- data$DDQC == i
  }
  
  print("ScType...")
  list <- ScType(data, 
                 annotation.slot = annotation.slot,
                 cell_type_score = cell_type_score,
                 confidence.parameter = confidence.parameter)
  data <- list[[1]]
  
  image.list[[paste0("ScType_", database, "_celltypescore")]] <- list[[2]]
  image.list[[paste0("ScType_", database, "_geneset")]] <- gene_set_list$gs_positive
  
  data@images <- image.list
  
  return(data)
}


ddqc <- function(data, filter.RNA.patterns = "^mt-", filter.range = 2) {
  # measure percentage of interest mRNA and make a dataframe of that and cell ID
  df <- data.frame(PercentageFeatureSet(data, pattern = filter.RNA.patterns),
                   colnames(data))
  
  # name colname as below
  colnames(df) <- c("percentage", "cellID")
  
  # extract alphabets
  rna <- gsub("[^a-zA-Z]", "", filter.RNA.patterns)
  
  pct_name <- paste0(rna, ".percent")
  filter_name <- paste0(rna, ".filter")
  
  # convert the dataframe to list by seurat clusters
  list <- split(df, data$seurat_clusters)
  
  # calculate median absolute deviation (mad) and thresholding by median and mad
  list <- lapply(list, function(x){
    med <- median(x$percentage, na.rm = T) # median
    mad <- mad(x$percentage, na.rm = T) # median absolute deviation
    
    lower.co <- min(med - filter.range * mad) # lower threshold to subset
    upper.co <- max(med + filter.range * mad) # upper threshold to subset
    
    x$filter <- x$percentage >= lower.co & x$percentage <= upper.co
    return(x)
  })
  
  # bind each dataframe in the list by row
  df <- do.call(rbind.data.frame, list)
  rownames(df) <- df$cellID
  
  # embed percentage and filtering information in original data
  data[[pct_name]] <- df[colnames(data), "percentage"]
  data[[filter_name]] <- df[colnames(data), "filter"]
  
  return(data)
}


ScType <- function(data, 
                   based.cluster = "seurat_clusters",
                   annotation.slot = "",
                   cell_type_score = NULL,
                   confidence.parameter = 4) {
  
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
  
  return(list(data, cell_type_score_list))
}


sctype.heatmap <- function(data, 
                           tissue = "Brain",
                           all = F,
                           annotation.slot = "Before_DDQC_Brain",
                           low = "lightblue",
                           mid = "gray92",
                           high = "orange",
                           NAcolor = "white",
                           grid.color = "gray80",
                           text.size = 4,
                           highlight = "#",
                           x.angle = 0,
                           confidence.parameter = 4) {
  slot <- paste0("ScType_", tissue, "_celltypescore")
  
  if (all) {
    sctype.score <- data@images[[slot]][["all.score"]]
  } else {
    sctype.score <- data@images[[slot]][["score"]]
  }
  
  sctype.score$label <- ""
  
  cluster.celltype <- unlist(lapply(split(data[[annotation.slot]][, 1], data$seurat_clusters), 
                                    unique))
  cluster.celltype <- paste0(names(cluster.celltype), cluster.celltype)
  
  sctype.score[paste0(sctype.score$cluster, sctype.score$celltype) %in%
                 cluster.celltype, "label"] <- highlight
  
  if (all) {
    g <- ggplot(sctype.score, aes(cluster, celltype, fill = score, label = label)) +
      geom_tile(color = grid.color) +
      scale_fill_gradient2(low = low, high = high, mid = mid,
                           name = "Score") +
      geom_text(size = text.size) +
      theme(plot.background = element_blank(),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            panel.background = element_blank(),
            axis.line = element_blank(),
            axis.ticks = element_blank(),
            strip.background = element_rect(fill = "white", colour = "white"),
            axis.text.x = element_text(angle = x.angle, vjust = 1)) +
      ylab(annotation.slot)
  } else {
    new.score <- log2(sctype.score$score)
    new.score <- as.numeric(quantile(new.score[!is.na(new.score)], c(0.01, 0.5, 0.99)))
    new.score <- c(new.score[1], 
                   (new.score[1] + new.score[2]) / 2,
                   new.score[2],
                   (new.score[3] + new.score[2]) / 2,
                   new.score[3])
    label <- round(2 ^ new.score)
    
    g <- ggplot(sctype.score, aes(cluster, celltype, fill = log2(score), label = label)) +
      geom_tile(color = grid.color) +
      scale_fill_gradient2(low = low, high = high, mid = mid,
                           midpoint = new.score[3],
                           na.value = NAcolor,
                           breaks = new.score,
                           label = label,
                           name = "Score") +
      geom_text(size = text.size) +
      theme(plot.background = element_blank(),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            panel.background = element_blank(),
            axis.line = element_blank(),
            axis.ticks = element_blank(),
            strip.background = element_rect(fill = "white", colour = "white"),
            axis.text.x = element_text(angle = x.angle, vjust = 1)) +
      ylab(annotation.slot)
  }
  
  return(g)
}



DimPlot.filter <- function(data, 
                           filter.color = "gray90", 
                           cluster = "seurat_clusters", 
                           size = 0.5,
                           size.out = 0.1) {
  if (!("DDQC" %in% colnames(data@meta.data))) {
    stop("the data should be before DDQC filtering")
  }
  df <- data.frame(data@reductions$umap@cell.embeddings[, 1],
                   data@reductions$umap@cell.embeddings[, 2],
                   data$DDQC,
                   data[[cluster]])
  colnames(df) <- c("UMAP1", "UMAP2", "filter", "cluster")
  df1 <- subset(df, filter == T)
  df2 <- subset(df, filter == F)
  
  ggplot() +
    geom_point(data = df1, mapping = aes(UMAP1, UMAP2, color = cluster),
               size = size) +
    geom_point(data = df2, mapping = aes(UMAP1, UMAP2), 
               color = filter.color, size = size.out) +
    theme_classic()
}


segmented.violin.QC <- function(data, 
                                rna = "mt", 
                                cluster = "seurat_clusters") {
  
  if (!("DDQC" %in% colnames(data@meta.data))) {
    stop("the data should be before DDQC filtering")
  }
  
  cn <- levels(data[[cluster]][, 1])
  
  pct <- paste0(rna, ".percent")
  fil <- paste0(rna, ".filter")
  
  df <- data.frame(data[[pct]], data[[fil]], data[[cluster]])
  colnames(df) <- c("percent", "filter", "cluster")
  
  df$x <- as.numeric(match(df$cluster, cn)) - 1
  
  li <- split(df, df$cluster)
  li <- lapply(li, function(x){
    n <- unique(x$x)
    thre <- x$percent[x$filter]
    thre.top <- max(thre)
    thre.bot <- min(thre)
    
    y <- density(x$percent)
    y$central <- y$x >= thre.bot & y$x <= thre.top
    
    ri <- data.frame(x = y$y, y = y$x, central = y$central)
    ri$x <- ri$x / max(ri$x) * 0.42
    ri$y[ri$y < min(x$percent)] <- min(x$percent)
    ri$y[ri$y > max(x$percent)] <- max(x$percent)
    
    le <- ri[nrow(ri) : 1, ]
    le$x <- 0 - le$x
    
    density_dat <-  rbind.data.frame(ri, le)
    density_dat$cluster <- unique(x$cluster)
    density_dat$x <- density_dat$x + n
    
    return(density_dat)
  })
  
  df <- do.call(rbind.data.frame, li)
  cluster.num <- (1:length(unique(df$cluster))) - 1
  df$cluster <- factor(df$cluster, cluster.num)
  
  df_sub <- subset(df, central == T)
  
  g <- ggplot() +
    geom_polygon(data = df_sub, 
                 mapping = aes(x, y, group = cluster, fill = cluster)) +
    geom_path(data = df, mapping = aes(x, y, group = cluster)) +
    scale_x_continuous(breaks = cluster.num) +
    theme_classic() +
    theme(axis.ticks.x = element_blank(), legend.position = "none") +
    xlab("Cluster") + ylab(paste0("% of ", rna))
  
  return(g)
}

