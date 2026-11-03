

SankeyArrow2 <- function(df, gap = 0.05, size = 4,
                         force = FALSE, trans_log = FALSE) {
  
  stopifnot(all(c("GSE", "GSM", "Note") %in% names(df)))
  stopifnot(nrow(df) >= 2)
  
  n <- nrow(df)
  
  gse_values <- c(
    df$GSE[1],
    -diff(df$GSE),
    df$GSE[n]
  )
  
  gsm_values <- c(
    df$GSM[1],
    -diff(df$GSM),
    df$GSM[n]
  )
  
  gsm_text <- format(
    gsm_values,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
  
  labels <- c(
    paste0("Curated GSM\n(", gsm_text[1], ")"),
    paste0(
      ifelse(df$Note[2:n] == "CTX/HIP", "   Not ", 
             ifelse(df$Note[2:n] == "Failed LLM screening", "                                    ", 
                    ifelse(df$Note[2:n] == "count data", "No ", "Not "))), df$Note[2:n],
      ifelse(df$Note[2:n] == "count data", "          \n(", " ("), gsm_text[2:n], ")"
    ),
    paste0("Remained\n(", gsm_text[n + 1], ")")
  )
  
  labels <- c(labels[1], labels[n + 1], labels[n:2])
  
  values <- gse_values
  if (trans_log) {
    if (any(values <= 0)) {
      stop("All values must be positive for log transformation.")
    }
    values <- log(values)
  }
  
  inputs <- values[1]
  outputs <- values[-1]
  
  if (!isTRUE(all.equal(inputs, sum(outputs))) && !force) {
    stop("outputs != inputs")
  }
  
  inputs <- sum(outputs)
  values[1] <- inputs
  
  op <- outputs / inputs
  op_bottom <- 1 - cumsum(op)
  op_top <- op_bottom + op
  
  x_inits <- c(0, cumsum(1.5 * head(op, -1)))
  
  text_y <- 0.5
  text_x <- -0.32 - gap
  
  g <- ggplot() +
    geom_segment(aes(x = -0.4, y = 0,
                     xend = -0.32, yend = 0.5)) +
    geom_segment(aes(x = -0.4, y = 1,
                     xend = -0.32, yend = 0.5)) +
    geom_segment(aes(x = -0.2, y = 1,
                     xend = -0.2, yend = 0),
                 linetype = "dashed")
  
  for (i in length(op):1) {
    
    if (i == length(op)) {
      
      line1 <- data.frame(
        x = -0.4, y = 0,
        xend = x_inits[i], yend = 0
      )
      
      line2 <- data.frame(
        x = x_inits[i - 1], y = op_top[i],
        xend = x_inits[i], yend = op_top[i]
      )
      
      line3 <- data.frame(
        x = x_inits[i], y = 0,
        xend = x_inits[i] + 0.08 * op[i],
        yend = op[i] / 2
      )
      
      line4 <- data.frame(
        x = x_inits[i], y = op_top[i],
        xend = x_inits[i] + 0.08 * op[i],
        yend = op[i] / 2
      )
      
      g <- g +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = line1
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = line2
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = line3
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = line4
        )
      
      y_top <- op_top[i]
      
      text_y <- c(text_y, op[i] / 2)
      text_x <- c(
        text_x,
        x_inits[i] + 0.08 * op[i] + gap
      )
      
    } else {
      
      x_init <- if (i == 1) -0.4 else x_inits[i - 1]
      
      if (y_top < op_top[i] + op[i] / 2) {
        y_top <- op_top[i] + op[i] / 2
      }
      
      small_circle <- data.frame(
        x = x_inits[i],
        y = op_top[i],
        xend = x_inits[i] + op[i] / 2,
        yend = op_top[i] + op[i] / 2
      )
      
      large_circle <- data.frame(
        x = x_inits[i],
        y = op_bottom[i],
        xend = x_inits[i] + op[i] * 3 / 2,
        yend = op_top[i] + op[i] / 2
      )
      
      mid_line1 <- data.frame(
        x = x_inits[i] + op[i] * 3 / 2,
        y = op_top[i] + op[i] / 2,
        xend = x_inits[i] + op[i] * 3 / 2,
        yend = y_top
      )
      
      mid_line2 <- data.frame(
        x = x_inits[i] + op[i] / 2,
        y = op_top[i] + op[i] / 2,
        xend = x_inits[i] + op[i] / 2,
        yend = y_top
      )
      
      arrow_left1 <- data.frame(
        x = x_inits[i] + op[i] / 2,
        y = y_top,
        xend = x_inits[i] + op[i] / 3,
        yend = y_top
      )
      
      arrow_left2 <- data.frame(
        x = x_inits[i] + op[i] / 3,
        y = y_top,
        xend = x_inits[i] + op[i],
        yend = y_top + op[i] / 2
      )
      
      arrow_right1 <- data.frame(
        x = x_inits[i] + op[i] * 3 / 2,
        y = y_top,
        xend = x_inits[i] + op[i] * 10 / 6,
        yend = y_top
      )
      
      arrow_right2 <- data.frame(
        x = x_inits[i] + op[i] * 10 / 6,
        y = y_top,
        xend = x_inits[i] + op[i],
        yend = y_top + op[i] / 2
      )
      
      line1 <- data.frame(
        x = x_inits[i],
        y = op_top[i],
        xend = x_init,
        yend = op_top[i]
      )
      
      g <- g +
        geom_curve(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = small_circle
        ) +
        geom_curve(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = large_circle
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = arrow_left1
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = arrow_left2
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = arrow_right1
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = arrow_right2
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = line1
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = mid_line1
        ) +
        geom_segment(
          aes(x = x, y = y, xend = xend, yend = yend),
          data = mid_line2
        )
      
      y_top <- y_top + op[i] / 2
      
      text_y <- c(text_y, y_top)
      text_x <- c(text_x, x_inits[i] + op[i] + gap)
    }
  }
  
  label_df <- data.frame(
    x = text_x,
    y = text_y,
    label = labels
  )
  
  g <- g +
    geom_text(
      data = label_df[1, ],
      aes(x = x - 0.3, y = y, label = label),
      hjust = 0.5, size = size
    ) +
    geom_text(
      data = label_df[2, ],
      aes(x = x + 0.2, y = y, label = label),
      hjust = 0.5, size = size
    ) +
    geom_text(
      data = label_df[-c(1, 2), ],
      aes(x = x - 0.05 + 0.3 * x,
          y = y + 0.1,
          label = label),
      vjust = 1, hjust = 0.5, size = size
    ) +
    coord_fixed(ratio = 1) +
    theme_void() +
    scale_x_continuous(
      limits = c(-0.9, label_df$x[2] + 0.4)
    ) +
    coord_cartesian(ylim = c(0, 1.2))
  
  return(g)
}

SankeyArrow <- function(df, gap = 0.05, size = 4, force = FALSE, trans_log = FALSE) {
  
  if ("GSE" %in% colnames(df)) {
    gse_values <- c(df$GSE[1], df$GSE[-nrow(df)] - df$GSE[-1], df$GSE[nrow(df)])
    gsm_values <- c(df$GSM[1], df$GSM[-nrow(df)] - df$GSM[-1], df$GSM[nrow(df)])
    
    label <- c(
      "Curated\nGSE # / GSM #",
      paste0(
        ifelse(df$Note[2:nrow(df)] == "WT/AD", "\nNon-", "Non-"),
        df$Note[2:nrow(df)]
      ),
      "Remained"
    )
    
    gse_text <- format(gse_values, big.mark = ",", scientific = FALSE, trim = TRUE)
    gsm_text <- format(gsm_values, big.mark = ",", scientific = FALSE, trim = TRUE)
    
    labels <- paste0(label, "\n(", gse_text, " / ", gsm_text, ")")
    labels <- c(labels[1], labels[length(labels)], labels[(length(labels) - 1):2])
    
    values <- gse_values
    if (trans_log) values <- log(values)
    
  } else {
    gsm_values <- df$GSM
    gsm_text <- format(gsm_values, big.mark = ",", scientific = FALSE, trim = TRUE)
    
    labels <- paste0(df$Note, " (", gsm_text, ")")
    labels <- c(labels[1], labels[length(labels)], labels[(length(labels) - 1):2])
    
    values <- rep(10, nrow(df))
  }
  
  inputs <- values[1]
  outputs <- values[-1]
  
  if (inputs != sum(outputs) & !force) {
    stop("outputs != inputs")
  } else {
    inputs <- sum(outputs)
    values[1] <- inputs
  }
  
  text_y <- 0.5
  text_x <- -0.32 - gap
  
  op <- outputs / inputs
  op_bottom <- 1 - cumsum(outputs) / inputs
  op_top <- op_bottom + outputs / inputs
  
  x_inits <- c(0, cumsum(1.5 * op[-length(op)]))
  g <- ggplot() + geom_segment(aes(x = -0.4, y = 0, xend = -0.32, yend = 0.5)) +
    geom_segment(aes(x = -0.4, y = 1, xend = -0.32, yend = 0.5)) +
    geom_segment(aes(x = -0.2, y = 1, xend = -0.2, yend = 0), linetype = "dashed")
  
  for (i in length(op):1) {
    if (i == length(op)) {
      line1 <- data.frame(x = -0.4, y = 0, xend = x_inits[i], yend = 0)
      line2 <- data.frame(x = x_inits[i - 1], y = op_top[i], xend = x_inits[i], yend = op_top[i])
      line3 <- data.frame(x = x_inits[i],y = 0,xend = x_inits[i] + 0.08 * op[i],yend = op[i] / 2)
      line4 <- data.frame(x = x_inits[i],y = op_top[i],xend = x_inits[i] + 0.08 * op[i],yend = op[i] / 2)
      
      g <- g + geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line2) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line3) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line4)
      
      y_top <- op_top[i]
      text_y <- c(text_y, op[i] / 2)
      text_x <- c(text_x, x_inits[i] + 0.08 * op[i] + gap)
      
    } else {
      
      if (i == 1) {
        x_init <- -0.4
      } else {
        x_init <- x_inits[i - 1]
      }
      
      if (y_top < op_top[i] + op[i] / 2) {
        y_top <- op_top[i] + op[i] / 2
      }
      
      small_circle <- data.frame(x = x_inits[i],y = op_top[i],xend = x_inits[i] + op[i] / 2,yend = op_top[i] + op[i] / 2)
      large_circle <- data.frame(x = x_inits[i],y = op_bottom[i],xend = x_inits[i] + op[i] * 3 / 2,yend = op_top[i] + op[i] / 2)
      mid_line1 <- data.frame(x = x_inits[i] + op[i] * 3 / 2,y = op_top[i] + op[i] / 2,xend = x_inits[i] + op[i] * 3 / 2,yend = y_top)
      mid_line2 <- data.frame(x = x_inits[i] + op[i] / 2,y = op_top[i] + op[i] / 2,xend = x_inits[i] + op[i] / 2,yend = y_top)
      arrow_left1 <- data.frame(x = x_inits[i] + op[i] / 2,y = y_top,xend = x_inits[i] + op[i] / 3,yend = y_top)
      arrow_left2 <- data.frame(x = x_inits[i] + op[i] / 3,y = y_top,xend = x_inits[i] + op[i],yend = y_top + op[i] / 2)
      arrow_right1 <- data.frame(x = x_inits[i] + op[i] * 3 / 2,y = y_top,xend = x_inits[i] + op[i] * 10 / 6,yend = y_top)
      arrow_right2 <- data.frame(x = x_inits[i] + op[i] * 10 / 6,y = y_top,xend = x_inits[i] + op[i],yend = y_top + op[i] / 2)
      
      line1 <- data.frame(x = x_inits[i],y = op_top[i],xend = x_init,yend = op_top[i])
      
      g <- g +
        geom_curve(aes(x = x, y = y, xend = xend, yend = yend), small_circle) +
        geom_curve(aes(x = x, y = y, xend = xend, yend = yend), large_circle) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_left1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_left2) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_right1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), arrow_right2) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), line1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), mid_line1) +
        geom_segment(aes(x = x, y = y, xend = xend, yend = yend), mid_line2)
      
      y_top <- y_top + op[i] / 2
      text_y <- c(text_y, y_top)
      text_x <- c(text_x, x_inits[i] + op[i] + gap)
    }
  }
  
  label_df <- data.frame(x = text_x,y = text_y,label = labels)
  
  if ("GSE" %in% colnames(df)) {
    g <- g + 
      geom_text(aes(x-0.3, y, label = label), label_df[1, ], hjust = 0.5, size = size) +
      geom_text(aes(x+0.2, y, label = label), label_df[2, ], hjust = 0.5, size = size) +
      geom_text(aes(x-0.075+0.3 * x, y+0.125, label = label), label_df[-1:-2, ], vjust = 0.5, hjust = 0.5, size = size)
    g <- g + coord_fixed(ratio = 1) + theme_void() + scale_x_continuous(limits = c(-0.9, label_df$x[2] + 0.4)) +
      scale_y_continuous(limits = c(0, 1.35))
  } else {
    g <- g + 
      geom_text(aes(x, y, label = label), label_df[1, ], hjust = 1, size = size) +
      geom_text(aes(x, y, label = label), label_df[2, ], hjust = 0, size = size) +
      geom_text(aes(x-0.075+0.4 * x, y+0.075, label = label), label_df[-1:-2, ], vjust = 0.5, hjust = 0.5, size = size)
    g <- g + coord_fixed(ratio = 1) + theme_void() + 
      scale_x_continuous(limits = c(-1.2, label_df$x[2] + 1)) +
      scale_y_continuous(limits = c(0, 1.5))
    
  }
  return(g)
}

tag_theme <- theme(
  plot.tag = element_text(size = 20, face = "bold"),
  plot.tag.position = c(0, 1)
)

GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin, 
                           draw_group = function(self, data, ..., draw_quantiles = NULL) {
                             data <- transform(data, xminv = x - violinwidth * (x - xmin), xmaxv = x + violinwidth * (xmax - x))
                             grp <- data[1, "group"]
                             newdata <- plyr::arrange(transform(data, x = if (grp %% 2 == 1) xminv else xmaxv), if (grp %% 2 == 1) y else -y)
                             newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
                             newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[1, "x"])
                             
                             if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
                               stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <=
                                                                         1))
                               quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
                               aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
                               aesthetics$alpha <- rep(1, nrow(quantiles))
                               both <- cbind(quantiles, aesthetics)
                               quantile_grob <- GeomPath$draw_panel(both, ...)
                               ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
                             }
                             else {
                               ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
                             }
                           })

geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity", position = "identity", ..., 
                              draw_quantiles = NULL, trim = TRUE, scale = "area", na.rm = FALSE, 
                              show.legend = NA, inherit.aes = TRUE) {
  layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin, 
        position = position, show.legend = show.legend, inherit.aes = inherit.aes, 
        params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
}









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
    
    if (mad > 0) {
      lower.co <- min(med - filter.range * mad) # lower threshold to subset
      upper.co <- max(med + filter.range * mad) # upper threshold to subset
      
      # logically represent filter or not
      x$filter <- x$percentage >= lower.co & x$percentage <= upper.co
      return(x)
    } else {
      x$filter <- F
      return(x)
    }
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
                           filter.color = "gray95", 
                           cluster = "seurat_clusters", 
                           size = 0.5,
                           alpha = 0.8,
                           size.out = 0.1,
                           label = F,
                           label.cluster = "seurat_clusters",
                           label.size = 4,
                           color = NULL) {
  if (!("DDQC" %in% colnames(data@meta.data))) {
    stop("the data should be before DDQC filtering")
  }
  df <- data.frame(data@reductions$umap@cell.embeddings[, 1],
                   data@reductions$umap@cell.embeddings[, 2],
                   data$DDQC,
                   data[[cluster]],
                   data[[label.cluster]])
  colnames(df) <- c("UMAP1", "UMAP2", "filter", "cluster", "label_cluster")
  df1 <- subset(df, filter == "Pass")
  df2 <- subset(df, filter == "Filtered_out")
  
  df$cluster <- as.factor(df$cluster)
  
  g <- ggplot() +
    geom_point(data = df1, mapping = aes(UMAP1, UMAP2, color = cluster),
               size = size, alpha = alpha) +
    geom_point(data = df2, mapping = aes(UMAP1, UMAP2), 
               color = filter.color, size = size.out, alpha = 0.25) +
    theme_classic() + guides(colour = guide_legend(override.aes = list(size=3, alpha = 1)))
  
  if (label) {
    df3 <- df %>% group_by(label_cluster) %>%
      summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2))
    s <- df1 %>% group_by(label_cluster) %>% 
      summarise(mode = names(sort(table(cluster), decreasing = TRUE))[1])
    s <- s %>% group_by(mode) %>%
      summarise(new_label = paste0(unique(mode), " (", paste(label_cluster, collapse = ","), ")"))
    
    s <- as.data.frame(s)
    rownames(s) <- s$mode
    s <- s[levels(df$cluster), ]
    
    new_label <- s$new_label
    
    g <- g + geom_text(aes(UMAP1, UMAP2, label = label_cluster), df3, size = label.size)
  } else {
    new_label <- as.character(levels(df$cluster))
  }
  
  if (!is.null(color)) {
    g <- g + scale_color_manual(values = color, label = new_label)
  } 
  
  return(g)
}


segmented.violin.QC <- function(data, 
                                rna = "percent.mt", 
                                fill.color = NULL) {
  
  if (!("DDQC" %in% colnames(data@meta.data))) {
    stop("the data should be before DDQC filtering")
  }
  
  major_celltype <- data@meta.data %>% group_by(seurat_clusters, Celltype) %>% summarise(n = length(GSM)) %>%
    group_by(seurat_clusters) %>% filter(Celltype != "Removed") %>% filter(n == max(n))
  data$Celltype <- major_celltype$Celltype[match(data$seurat_clusters, major_celltype$seurat_clusters)]
  cn <- levels(data[[cluster]][, 1])
  
  cluster <- "seurat_clusters"
  fill.cluster <- "Celltype"
  
  if (cluster != fill.cluster) {
    ord <- levels(data[[fill.cluster]][, 1])
    m <- data@meta.data[data$DDQC == "Pass", c(cluster, fill.cluster)]
    
    colnames(m) <- c("cluster", "fill.cluster")
    
    s <- m %>% group_by(cluster) %>% 
      summarise(mode = names(sort(table(fill.cluster), decreasing = TRUE))[1])
    n <- as.numeric(unlist(sapply(ord, function(x) {
      s$cluster[s$mode == x]
    })))
    cn <- cn[n]
  }
  
  pct <- rna
  if (!grepl("RNA", rna)) {
    fil <- paste0(rna, "_RNA_pass_ddqc")
  } else {
    fil <- paste0(rna, "_pass_ddqc")
  }
  
  
  df <- data.frame(data[[pct]], data[[fil]], data[[cluster]], data[[fill.cluster]])
  colnames(df) <- c("percent", "filter", "cluster", "fill.cluster")
  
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
    density_dat$fill.cluster <- names(sort(table(x$fill.cluster), decreasing = TRUE))[1]
    density_dat$x <- density_dat$x + n
    
    return(density_dat)
  })
  
  df2 <- do.call(rbind.data.frame, li)
  df2$cluster <- factor(df2$cluster, cn)
  df2$fill.cluster <- factor(df2$fill.cluster, levels(data[[fill.cluster]][, 1]))
  
  df_sub <- subset(df2, central == T)
  
  g <- ggplot() +
    geom_polygon(data = df_sub, 
                 mapping = aes(x, y, group = cluster, fill = fill.cluster)) +
    geom_path(data = df2, mapping = aes(x, y, group = cluster)) +
    scale_x_continuous(breaks = 1:length(unique(df2$cluster)) - 1,
                       label = cn) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.05))) +
    theme_classic() +
    xlab("Cluster and major celltype") + ylab(rna) +
    facet_grid(~fill.cluster, scales = "free_x", space = "free", switch = "x") +
    theme(axis.ticks.x = element_blank(), legend.position = "none",
          strip.placement = "outside",
          strip.background = element_rect(color = NA))
  
  if (!is.null(fill.color)) {
    g <- g + scale_fill_manual(values = fill.color)
  }
  
  return(g)
}





plot_predict <- function(list, print.summary = T) {
  d <- list$original_data
  celltype <- unique(d$Celltype)
  
  s <- summary(list$model_data)
  
  if (print.summary) {
    print(s)
  }
  
  s <- as.data.frame(coefficients(s))
  s$q <- p.adjust(s$`Pr(>|z|)`, method = "BH")
  s <- round(s[-1, c(1, 5)], 3)
  rownames(s) <- c("Age", "WT", "Age x WT")
  tag <- paste0(rownames(s), ": ", s$Estimate, " (q=", s$q, ")")
  tag <- paste(c("Effect size", tag), collapse = "\n")
  
  
  g <- plot_model(list$model_data, type = "pred", 
                  terms = c("weeks_old [all]", "model"))
  
  g <- ggplot_build(g)$data
  
  d1 <- d[, c("nCell", "total", "weeks_old", "model")]
  d1$Ratio <- d1$nCell / d1$total
  d2 <- data.frame(Ratio = g[[1]]$y,
                   weeks_old = g[[1]]$x,
                   model = g[[1]]$fill,
                   ymax = g[[2]]$ymax,
                   ymin = g[[2]]$ymin)
  d2$model <- c("AD", "WT")[match(d2$model, unique(d2$model))]
  
  label <- as.data.frame(table(d1$model))
  label <- paste0(label$Var1, " (n=", label$Freq, ")")
  
  ggplot(mapping = aes(weeks_old, Ratio, group = model)) +
    geom_ribbon(aes(ymax = ymax, ymin = ymin, fill = model), 
                d2, alpha = 0.15) +
    geom_line(aes(color = model), d2, size = 1.25) +
    geom_point(aes(color = model), d1, size = 1) +
    theme_bw() +
    labs(x = "Age (weeks)", y = "Proportion",
         fill = "Mouse model", color = "Mouse model",
         tag = tag) + 
    ggtitle(celltype) +
    scale_y_continuous(labels = scales::percent) +
    scale_color_discrete(label = label) +
    scale_fill_discrete(label = label) +
    theme(legend.justification = "top",
          plot.tag.position = c(.7, .3),
          plot.tag = element_text(hjust = 0, size = 8),
          plot.margin = unit(c(0.5, 2.5, 0.5, 0.5), "lines"))
}




my_venn <- function(e, lp = "right") {
  lab <- e$stat
  
  levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI")
  col <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  num <- c(7, 4, 1, 2, 6, 3, 5)
  
  p <- ggVennDiagram(list(Age = e$gene[e$Q_age < 0.05], 
                          WT = e$gene[e$Q_WT < 0.05], 
                          `Age:WT` = e$gene[e$Q_inter < 0.05]),
                     label_alpha = 0, edge_size = 0.25, label = "count",
                     label_size = 4, set_size = 3) +
    scale_fill_gradient(low = NA, high = NA) +
    theme(legend.position = "")
  
  p <- ggplot_build(p)
  
  p.data <- p$data
  
  ggplot() +
    geom_polygon(aes(x, -y, group = group, fill = as.character(group)), p.data[[1]]) +
    scale_fill_manual(values = col[num], labels = levels[num], name = "Statistics") +
    geom_path(aes(x, -y, group = group), p.data[[2]], linewidth = 0.25) +
    geom_text(aes(x, -y + 0.5, label = label), p.data[[3]], size = 3) +
    geom_label(aes(x, -y, label = label), p.data[[4]], size = 3, color = "white", alpha = 0.75) +
    geom_label(aes(x, -y, label = label), p.data[[4]], size = 3, fill = NA) +
    theme_void() +
    theme(plot.margin = unit(c(1, 1, 1, 1), "lines"), 
          legend.position = lp)
}



my_heatmap <- function(pseudobulk.df, sub.df, split = F) {
  
  levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI", "AWI")
  col <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  # align gene and color 
  sub.df$color <- col[match(sub.df$stat, levels)]
  
  plot.df <- subset(pseudobulk.df, Gene %in% sub.df$gene)
  genes <- levels(sub.df$gene)
  
  # align gene level and corresponding color
  colors <- sub.df$color[match(genes, sub.df$gene)]
  plot.df$Gene <- factor(plot.df$Gene, levels = genes)
  
  
  label_map <- setNames(
    # Gene 名を <span style='color:...'>Gene名</span> で囲む
    paste0("<span style='color:", colors, "'>", genes, "</span>"),
    genes
  )
  
  
  g <- ggplot(plot.df, 
         aes(Gene, Celltype, fill = Count)) +
    geom_tile() +
    theme_minimal() +
    scale_x_discrete(labels = label_map) +
    theme(axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5, face = "bold.italic"),
          plot.title = element_text(hjust = 0.5),
          axis.title.x = element_blank(),
          panel.grid = element_blank()) +
    scale_fill_viridis_c(option = "E", breaks = c(0, 1), labels = c("Min", "Max"),
                         name = "Scaled mean\npseudo count")
  
  if (split) {
    g <- g + 
      facet_grid(~Split.by, scales = "free_x", space = "free_x")
  }
  
  return(g)
}





integrate_venn_heatmap <- function(glmm_summary_list, width.layout = c(1, 1, 3)) {
  
  g1 <- my_venn(glmm_summary_list$significant_genes, lp = "none")
  g2 <- my_venn(glmm_summary_list$significant_specific_genes)
  
  
  sub.df <- glmm_summary_list$significant_specific_genes
  
  gene.levels <- glmm_summary_list$Gene_function$Gene
  gene.levels <- gene.levels[gene.levels %in% sub.df$gene]
  gene.levels <- c(gene.levels, unique(sub.df$gene)[!(unique(sub.df$gene) %in% gene.levels)])
  
  sub.df$gene <- factor(sub.df$gene, levels = gene.levels)
  gene.function <- glmm_summary_list$Gene_function
  
  pseudobulk.df <- glmm_summary_list$pseudobulk_df
  pseudobulk.df$Split.by <- gene.function$Function[
    match(pseudobulk.df$Gene, gene.function$Gene)
  ]
  pseudobulk.df$Split.by[is.na(pseudobulk.df$Split.by)] <- "Else"
  
  
  split.level <- unique(pseudobulk.df$Split.by)
  split.level <- c(split.level[-grep("Else", split.level)], "Else")
  pseudobulk.df$Split.by <- factor(pseudobulk.df$Split.by, split.level)
  
  
  g3 <- my_heatmap(pseudobulk.df, sub.df, split = T)

  (g1 | g2 | g3) + plot_layout(widths = width.layout)
}







my_wilcox.test <- function(df, target = "MG", target.genes = NULL) {
  c1 <- target
  c2 <- as.character(unique(df$Celltype))
  c2 <- c2[c2 != c1]
  
  cell.levels <- levels(df$Celltype)
  
  
  # control statistics direction
  alt <- rep("greater", length(c2))
  if (which(cell.levels == c1) != 1) {
    alt[1 : (which(cell.levels == c1) - 1)] <- "less"
  }
  
  
  cell.levels <- cell.levels[cell.levels %in% c2]
  names(alt) <- cell.levels
  
  
  p_list <- lapply(c2, function(i) {
    p <- df %>% group_by(Gene) %>% filter(Celltype %in% c(c1, i)) %>% 
      summarise(p = wilcox.test(Count ~ Celltype, alternative = alt[i])$p.value, Cells = i)
  })
  
  p <- do.call(rbind, p_list)
  p$q <- p.adjust(p$p, method = "BH")
  
  p.wide <- pivot_wider(p[, -2], names_from = "Cells", values_from = "q")
  
  
  for (i in c2) {
    for (k in 1 : nrow(p.wide)) {
      x <- p.wide[k, i]
      star <- paste(c("*", "*", "*", "")[c(1, 2, 3, 4)[which(c(x < 0.001, x < 0.01, x < 0.05, x >= 0.05))]], collapse = "")
      
      if (i == c2[1] & k == 1) {
        stat.df <- data.frame(star = star, Cell = i, Gene = p.wide$Gene[k], x = (which(cell.levels == i) - 2) / 5 / 2 + 0.38, Celltype = c1)
      } else {
        stat.df <- rbind(stat.df, data.frame(star = star, Cell = i, Gene = p.wide$Gene[k], x = (which(cell.levels == i) - 2) / 5 / 2 + 0.38, Celltype = c1))
      }
    }
  }
  
  
  stat.df$Celltype <- factor(stat.df$Celltype, levels = levels(df$Celltype))
  stat.df$Cell <- factor(stat.df$Cell, levels = cell.levels)
  
  
  if (!is.null(target.genes)) {
    stat.df <- subset(stat.df, Gene %in% target.genes)
    df1 <- subset(df, Gene %in% unique(stat.df$Gene))
  } else {
    df1 <- df
  }
  
  # https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
  colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  
  fill.color <- colorBlindGrey8[c(4, 3, 2, 1, 6, 5, 7)]
  names(fill.color) <- levels(df$Celltype)
  text.color <- fill.color[levels(stat.df$Cell)]
  
  
  ggplot(df1, 
         aes(y = Scaled_count, fill = Celltype)) +
    geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
    geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
    geom_text(aes(x, 1.5, label = star, color = Cell), stat.df, angle = 90, size = 3.5) +
    scale_color_manual(values = text.color) +
    theme_classic() +
    scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                       expand = expansion(mult = c(0.1, 0.3))) +
    scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                       position = "top") +
    scale_fill_manual(values = fill.color) +
    theme(axis.text.x = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank()) +
    facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
    theme(strip.placement = "outside", legend.position = "none",
          axis.line.x = element_blank(), axis.ticks.x = element_blank(),
          strip.background = element_rect(color = NA),
          strip.text.y.left = element_text(angle = 0, hjust = 1),
          axis.title.y = element_blank()) +
    labs(x = "Celltype")
  
}




neural_transcriptome_meta_figures <- function(d) {
  colnames(d)[1] <- "Celltype"
  
  d$Celltype[d$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  d$Celltype[d$Celltype == "Microglial cells"] <- "MG"
  d$Celltype[d$Celltype == "GABAergic neurons"] <- "IN"
  d$Celltype[d$Celltype == "Glutamatergic neurons"] <- "EN"
  d$Celltype[d$Celltype == "Oligodendrocytes"] <- "ODC"
  d$Celltype[d$Celltype == "Endothelial cells"] <- "EC"
  d$Celltype[d$Celltype == "Astrocytes"] <- "AST"
  
  
  df <- d %>% filter(Celltype %in% c("IN", "EN", "OPC", "AST", "MG", "ODC", "EC"))
  df$Celltype <- factor(df$Celltype, c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC"))
  
  s <- df %>% group_by(Celltype) %>%
    summarise(len = length(unique(GSM)))
  s <- s %>% group_by(Celltype) %>% summarise(n = paste0(" (n=", max(len), ")")) # min and max were same
  label <- paste0(s$Celltype, s$n)
  
  set.seed(42)
  g0 <- ggplot(df, aes(Celltype, nCount_RNA)) +
    geom_jitter(aes(color = Celltype), width = 0.25, size = 0.25, alpha = 0.5) +
    geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.75) +
    scale_color_manual(values = colorBlindGrey8[1:7], label = label) +
    theme_minimal() +
    labs(x = "Celltype", y = "Median total reads (log scale)", color = "Celltype") +
    scale_y_continuous(trans = "log10", breaks = c(100, 300, 1000, 3000, 10000, 30000)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
  
  
  
  df <- df %>% group_by(GSM) %>%
    mutate(filter = sum(c("IN", "EN", "OPC", "AST", "MG", "ODC", "EC") %in% Celltype) == 7) %>%
    filter(filter == T)
  
  sdf <- df %>% group_by(GSM) %>% mutate(Ratio = nCell / sum(nCell)) %>%
    group_by(GSM, Celltype) %>% summarise(Ratio = sum(Ratio))
  
  sdf$Celltype <- factor(sdf$Celltype, 
                         levels = c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC"))
  
  set.seed(42)
  g1 <- ggplot(sdf, aes(Celltype, Ratio)) +
    geom_jitter(aes(color = Celltype), width = 0.25, size = 0.25, alpha = 0.5) +
    geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.75) +
    scale_color_manual(values = colorBlindGrey8[1:7]) +
    theme_minimal() +
    labs(x = "Celltype", y = "Proportion (log scale)", color = "Cell") +
    scale_y_continuous(trans = "log10", 
                       breaks = c(0.01, 0.03, 0.1, 0.3, 0.9), 
                       expand = expansion(mult = c(0.1, 0.1)),
                       labels = scales::label_percent(accuracy = 1)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "")
  
  
  cdf <- df %>% group_by(GSM) %>% summarise(Count = sum(nCell))
  cdf <- cdf[order(-cdf$Count), ]
  
  sdf$GSM <- factor(sdf$GSM, levels = cdf$GSM)
  cdf$GSM <- factor(cdf$GSM, levels = cdf$GSM)
  
  N <- length(unique(sdf$GSM))
  
  g2 <- ggplot(sdf, aes(GSM, Ratio, fill = Celltype)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = colorBlindGrey8[1:7]) +
    theme_minimal() +
    theme(axis.text.x = element_blank(),
          panel.grid = element_blank()) +
    labs(x = paste0(N, " GSM ID ordered by ranked cell count"),
         fill = paste0("Celltype\n  n=", N)) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), 
                       labels = scales::label_percent(accuracy = 1),
                       name = "Proportion")
  
  g3 <- ggplot(cdf, aes(GSM, Count, group = 1)) +
    geom_line(linewidth = 0.75) +
    scale_y_continuous(trans = "log10") +
    theme_minimal() +
    theme(axis.text.x = element_blank(),
          panel.grid = element_blank(),
          axis.title.x = element_blank()) +
    ylab("Cell count")
  
  g4 <- (g3 / g2 / plot_spacer()) + plot_layout(heights = c(1, 2, 0.1))
  g6 <- (g0 / plot_spacer()) + plot_layout(heights = c(3, 0.1))
  g5 <- (g1 / plot_spacer()) + plot_layout(heights = c(3, 0.1))
  
  g6|g5|g4
}





neural_transcriptome_mt_rb_ncount_figures <- function(d) {
  colnames(d)[1] <- "Celltype"
  
  d$Celltype[d$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  d$Celltype[d$Celltype == "Microglial cells"] <- "MG"
  d$Celltype[d$Celltype == "GABAergic neurons"] <- "IN"
  d$Celltype[d$Celltype == "Glutamatergic neurons"] <- "EN"
  d$Celltype[d$Celltype == "Oligodendrocytes"] <- "ODC"
  d$Celltype[d$Celltype == "Endothelial cells"] <- "EC"
  d$Celltype[d$Celltype == "Astrocytes"] <- "AST"
  
  
  df <- d %>% filter(Celltype %in% c("IN", "EN", "OPC", "AST", "MG", "ODC", "EC"))
  df$Celltype <- factor(df$Celltype, c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC"))
  
  s <- df %>% group_by(Celltype) %>%
    summarise(len = length(unique(GSM)))
  s <- s %>% group_by(Celltype) %>% summarise(n = paste0(" (n=", max(len), ")")) # min and max were same
  label <- paste0(s$Celltype, s$n)
  df$Celltype <- factor(label[match(df$Celltype, levels(df$Celltype))], levels = label)
  
  set.seed(42)
  g0 <- ggplot(df, aes(Celltype, nFeature_RNA)) +
    geom_jitter(aes(color = Celltype), width = 0.25, size = 0.25, alpha = 0.5) +
    geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.75) +
    scale_color_manual(values = colorBlindGrey8[1:7], label = label) +
    theme_minimal() +
    labs(x = "Celltype", y = "Median UMI (log scale)", color = "Celltype") +
    scale_y_continuous(trans = "log10", breaks = c(100, 300, 1000, 3000, 10000, 30000)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  
  g1 <- ggplot(df, aes(Celltype, (1 + percent.mt) / 100)) +
    geom_jitter(aes(color = Celltype), width = 0.25, size = 0.25, alpha = 0.5) +
    geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.75) +
    scale_color_manual(values = colorBlindGrey8[1:7], label = label) +
    theme_minimal() +
    labs(x = "Celltype", y = "1 + % mt (log scale)", color = "Celltype") +
    scale_y_continuous(trans = "log10", labels = scales::label_percent(accuracy = 1)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  
  g2 <- ggplot(df, aes(Celltype, (1 + percent.rb) / 100)) +
    geom_jitter(aes(color = Celltype), width = 0.25, size = 0.25, alpha = 0.5) +
    geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.75) +
    scale_color_manual(values = colorBlindGrey8[1:7], label = label) +
    theme_minimal() +
    labs(x = "Celltype", y = "1 + % rb (log scale)", color = "Celltype") +
    scale_y_continuous(trans = "log10", labels = scales::label_percent(accuracy = 1)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  
  g0 | g1 | g2
}


sctype_violin <- function(d) {
  
  d$Celltype[d$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  d$Celltype[d$Celltype == "Microglial cells"] <- "MG"
  d$Celltype[d$Celltype == "GABAergic neurons"] <- "IN"
  d$Celltype[d$Celltype == "Glutamatergic neurons"] <- "EN"
  d$Celltype[d$Celltype == "Oligodendrocytes"] <- "ODC"
  d$Celltype[d$Celltype == "Endothelial cells"] <- "EC"
  d$Celltype[d$Celltype == "Astrocytes"] <- "AST"
  
  d$Cell[d$Cell == "Oligodendrocyte precursor cells"] <- "OPC"
  d$Cell[d$Cell == "Microglial cells"] <- "MG"
  d$Cell[d$Cell == "GABAergic neurons"] <- "IN"
  d$Cell[d$Cell == "Glutamatergic neurons"] <- "EN"
  d$Cell[d$Cell == "Oligodendrocytes"] <- "ODC"
  d$Cell[d$Cell == "Endothelial cells"] <- "EC"
  d$Cell[d$Cell == "Astrocytes"] <- "AST"
  
  
  df <- d %>% filter(Celltype %in% c("IN", "EN", "OPC", "AST", "MG", "ODC", "EC") & 
                       Cell %in% c("IN", "EN", "OPC", "AST", "MG", "ODC", "EC"))
  
  s <- df %>% group_by(Celltype, Cell) %>%
    summarise(len = length(unique(GSM)))
  s <- s %>% group_by(Celltype) %>% summarise(n = paste0("n=", max(len))) # min and max were same
  label <- paste0(s$Celltype, "\n", s$n)
  label <- label[c(3, 4, 7, 1, 5, 6, 2)]
  
  df$Cell <- factor(df$Cell, levels = c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC"))
  df$Celltype <- factor(df$Celltype, levels = c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC"))
  
  
  set.seed(42)
  ggplot(df, 
         aes(y = Score, fill = Celltype)) +
    geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
    geom_jitter(aes(0.8), width = 0.15, size = 0.05, alpha = 0.5) +
    geom_violin(aes(0.3), scale = "width", linewidth = 0.1, width = 0.5) +
    scale_fill_manual(values = colorBlindGrey8,
                      label = label) +
    theme_classic() +
    scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                       position = "top") +
    scale_y_continuous(breaks = seq(-5, 25, 5)) +
    theme(axis.text.x = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank()) +
    facet_grid(Celltype~Cell, scales = "free_y", space='free_x', switch = "y") +
    theme(strip.placement = "outside", legend.position = "top",
          axis.line.x = element_blank(), axis.ticks.x = element_blank(),
          strip.background = element_rect(color = NA)) +
    labs(x = "Target celltype", y = "Median ScType score in identified celltype")
}



marker_violin <- function(d) {
  
  d$Celltype[d$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  d$Celltype[d$Celltype == "Microglial cells"] <- "MG"
  d$Celltype[d$Celltype == "GABAergic neurons"] <- "IN"
  d$Celltype[d$Celltype == "Glutamatergic neurons"] <- "EN"
  d$Celltype[d$Celltype == "Oligodendrocytes"] <- "ODC"
  d$Celltype[d$Celltype == "Endothelial cells"] <- "EC"
  d$Celltype[d$Celltype == "Astrocytes"] <- "AST"
  
  d$Cell[d$Cell == "Oligodendrocyte precursor cells"] <- "OPC"
  d$Cell[d$Cell == "Microglial cells"] <- "MG"
  d$Cell[d$Cell == "GABAergic neurons"] <- "IN"
  d$Cell[d$Cell == "Glutamatergic neurons"] <- "EN"
  d$Cell[d$Cell == "Oligodendrocytes"] <- "ODC"
  d$Cell[d$Cell == "Endothelial cells"] <- "EC"
  d$Cell[d$Cell == "Astrocytes"] <- "AST"
  
  d <- d[!is.na(d$Count), ]
  
  s <- d %>% group_by(Celltype, Gene) %>%
    summarise(len = length(unique(GSM)))
  s <- s %>% group_by(Celltype) %>% summarise(n = paste0("\nn=", min(len), "~", max(len)))
  label <- paste0(s$Celltype, s$n)
  
  ggplot(d, aes(reorder(Gene, -Count), Count, fill = Celltype)) +
    geom_violin(scale = "width", linewidth = 0.1) +
    scale_fill_manual(values = colorBlindGrey8[4:6],
                      label = label) +
    theme_minimal() +
    scale_y_continuous(trans = "log10", expand = expansion(mult = c(0, 0))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 8, vjust = 0.5),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank()) +
    facet_grid(Celltype~paste0(Cell, " markers"), scales = "free_x", space='free', switch = "y") +
    theme(strip.placement = "outside", legend.position = "top",
          axis.title.x = element_blank()) +
    labs(y = "Median normalized count")
}





plot.ggsankey <- function(data, 
                          ann1 = "Before_DDQC_ScType_Score",
                          ann2 = "After_DDQC_ScType_Score",
                          fill = NULL) {
  df <- data@meta.data[, c(ann1, ann2)]
  df$v <- 1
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
  
  node1_level <- df %>% group_by(node1) %>% filter(freq == max(freq), x == "seurat_clusters")
  c <- c()
  for (i in levels(node1_level$node2)) {
    c <- c(c, node1_level$node1[node1_level$node2 == i])
  }
  
  df$y <- factor(df$y, levels = c(as.character(c - 1), levels(df$node2)))
  
  sg <- ggplot() +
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
  
  if (!is.null(fill)) {
    sg <- sg + scale_fill_manual(values = fill)
  }
}


check_ddqc_sctype_quality <- function(d_before, d_after) {
  
  d_before$Celltype <- "Removed"
  d_before$Celltype[colnames(d_after)] <- as.character(d_after$After_DDQC_Brain)
  
  d_before$Celltype[d_before$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  d_before$Celltype[d_before$Celltype == "Microglial cells"] <- "MG"
  d_before$Celltype[d_before$Celltype == "GABAergic neurons"] <- "IN"
  d_before$Celltype[d_before$Celltype == "Glutamatergic neurons"] <- "EN"
  d_before$Celltype[d_before$Celltype == "Oligodendrocytes"] <- "ODC"
  d_before$Celltype[d_before$Celltype == "Astrocytes"] <- "AST"
  d_before$Celltype[d_before$Celltype == "Endothelial cells"] <- "EC"
  d_before$Celltype[d_before$Celltype == "Immune system cells"] <- "ISC"
  d_before$Celltype[d_before$Celltype == "Mature neurons"] <- "MN"
  d_before$Celltype[d_before$Celltype == "Unknown"] <- "Unknown"
  
  colors   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00",
                "purple", "#F0E442", "gray30", "gray95")
  d_before$Celltype <- factor(d_before$Celltype, levels = c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC",
                                              "ISC", "MN", "Unknown", "Removed"))
  g0 <- plot.ggsankey(data = d_before, ann1 = "seurat_clusters", ann2 = "Celltype", fill = colors)
  
  if (!("umap" %in% names(d_before@reductions))) {
    d_before <- RunUMAP(d_before, dims = 1:30)
  }
  
  g1 <- DimPlot.filter(d_before, size = 0.1, cluster = "Celltype", label = T, label.cluster = "seurat_clusters", 
                       color = colors, label.size = 4) + labs(color = "Celltype\n(major cluster)") + guides(alpha = "none")
  
  
  g2 <- segmented.violin.QC(d_before, rna = "percent.mt", fill.color = colors) + ylab("% mt")
  g3 <- segmented.violin.QC(d_before, rna = "percent.rb", fill.color = colors) +
    theme(axis.title.x = element_blank(), 
          axis.text.x = element_blank(),
          strip.text.x = element_blank()) + ylab("% ribosomal")
  g4 <- segmented.violin.QC(d_before, "nCount_RNA", fill.color = colors) +
    theme(axis.title.x = element_blank(), 
          axis.text.x = element_blank(),
          strip.text.x = element_blank()) + ylab("# of UMI")
  g5 <- segmented.violin.QC(d_before, "nFeature_RNA", fill.color = colors) +
    theme(axis.title.x = element_blank(), 
          axis.text.x = element_blank(),
          strip.text.x = element_blank()) + ylab("# of read")
  
  
  
  d_after$Celltype <- "Unknown"
  d_after$Celltype[d_after$After_DDQC_Brain == "Oligodendrocyte precursor cells"] <- "OPC"
  d_after$Celltype[d_after$After_DDQC_Brain == "Microglial cells"] <- "MG"
  d_after$Celltype[d_after$After_DDQC_Brain == "Astrocytes"] <- "AST"
  d_after$Celltype[d_after$After_DDQC_Brain == "GABAergic neurons"] <- "IN"
  d_after$Celltype[d_after$After_DDQC_Brain == "Glutamatergic neurons"] <- "EN"
  d_after$Celltype[d_after$After_DDQC_Brain == "Oligodendrocytes"] <- "ODC"
  d_after$Celltype[d_after$After_DDQC_Brain == "Endothelial cells"] <- "EC"
  d_after$Celltype[d_after$After_DDQC_Brain == "Mature neurons"] <- "MN"
  d_after$Celltype[d_after$After_DDQC_Brain == "Immune system cells"] <- "ISC"
  
  d_after$Celltype <- factor(d_after$Celltype, levels = c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC",
                                                          "ISC", "MN", "Unknown"))
  d_after@images <- list()
  if (!("umap" %in% names(d_after@reductions))) {
    d_after <- RunUMAP(d_after, dims = 1:30)
  }
  g6 <- DimPlot.filter(d_after, size = 0.1, cluster = "Celltype", label = T, label.cluster = "seurat_clusters", 
                       color = colors, label.size = 4, alpha = 0.25) + labs(color = "Celltype") + guides(alpha = "none")
  
  top_row <- cowplot::plot_grid(g1, g6, ncol = 2, rel_widths = c(1, 1))
  bottom_stack <- cowplot::plot_grid(g4, g5, g3, g2, ncol = 1, rel_heights = c(1, 1, 1, 1.75), align = "v", axis = "lr")
  left_column <- cowplot::plot_grid(top_row, bottom_stack, ncol = 1, rel_heights = c(1, 1.25))
  final_plot <- cowplot::plot_grid(left_column, g0, ncol = 2, rel_widths = c(2, 1.5))
  
  final_plot
}




subtype_sctype_summary <- function(d1, target.glia = "microglia", target.subglia = "DAM1") {
  color.list <- list(microglia = c("#DBA0B6", "#F4E0F3"),
                     astrocyte = c("#4DBE8C", "#BFEAD1"),
                     oligodendrocyte = c("#87C9F3", "#DFF1FD"))
  
  stat.list <- list(`microglia_DAM1` = data.frame(y = c(8, 9.5, 8, 11),
                                                  x = c(0.75, 0.75, 1.75, 2.25),
                                                  xend = c(1.25, 1.75, 2.25, 1.25),
                                                  xtext = c(1, 1.25, 2, 1.75),
                                                  label = c("***", "***", "***", "***")),
                    `astrocyte_GFAP-low` = data.frame(y = c(5, 6, 5, 7),
                                                      x = c(0.75, 0.75, 1.75, 2.25),
                                                      xend = c(1.25, 1.75, 2.25, 1.25),
                                                      xtext = c(1, 1.25, 2, 1.75),
                                                      label = c("***", "***", "***", "***")),
                    `astrocyte_Int.1` = data.frame(y = c(5, 6, 5, 7),
                                                   x = c(0.75, 0.75, 1.75, 2.25),
                                                   xend = c(1.25, 1.75, 2.25, 1.25),
                                                   xtext = c(1, 1.25, 2, 1.75),
                                                   label = c("***", "***", "***", "***")),
                    `oligodendrocyte_Int.1` = data.frame(y = c(5, 5.5, 6, 6.5),
                                                         x = c(0.75, 0.75, 1.75, 2.25),
                                                         xend = c(1.25, 1.75, 2.25, 1.25),
                                                         xtext = c(1, 1.25, 2, 1.75),
                                                         label = c("***", "***", "***", "***")))
  
  layout_list <- list(`microglia_DAM1` = list(`g1_height` = c(10,0.5),
                                              `g2_height` = c(10,0.1),
                                              `g34_heigh5` = c(1, 2),
                                              `g5_height` = c(3, 6, 0.1),
                                              width = c(1, 0.8, 1.5)),
                      `astrocyte_GFAP-low` = list(`g1_height` = c(10,0.7),
                                                  `g2_height` = c(10,0.1),
                                                  `g34_heigh5` = c(1, 2),
                                                  `g5_height` = c(3, 6, 0.1),
                                                  width = c(0.95, 0.85, 1.5)),
                      `astrocyte_Int.1` = list(`g1_height` = c(10,0.5),
                                               `g2_height` = c(10,0.1),
                                               `g34_heigh5` = c(1, 2),
                                               `g5_height` = c(3, 6, 0.1),
                                               width = c(0.95, 0.85, 1.5)),
                      `oligodendrocyte_Int.1` = list(`g1_height` = c(10,1.2),
                                                     `g2_height` = c(10,0.2),
                                                     `g34_heigh5` = c(1, 2),
                                                     `g5_height` = c(3, 6, 0.1),
                                                     width = c(1, 0.85, 1.5)))
  
  plot_parameter <- list(`microglia_DAM1` = list(`g2_legend` = c(0.75,0.625,1,0.5),
                                                 `g2_nudgey` = c(0.4),
                                                 `g3_legend` = c(1,1,1,0.75)),
                               `astrocyte_GFAP-low` = list(`g2_legend` = c(0.775, 0.6, 1,0.5),
                                                           `g2_nudgey` = c(0.25),
                                                           `g3_legend` = c(1,1,1,0.75)),
                               `astrocyte_Int.1` = list(`g2_legend` = c(0.7, 0.575, 1,0.5),
                                                        `g2_nudgey` = c(0.1),
                                                        `g3_legend` = c(1,1,1,0.75)),
                               `oligodendrocyte_Int.1` = list(`g2_legend` = c(0.7,0.5,1,0.5),
                                                              `g2_nudgey` = c(0.1),
                                                              `g3_legend` = c(1,1,1,0.75)))
  
  
  
  colors <- color.list[[target.glia]]
  stat.df <- stat.list[[paste0(target.glia, "_", target.subglia)]]
  layout.list <- layout_list[[paste0(target.glia, "_", target.subglia)]]
  plot.parameter <- plot_parameter[[paste0(target.glia, "_", target.subglia)]]
  
  
  
  sdf <- d1 %>% group_by(GSM) %>% mutate(Ratio = nCell / sum(nCell)) %>%
    group_by(GSM, Celltype) %>% summarise(Ratio = sum(Ratio))
  
  # as not all datasets include all subtypes, create ratio 0 for subtypes that are not detected
  sdf <- sdf %>% pivot_wider(names_from = Celltype, values_from = Ratio)
  sdf[is.na(sdf)] <- 0
  sdf <- sdf %>% pivot_longer(!GSM, names_to = "Celltype", values_to = "Ratio")
  
  sdf <- subset(sdf, Celltype != "Unknown")
  
  cdf <- sdf %>% group_by(Celltype) %>% summarise(position = max(Ratio), n = sum(Ratio > 0))
  
  set.seed(42)
  g1 <- ggplot(sdf, aes(reorder(Celltype, Ratio), Ratio)) +
    geom_jitter(width = 0.25, size = 0.1, alpha = 0.5) +
    geom_boxplot(outlier.size = 0, outlier.colour = "white", alpha = 0, linewidth = 0.5) +
    geom_text(aes(Celltype, position, label = n), cdf, nudge_y = 0.1, size = 3) +
    theme_minimal() +
    labs(x = "Identified microglial subtype", y = "Proportion", color = "Cell") +
    theme(legend.position = "", 
          panel.grid.major.y = element_blank(),
          panel.grid.minor.x = element_blank()) +
    coord_flip()
  
  
  
  # subtype sctype score violin plot
  
  df <- read.csv(paste0("data/figure_data/", 
                        sub.project, "/1_", 
                        gsub("\\.", "", target.subglia), "_", 
                        target.glia, 
                        "_median_sctype_score.csv"))
  
  df1 <- df %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype == target.subglia, Cell == target.subglia) %>% summarize(Score = mean(ScType_score))
  df2 <- df %>% filter(Cell == target.subglia, Celltype != target.subglia) %>% group_by(GSM, Celltype == target.subglia, Cell == target.subglia) %>% summarize(Score = mean(ScType_score))
  df3 <- df %>% filter(Cell != target.subglia, Celltype == target.subglia) %>% group_by(GSM, Celltype == target.subglia, Cell == target.subglia) %>% summarize(Score = mean(ScType_score))
  df <- rbind(df1, df2, df3)
  
  colnames(df)[2:3] <- c("Celltype", "Cell")
  df$Celltype <- ifelse(df$Celltype, target.subglia, paste0("non-", target.subglia))
  df$Cell <- ifelse(df$Cell, target.subglia, paste0("non-", target.subglia))
  df$Celltype <- factor(df$Celltype, levels = c(target.subglia, paste0("non-", target.subglia)))
  df$Cell <- factor(paste0(df$Cell, "\nscore"), levels = paste0(c(target.subglia, paste0("non-", target.subglia)), "\nscore"))
  
  df$Cell <- gsub(" score", "\nscore", df$Cell)
  n <- df %>% group_by(Celltype) %>% summarise(n = length(unique(GSM)))
  label <- paste0(n$Celltype, "\nn=", n$n)
  
  
  
  set.seed(42)
  g2 <- ggplot(df) +
    geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
    geom_violin(aes(Cell, Score, fill = Celltype, group = paste0(Celltype, Cell)),
                width = 0.6, position = position_dodge(width = 0.75), scale = "width", linewidth = 0.25) +
    geom_jitter(aes(Cell, Score, fill = Celltype, group = paste0(Celltype, Cell)),
                position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75), size = 0.1, alpha = 0.5) +
    geom_segment(aes(x, y, xend = xend, yend = y), stat.df) +
    geom_text(aes(xtext, y, label = label), stat.df, nudge_y = plot.parameter$g2_nudgey[1]) +
    theme_minimal() +
    scale_fill_manual(values = colors, label = label) +
    scale_x_discrete(name = element_blank()) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          legend.position = c(plot.parameter$g2_legend[1], plot.parameter$g2_legend[2]),
          legend.justification = c(plot.parameter$g2_legend[3], plot.parameter$g2_legend[4])) +
    labs(y = "Median ScType Score", fill = element_blank())
  
  
  
  
  # normalized pseudo count comparison
  # only dataset that had both DAM1 and non DAM1 are extracted
  d3 <- read.csv(paste0("data/figure_data/", sub.project, "/1_",
                        gsub("\\.", "", target.subglia), "_", 
                        target.glia, "_pseudocount_marker_genes.csv"))
  
  d4 <- subset(d3, Celltype == target.subglia)
  d4$FC <- log(d4$Count / subset(d3, Celltype != target.subglia)$Count, base = 2)
  
  
  n <- d3 %>% group_by(Gene, Celltype) %>% summarise(n = length(unique(GSM)))
  n <- n %>% group_by(Celltype) %>% summarise(n = paste0(min(n), "~", max(n)))
  # 68 ~ 101
  
  d3$Celltype <- paste0(d3$Celltype, "\nn=", n$n[1])
  
  ord <- d3 %>% group_by(Gene) %>% summarise(count = mean(Count))
  ord <- ord[order(-ord$count), ]$Gene
  
  d3$Gene <- factor(d3$Gene, levels = ord)
  
  g3 <- ggplot(d3, aes(Gene, Count, fill = Celltype)) +
    geom_split_violin(scale = "width", linewidth = 0.25, width = 0.8) +
    geom_jitter(aes(group = Celltype), position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.5),
                size = 0.025) +
    scale_y_continuous(trans=scales::pseudo_log_trans(base = 10),
                       breaks=c(1, 10, 100, 1000, 10000, 100000), 
                       labels = expression(1, 10, 10^2, 10^3, 10^4, 10^5)) +
    scale_fill_manual(values = colors) +
    theme_minimal() +
    scale_x_discrete(name = paste0(target.subglia, " marker gene")) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.y = element_blank(),
          legend.position = c(plot.parameter$g3_legend[1], plot.parameter$g3_legend[2]),
          legend.justification = c(plot.parameter$g3_legend[3],plot.parameter$g3_legend[4]),
          axis.text.x = element_text(angle = 30, hjust = 1)) +
    guides(fill = guide_legend(ncol = 2)) +
    labs(y = "Median normalized count    ",
         fill = element_blank())
  
  
  d4$Gene <- factor(d4$Gene, levels = ord)
  set.seed(42)
  g4 <- ggplot(d4, aes(Gene, FC)) +
    geom_abline(slope = 0, intercept = 0, color = "gray30", linewidth = 0.1) +
    geom_violin(scale = "width", width = 0.7) +
    geom_jitter(size = 0.025, width = 0.1) +
    theme_classic() +
    ylab(expression(Log[2]~FC)) + 
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), axis.line.x = element_blank())
  
  g5 <- (g4/g3) + plot_layout(heights = layout.list$g34_heigh5)
  
  (((g1/plot_spacer())+plot_layout(heights = layout.list$g1_height))|
      ((g2/plot_spacer())+plot_layout(heights = layout.list$g2_height))|
      ((g5/plot_spacer())+plot_layout(heights = layout.list$g5_height))) +
    plot_layout(widths = layout.list$width)
}




upset_two_data <- function(all_count_rds_path1 = "data/processed_data/3_subtype_annotation/1_GFAP-low_astrocyte_median_count.rds", 
                           all_count_rds_path2 = "data/processed_data/6_dataset_curation/8_GFAP-low_astrocyte_median_count.rds", 
                           glmm_summary_csv_path1 = "data/processed_data/5_glmm_sub_glia/3_GFAP-low_astrocyte_Weeks_old_FC_Model_summary.csv", 
                           glmm_summary_csv_path2 = "data/processed_data/6_dataset_curation/11_GFAP-low_astrocyte_Weeks_old_FC_Model_summary.csv", 
                           subtype1 = "GFAP-low",
                           subtype2 = NULL,
                           label1 = "Cortex",
                           label2 = "Hippocampus",
                           new.label = NULL,
                           taeget_genes = NULL) {
  if (is.null(subtype2)) {
    subtype2 <- subtype1
  }
  
  print("Import data...")
  list1 <- upset_gene_list(all_count_rds_path1, glmm_summary_csv_path1, subtype1)
  list2 <- upset_gene_list(all_count_rds_path2, glmm_summary_csv_path2, subtype2)
  
  
  
  gene_list <- list(
    list1$Detected, list1$Tested, list1$Significant,
    list2$Detected, list2$Tested, list2$Significant
  )
  
  names(gene_list) <- c(paste0("Detected_", subtype1, "_in_", label1), paste0("Tested_", subtype1, "_in_", label1), paste0("Significant_", subtype1, "_in_", label1),
                        paste0("Detected_", subtype2, "_in_", label2), paste0("Tested_", subtype2, "_in_", label2), paste0("Significant_", subtype2, "_in_", label2))
  
  df <- my_fromList(gene_list)
  
  
  sets_to_plot <- colnames(df)
  
  presence = ComplexUpset:::get_mode_presence('exclusive_intersection')
  
  summarise_values = function(df) {
    aggregate(
      as.formula(paste0(presence, '~ intersection')),
      df,
      FUN=sum
    )
  }
  
  class_order <- sort(unlist(lapply(gene_list, length)), decreasing = T)
  
  if (is.null(new.label)) {
    set_sizes <- upset_set_size(geom = geom_bar(width = 0.95)) +
      geom_text(aes(x, y, label = label, hjust = 1), 
                data.frame(x = 6:1, y = 1.2, label = names(class_order)), 
                color = "white", size = 3) +
      geom_text(aes(x, y, label = label, hjust = 1), 
                data.frame(x = 6:1, y = class_order * 1.5, label = class_order), 
                color = "black", size = 4) +
      scale_y_continuous(trans = reverse_log_trans(base = 10), breaks = c(1, 10, 100, 1000, 10000),
                         expand = expansion(mult = c(0.2, 0))) + 
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1), 
            axis.ticks.x = element_line(color = "black", linewidth = 0.25),
            axis.text.y = element_blank(), axis.title.y = element_blank(),
            panel.grid = element_blank()) +
      ylab("Gene size")
  } else {
    set_sizes <- upset_set_size(geom = geom_bar(width = 0.95)) +
      geom_text(aes(x, y, label = label, hjust = 1), 
                data.frame(x = 6:1, y = 1.2, label = new.label), 
                color = "white", size = 4) +
      geom_text(aes(x, y, label = label, hjust = 1), 
                data.frame(x = 6:1, y = class_order * 1.5, label = class_order), 
                color = "black", size = 3) +
      scale_y_continuous(trans = reverse_log_trans(base = 10), breaks = c(1, 10, 100, 1000, 10000),
                         expand = expansion(mult = c(0.2, 0))) + 
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1), 
            axis.ticks.x = element_line(color = "black", linewidth = 0.25),
            axis.text.y = element_blank(), axis.title.y = element_blank(),
            panel.grid = element_blank()) +
      ylab("Gene size")
  }
  
  
  custom_matrix <- intersection_matrix(
    geom = geom_point(size = 2)  # ドットの大きさを指定
  )
  
  print("Create Upset Plot...")
  
  g <- upset(
    df,
    sets_to_plot,
    base_annotations=list(
      'Intersection size'=(
        ggplot()
        + geom_bar(data=summarise_values, stat='identity', 
                   aes(y=!!presence))
        + geom_label(data=summarise_values, aes(y=!!presence * 2.5, label = !!presence), size = 2, color = NA)
        + geom_text(data=summarise_values, aes(y=!!presence * 2.5, label = !!presence), size = 3)
        + scale_y_continuous(trans='log10', breaks = c(10, 100, 1000, 10000))
        + ylab('Intersection size')
        + theme(legend.position = "none")
      )
    ), 
    set_sizes = set_sizes,
    sort_intersections = FALSE,
    matrix = custom_matrix,
    min_size=1,
    width_ratio=0.1
  )
  
  gdf <- g[[2]]$data
  
  orders <- names(sort(table(gdf$intersection), decreasing = T))
  orders <- lapply(orders, function(x) unlist(strsplit(x, "-")))
  
  interaction_list <- lapply(orders, function(x) {
    sort(names(class_order))[as.numeric(x)]
  })
  
  g <- upset(
    df,
    sets_to_plot,
    base_annotations=list(
      'Intersection size'=(
        ggplot()
        + geom_bar(data=summarise_values, stat='identity', 
                   aes(y=!!presence))
      )
    ), 
    set_sizes = set_sizes,
    intersections = interaction_list,
    sort_intersections = FALSE,
    matrix = custom_matrix,
    min_size=1,
    width_ratio=0.1
  )
  g_bar <- g[[2]]$data
  g_bar <- g_bar[!duplicated(g_bar$intersection), ]
  g_bar <- g_bar[order(-g_bar$exclusive_intersection_size), ]
  g_bar$intersection <- factor(g_bar$intersection, g_bar$intersection)
  
  g2 <- ggplot(g_bar, aes(intersection, exclusive_intersection_size)) +
    geom_label(aes(y = exclusive_intersection_size * 3, label = exclusive_intersection_size),
               color = NA) + 
    geom_bar(stat = "identity") +
    geom_text(aes(y = exclusive_intersection_size * 3, label = exclusive_intersection_size), size = 3) + 
    theme_minimal() + 
    theme(axis.text.x = element_blank(), axis.title.x = element_blank(), axis.text.y = element_text(vjust = 0)) +
    scale_y_continuous(trans = "log10", position = "right", expand = expansion(mult = c(0, 0.1)),
                       name = "Intersection size", breaks = c(10, 100, 1000, 10000))
  
  
  if (!is.null(target_genes)) {
    gene_label_df <- data.frame(intersection = gdf[target_genes, "exclusive_intersection"],
                                Gene = target_genes)
    gene_label_df <- gene_label_df %>% group_by(intersection) %>% summarise(Gene = paste(Gene, collapse = "\n"))
    gene_label_df$exclusive_intersection_size <- max(g_bar$exclusive_intersection_size) * 3
    
    g2 <- g2 + geom_text(aes(label = Gene), gene_label_df, size = 2, vjust = 1)
  }

  g[[2]] <- g2
  
  g[[1]] <- g[[1]] + theme(plot.margin = margin(0, 0, 0, 0, "lines"))
  g[[3]] <- g[[3]] + theme(plot.margin = margin(0, 0, 0, 0, "lines"))
  g[[4]] <- g[[4]] + theme(axis.text.y = element_blank(), 
                           plot.margin = margin(0, 0, 0, 0, "lines"),
                           panel.grid = element_blank())
  if (subtype1 == subtype2) {
    g[[4]] <- g[[4]] + xlab(paste0(subtype1, " group"))
  }
  
  
  g + plot_layout(widths = c(1,1.5), heights = c(1, 1))
}



upset_gene_list <- function(all_count_rds_path, glmm_summary_csv_path, subtype) {
  cortex_list <- readRDS(all_count_rds_path)
  
  cortex_list_ast <- lapply(cortex_list, function(x) {
    if (subtype %in% colnames(x)) {
      x[, subtype, drop = F]
    } else {
      NULL
    }
  })
  cortex_ast_df <- do.call(cbind, cortex_list_ast)
  
  num <- which(apply(cortex_ast_df, 1, function(x) sum(is.na(x))) == ncol(cortex_ast_df))
  
  detected_genes_astrocyte <- rownames(cortex_ast_df)
  
  pseudobulk_gfap_ast <- read.csv(glmm_summary_csv_path)
  
  tested_genes_gfap_ast <- pseudobulk_gfap_ast$gene
  
  sig_genes_gfap_ast <- pseudobulk_gfap_ast$gene[pseudobulk_gfap_ast$stat != "AWI"]
  
  return(list(Detected = detected_genes_astrocyte, Tested = tested_genes_gfap_ast, Significant = sig_genes_gfap_ast))
}


my_fromList <- function(input){
  elements <- unique(unlist(input))
  data <- unlist(lapply(input, function(x){x <- as.vector(match(elements, x))}))
  data[is.na(data)] <- as.integer(0); data[data != 0] <- as.integer(1)
  data <- data.frame(matrix(data, ncol = length(input), byrow = F))
  data <- data[which(rowSums(data) !=0), ]
  names(data) <- names(input)
  rownames(data) <- elements
  return(data)
}






sankey_metadata <- function(sankey_df, 
                            ID_index = "GSM",
                            Color_by = "Model",
                            order = c("Age", "Model", "Sex", "Mesoregion", "scsn"),
                            ratio_margin = 0.1,
                            segment_width = 0.05,
                            ratio_count = 1,
                            width = 0.12,
                            flow_size = 0.05,
                            flow_alpha = 0.5,
                            box_stroke_size = 0.25,
                            fill_color = "white",
                            box_stroke_color = "black",
                            target_GSM = NULL) {
  N <- nrow(sankey_df) / ratio_count
  ID <- sankey_df[, ID_index]
  
  sankey_df_new <- sankey_df[, order]
  
  sankey_list <- list()
  for (i in 1 : length(order)) {
    if (is.numeric(sankey_df_new[, i])) {
      df <- data.frame(X = i, !is.na(sankey_df_new[, i]), sankey_df_new[, i])
      colnames(df) <- c("X", order[i], paste0(order[i], "_continuous"))
    } else {
      df <- data.frame(X = i, sankey_df_new[, i])
      colnames(df) <- c("X", order[i])
    }
    df$ID <- ID
    sankey_list[[i]] <- df
  }
  
  box_df <- do.call(rbind, lapply(sankey_list, function(x) {
    if (is.logical(x[, 2])) {
      x[, 2] <- ifelse(x[, 2], "", "Unknown")
    }
    y <- x[, c(1, 2, ncol(x))]
    colnames(y) <- c("X", "Label", "ID")
    y <- y %>% group_by(X, Label) %>% summarise(Count = length(ID), Y = Count / N, ID = paste(ID, collapse = ";"))
    y <- rbind(subset(y, Label == "Unknown"), subset(y, Label != "Unknown")[order(subset(y, Label != "Unknown")$Y), ])
    
    y$ymax <- cumsum(y$Y) + cumsum(c(0, rep(ratio_margin, nrow(y) - 1)))
    y$ymax <- y$ymax - max(y$ymax) / 2
    y$ymin <- y$ymax - y$Y
    y$xmax <- y$X + width / 2
    y$xmin <- y$X - width / 2
    
    y$Labels <- paste0(y$Label, "\n", y$Count)
    y$Labels[y$Label == ""] <- ""
    y$Label_y <- (y$ymax + y$ymin) / 2
    
    y$Fill <- NA
    y$Type <- colnames(x)[2]
    y$Color <- box_stroke_color
    
    if (ncol(x) == 4) {
      sub.x <- x[!is.na(x[, 3]), ]
      sub.x <- sub.x[order(sub.x[, 3]), ]
      
      for (i in unique(sub.x[, 2])) {
        n <- sum(sub.x[, 2] == i)
        
        ymin <- y$ymin[y$Label == i]
        ymax <- y$ymax[y$Label == i]
        
        yrange <- seq(ymin, ymax, length.out = n + 1)
        
        sub.y <- y[y$Label == i, ]
        sub.y <- sub.y[rep(1, n), ]
        
        sub.y$ymin <- yrange[-(n + 1)]
        sub.y$ymax <- yrange[-1]
        sub.y$Fill <- sub.x[, 3]
        sub.y$ID <- sub.x$ID
        sub.y$Color <- NA
        
        y <- rbind(y[y$Label != i, ], sub.y)
      }
    }
    
    return(y)
  }))
  
  
  Patterns <- get_all_patterns(box_df)
  box_df_long <- box_df %>% separate_rows(ID, sep = ";")
  pattern_by_ID <- box_df_long %>% group_by(ID) %>% summarise(Pattern = paste(paste0(Type,":", Label), collapse = ";"))
  Patterns <- Patterns[Patterns %in% pattern_by_ID$Pattern]
  c <- c()
  for (i in subset(box_df, Type == Color_by)$Label) {
    c <- c(c, Patterns[grepl(paste0(Color_by, ":", i), Patterns)])
  }
  Patterns <- c
  pattern_by_ID <- pattern_by_ID[order(match(pattern_by_ID$Pattern, Patterns)), ]
  
  
  lines_df <- do.call(rbind, apply(box_df, 1, function(x) {
    
    if (grepl(";", x[5])) {
      gsms <- unlist(strsplit(as.character(x[5]), ";"))
      gsms <- pattern_by_ID$ID[pattern_by_ID$ID %in% gsms]
      
      n <- length(gsms)
      ymin <- as.numeric(x[7])
      ymax <- as.numeric(x[6])
      
      yrange <- seq(ymin, ymax, length.out = n + 1)
      
      sub.x <- as.data.frame(matrix(x, nrow = 1))[rep(1, n), ]
      colnames(sub.x) <- names(x)
      
      sub.x$ymin <- yrange[-(n + 1)]
      sub.x$ymax <- yrange[-1]
      sub.x$ID <- gsms
      
      x <- sub.x
    }
    
    return(x)
  }))
  
  lines_df$X <- as.numeric(lines_df$X)
  lines_df$ymax <- as.numeric(lines_df$ymax)
  lines_df$ymin <- as.numeric(lines_df$ymin)
  lines_df$xmax <- as.numeric(lines_df$xmax)
  lines_df$xmin <- as.numeric(lines_df$xmin)
  
  segment_df <- list()
  for (i in 1 : (max(lines_df$X) - 1)) {
    df1 <- subset(lines_df, X == i)
    df2 <- subset(lines_df, X == i + 1)
    df2 <- df2[match(df1$ID, df2$ID), ]
    
    df1$y <- (df1$ymax + df1$ymin) / 2
    df2$y <- (df2$ymax + df2$ymin) / 2
    
    tf <- T
    if (i == 1) {
      x_path_mat <- as.matrix(data.frame(df1$xmax, df1$xmax + segment_width, df2$xmin - segment_width))
      y_path_mat <- as.matrix(data.frame(df1$y, df1$y, df2$y))
    } else if (i == (max(lines_df$X) - 1)) {
      x_path_mat <- as.matrix(data.frame(df1$xmax + segment_width, df2$xmin - segment_width, df2$xmin))
      y_path_mat <- as.matrix(data.frame(df1$y, df2$y, df2$y))
    } else {
      x_path_mat <- as.matrix(data.frame(df1$xmax + segment_width, df2$xmin - segment_width))
      y_path_mat <- as.matrix(data.frame(df1$y, df2$y))
      tf <- F
    }
    
    x_path <- as.numeric(matrix(t(x_path_mat)))
    y_path <- as.numeric(matrix(t(y_path_mat)))
    
    if (tf) {
      output_df <- data.frame(x = x_path, y = y_path, ID = rep(df1$ID, each = 3))
    } else {
      output_df <- data.frame(x = x_path, y = y_path, ID = rep(df1$ID, each = 2))
    }
    
    output_df$Color <- sankey_df[[Color_by]][match(output_df$ID, sankey_df$GSM)]
    output_df$Level <- i
    segment_df[[i]] <- output_df
  }
  
  segment_df <- do.call(rbind, segment_df)
  
  if (!is.null(target_GSM)) {
    segment_df <- subset(segment_df, ID %in% target_GSM)
  }
  
  ggplot(box_df) + 
    geom_path(aes(x, y, color = Color, group = ID), segment_df,
              linewidth = flow_size, alpha = flow_alpha) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Fill),
              color = box_df$Color, linewidth = box_stroke_size) + 
    scale_fill_viridis_c(na.value = fill_color, option = "H", 
                         name = unique(box_df$Type[!is.na(box_df$Fill)])) +
    geom_text(aes(X, Label_y, label = Labels), color = "white") +
    geom_text(aes(X, Label_y, label = Labels)) + theme_classic() +
    theme(axis.line = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(), 
          axis.title = element_blank(), axis.text.x = element_text(size = 15)) +
    scale_x_continuous(breaks = unique(box_df$X), labels = paste0("\n", unique(box_df$Type))) +
    guides(color = guide_legend(override.aes = list(linewidth = 1, alpha = 1))) +
    labs(color = Color_by)
}



get_all_patterns <- function(box_df) {
  Patterns <- box_df %>% group_by(X) %>% summarise(Pattern = paste0(unique(Type), ":", unique(Label)), n = 1 : length(Pattern))
  
  ## --- ① X_n のキー列を作る -----------------------------------------
  patterns2 <- Patterns %>% 
    arrange(X, n) %>% 
    mutate(idx = paste0(X, "_", n))
  
  lst <- patterns2 %>% 
    group_split(X) %>% 
    map2(seq_along(.), \(tbl, i) {
      tbl %>% 
        dplyr::select(idx, Pattern) %>% 
        rename(!!paste0("idx_", i) := idx,
               !!paste0("pat_", i) := Pattern)
    })
  
  ## ② full_join のクロス結合で畳み込む
  comb <- reduce(lst, full_join, by = character())   # ← デカルト積
  
  ## ③ idx / Pattern を 1 列ずつ連結
  result <- comb %>% 
    mutate(
      combo_idx = do.call(paste, c(dplyr::select(., starts_with("idx_")),  sep = ";")),
      combo_pat = do.call(paste, c(dplyr::select(., starts_with("pat_")),  sep = ";"))
    ) %>% 
    dplyr::select(combo_idx, combo_pat) %>% 
    arrange(combo_idx)
  
  return(result$combo_pat)
}


umap_axis_arrow <- function(df) {
  x_range <- range(df$UMAP1)
  y_range <- range(df$UMAP2)
  x_len <- (x_range[2] - x_range[1]) / 5
  y_len <- (y_range[2] - y_range[1]) / 5
  
  arr <- data.frame(x = c(x_range[1] + x_len, x_range[1], x_range[1]),
                    y = c(y_range[1], y_range[1], y_range[1] + y_len),
                    label = c("UMAP1", "", "UMAP2"),
                    UMAP1 = c(x_range[1] + x_len / 2, 0, x_range[1] - x_len / 3),
                    UMAP2 = c(y_range[1] - y_len / 3, 0, y_range[1] + y_len / 2))
  
  return(arr)
}


dimplot_featureplot_metadata <- function(s, option = "H", theta = 0) {
  theta <- theta / 180 * pi
  s$percent.mt <- PercentageFeatureSet(s, pattern = "^mt-")
  df <- s@meta.data
  df$UMAP1 <- s@reductions$umap@cell.embeddings[, 1]
  df$UMAP2 <- s@reductions$umap@cell.embeddings[, 2]
  
  rotation_matrix <- matrix(c(cos(theta), -sin(theta),
                              sin(theta),  cos(theta)),
                            nrow = 2)
  
  rotated_umap <- as.matrix(df[, c("UMAP1", "UMAP2")]) %*% rotation_matrix
  
  df$UMAP1 <- rotated_umap[, 1]
  df$UMAP2 <- rotated_umap[, 2]
  
  arr <- umap_axis_arrow(df)
  
  df <- df %>%
    add_count(Sex, name = "Sex_n") %>%  # 各Sexごとの出現数をカウント
    mutate(Sex = paste0(Sex, " (n = ", Sex_n, ")")) %>%  # ラベル化
    dplyr::select(-Sex_n)
  df <- df %>%
    add_count(Model, name = "Sex_n") %>%  # 各Sexごとの出現数をカウント
    mutate(Model = paste0(Model, " (n = ", Sex_n, ")")) %>%  # ラベル化
    dplyr::select(-Sex_n)
  df$Model <- factor(df$Model, sort(unique(df$Model))[2:1])
  df <- df %>%
    add_count(scsn, name = "Sex_n") %>%  # 各Sexごとの出現数をカウント
    mutate(scsn = paste0(scsn, " (n = ", Sex_n, ")")) %>%  # ラベル化
    dplyr::select(-Sex_n)
  df <- df %>%
    add_count(Region, name = "Sex_n") %>%  # 各Sexごとの出現数をカウント
    mutate(Region = paste0(Region, " (n = ", Sex_n, ")")) %>%  # ラベル化
    dplyr::select(-Sex_n)
  
  df$Region <- gsub("Cortex", "CTX", df$Region)
  df$Region <- gsub("Hippocampus", "HIP", df$Region)
  
  g1 <- ggplot(df, aes(UMAP1, UMAP2, color = GSE)) + geom_point(size = 0.25) +
    theme_void() + theme(legend.position = "none") + ggtitle("Colored by GSE") +
    theme(plot.title = element_text(hjust = 0.5, size = 11)) +
    scale_color_manual(values = rainbow(length(unique(df$GSE))))
  g4 <- ggplot(df, aes(UMAP1, UMAP2, color = Sex)) + geom_point(size = 0.25) +
    theme_void() + scale_color_manual(values = c("pink", "skyblue", "lightgreen", "gray80")) +
    guides(color = guide_legend(override.aes = list(size = 1, alpha = 1)))
  g3 <- ggplot(df, aes(UMAP1, UMAP2, color = Region)) + geom_point(size = 0.25) +
    theme_void() +
    guides(color = guide_legend(override.aes = list(size = 1, alpha = 1)))
  g2 <- ggplot(df, aes(UMAP1, UMAP2, color = Model)) + geom_point(size = 0.25) +
    theme_void() + scale_color_manual(values = c("#00bfc4", "#f8766d")) +
    guides(color = guide_legend(override.aes = list(size = 1, alpha = 1)))
  g5 <- ggplot(df, aes(UMAP1, UMAP2)) + 
    theme_void() + geom_point(aes(color = scsn), size = 0.25) +
    guides(color = guide_legend(override.aes = list(size = 1, alpha = 1)))
  g6 <- ggplot(df, aes(UMAP1, UMAP2)) +
    geom_point(aes(color = Age), size = 0.25) +
    geom_path(aes(x, y), arr, linewidth = 0.5, 
              arrow = arrow(length = unit(0.25, "lines"), 
                            ends = "both", 
                            type = "closed")) +
    geom_text(aes(label = label, angle = ifelse(label == "UMAP2", 90, 0)), 
              arr, size = 2.5) +
    theme_void() + scale_color_viridis_c(option = option)
  g7 <- ggplot(df, aes(UMAP1, UMAP2, color = 1 + percent.mt)) + geom_point(size = 0.25) +
    theme_void() + scale_color_viridis_c(trans = "log10", name = "1 + % mt\n(log scale)")
  g8 <- ggplot(df, aes(UMAP1, UMAP2, color = nFeature_RNA)) + geom_point(size = 0.25) +
    theme_void() + scale_color_viridis_c(trans = "log10")
  
  
  
  (g1 / g6) | (g2 / g5) | (g3 / g7) | (g4 / g8)
}



plot_upset <- function(df, GoI = NULL, add_y = 30, nudge_y = 2, size = 2, linewidth = 8.75) {
  
  list_upset <- list(sc_Age = subset(df, scsn == "sc")$Gene[subset(df, scsn == "sc")$`q_Age` < 0.05],
                     sn_Age = subset(df, scsn == "sn")$Gene[subset(df, scsn == "sn")$`q_Age` < 0.05],
                     sc_Model = subset(df, scsn == "sc")$Gene[subset(df, scsn == "sc")$`q_Model` < 0.05],
                     sn_Model = subset(df, scsn == "sn")$Gene[subset(df, scsn == "sn")$`q_Model` < 0.05],
                     sc_Interaction = subset(df, scsn == "sc")$Gene[subset(df, scsn == "sc")$`q_Age.Model` < 0.05],
                     sn_Interaction = subset(df, scsn == "sn")$Gene[subset(df, scsn == "sn")$`q_Age.Model` < 0.05])
  
  
  all_genes <- unique(unlist(list_upset))
  
  upset_df <- as.data.frame(matrix(0, nrow = length(all_genes), ncol = length(list_upset)))
  rownames(upset_df) <- all_genes
  colnames(upset_df) <- names(list_upset)
  
  for (cond in names(list_upset)) {
    upset_df[list_upset[[cond]], cond] <- 1
  }
  
  uni_class <- apply(upset_df, 1, function(x) paste(x, collapse = ""))
  upset_class_levels <- names(table(uni_class)[order(-table(uni_class))])
  
  dot_df_base <- data.frame(Meta_class = rep(names(list_upset), length(unique(uni_class))),
                            Upset_class = rep(unique(uni_class), each = length(list_upset)))
  dot_df <- do.call(rbind, lapply(unique(uni_class), function(x) {
    l <- which(strsplit(x, "")[[1]] == "1")
    data.frame(Meta_class = names(list_upset)[l], Upset_class = x)
  }))
  
  dot_df_base$Upset_class <- factor(dot_df_base$Upset_class, levels = upset_class_levels)
  dot_df$Upset_class <- factor(dot_df$Upset_class, levels = upset_class_levels)
  dot_df_base$Color <- unlist(lapply(strsplit(dot_df_base$Meta_class, "_"), function(x) x[2]))
  dot_df$Color <- unlist(lapply(strsplit(dot_df$Meta_class, "_"), function(x) x[2]))
  rev_levels <- rev(names(list_upset))
  
  g1 <- ggplot(mapping = aes(Upset_class, Meta_class), color = "gray50") + 
    geom_hline(aes(yintercept = Meta_class), data.frame(Upset_class = 1, Meta_class = rev_levels[seq(1, length(rev_levels), by = 2)]),
               color = "gray92", linewidth = linewidth, alpha = 0.75) +
    geom_line(aes(group = Upset_class), dot_df, linewidth = 0.75) + 
    geom_point(aes(fill = Color), dot_df_base, alpha = 0.1, size = 4, shape = 21) +
    geom_point(aes(fill = Color), dot_df, size = 4, shape = 21) + theme_classic() +
    scale_y_discrete(limits = rev_levels, name = "",
                     labels = paste0(rev_levels, " (", unlist(lapply(list_upset, length))[length(list_upset) : 1], ")")) + 
    theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.title.x = element_blank(), 
          axis.ticks.x = element_blank(), legend.position = "bottom")
  
  
  uni_class_bar <- data.frame(Upset_class = names(table(uni_class)), Count = as.numeric(table(uni_class)))
  g2 <- ggplot(uni_class_bar, aes(factor(Upset_class, upset_class_levels), Count)) + 
    geom_bar(stat = "identity") + theme_minimal() + theme(axis.title.x = element_blank()) +
    scale_x_discrete(labels = paste0(c("Count = ", rep("", nrow(uni_class_bar) - 1)), 
                                     uni_class_bar$Count[order(-uni_class_bar$Count)]))
  g_data <- ggplot_build(g2)
  yr <- g_data[["layout"]][["panel_params"]][[1]][["y"]][["breaks"]]
  yr <- yr[!is.na(yr)]
  ylim <- range(yr)
  if (max(yr) < max(uni_class_bar$Count)) {
    yr <- c(yr, max(yr) + yr[2] - yr[1])
    ylim <- range(yr)
  }
  ylab <- yr
  ylab[length(ylab)] <- "\nGene count  "
  
  if (!is.null(GoI)) {
    label_df <- data.frame(Upset_class = uni_class[GoI], Genes = GoI)
    label_df$Count <- uni_class_bar$Count[match(label_df$Upset_class, uni_class_bar$Upset_class)]
    label_df <- label_df %>% group_by(Upset_class, Count) %>% summarise(Genes = paste(Genes, collapse = "\n"))
    
    g2 <- g2 + geom_text(aes(label = Genes), label_df, vjust = 0, nudge_y = nudge_y, size = size, lineheight = 0.9)
    ylim <- range(c(ylim, ylim + add_y))
  }
  
  g2 <- g2 + scale_y_continuous(limits = ylim, breaks = yr, labels = ylab, name = "", expand = expansion(mult = c(0, 0.05)))
  
  g2 / g1
  
}





plot_upset_GSM <- function(list, add_y = NULL, add_y_for_text = 30, nudge_y = 2, size = 2, linewidth = 8.75) {
  
  list_upset <- list
  
  all_genes <- unique(unlist(list_upset))
  
  upset_df <- as.data.frame(matrix(0, nrow = length(all_genes), ncol = length(list_upset)))
  rownames(upset_df) <- all_genes
  colnames(upset_df) <- names(list_upset)
  
  for (cond in names(list_upset)) {
    upset_df[list_upset[[cond]], cond] <- 1
  }
  
  uni_class <- apply(upset_df, 1, function(x) paste(x, collapse = ""))
  upset_class_levels <- names(table(uni_class)[order(-table(uni_class))])
  
  dot_df_base <- data.frame(Meta_class = rep(names(list_upset), length(unique(uni_class))),
                            Upset_class = rep(unique(uni_class), each = length(list_upset)))
  dot_df <- do.call(rbind, lapply(unique(uni_class), function(x) {
    l <- which(strsplit(x, "")[[1]] == "1")
    data.frame(Meta_class = names(list_upset)[l], Upset_class = x)
  }))
  
  dot_df_base$Upset_class <- factor(dot_df_base$Upset_class, levels = upset_class_levels)
  dot_df$Upset_class <- factor(dot_df$Upset_class, levels = upset_class_levels)
  dot_df_base$Color <- unlist(lapply(strsplit(dot_df_base$Meta_class, "_"), function(x) x[2]))
  dot_df$Color <- unlist(lapply(strsplit(dot_df$Meta_class, "_"), function(x) x[2]))
  rev_levels <- rev(names(list_upset))
  
  g1 <- ggplot(mapping = aes(Upset_class, Meta_class), color = "gray50") + 
    geom_hline(aes(yintercept = Meta_class), data.frame(Upset_class = 1, Meta_class = rev_levels[seq(1, length(rev_levels), by = 2)]),
               color = "gray95", linewidth = linewidth, alpha = 0.75) +
    geom_line(aes(group = Upset_class), dot_df, linewidth = 0.75) + 
    geom_point(data = dot_df_base, fill = "gray20", alpha = 0.1, size = 4, shape = 21) +
    geom_point(data = dot_df, fill = "gray20", size = 4, shape = 21) + theme_classic() +
    scale_y_discrete(limits = rev_levels, name = "",
                     labels = paste0(rev_levels, " (", unlist(lapply(list_upset, length))[length(list_upset) : 1], ")")) + 
    theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.title.x = element_blank(), 
          axis.ticks.x = element_blank(), legend.position = "bottom")
  
  
  uni_class_bar <- data.frame(Upset_class = names(table(uni_class)), Count = as.numeric(table(uni_class)))
  g2 <- ggplot(uni_class_bar, aes(factor(Upset_class, upset_class_levels), Count)) + 
    geom_bar(stat = "identity") + theme_minimal() + 
    geom_text(aes(label = Count), nudge_y = 20, size = 3) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank())
  
  g_data <- ggplot_build(g2)
  yr <- g_data[["layout"]][["panel_params"]][[1]][["y"]][["breaks"]]
  yr <- yr[!is.na(yr)]
  ylim <- range(yr)
  if (max(yr) < max(uni_class_bar$Count)) {
    yr <- c(yr, ifelse(is.null(add_y), max(yr) + yr[2] - yr[1], max(yr) + add_y))
    ylim <- range(yr)
  }
  ylab <- yr
  ylab[length(ylab)] <- "\nGSM #  "
  
  g2 <- g2 + scale_y_continuous(limits = ylim, breaks = yr, labels = ylab, name = "", expand = expansion(mult = c(0, 0.05))) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
  
  g2 / g1
  
}




get_stat_df <- function(df) {
  
  # Step 1: scsn_with_n から n数とq値を抽出
  parse_scsn <- function(scsn_str) {
    ad_n <- stringr::str_match(scsn_str, "AD: n = (\\d+)")[,2]
    wt_n <- stringr::str_match(scsn_str, "WT: n = (\\d+)")[,2]
    q_value <- stringr::str_match(scsn_str, "WT: [\\d\\.-]+ \\(q\\s*[<|=]\\s*([\\d\\.]+)\\)")[,2]
    return(data.frame(AD_n = as.numeric(ad_n),
                      WT_n = as.numeric(wt_n),
                      q_value = as.numeric(q_value)))
  }
  
  # 遺伝子ごとに Count の調整済み max を計算
  count_stats <- df %>%
    group_by(Gene) %>%
    summarise(max_count = max(Count, na.rm=TRUE),
              min_count = min(Count, na.rm=TRUE),
              adj = (max_count - min_count),
              .groups = "drop")
  
  # scsnごとの代表行だけ抽出（繰り返しを避ける）
  scsn_stats <- df %>%
    select(Gene, Model, scsn, scsn_with_n) %>%
    distinct() %>%
    rowwise() %>%
    mutate(parsed = list(parse_scsn(scsn_with_n))) %>%
    unnest(cols = c(parsed))
  
  # 結合して stat_df に
  stat_df <- scsn_stats %>%
    left_join(count_stats, by = "Gene") %>%
    select(Gene, Model, scsn, AD_n, WT_n, q_value, max_count, adj)
  stat_df$q_value <- paste0("q = ", stat_df$q_value)
  stat_df$q_value[stat_df$q_value == "q = 0.001"] <- "q < 0.001"
  stat_df$x <- (stat_df$scsn == "sn") + 0.75 + (stat_df$Model == "WT") * 0.5
  
  return(stat_df)
}



reverse_log10_trans <- function() {
  trans_new(
    name = "reverse_log10",
    transform = function(x) -log10(x),
    inverse = function(x) 10^(-x),
    domain = c(1e-100, Inf)
  )
}



# UMAP axis arrows at the bottom-left corner
umap_axis <- function(d, x, y, lab) {
  rx <- range(d[[x]]); ry <- range(d[[y]]); len <- 0.2
  x0 <- rx[1] - 0.02 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  list(annotate("segment", x = x0, y = y0, xend = x0 + len * diff(rx), yend = y0, linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + len * diff(ry), linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("text", x = x0, y = y0 - 0.04 * diff(ry), label = paste0(lab, "UMAP1"), hjust = 0, vjust = 1, size = 3.5),
       annotate("text", x = x0 - 0.04 * diff(rx), y = y0, label = paste0(lab, "UMAP2"), angle = 90, hjust = 0, vjust = 0, size = 3.5))
}
umap_axis_panel <- function(d, panel) {
  d <- d[d$Celltype == panel, ]
  rx <- range(d$umap_scvi_1); ry <- range(d$umap_scvi_2); len <- 0.2
  x0 <- rx[1] - 0.02 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  seg <- data.frame(Celltype = factor(panel, class_map), x = x0, y = y0,
                    xend = c(x0 + len * diff(rx), x0), yend = c(y0, y0 + len * diff(ry)))
  txt <- data.frame(Celltype = factor(panel, class_map), x = c(x0, x0 - 0.04 * diff(rx)), y = c(y0 - 0.04 * diff(ry), y0),
                    label = c("scVI-UMAP1", "scVI-UMAP2"), angle = c(0, 90), vjust = c(1, 0))
  list(geom_segment(aes(x, y + 1.8, xend = xend, yend = yend + 1.8), seg, inherit.aes = FALSE, linewidth = 0.3,
                    arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       geom_text(aes(x, y + 1.8, label = label, angle = angle, vjust = vjust), txt, inherit.aes = FALSE, hjust = 0, size = 3.5))
}
plot_umap <- function(cv, emb, add_guide = T) {
  x <- paste0("umap_", emb, "_1"); y <- paste0("umap_", emb, "_2")
  d_bg <- df[df[[cv$col]] %in% cv$bg, ]; d_fg <- df[!df[[cv$col]] %in% cv$bg, ]
  hl <- cv$col %in% c("sample_hl", "GSE_hl") # highlighted cells are few: bigger and opaque
  n <- length(cv$colors)
  if (add_guide) {
    ggplot(mapping = aes(.data[[x]], .data[[y]], color = .data[[cv$col]])) +
      geom_point_rast(data = d_bg, size = 0.1, alpha = 0.1, raster.dpi = 300) +
      geom_point_rast(data = d_fg, size = ifelse(hl, 0.3, 0.1), alpha = ifelse(hl, 0.8, 0.1), raster.dpi = 300) +
      umap_axis(df, x, y, ifelse(emb == "pca", "PCA-", ifelse(emb == "scvi", "scVI-", "Kanade-"))) +
      scale_color_manual(values = cv$colors, drop = FALSE, name = NULL) +
      guides(color = if (hl) "none" else guide_legend(override.aes = list(size = 3, alpha = 1), ncol = min(n, 4), byrow = TRUE)) +
      coord_fixed(clip = "off") + # clip off: keep axis labels outside the data range
      theme_void(base_size = 16) +
      theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
            plot.margin = margin(0, 0, 12, 12), # only room for the axis labels (bottom, left)
            legend.text = element_text(size = ifelse(n > 8, 10, 12)), legend.key.size = unit(ifelse(n > 8, 0.6, 0.8), "lines"))
  } else {
    ggplot(mapping = aes(.data[[x]], .data[[y]], color = .data[[cv$col]])) +
      geom_point_rast(data = d_bg, size = 0.1, alpha = 0.1, raster.dpi = 300) +
      geom_point_rast(data = d_fg, size = ifelse(hl, 0.3, 0.1), alpha = ifelse(hl, 0.8, 0.1), raster.dpi = 300) +
      scale_color_manual(values = cv$colors, drop = FALSE, name = NULL) +
      guides(color = if (hl) "none" else guide_legend(override.aes = list(size = 3, alpha = 1), ncol = min(n, 4))) +
      theme_void(base_size = 16) +
      coord_fixed(clip = "off") +
      theme(legend.margin = margin(0, 0, 0, 0),
            plot.margin = margin(0, 0, 12, 12), # only room for the axis labels (bottom, left)
            legend.text = element_text(size = ifelse(n > 8, 10, 12)), legend.key.size = unit(ifelse(n > 8, 0.6, 0.8), "lines"))
  }
}
plot_umap2 <- function(cv, emb, add_guide = T) {
  x <- paste0("umap_", emb, "_1"); y <- paste0("umap_", emb, "_2")
  d_bg <- df[df[[cv$col]] %in% cv$bg, ]; d_fg <- df[!df[[cv$col]] %in% cv$bg, ]
  hl <- cv$col %in% c("sample_hl", "GSE_hl") # highlighted cells are few: bigger and opaque
  n <- length(cv$colors)
  if (add_guide) {
    ggplot(mapping = aes(.data[[x]], .data[[y]], color = .data[[cv$col]])) +
      geom_point_rast(data = d_bg, size = 0.1, alpha = 0.1, raster.dpi = 300) +
      geom_point_rast(data = d_fg, size = ifelse(hl, 0.3, 0.1), alpha = ifelse(hl, 0.8, 0.1), raster.dpi = 300) +
      umap_axis(df, x, y, ifelse(emb == "pca", "PCA-", ifelse(emb == "scvi", "scVI-", "Kanade-"))) +
      scale_color_manual(values = cv$colors, drop = FALSE, name = NULL) +
      guides(color = if (hl) "none" else guide_legend(override.aes = list(size = 3, alpha = 1))) +
      coord_fixed(clip = "off") + # clip off: keep axis labels outside the data range
      theme_void(base_size = 16) +
      theme(legend.margin = margin(0, 0, 0, 0),
            plot.margin = margin(0, 0, 12, 12), # only room for the axis labels (bottom, left)
            legend.text = element_text(size = ifelse(n > 8, 10, 12)), legend.key.size = unit(ifelse(n > 8, 0.6, 0.8), "lines"))
  } else {
    ggplot(mapping = aes(.data[[x]], .data[[y]], color = .data[[cv$col]])) +
      geom_point_rast(data = d_bg, size = 0.1, alpha = 0.1, raster.dpi = 300) +
      geom_point_rast(data = d_fg, size = ifelse(hl, 0.3, 0.1), alpha = ifelse(hl, 0.8, 0.1), raster.dpi = 300) +
      scale_color_manual(values = cv$colors, drop = FALSE, name = NULL) +
      guides(color = if (hl) "none" else guide_legend(override.aes = list(size = 3, alpha = 1))) +
      theme_void(base_size = 16) +
      coord_fixed(clip = "off") +
      theme(legend.margin = margin(0, 0, 0, 0),
            plot.margin = margin(0, 0, 12, 12), # only room for the axis labels (bottom, left)
            legend.text = element_text(size = ifelse(n > 8, 10, 12)), legend.key.size = unit(ifelse(n > 8, 0.6, 0.8), "lines"))
  }
}

plot_mixing <- function(cv) {
  # cell type in OPC/AST/ODC has only one value, but neighbours are searched in all labelled cells so LISI is slightly > 1
  d <- df_lisi %>% filter(covariate == cv$lisi)
  dodge <- position_dodge(width = 0.6)
  ggplot(d, aes(stratum_label, mixing_score_median, color = embedding)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.3) +
    geom_errorbar(aes(ymin = mixing_score_q25, ymax = mixing_score_q75), position = dodge, width = 0.1) +
    geom_point(position = dodge, size = 2) +
    scale_color_manual(values = emb_colors, name = NULL) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Mixing score") +
    theme_classic(base_size = 16) +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), axis.text.x = element_text(angle = 45, hjust = 1)) +
    # cell type differs from other covariates in how neighbours are searched (title is drawn above the legend)
    (if (cv$lisi == "CL_ID") list(labs(title = "\nNeighbours searched in all\nlabelled cells (other covariates:\nwithin class)\nLower = cell types kept separate\n"),
                                  theme(plot.title = element_text(size = 12, lineheight = 0.9, vjust = 0.5))))
}
plot_row <- function(cv, target) {
  title <- wrap_elements(full = grid::textGrob(cv$title, rot = 90, gp = grid::gpar(fontsize = 18, fontface = "bold")))
  # UMAP legend is collected above the two UMAPs
  umaps <- (plot_umap(cv, "pca") | plot_spacer() | plot_umap(cv, target)) +
    plot_layout(widths = c(1, 0.1, 1), guides = "collect") & theme(legend.position = "top")
  wrap_elements(full = (title | umaps | wrap_elements(full = plot_mixing(cv))) + plot_layout(widths = c(0.15, 2, 1)))
}
plot_row2 <- function(cv, target, add_guide = F, add_tag = NULL) {
  title <- wrap_elements(full = grid::textGrob(cv$title, rot = 90, gp = grid::gpar(fontsize = 18, fontface = "bold")))
  if (!is.null(add_tag)) title <- title + labs(tag = add_tag) + tag_theme
  # UMAP legend is collected above the two UMAPs
  # if (grepl("Sex|Age", cv$title)) {
  #   um1 <- plot_umap2(cv, "pca", add_guide) + theme(legend.position = "top") +
  #     guides(color = guide_legend(nrow = 2, byrow = TRUE, size = 3, alpha = 1))
  #   ht <- 1.2
  # } else {
  #   um1 <- plot_umap2(cv, "pca", add_guide) + theme(legend.position = "top")
  #   ht <- 1.15
  # }
  ht <- 1.15
  umaps <- (plot_umap2(cv, "pca", add_guide) / (plot_umap2(cv, target, add_guide) + theme(legend.position = ""))) +
    plot_layout(heights = c(ht,1))
  (title | umaps)
}


# 指定node以下に含まれる全leaf IDを再帰的に取得
get_leaves <- function(node) {
  i <- match(node, df_tree$node)
  
  if (is.na(i)) return(node)
  
  c(
    get_leaves(df_tree$child_1[i]),
    get_leaves(df_tree$child_2[i])
  )
}

# Kクラスタに切ったときのroot nodeを取得
get_roots <- function(k) {
  merged <- head(df_tree, nrow(df_tree) - k + 1)
  
  leaves <- setdiff(
    unique(c(df_tree$child_1, df_tree$child_2)),
    df_tree$node
  )
  
  roots <- setdiff(
    c(leaves, merged$node),
    c(merged$child_1, merged$child_2)
  )
  
  roots[order(df_tree$height[match(roots, df_tree$node)],
              decreasing = TRUE, na.last = TRUE)]
}

get_nodes_at_k <- function(df_tree, k) {
  # K個になるまでのmerge
  merges <- df_tree[df_tree$K_after_merge >= k, ]
  
  # Leaf node
  leaves <- setdiff(
    unique(c(df_tree$child_1, df_tree$child_2)),
    df_tree$node
  )
  
  # その時点で残っているnode
  nodes <- setdiff(
    c(leaves, merges$node),
    c(merges$child_1, merges$child_2)
  )
  
  idx <- match(nodes, df_tree$node)
  
  result <- data.frame(
    K = k,
    node = nodes,
    height = ifelse(is.na(idx), 0, df_tree$height[idx]),
    n_leaves = ifelse(is.na(idx), 1, df_tree$n_leaves[idx])
  )
  
  result[order(result$height, decreasing = TRUE), ]
}

get_tree_summary <- function(roots, nodes) {
  data.frame(
    cluster = names(nodes),
    root_node = roots,
    height = df_tree$height[match(roots, df_tree$node)],
    n_leaves = lengths(nodes)
  )
}

pca_axis <- function(d, x, y, lab) {
  rx <- range(d[[x]]); ry <- range(d[[y]]); len <- 0.2
  x0 <- rx[1] - 0.12 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  list(annotate("segment", x = x0, y = y0, xend = x0 + len * diff(rx), yend = y0, linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + len * diff(ry), linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("text", x = x0, y = y0 - 0.04 * diff(ry), label = paste0(lab, "PC1"), hjust = 0, vjust = 1, size = 3.5),
       annotate("text", x = x0 - 0.04 * diff(rx), y = y0, label = paste0(lab, "PC2"), angle = 90, hjust = 0, vjust = 0, size = 3.5))
}

pca_axis2 <- function(d, x, y, lab, l1, l2) {
  rx <- range(d[[x]]); ry <- range(d[[y]]); len <- 0.2
  x0 <- rx[1] - 0.12 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  list(annotate("segment", x = x0, y = y0, xend = x0 + len * diff(rx), yend = y0, linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + len * diff(ry), linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("text", x = x0, y = y0 - 0.04 * diff(ry), label = paste0(lab, "PC1", l1), hjust = 0, vjust = 1, size = 3.5),
       annotate("text", x = x0 - 0.04 * diff(rx), y = y0, label = paste0(lab, "PC2", l2), angle = 90, hjust = 0, vjust = 0, size = 3.5))
}


# child ID → hclust形式
# leaf: 負数、内部ノード: 結合行番号（正数）
to_hclust_id <- function(x) {
  ifelse(x < n, -(x + 1L), match(x, df_tree$node))
}

# 左から右へのleaf順序を再構築
get_order <- function(id) {
  if (id < n) return(id + 1L)
  i <- match(id, df_tree$node)
  c(get_order(df_tree$child_1[i]),
    get_order(df_tree$child_2[i]))
}



plot_layer <- function(d, layer, log_y = FALSE, legend_title = "Cluster") {
  cl_name <- if (layer == "R0") "cluster_k3_raw" else "cluster_k3"
  d <- d %>% mutate(key = do.call(paste, c(across(all_of(sigcols)), sep = "")),
                    cluster = factor(cluster, levels = 1:3))
  n_none <- sum(d$n_sig_terms == 0)
  cnt <- d %>% count(key, cluster, .drop = FALSE) %>% complete(key, cluster, fill = list(n = 0))
  none_key <- strrep("0", length(TERMS))
  top <- cnt %>% filter(key != none_key) %>% group_by(key) %>% summarise(tot = sum(n), .groups = "drop") %>%
    filter(tot > 0) %>% arrange(desc(tot)) %>% slice_head(n = NCOL)
  keys <- c(top$key, none_key)
  cnt <- cnt %>% filter(key %in% keys) %>% mutate(x = match(key, keys))
  tot <- cnt %>% group_by(x) %>% summarise(tot = sum(n), .groups = "drop")
  nx <- length(keys)
  # 対数軸用: 線形のまま積み上げ(cluster 1 が最上段)てから高さを求める。下端は軸下限 0.5 に丸める
  cnt_log <- cnt %>% filter(n > 0) %>% arrange(x, desc(cluster)) %>% group_by(x) %>%
    mutate(ymax = cumsum(n), ymin = pmax(ymax - n, .5)) %>% ungroup()
  
  pb <- ggplot(cnt, aes(x, n, fill = cluster)) +
    (if (log_y) geom_rect(data = cnt_log, aes(xmin = x - .31, xmax = x + .31, ymin = ymin, ymax = ymax, fill = cluster),
                          inherit.aes = FALSE, colour = "white", linewidth = .3)
     else geom_col(width = .62, colour = "white", linewidth = .3)) +
    geom_text(data = tot, aes(x, tot, label = tot), inherit.aes = FALSE, vjust = -.4) +
    scale_fill_manual(values = CL, name = legend_title, drop = FALSE) +
    scale_x_continuous(limits = c(.5, nx + .5), expand = c(0, 0)) +
    (if (log_y) scale_y_log10(limits = c(.5, max(tot$tot) * 6), breaks = c(1, 10, 100), expand = c(0, 0))
     else scale_y_continuous(expand = expansion(mult = c(0, .2)))) +
    labs(y = "Gene #", x = NULL) +
    theme_classic(base_size = 16) + guides(fill = guide_legend(nrow = 1)) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), 
          legend.position = if (log_y) c(.72, .85) else c(.5, .8))
  
  sizes <- colSums(d[sigcols])
  grid <- expand.grid(x = seq_len(nx), t = seq_along(TERMS)) %>%
    mutate(on = mapply(function(x, t) substr(keys[x], t, t) == "1", x, t))
  segs <- grid %>% filter(on) %>% group_by(x) %>% filter(n() > 1) %>% summarise(lo = min(t), hi = max(t), .groups = "drop")
  pm <- ggplot(grid, aes(x, t)) +
    geom_point(aes(colour = on), size = 3.2) +
    geom_segment(data = segs, aes(x = x, xend = x, y = lo, yend = hi), inherit.aes = FALSE, linewidth = .8, colour = "#222222") +
    annotate("label", x = nx, y = (length(TERMS) + 1) / 2, label = "none", label.size = 0, size = 3.3) +
    scale_colour_manual(values = c(`TRUE` = "#222222", `FALSE` = "#dddddd"), guide = "none") +
    scale_x_continuous(limits = c(.5, nx + .5), expand = c(0, 0)) +
    scale_y_reverse(breaks = seq_along(TERMS), labels = sprintf("%s (%d)", sub("^age", "Age", gsub("\\.", ":", TERMS)), sizes[sigcols])) +
    labs(x = NULL, y = NULL) + theme_void(base_size = 16) +
    theme(axis.text.y = element_text(hjust = 1, margin = margin(r = 4), size = 12))
  
  (pb / pm) + plot_layout(heights = c(1, 1.5))
}
