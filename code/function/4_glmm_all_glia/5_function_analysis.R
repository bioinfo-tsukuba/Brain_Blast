

extract_specific_genes <- function(df, gsm_median_count_list, rm.stat.group ="AWI", target.cell = "Astrocytes") {
  genes <- subset(df, stat != rm.stat.group)$gene
  
  celltype <- unique(unlist(lapply(gsm_median_count_list, colnames)))
  
  
  print("decompose pseudobulk list and make a pseudobulk matrix...")
  pseudobulk.list <- lapply(genes, function(x){
    c <- rep(NA, length(celltype))
    names(c) <- celltype
    y <- do.call(rbind, lapply(gsm_median_count_list, function(z) {
      c[colnames(z)] <- as.numeric(z[x, ])
      return(c)
    }))
    
    return(y)
  })
  names(pseudobulk.list) <- genes
  
  
  print("statistics to obtain target cell specifically expressed genes...")
  
  object.cell <- celltype[!(celltype %in% target.cell)]
  stat.list <- lapply(pseudobulk.list, function(x) {
    p1 <- x[, target.cell]
    p1 <- p1[!is.na(p1)]
    
    p <- unlist(lapply(object.cell, function(y) {
      p2 <- x[, y]
      p2 <- p2[!is.na(p2)]
      wilcox.test(p1, p2, alternative = "greater")$p.value
    }))
    names(p) <- object.cell
    
    return(p)
  })
  
  
  stat.mat <- do.call(rbind, stat.list)
  stat.mat <- matrix(p.adjust(stat.mat, method = "BH"), ncol = ncol(stat.mat))
  
  colnames(stat.mat) <- object.cell
  rownames(stat.mat) <- genes
  
  
  num <- which(apply(stat.mat, 1, function(x) sum(x < 0.05) == 6))
  sub.df <- df[df$gene %in% names(num), ]
  
  
  # make pseudobulk df for specific genes
  pseudobulk.df <- do.call(rbind, lapply(pseudobulk.list[which(genes %in% sub.df$gene)], function(x) {
    y <- apply(x, 2, function(y) mean(y, na.rm = T))
    (y - min(y)) / (max(y) - min(y))
  }))
  pseudobulk.df <- data.frame(Count = matrix(pseudobulk.df),
                              Gene = rep(rownames(pseudobulk.df), ncol(pseudobulk.df)),
                              Celltype = rep(colnames(pseudobulk.df), each = nrow(pseudobulk.df)))
  
  pseudobulk.df$Gene <- factor(pseudobulk.df$Gene, 
                               levels = unique(pseudobulk.df$Gene)[order(-subset(pseudobulk.df, Celltype == target.cell)$Count)])
  
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Microglial cells"] <- "MG"
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "GABAergic neurons"] <- "IN"
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Astrocytes"] <- "AST"
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Glutamatergic neurons"] <- "EN"
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocytes"] <- "ODC"
  pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Endothelial cells"] <- "EC"
  pseudobulk.df$Celltype <- factor(pseudobulk.df$Celltype, levels = c("AST", "OPC", "IN", "EN", "ODC", "MG", "EC"))
  
  
  
  prompt <- paste0("Based on the following gene list, please identify three single distinct and reliable biological functions specific to ", 
                   target.cell, 
                   ". Format your answer as:
title of gene function 1
Genes: gene1, gene2, ...
title of gene function 2
Genes: gene3, gene4, ...
title of gene function 3
Genes: gene5, gene6, ...\n
As I am asking you to identify single function, could you please NOT use 'and' in the titles.\n\n The gene list:\n",
                   paste(sub.df$gene, collapse = " "))
  
  return(list(significant_genes = df, 
              significant_specific_genes = sub.df, 
              pseudobulk_df = pseudobulk.df, 
              GeneGPT_prompt = prompt))
}











