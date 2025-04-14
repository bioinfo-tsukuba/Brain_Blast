
# for now it is only for astrocyte population
check_astrocyte_specific_GO_genes <- function(l, ego, target_GO = NULL, target_genes = NULL) {
  if (is.null(target_GO) & is.null(target_genes)) {
    stop("no GO and genes have been supplied")
  }
  if (!is.null(target_GO)) {
    result <- ego@result
    result <- result[result$Description %in% target_GO, 8]
    gene <- unique(unlist(strsplit(result, "/")))
  }
  
  if (!is.null(target_genes)) {
    gene <- target_genes
  }
  
  
  df <- lapply(l, function(x){
    cell <- colnames(x)
    y <- x[gene, ]
    data.frame(Count = matrix(y, ncol = 1),
               Gene = rep(gene, length(cell)),
               Celltype = rep(cell, each = length(gene)))
  })
  id <- rep(names(l), unlist(lapply(df, nrow)))
  
  df <- do.call(rbind, df)
  df$GSM <- id
  
  
  df$Celltype[df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
  df$Celltype[df$Celltype == "Microglial cells"] <- "MG"
  df$Celltype[df$Celltype == "GABAergic neurons"] <- "IN"
  df$Celltype[df$Celltype == "Astrocytes"] <- "AST"
  df$Celltype[df$Celltype == "Glutamatergic neurons"] <- "EN"
  df$Celltype[df$Celltype == "Oligodendrocytes"] <- "ODC"
  df$Celltype[df$Celltype == "Endothelial cells"] <- "EC"
  
  
  s <- df %>% group_by(Celltype) %>%
    summarise(len = length(unique(GSM)))
  s <- s %>% group_by(Celltype) %>% summarise(n = paste0("n=", max(len))) # min and max were same
  label <- paste0(s$Celltype, "\n", s$n)
  label <- label[c(1, 7, 4, 3, 6, 5, 2)]
  
  df$Celltype <- factor(df$Celltype, levels = c("AST", "OPC", "IN", "EN", "ODC", "MG", "EC"))
  
  
  df <- df %>% group_by(Gene) %>% 
    mutate(Scaled_count = (Count - min(Count, na.rm = T)) / (max(Count, na.rm = T) - min(Count, na.rm = T)))
  df <- df[order(df$Celltype), ]
  
  p1 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("AST", "OPC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "OPC")
  p2 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("AST", "IN")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "IN")
  p3 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("AST", "EN")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "EN")
  p4 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("AST", "ODC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "ODC")
  p5 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("AST", "MG")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "MG")
  p6 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("AST", "EC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "EC")
  
  p <- rbind(p1,p2,p3,p4,p5,p6)
  p$q <- p.adjust(p$p, method = "BH")
  
  p.wide <- pivot_wider(p[, -2], names_from = "Cells", values_from = "q")
  
  for (i in 2 : 7) {
    for (k in 1 : nrow(p.wide)) {
      x <- p.wide[k, i]
      star <- paste(c("*", "*", "*", "")[c(1, 2, 3, 4)[which(c(x < 0.001, x < 0.01, x < 0.05, x >= 0.05))]], collapse = "")
      
      if (i == 2 & k == 1) {
        stat.df <- data.frame(star = star, Cell = colnames(p.wide)[i], Gene = p.wide$Gene[k], x = (i - 2) / 5 / 2 + 0.325, Celltype = "AST")
      } else {
        stat.df <- rbind(stat.df, data.frame(star = star, Cell = colnames(p.wide)[i], Gene = p.wide$Gene[k], x = (i - 2) / 5 / 2 + 0.325, Celltype = "AST"))
      }
    }
  }
  
  stat.df$Celltype <- factor(stat.df$Celltype, levels = c("AST", "OPC", "IN", "EN", "ODC", "MG", "EC"))
  stat.df$Cell <- factor(stat.df$Cell, levels = c("AST", "OPC", "IN", "EN", "ODC", "MG", "EC"))
  
  
  return(list(scaled_count = df, statistics = stat.df))
}