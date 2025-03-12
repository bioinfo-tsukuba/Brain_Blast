library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)

install.packages("ggVennDiagram")
library(ggVennDiagram)

# gene gpt
# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/67d12460-960c-8001-b9ed-b053ab6f8077

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "4_glmm_all_glia"
STEP <- 4


setwd("~/Projects/Brain_Blast")

df <- read.csv(paste0("data/processed_data/", sub.project, "/3_microglia_Weeks_old_Model_summary.csv"))

g1 <- my_venn(df) + theme(legend.position = "")

genes <- subset(df, stat != "AWI")$gene


l <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_all_celltype_median_count.rds")
celltype <- unique(unlist(lapply(l, colnames)))

pseudobulk.list <- lapply(genes, function(x){
  c <- rep(NA, length(celltype))
  names(c) <- celltype
  y <- do.call(rbind, lapply(l, function(z) {
    c[colnames(z)] <- as.numeric(z[x, ])
    return(c)
  }))
  
  return(y)
})
names(pseudobulk.list) <- genes


target.cell <- "Microglial cells"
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


pseudobulk.df <- do.call(rbind, lapply(pseudobulk.list[which(genes %in% sub.df$gene)], function(x) {
  y <- apply(x, 2, function(y) mean(y, na.rm = T))
  (y - min(y)) / (max(y) - min(y))
}))
pseudobulk.df <- data.frame(Count = matrix(pseudobulk.df),
                            Gene = rep(rownames(pseudobulk.df), ncol(pseudobulk.df)),
                            Celltype = rep(colnames(pseudobulk.df), each = nrow(pseudobulk.df)))

pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Microglial cells"] <- "MG"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "GABAergic neurons"] <- "IN"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Astrocytes"] <- "AST"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Glutamatergic neurons"] <- "EN"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocytes"] <- "ODC"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Endothelial cells"] <- "EC"
pseudobulk.df$Celltype <- factor(pseudobulk.df$Celltype, levels = c("AST", "OPC", "IN", "EN", "ODC", "MG", "EC"))
pseudobulk.df$Gene <- factor(pseudobulk.df$Gene, levels = unique(pseudobulk.df$Gene)[order(-subset(pseudobulk.df, Celltype == "MG")$Count)])

g2 <- my_venn(sub.df) + theme(legend.position = "")


cat(paste0("Can you suggest three reliable biological functions in ", 
           target.cell, 
           " based on these gene list? You have to describe including title of gene function and list of genes.\n",
           paste(sub.df$gene, collapse = " ")))

# 1. Phagocytosis
# "C1qa", "C1qb", "C1qc", "Ctss", "Ctsc", "Lgmn", "Lyz2", "Mpeg1", "P2ry12", "P2ry13", "Tmem119"

# 2. Microglial Activation
# "Ccl3", "Ccl4", "Ifngr1", "Hpgd", "Rgs2", "Vsir", "Selplg", "Alox5ap", "Egr1"

# 3. Cell Motility
# "Abi3", "Coro1a", "Wasf2", "Basp1", "Plekho1", "Actb"

gene.levels <- c("C1qa", "C1qb", "C1qc", "Ctss", "Ctsc", "Lgmn", "Lyz2", "Mpeg1", "P2ry12", "P2ry13", "Tmem119",
                 "Ccl3", "Ccl4", "Ifngr1", "Hpgd", "Rgs2", "Vsir", "Selplg", "Alox5ap", "Egr1",
                 "Abi3", "Coro1a", "Wasf2", "Basp1", "Plekho1", "Actb")
gene.levels <- c(gene.levels, unique(sub.df$gene)[!(unique(sub.df$gene) %in% gene.levels)])

sub.df$gene <- factor(sub.df$gene, levels = gene.levels)

g3 <- my_heatmap(pseudobulk.df, sub.df)


p <- (g1 | g2 | g3) +
  plot_layout(widths = c(1, 1, 3))
p





my_heatmap(pseudobulk.df, sub.df)

my_heatmap <- function(pseudobulk.df, sub.df) {
  
  levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI", "AWI")
  col <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  sub.df$color <- col[match(sub.df$stat, levels)]
  
  plot.df <- subset(pseudobulk.df, Gene %in% sub.df$gene)
  genes <- levels(sub.df$gene)
  
  colors <- sub.df$color[match(genes, sub.df$gene)]
  plot.df$Gene <- factor(plot.df$Gene, levels = genes)
  
  ggplot(plot.df, 
         aes(Gene, Celltype, fill = Count)) +
    geom_tile() +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = colors, face = "bold.italic"),
          plot.title = element_text(hjust = 0.5),
          axis.title.x = element_blank(),
          panel.grid = element_blank()) +
    scale_fill_viridis_c(option = "E", breaks = c(0, 1), labels = c("Min", "Max"),
                         name = "Scaled mean\npseudo count")
}















