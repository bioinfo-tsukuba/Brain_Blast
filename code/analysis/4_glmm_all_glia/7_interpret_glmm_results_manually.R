library(clusterProfiler)
# install.packages("ggVennDiagram")
library(ggVennDiagram)
library(ggplot2)
library(patchwork)

# for GeneGPT
# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/679c538e-49f0-8001-a82a-5b7da2df287e


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
df <- read.csv("4_3_astrocyte_Weeks_old_Model_summary.csv")
g1 <- my_venn(df) + theme(legend.position = "")

genes <- subset(df, stat != "YWI")$gene


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
l <- readRDS("2_6_all_celltype_median_count.rds")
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


target.cell <- "Astrocytes"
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
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Astrocytes"] <- "Ast"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Glutamatergic neurons"] <- "EN"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocytes"] <- "ODC"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Endothelial cells"] <- "EC"
pseudobulk.df$Celltype <- factor(pseudobulk.df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
pseudobulk.df$Gene <- factor(pseudobulk.df$Gene, levels = unique(pseudobulk.df$Gene)[order(-subset(pseudobulk.df, Celltype == "Ast")$Count)])

g2 <- my_venn(sub.df) + theme(legend.position = "")


cat(paste0("Can you suggest three reliable biological functions in ", 
           target.cell, 
           " based on these gene list? You have to describe including title of gene function and list of genes.\n",
             paste(sub.df$gene, collapse = " ")))

# 1. Regulation of Neurotransmitter Homeostasis and Synaptic Function
# "Slc1a2", "Gja1", "Cspg5", "Clu", "Slc1a3"

# 2. Lipid and Energy Metabolism in Astrocytes
# "Plpp3", "Mt2", "Mt3", "Enho", "Fxyd1", "Msmo1", "Ndrg2", "Pmm1"

# 3. Astrocyte-Mediated Neuroprotection and Injury Response
# "Timp4", "Mfge8", "Gli3", "Vcl", "Prnp", "Lama2", "Chchd10", "Id2"

gene.levels <- c("Slc1a2", "Gja1", "Cspg5", "Clu", "Slc1a3",
                 "Plpp3", "Mt2", "Mt3", "Enho", "Fxyd1", "Msmo1", "Ndrg2", "Pmm1",
                 "Timp4", "Mfge8", "Gli3", "Vcl", "Prnp", "Lama2", "Chchd10", "Id2")
gene.levels <- c(gene.levels, unique(sub.df$gene)[!(unique(sub.df$gene) %in% gene.levels)])

sub.df$gene <- factor(sub.df$gene, levels = gene.levels)

g3 <- my_heatmap(pseudobulk.df, sub.df)


p <- (g1 | g2 | g3) +
  plot_layout(widths = c(1, 1, 3))


setwd("~/brain_blast/folder_for_paper/figures/data/4_glmm_all_glia")
saveRDS(p, "4_6_astrocyte_effect_genes.rds")







setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
df <- read.csv("4_3_microglia_Weeks_old_Model_summary.csv")
g1 <- my_venn(df) + theme(legend.position = "")

genes <- subset(df, stat != "YWI")$gene


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
l <- readRDS("2_6_all_celltype_median_count.rds")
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
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Astrocytes"] <- "Ast"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Glutamatergic neurons"] <- "EN"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocytes"] <- "ODC"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Endothelial cells"] <- "EC"
pseudobulk.df$Celltype <- factor(pseudobulk.df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
pseudobulk.df$Gene <- factor(pseudobulk.df$Gene, levels = unique(pseudobulk.df$Gene)[order(-subset(pseudobulk.df, Celltype == "Ast")$Count)])

g2 <- my_venn(sub.df) + theme(legend.position = "")


cat(paste0("Can you suggest three reliable biological functions in ", 
           target.cell, 
           " based on these gene list? You have to describe including title of gene function and list of genes.\n",
           paste(sub.df$gene, collapse = " ")))

# 1. Microglial Activation and Immune Response
# "Tyrobp", "Fcgr3", "Fcer1g", "C1qa", "C1qc", "B2m", "Ifngr1", "Selplg", "Csf1r"

# 2. Microglial Phagocytosis and Synaptic Pruning
# "P2ry12", "P2ry13", "Fcrls", "Tmem119", "Cd68", "Ctsb", "Ctsd", "Ctsl", "Grn", "Lgmn"

# 3. Microglial-Mediated Inflammation and Neuroprotection
# "Cebpb", "Mafb", "Fos", "Jun", "Junb", "Egr1", "Sparc", "Timp2", "Alox5ap", "Hpgd"

gene.levels <- c("Tyrobp", "Fcgr3", "Fcer1g", "C1qa", "C1qc", "B2m", "Ifngr1", "Selplg", "Csf1r",
                 "P2ry12", "P2ry13", "Fcrls", "Tmem119", "Cd68", "Ctsb", "Ctsl", "Grn", "Lgmn",
                 "Cebpb", "Mafb", "Fos", "Jun", "Junb", "Egr1", "Sparc", "Timp2", "Alox5ap", "Hpgd")
gene.levels <- c(gene.levels, unique(sub.df$gene)[!(unique(sub.df$gene) %in% gene.levels)])

sub.df$gene <- factor(sub.df$gene, levels = gene.levels)

g3 <- my_heatmap(pseudobulk.df, sub.df)

p <- (g1 | g2 | g3) +
  plot_layout(widths = c(1, 1, 3))


setwd("~/brain_blast/folder_for_paper/figures/data/4_glmm_all_glia")
saveRDS(p, "4_6_microglia_effect_genes.rds")





setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
df <- read.csv("4_3_oligodendrocyte_Weeks_old_Model_summary.csv")
g1 <- my_venn(df) + theme(legend.position = "")

genes <- subset(df, stat != "YWI")$gene


setwd("~/brain_blast/folder_for_paper/analysis/data/2_semi_automated_celltype_annotation")
l <- readRDS("2_6_all_celltype_median_count.rds")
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


target.cell <- "Oligodendrocytes"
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
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Astrocytes"] <- "Ast"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Glutamatergic neurons"] <- "EN"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Oligodendrocytes"] <- "ODC"
pseudobulk.df$Celltype[pseudobulk.df$Celltype == "Endothelial cells"] <- "EC"
pseudobulk.df$Celltype <- factor(pseudobulk.df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
pseudobulk.df$Gene <- factor(pseudobulk.df$Gene, levels = unique(pseudobulk.df$Gene)[order(-subset(pseudobulk.df, Celltype == "Ast")$Count)])

g2 <- my_venn(sub.df) + theme(legend.position = "")


cat(paste0("Can you suggest three reliable biological functions in ", 
           target.cell, 
           " based on these gene list? You have to describe including title of gene function and list of genes.\n",
           paste(sub.df$gene, collapse = " ")))

# 1. Myelination and Axonal Insulation
# "Mbp", "Plp1", "Cnp", "Mobp", "Mal", "Ermn", "Gpm6b", "Cldn11", "Tubb4a"

# 2. Lipid Metabolism and Myelin Maintenance
# "Ugt8a", "Enpp2", "Scd2", "Car2", "Apod", "Plaat3", "Gltp"

# 3. Oligodendrocyte Differentiation and Maturation
# "Zeb2", "Fgfr2", "Nfix", "Gab1", "Rap1a", "Map1a", "Map7", "Dnajb2", "Prr5l", "Tmod2"

gene.levels <- c("Mbp", "Plp1", "Cnp", "Mobp", "Mal", "Ermn", "Gpm6b", "Cldn11", "Tubb4a",
                 "Ugt8a", "Enpp2", "Scd2", "Car2", "Apod", "Plaat3", "Gltp",
                 "Zeb2", "Fgfr2", "Nfix", "Gab1", "Rap1a", "Map1a", "Map7", "Dnajb2", "Prr5l", "Tmod2")
gene.levels <- c(gene.levels, unique(sub.df$gene)[!(unique(sub.df$gene) %in% gene.levels)])

sub.df$gene <- factor(sub.df$gene, levels = gene.levels)

g3 <- my_heatmap(pseudobulk.df, sub.df)


p <- (g1 | g2 | g3) +
  plot_layout(widths = c(1, 1, 3))


setwd("~/brain_blast/folder_for_paper/figures/data/4_glmm_all_glia")
saveRDS(p, "4_6_oligodendrocyte_effect_genes.rds")









glmm_qval <- function(data) {
  pvals <- data[, grepl("P_", colnames(data))]
  
  qvals <- apply(pvals, 2, function(x) { # reference https://github.com/myles-lewis/glmmSeq/blob/master/R/glmmQvals.R
    out <- rep_len(NA, length(x))
    qv <- try(qvalue(x[!is.na(x)])$qvalues, silent = TRUE)
    if (!inherits(qv, 'try-error')) {
      out[!is.na(x)] <- qv
    } else {
      out[!is.na(x)] <- p.adjust(x[!is.na(x)], method='BH')
    }
    out
  })
  
  colnames(qvals) <- gsub("P_", "Q_", colnames(qvals))
  
  return(cbind(data, qvals))
}


my_venn <- function(df, test = c("Q_age", "Q_WT", "Q_inter"), lp = "right") {
  e <- df[, test]
  lab <- apply(e, 1, function(x) {
    paste(c(paste0("A", c("", "*")[1 + 1 * (x[1] < 0.05)]),
            paste0("W", c("", "*")[1 + 1 * (x[2] < 0.05)]),
            paste0("I", c("", "*")[1 + 1 * (x[3] < 0.05)])),
          collapse = "")
  })
  
  levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI")
  col <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")
  
  num <- c(7, 4, 1, 2, 6, 3, 5)
  
  p <- ggVennDiagram(list(Age = df$gene[df[, test[1]] < 0.05], 
                          WT = df$gene[df[, test[2]] < 0.05], 
                          `Age:WT` = df$gene[df[, test[3]] < 0.05]),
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






my_heatmap <- function(pseudobulk.df, sub.df) {
  
  levels <- c("Y*W*I*", "Y*WI*", "YW*I*", "Y*W*I", "YWI*", "YW*I", "Y*WI", "YWI")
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


