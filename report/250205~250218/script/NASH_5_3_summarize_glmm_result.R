library(dplyr)
library(tidyverse)
library(ggrepel)
library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(org.Mm.eg.db)

install.packages("ggVennDiagram")
library(ggVennDiagram)


levels <- c("Y*W*I*", "Y*WI*", "YW*I*", "Y*W*I", "YWI*", "YW*I", "Y*WI", "YWI")
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442", "#999999")



setwd("~/BB/while_repairing")

am <- read.csv("NASH_5_2_Int.1_astrocyte_Weeks_old_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))

write.csv(df, "NASH_5_3_Int.1_astrocyte_Weeks_old_Model_summary.csv", row.names = F)


gene_list <- list(Age = df$gene[df$Q_age < 0.05],
                  WT = df$gene[df$Q_WT < 0.05],
                  `Age:WT` = df$gene[df$Q_inter < 0.05])
ggVennDiagram(gene_list, label_alpha = 0) + scale_fill_gradient(low = "white", high = "white")




genes <- subset(df, stat != "YWI")$gene
all_genes <- df$gene

ego <- enrichGO(
  gene=genes, 
  universe = all_genes,
  OrgDb=org.Mm.eg.db,
  ont="BP", 
  pvalueCutoff=0.01,
  qvalueCutoff=0.05,
  keyType = "SYMBOL"
)



saveRDS(ego, "NASH_5_3_Int.1_astrocyte_Weeks_old_enrich.rds")

d <- ego@result
res <- subset(d, pvalue < 0.01)
res2 <- subset(res, qvalue < 0.05)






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



