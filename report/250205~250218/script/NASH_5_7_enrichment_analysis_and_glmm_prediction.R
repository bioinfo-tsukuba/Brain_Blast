library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(org.Mm.eg.db)

install.packages("ggVennDiagram")
library(ggVennDiagram)


setwd("~/BB/while_repairing")
df <- read.csv("NASH_5_6_Int.1_astrocyte_Weeks_old_FC_Model_summary.csv")

gene_list <- list(Age = df$gene[df$Q_age < 0.05],
                  WT = df$gene[df$Q_WT < 0.05],
                  `Age:WT` = df$gene[df$Q_inter < 0.05])
ggVennDiagram(gene_list, label_alpha = 0) + scale_fill_gradient(low = "white", high = "white")

## enrichment analysis


genes <- subset(df, stat != "AWI")$gene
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



saveRDS(ego, "NASH_5_7_Int.1_astrocyte_Weeks_old_enrich.rds")

d <- ego@result
res <- subset(d, pvalue < 0.01)
res2 <- subset(res, qvalue < 0.05)








