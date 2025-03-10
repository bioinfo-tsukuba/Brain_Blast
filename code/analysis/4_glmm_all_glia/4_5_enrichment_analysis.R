library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(org.Mm.eg.db)
install.packages("glmmTMB")
library(glmmTMB)
library(lme4)


## enrichment analysis

setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
df <- read.csv("4_3_astrocyte_Weeks_old_Model_summary.csv")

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


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
saveRDS(ego, "4_5_astrocyte_Weeks_old_enrich.rds")




setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
df <- read.csv("4_3_microglia_Weeks_old_Model_summary.csv")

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


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
saveRDS(ego, "4_5_microglia_Weeks_old_enrich.rds")




setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
df <- read.csv("4_3_oligodendrocyte_Weeks_old_Model_summary.csv")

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


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
saveRDS(ego, "4_5_oligodendrocyte_Weeks_old_enrich.rds")





