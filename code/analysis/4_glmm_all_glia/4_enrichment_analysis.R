library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(org.Mm.eg.db)



# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "4_glmm_all_glia"
STEP <- 4


setwd("~/Projects/Brain_Blast")

df <- read.csv(paste0("data/processed_data/", sub.project, "/3_microglia_Weeks_old_Model_summary.csv"))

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


saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_microglia_Weeks_old_enrich.rds"))




df <- read.csv(paste0("data/processed_data/", sub.project, "/3_astrocyte_Weeks_old_Model_summary.csv"))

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


saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_astrocyte_Weeks_old_enrich.rds"))




df <- read.csv(paste0("data/processed_data/", sub.project, "/3_oligodendrocyte_Weeks_old_Model_summary.csv"))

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


saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_oligodendrocyte_Weeks_old_enrich.rds"))



