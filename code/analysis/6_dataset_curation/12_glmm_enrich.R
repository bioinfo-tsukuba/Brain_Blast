library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(org.Mm.eg.db)
# install.packages("glmmTMB")
# library(glmmTMB)
# library(lme4)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "6_dataset_curation"
STEP <- 12


setwd("~/Projects/Brain_Blast")


## enrichment analysis
df <- read.csv(paste0("data/processed_data/", sub.project, "/11_DAM1_microglia_Weeks_old_FC_Model_summary.csv"))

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

saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_DAM1_microglia_Weeks_old_FC_enrich.rds"))



df <- read.csv(paste0("data/processed_data/", sub.project, "/11_GFAP-low_astrocyte_Weeks_old_FC_Model_summary.csv"))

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

saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_Weeks_old_FC_enrich.rds"))



df <- read.csv(paste0("data/processed_data/", sub.project, "/11_Int1_astrocyte_Weeks_old_FC_Model_summary.csv"))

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

saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_astrocyte_Weeks_old_FC_enrich.rds"))



df <- read.csv(paste0("data/processed_data/", sub.project, "/11_Int1_oligodendrocyte_Weeks_old_FC_Model_summary.csv"))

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

saveRDS(ego, paste0("data/processed_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_Weeks_old_FC_enrich.rds"))


