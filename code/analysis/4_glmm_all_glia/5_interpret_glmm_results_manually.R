library(clusterProfiler)
# install.packages("ggVennDiagram")
library(ggVennDiagram)
library(ggplot2)
library(patchwork)

# for GeneGPT
# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/67f0db0c-4650-8001-adda-6c80fa0095f2


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "4_glmm_all_glia"
STEP <- 5


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


gsm_median_count_list <- readRDS("data/processed_data/2_semi_automated_celltype_annotation/2_all_celltype_median_count.rds")




df <- read.csv(paste0("data/processed_data/", sub.project, "/3_microglia_Weeks_old_Model_summary.csv"))

target.cell <- "Microglial cells"
list <- extract_specific_genes(df, gsm_median_count_list, target.cell = target.cell)

cat(list$GeneGPT_prompt)

# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/67f0db0c-4650-8001-adda-6c80fa0095f2
# 1. Phagocytosis
# "Ctss", "Ctsd", "Ctsc", "Mpeg1", "Fcgr3", "C1qa", "C1qb", "C1qc", "Hexb", "Lgmn", "Cd81"

# 2. Inflammatory response
# "Ccl3", "Ccl4", "Cebpb", "Rgs2", "Tgfbr1", "Ifngr1", "Jun", "Egr1", "Siglech", "Abhd12"

# 3. Lipid metabolism
# "Abhd12", "Serinc3", "Alox5ap", "Abca9", "Hpgd", "Gpr183"

gene_functions <- data.frame(Gene = gene.levels <- c("Ctss", "Ctsd", "Ctsc", "Mpeg1", "Fcgr3", "C1qa", "C1qb", "C1qc", "Hexb", "Lgmn", "Cd81",
                                                     "Ccl3", "Ccl4", "Cebpb", "Rgs2", "Tgfbr1", "Ifngr1", "Jun", "Egr1", "Siglech", "Abhd12",
                                                     "Abhd12", "Serinc3", "Alox5ap", "Abca9", "Hpgd", "Gpr183"),
                             Function = rep(c("Phagocytosis", "Inflammatory response", "Lipid metabolism"), c(11, 10, 6)))
list$Gene_function <- gene_functions

saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_microglia_glmm_significant_gene_function.rds"))



df <- read.csv(paste0("data/processed_data/", sub.project, "/3_astrocyte_Weeks_old_Model_summary.csv"))

target.cell <- "Astrocytes"
list <- extract_specific_genes(df, gsm_median_count_list, target.cell = target.cell)

cat(list$GeneGPT_prompt)

# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/67f0db0c-4650-8001-adda-6c80fa0095f2
# 1. Ion Homeostasis
# "Atp1a2", "Atp1b2", "Kcnk1", "Slc1a2", "Slc25a18"

# 2. Synapse modulation
# "Gpc5", "Mfge8", "Clu", "Cspg5", "Gpr37l1"

# 3. Lipid metabolism
# "Apoe", "Plpp3", "Msmo1", "Hacd2", "S1pr1"

gene_functions <- data.frame(Gene = gene.levels <- c("Atp1a2", "Atp1b2", "Kcnk1", "Slc1a2", "Slc25a18",
                                                     "Gpc5", "Mfge8", "Clu", "Cspg5", "Gpr37l1",
                                                     "Apoe", "Plpp3", "Msmo1", "Hacd2", "S1pr1"),
                             Function = rep(c("Ion homeostasis", "Synapse modulation", "Lipid metabolism"), c(5, 5, 5)))
list$Gene_function <- gene_functions

saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_astrocyte_glmm_significant_gene_function.rds"))





df <- read.csv(paste0("data/processed_data/", sub.project, "/3_oligodendrocyte_Weeks_old_Model_summary.csv"))


target.cell <- "Oligodendrocytes"
list <- extract_specific_genes(df, gsm_median_count_list, target.cell = target.cell)

cat(list$GeneGPT_prompt)

# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/679c538e-49f0-8001-a82a-5b7da2df287e
# 1. Myelin formation
# "Mog", "Cldn11", "Tubb4a", "Rtn4", "Gpm6b", "Slc12a2"

# 2. Lipid biosynthesis
# "Degs1", "Ptgds", "Gltp", "Enpp2", "Plaat3"

# 3. Cytoskeletal organization
# "Map1a", "Stmn1", "Tmod2", "Map7", "Clasp2", "Dnm3"

gene_functions <- data.frame(Gene = gene.levels <- c("Mog", "Cldn11", "Tubb4a", "Rtn4", "Gpm6b", "Slc12a2",
                                                     "Degs1", "Ptgds", "Gltp", "Enpp2", "Plaat3",
                                                     "Map1a", "Stmn1", "Tmod2", "Map7", "Clasp2", "Dnm3"),
                             Function = rep(c("Myelin formation", "Lipid biosynthesis", "Cytoskeletal organization"), c(6, 5, 6)))
list$Gene_function <- gene_functions

saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_oligodendrocyte_glmm_significant_gene_function.rds"))



