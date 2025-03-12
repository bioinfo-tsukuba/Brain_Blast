library(clusterProfiler)
# install.packages("ggVennDiagram")
library(ggVennDiagram)
library(ggplot2)
library(patchwork)

# for GeneGPT
# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/679c538e-49f0-8001-a82a-5b7da2df287e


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

# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/679c538e-49f0-8001-a82a-5b7da2df287e
# 1. Phagocytosis
# "C1qa", "C1qb", "C1qc", "Ctss", "Ctsc", "Lgmn", "Lyz2", "Mpeg1", "P2ry12", "P2ry13", "Tmem119"

# 2. Microglial Activation
# "Ccl3", "Ccl4", "Ifngr1", "Hpgd", "Rgs2", "Vsir", "Selplg", "Alox5ap", "Egr1"

# 3. Cell Motility
# "Abi3", "Coro1a", "Wasf2", "Basp1", "Plekho1", "Actb"

gene_functions <- data.frame(Gene = gene.levels <- c("C1qa", "C1qb", "C1qc", "Ctss", "Ctsc", "Lgmn", "Lyz2", "Mpeg1", "P2ry12", "P2ry13", "Tmem119",
                                                     "Ccl3", "Ccl4", "Ifngr1", "Hpgd", "Rgs2", "Vsir", "Selplg", "Alox5ap", "Egr1",
                                                     "Abi3", "Coro1a", "Wasf2", "Basp1", "Plekho1", "Actb"),
                             Function = rep(c("Phagocytosis", "Microglial activation", "Cell motility"), c(11, 9, 6)))
list$Gene_function <- gene_functions

saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_microglia_glmm_significant_gene_function.rds"))



df <- read.csv(paste0("data/processed_data/", sub.project, "/3_astrocyte_Weeks_old_Model_summary.csv"))

target.cell <- "Astrocytes"
list <- extract_specific_genes(df, gsm_median_count_list, target.cell = target.cell)

cat(list$GeneGPT_prompt)

# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/679c538e-49f0-8001-a82a-5b7da2df287e
# 1. Ion Homeostasis
# "Atp1a2", "Atp1b2", "Slc1a2", "Slc1a3", "Kcnk1", "Plpp3"

# 2. Synaptic Support
# "Gja1", "Cadm1", "Cspg5", "Vcl", "Clu", "Gpc5", "Luzp2"

# 3. Neuroprotection
# "Apoe", "Mfge8", "Msmo1", "Mt1", "Mt2", "Timp4", "Cxcl14", "Gstm1", "Gstm5"

gene_functions <- data.frame(Gene = gene.levels <- c("Atp1a2", "Atp1b2", "Slc1a2", "Slc1a3", "Kcnk1", "Plpp3",
                                                     "Gja1", "Cadm1", "Cspg5", "Vcl", "Clu", "Gpc5", "Luzp2",
                                                     "Apoe", "Mfge8", "Msmo1", "Mt1", "Mt2", "Timp4", "Cxcl14", "Gstm1", "Gstm5"),
                             Function = rep(c("Ion homeostasis", "Synaptic support", "Neuroprotection"), c(6, 7, 9)))
list$Gene_function <- gene_functions

saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_astrocyte_glmm_significant_gene_function.rds"))





df <- read.csv(paste0("data/processed_data/", sub.project, "/3_oligodendrocyte_Weeks_old_Model_summary.csv"))


target.cell <- "Oligodendrocytes"
list <- extract_specific_genes(df, gsm_median_count_list, target.cell = target.cell)

cat(list$GeneGPT_prompt)

# https://chatgpt.com/g/g-HvvFt9ohw-genegpt/c/679c538e-49f0-8001-a82a-5b7da2df287e
# 1. Myelination and Axonal Insulation
# "Cldn11", "Ugt8a", "Ptgds", "Enpp2", "Plp1", "Gpm6b", "Rtn4", "Stmn1", "Mapt"

# 2. Development and Differentiation
# "Zeb2", "Etv1", "St18", "Phlpp1", "Prr5l", "Dock10", "Edil3", "Shisa4"

# 3. Cytoskeletal Organization and Cellular Transport
# "Sept7", "Sept4", "Tubb4a", "Tmod2", "Clasp2", "Map7", "Ywhaq", "Golga7", "Nkain2"

gene_functions <- data.frame(Gene = gene.levels <- c("Cldn11", "Ugt8a", "Ptgds", "Enpp2", "Plp1", "Gpm6b", "Rtn4", "Stmn1", "Mapt",
                                                     "Zeb2", "Etv1", "St18", "Phlpp1", "Prr5l", "Dock10", "Edil3", "Shisa4",
                                                     "Sept7", "Sept4", "Tubb4a", "Tmod2", "Clasp2", "Map7", "Ywhaq", "Golga7", "Nkain2"),
                             Function = rep(c("Myelination", "Development", "Cytoskeletal\norganization"), c(9, 8, 9)))
list$Gene_function <- gene_functions

saveRDS(list, paste0("data/figure_data/", sub.project, "/", STEP, "_oligodendrocyte_glmm_significant_gene_function.rds"))



