library(dplyr)

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "3_subtype_annotation"
STEP <- 2


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


# microglia

df <- read.csv(paste0("data/figure_data/", sub.project, "/1_DAM1_microglia_median_sctype_score.csv"))
list <- sctype_score_pairwise_wilcoxon(df, target = "DAM1")

write.csv(list$statistics, paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_median_sctype_score_stat.csv"), 
          row.names = F)
write.csv(list$summary, paste0("data/figure_data/", sub.project, "/", STEP, "_DAM1_microglia_median_sctype_score_summary.csv"), 
          row.names = F)

# astrocyte

df <- read.csv(paste0("data/figure_data/", sub.project, "/1_GFAP-low_astrocyte_median_sctype_score.csv"))
list <- sctype_score_pairwise_wilcoxon(df, target = "GFAP-low")
write.csv(list$statistics, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_sctype_score_stat.csv"), 
          row.names = F)
write.csv(list$summary, paste0("data/figure_data/", sub.project, "/", STEP, "_GFAP-low_astrocyte_median_sctype_score_summary.csv"), 
          row.names = F)

list <- sctype_score_pairwise_wilcoxon(df, target = "Int.1")
write.csv(list$statistics, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_sctype_score_stat.csv"), 
          row.names = F)
write.csv(list$summary, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_astrocyte_median_sctype_score_summary.csv"), 
          row.names = F)



# oligodendrocyte

df <- read.csv(paste0("data/figure_data/", sub.project, "/1_Int1_oligodendrocyte_median_sctype_score.csv"))
list <- sctype_score_pairwise_wilcoxon(df, target = "Int.1")
write.csv(list$statistics, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_sctype_score_stat.csv"), 
          row.names = F)
write.csv(list$summary, paste0("data/figure_data/", sub.project, "/", STEP, "_Int1_oligodendrocyte_median_sctype_score_summary.csv"), 
          row.names = F)




metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))

df_mg <- read.csv(paste0("data/figure_data/", sub.project, "/1_DAM1_microglia_median_sctype_score.csv"))
df_ast <- read.csv(paste0("data/figure_data/", sub.project, "/1_GFAP-low_astrocyte_median_sctype_score.csv"))
df_odc <- read.csv(paste0("data/figure_data/", sub.project, "/1_Int1_oligodendrocyte_median_sctype_score.csv"))

df_mg <- subset(df_mg, Celltype == "DAM1" & Cell == "DAM1")
df_ast <- subset(df_ast, Celltype == "GFAP-low" & Cell == "GFAP-low")
df_odc <- subset(df_odc, Celltype == "Int.1" & Cell == "Int.1")

df <- rbind(df_ast, df_mg, df_odc)
df$Model <- metadata$Model[match(df$GSM, metadata$GSM)]
df$scsn <- metadata$scsn[match(df$GSM, metadata$GSM)]

df <- df %>% group_by(Celltype, Model, scsn) %>% summarize(Count = length(GSM))

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_subtype_by_model.csv"), row.names = F)

