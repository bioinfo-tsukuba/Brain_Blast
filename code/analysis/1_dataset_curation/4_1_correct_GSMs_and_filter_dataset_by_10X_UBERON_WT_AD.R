# define which sub project you are running !!!
# otherwise, you will import wrong codes

library(jsonlite)
library(dplyr)
library(igraph)
library(tidygraph)
library(ggplot2)
library(ggraph)
library(tidyr)
library(rvest)


sub.project <- "1_dataset_curation"
STEP <- 4

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/3_function_analysis.R"))


## mouse or not

d0 <- read.csv("data/original_data/1_dataset_curation/curated_GSE_GSM/1_checked_GSE_GSM.csv")

d0_all_gses <- unique(d0$GSE)
d0_all_gsms <- unique(unlist(strsplit(d0$GSM, ";")))
d1_mouse_gsms <- unique(unlist(strsplit(d0$GSM[d0$Organism == "Mus musculus"], ";")))
d1_mouse_gses <- unique(d0$GSE[d0$Organism == "Mus musculus"])

colns <- c("GSE", "GSM", "GSE_link", "Study_link", "Study_title", "Region", "UBERON_ID", 
           "Sex", "Age", "scsn" , "Platform", "Strain", "Genotype", "Allele",
           "Generalized_genotype", "Condition", "Treatment", "Model", "Note")
d1 <- rbind(
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/1_annotated_results_250430.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/2_annotated_results_scREAD_250518.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/3_annotated_results_260930.csv")[,colns],
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/4_261005_missed_GSEs.csv")[,colns]
)
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- d1[!grepl("gemma_label=", d1$Note) | grepl("gemma_label=1", d1$Note), ]

artificial_gsm_1 <- d1$GSM[grepl("COHORT_1", d1$Note)]
artificial_gsm_2 <- d1$GSM[grepl("COHORT_2", d1$Note)]
artificial_gsm_3 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) < 2 | as.numeric(Age) > 4)
artificial_gsm_3 <- artificial_gsm_3$GSM
artificial_gsm_4 <- d1 %>% filter(GSE == "GSE95315") %>% filter(as.numeric(Age) > 2 & as.numeric(Age) < 4)
artificial_gsm_4 <- artificial_gsm_4$GSM
artificial_gsm_5 <- read.csv("data/original_data/1_dataset_curation/curated_GSE/GSE99888.csv")[, c("GSM", "GSM_title")]
artificial_gsm_6 <- artificial_gsm_5$GSM[grepl("10X36_2", artificial_gsm_5$GSM_title)]
artificial_gsm_7 <- artificial_gsm_5$GSM[grepl("10X38_1", artificial_gsm_5$GSM_title)]
artificial_gsm_8 <- artificial_gsm_5$GSM[grepl("10X38_2", artificial_gsm_5$GSM_title)]
artificial_gsm_5 <- artificial_gsm_5$GSM[grepl("10X36_1", artificial_gsm_5$GSM_title)]
artificial_gsm_9 <- d1 %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"]))) %>% select(GSM, group)
artificial_gsm_9_sub <- d1 %>% filter(GSE == "GSE104323") %>% mutate(dup = !duplicated(Age)) %>% filter(dup) %>% 
  group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"]))) %>% select(GSM, group)

length(d0_all_gses) # 2249
length(unique(d0_all_gsms)) # 184385

d0_all_gsms[d0_all_gsms %in% artificial_gsm_1] <- paste0(artificial_gsm_1[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_2] <- paste0(artificial_gsm_2[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_3] <- paste0(artificial_gsm_3[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_4] <- paste0(artificial_gsm_4[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_5] <- paste0(artificial_gsm_5[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_6] <- paste0(artificial_gsm_6[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7] <- paste0(artificial_gsm_7[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_8] <- paste0(artificial_gsm_8[1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 1]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 1], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 2]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 2], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 3]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 3], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 4]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 4], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 5]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 5], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 6]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 6], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 7]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 7], "_1")
d0_all_gsms[d0_all_gsms %in% artificial_gsm_9$GSM[artificial_gsm_9$group == 8]] <- paste0(artificial_gsm_9_sub$GSM[artificial_gsm_9_sub$group == 8], "_1")
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_1] <- "GSM000001"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_2] <- "GSM000002"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_3] <- "GSM000003"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_4] <- "GSM000004"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_5] <- "GSM000005"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_6] <- "GSM000006"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d1_mouse_gsms[d1_mouse_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"
d1$GSM[d1$GSM %in% artificial_gsm_1] <- "GSM000001"
d1$GSM[d1$GSM %in% artificial_gsm_2] <- "GSM000002"
d1$GSM[d1$GSM %in% artificial_gsm_3] <- "GSM000003"
d1$GSM[d1$GSM %in% artificial_gsm_4] <- "GSM000004"
d1$GSM[d1$GSM %in% artificial_gsm_5] <- "GSM000005"
d1$GSM[d1$GSM %in% artificial_gsm_6] <- "GSM000006"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d1$GSM[d1$GSM %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"


length(d0_all_gses) # 2249
length(unique(d0_all_gsms)) # 171609
length(d1_mouse_gses) # 2103
length(unique(d1_mouse_gsms)) # 160225

d1 <- subset(d1, GSM %in% d1_mouse_gsms)
length(unique(d1$GSE)) # 1734
length(unique(d1$GSM)) # 94538


## 10X sc/sn or not
d2 <- subset(d1, Platform == "10X")
d2_10x_gsms <- unique(d2$GSM)
d2_10x_gses <- unique(d2$GSE)

d2_10x_gsms |> length() # 5654
d2_10x_gses |> length() # 612

d1_ub <- d1 %>% group_by(GSM) %>% summarise(UBERON_ID = unique(UBERON_ID))
uberons <- unlist(lapply(strsplit(d1_ub$UBERON_ID, ";"), unlist))
ont <- readRDS(paste0("data/processed_data/", sub.project,"/3_nervous-minimal_250428.rds"))

relationship <- read.csv(paste0("data/original_data/", sub.project, "/0_UBERON_pred_relationship_checked.csv"))
relationship <- subset(relationship, !is.na(Manual_check))

node_edge_df <- get_graph(ont, uberons, root_node = "UBERON:0000956")

node_edge_df$Mesoregion <- "Hippocampus"
node_edge_df$Mesoregion[grepl("area", node_edge_df$Label) | grepl("cortex", node_edge_df$Label)] <- "Cortex"
node_edge_df$Mesoregion[node_edge_df$Label == "retrosplenial region"] <- "Cortex"

write.csv(node_edge_df, paste0("data/figure_data/", sub.project, "/4_node_edge_target_UBERON_df_261005.csv"), row.names = F)

node_edge_df <- read.csv(paste0("data/figure_data/", sub.project, "/4_node_edge_target_UBERON_df_261005.csv"))
node_edge_df <- node_edge_df[order(node_edge_df$Mesoregion), ]

d3 <- d2[grepl("UBERON", d2$UBERON_ID),]
n <- which(colnames(d2) == "UBERON_ID")
mr <- apply(d3, 1, function(x) {
  ub <- unlist(strsplit(x[[n]], ";"))
  paste(unique(node_edge_df$Mesoregion[node_edge_df$ID %in% ub]), collapse = ";")
})
d3$Mesoregion <- mr
d3 <- d3[apply(d3, 1, function(x) {
  ub <- unlist(strsplit(x[[n]], ";"))
  all(ub %in% node_edge_df$ID)
}),]

d3_CH_gsms <- unique(d3$GSM)
d3_CH_gses <- unique(d3$GSE)
d3_CH_gsms |> length() # 3965
d3_CH_gses |> length() # 496


d4 <- subset(d3, Model %in% c("WT", "AD"))
d4_WA_gsms <- unique(d4$GSM)
d4_WA_gses <- unique(d4$GSE)
d4_WA_gsms |> length() # 1973
d4_WA_gses |> length() # 387


# free-text annotation correction
# organize genotype labels
geno_map <- c(
  "Unknown" = "WT", "non_phenotypic_mutant" = "WT",
  # capitalization
  "5XFAD" = "5xFAD", "ApoE4_KI" = "APOE4_KI",
  # App NL-G-F notation
  "App_NL-G-F" = "AppNL-G-F", "APPNL-G-F" = "AppNL-G-F",
  # APOE capitalization in combinations
  "APP;ApoE3_KI" = "APP;APOE3_KI", "APP;ApoE4_KI" = "APP;APOE4_KI",
  "P301S;ApoE4_KI" = "MAPT_P301S;APOE4_KI", "P301S;ApoE4_KI;TREM2_KO" = "MAPT_P301S;APOE4_KI;TREM2_KO",
  # same components, different order
  "APOE4_KI;P301S" = "P301S;APOE4_KI", "APP/PS1" = "APP;PS1", "Tau;PS2;APP" = "TauPS2APP",
  # combination capitalization
  "5XFAD;PS19" = "5xFAD;PS19", "P301L" = "MAPT_P301L", "P301S" = "MAPT_P301S", "PS2;APP;P301L" = "PS2;APP;MAPT_P301L",
  "PS2;APP;P301L;TREM2_KO" = "PS2;APP;MAPT_P301L;TREM2_KO", "P301S;hTREM2_R47H_KI" = "MAPT_P301S;hTREM2_R47H_KI",
  "P301S;APOE4_KI;TREM2_KO" = "MAPT_P301S;APOE4_KI;TREM2_KO", "P301S;APOE4_KI" = "MAPT_P301S;APOE4_KI", "P301S;APOE3_KI" = "MAPT_P301S;APOE3_KI"
)

generalize_wt_genotype <- function(x) {
  out <- character(0)
  if (grepl(
    "^(WT|C57BL/6|B6129|B6N|NC/Tnd)$",
    x, ignore.case = TRUE
  )) {
    out <- c(out, "WT")
  }
  if (grepl(
    "Cre",
    x, ignore.case = TRUE
  )) {
    out <- c(out, "Cre")
  }
  if (grepl(
    "flox",
    x, ignore.case = TRUE
  )) {
    out <- c(out, "flox")
  }
  if (grepl(
    "_KI($|;)|KI($|;)",
    x, ignore.case = TRUE
  )) {
    out <- c(out, "WT_gene_KI")
  }
  if (grepl(
    "GFP|EGFP|eGFP|sfGFP|mCherry|tdTomato|tdT|EYFP|YFP|Venus|lacZ|Ai9|Ai14",
    x, ignore.case = TRUE
  )) {
    out <- c(out, "Reporter")
  }
  if (grepl(
    "Lepr_db|NOD_scid_gamma",
    x, ignore.case = TRUE
  )) {
    out <- c(out, "Other")
  }
  if (x == "Unknown") {
    return("Other")
  }
  if (length(out) == 0) {
    return("Other")
  }
  order <- c("WT", "Cre", "flox", "WT_gene_KI", "Reporter", "Other")
  out <- order[order %in% unique(out)]
  paste(out, collapse = ";")
}

d4$Generalized_genotype_std <- d4$Generalized_genotype

i <- d4$Generalized_genotype %in% names(geno_map)
d4$Generalized_genotype_std[i] <- geno_map[d4$Generalized_genotype[i]]

idx <- d4$Model == "WT"

d4$Generalized_genotype_std[idx] <-
  vapply(
    d4$Genotype[idx],
    generalize_wt_genotype,
    character(1)
  )

geno_df <- d4 |> group_by(GSM) %>% summarise(Generalized_genotype_std = unique(Generalized_genotype_std), .groups = "drop") |>
  group_by(Generalized_genotype_std) |> summarise(n = length(GSM))
print(geno_df[order(-geno_df$n), ], n = 100)
# # A tibble: 38 × 2
# Generalized_genotype_std      n
# <chr>                     <int>
#   1 WT                         1171
# 2 5xFAD                       202
# 3 Cre;Reporter                 60
# 4 Reporter                     58
# 5 Cre                          53
# 6 APOE4_KI                     50
# 7 flox                         50
# 8 WT_gene_KI                   41
# 9 PS19                         38
# 10 MAPT_P301S                   37
# 11 Other                        29
# 12 Cre;flox                     16
# 13 APP;PS1dE9                   14
# 14 MAPT_P301S;APOE4_KI          14
# 15 APP                          12
# 16 APP;PS1_KI                   12
# 17 Cre;flox;Reporter            12
# 18 TauPS2APP                    12
# 19 APP;PS1                      11
# 20 MAPT_P301S;APOE3_KI          11
# 21 3xTgAD                       10
# 22 PS2;APP                      10
# 23 APP;APOE3_KI                  6
# 24 APP;APOE4_KI                  6
# 25 AppNL-G-F                     6
# 26 AppNL-G-F;MAPT_KI             6
# 27 5xFAD;PS19                    4
# 28 APPPS1-21                     4
# 29 MAPT_P301S;hTREM2_R47H_KI     4
# 30 flox;Reporter                 4
# 31 hTau;APPNL-G-F                4
# 32 J20;APOE4_KI                  3
# 33 MAPT_P301L                    3
# 34 PS2;APP;MAPT_P301L            3
# 35 hTREM2_R47H_KI                3
# 36 APP23                         2
# 37 J20                           1
# 38 P301S;APOE4_KI                1


# organize treatment labels
treat_map <- c(
  # unknown / none
  "unknown" = "None", "Unknown" = "None", "none" = "None", "None" = "None", "ad_lib" = "None",
  "Home_cage" = "None", "Group house" = "None", "Single house" = "None", "SPF" = "None", "Nulliparous" = "None",
  # generic controls
  "Control" = "Control", "control" = "Control", "Ctrl" = "Control", "Mock" = "Control", "Na√Øve" = "Control", "Sham" = "Control", 
  "sham operation" = "Control", "Control_diet;sham" = "Control", "No injury control" = "Control", "postmortem incubation 0 h at 25°C" = "Control",
  # vehicle controls
  "PBS" = "Vehicle", "Vehicle" = "Vehicle", "saline" = "Vehicle", "Saline" = "Vehicle", "aCSF" = "Vehicle", "BCD;Saline" = "Vehicle",
  "Oil" = "Vehicle", "IgG2b_isotype_control" = "Vehicle", "inactive H133N GPLD1 overexpression" = "Vehicle",
  # tau
  "Human Tau administration" = "Tau", "AAV-Tau" = "Tau",
  # tamoxifen
  "Tamoxifen" = "Tamoxifen", "Naive;Tamoxifen" = "Tamoxifen", "Untrained;tamoxifen" = "Tamoxifen",
  # tracing
  "Rabies" = "Viral_tracing", "monosynaptic rabies tracing" = "Viral_tracing", "AAV_retrograde" = "Viral_tracing",
  "AAVrg_Cre;DMS" = "Viral_tracing", "AAVrg_Cre;MD" = "Viral_tracing", "rAAV_GFP" = "Viral_tracing", 
  "rAAV_H2B_mGreenLantern" = "Viral_tracing", 
  
  "p6NST90-hUb-mCherry-Lv13" = "Viral_reporter", "AAV_mCherry" = "Viral_reporter", "AAV_EGFP" = "Viral_reporter", 
  "AAV_hSyn_DIO_tdTomato" = "Viral_reporter", "AAV_Syn_GFP" = "Viral_reporter", "Sham;AAV_GFP" = "Viral_reporter", 
  "AAV_GFAP_tdTomato" = "Viral_reporter", "AAV-EYFP" = "Viral_reporter", "AAV-mCherry" = "Viral_reporter", 
  
  "AAV_CaMKII_GFaMP6f" = "Virus_other", "AAV_CaMKII_Cre" = "Virus_other", "AAV-STOP" = "Virus_other", 
  "AAV8-hSyn-FLAG-SIK3(WT)" = "Virus_other",
  
  "AAV_CaMKIIα_SaCas9;non_targeting_sgRNA" = "Virus_control",
  "Scrambled_mimic" = "Virus_control", "Scrambled_antagomiR" = "Virus_control",
  "AAV_hSyn_SH_control_gRNA" = "Virus_control", "ATV_RSV" = "Virus_control",
  "Control_lenti_virus" = "Virus_control", "AAV_GfaABC1D_ΔCre" = "Virus_control"
)

d4$Treatment_std <- d4$Treatment

i <- d4$Treatment %in% names(treat_map)
d4$Treatment_std[i] <- treat_map[d4$Treatment[i]]

# AAV barcode / STAMP
x <- d4$Treatment
i <- grepl("BARCODE|barcode|STAMP|Flash|HAtag|STARR|STICR|Spatial_tag", x, ignore.case = TRUE)
d4$Treatment_std[i] <- "Tag"

treat_df <- d4 |> group_by(GSM) %>% summarise(Treatment_std = unique(Treatment_std), .groups = "drop") |>
  group_by(Treatment_std) |> summarise(n = length(GSM))
print(treat_df[order(-treat_df$n), ], n = 100)
# # A tibble: 10 × 2
# Treatment_std      n
# <chr>          <int>
#   1 None            1277
# 2 Control          202
# 3 Vehicle          149
# 4 Tamoxifen         87
# 5 Tag               67
# 6 Viral_tracing     53
# 7 Viral_reporter    20
# 8 Virus_control     20
# 9 Tau                4
# 10 Virus_other        4

d4$Sex[d4$Sex == "male"] <- "Male"
d4 |> group_by(GSM) %>% summarise(Sex = paste(unique(Sex), collapse = ";"), .groups = "drop") |>
  group_by(Sex) |> summarise(GSMs = paste(GSM, collapse = ";"), n = length(GSM))
# # A tibble: 6 × 3
# Sex         GSMs                           n
# <chr>       <chr>                        <int>
# 1 Female      GSM3746421;GSM3746422;…     484
# 2 Female;Male GSM000004                   1
# 3 Male        GSM10079388;GSM10079394;…   642
# 4 Male;Female GSM000003                   1
# 5 Mix         GSM4557211;GSM4792185;…     163
# 6 Unknown     GSM000005;GSM000006;…       692

# GSM000003/4 can be Mix, so # of mix is 165

d4$Age[d4$Age == "unknown"] <- "Unknown"

write.csv(d4, paste0("data/processed_data/", sub.project, "/4_2_10X_CH_WA_mouse_261003.csv"), row.names = F)

df <- data.frame(GSE = c(length(d0_all_gses), length(d1_mouse_gses), length(d2_10x_gses), length(d3_CH_gses), length(d4_WA_gses)),
                 GSM = c(length(d0_all_gsms), length(d1_mouse_gsms), length(d2_10x_gsms), length(d3_CH_gsms), length(d4_WA_gsms)),
                 Note = c("Curated", "Mouse", "10X", "CTX/HIP", "WT/AD"))
write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_filter_process_261003.csv"), row.names = F)



