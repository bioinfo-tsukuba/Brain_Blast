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
artificial_gsm_5 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) < 5)
artificial_gsm_5 <- artificial_gsm_5$GSM
artificial_gsm_6 <- d1 %>% filter(GSE == "GSE99888") %>% filter(as.numeric(Age) > 5)
artificial_gsm_6 <- artificial_gsm_6$GSM
artificial_gsm_7 <- d1 %>% filter(GSE == "GSE104323") %>% group_by(GSM) %>% mutate(group = which(Age == unique(d1$Age[d1$GSE == "GSE104323"])))

# GSE/GSM # before correction
length(d0_all_gses) # 2249
length(unique(d0_all_gsms)) # 184385

d0_all_gsms[d0_all_gsms %in% artificial_gsm_1] <- "GSM000001"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_2] <- "GSM000002"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_3] <- "GSM000003"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_4] <- "GSM000004"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_5] <- "GSM000005"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_6] <- "GSM000006"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 1]] <- "GSM000007"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 2]] <- "GSM000008"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 3]] <- "GSM000009"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 4]] <- "GSM000010"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 5]] <- "GSM000011"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 6]] <- "GSM000012"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 7]] <- "GSM000013"
d0_all_gsms[d0_all_gsms %in% artificial_gsm_7$GSM[artificial_gsm_7$group == 8]] <- "GSM000014"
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

d1 <- subset(d1, GSM %in% d1_mouse_gsms)

## 10X sc/sn or not
d2 <- subset(d1, Platform == "10X")
d2_10x_gsms <- unique(d2$GSM)
d2_10x_gses <- unique(d2$GSE)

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

d4 <- subset(d3, Model %in% c("WT", "AD"))
d4_WA_gsms <- unique(d4$GSM)
d4_WA_gses <- unique(d4$GSE)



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
#   1 WT                         1187
# 2 5xFAD                       206
# 3 Cre;Reporter                 62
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
  "unknown" = "None", "Unknown" = "None", "none" = "None", "None" = "None", "ad_lib" = "None", "Vascular_enrichment" = "None",
  "Home_cage" = "None", "Group house" = "None", "Single house" = "None", "SPF" = "None", "Nulliparous" = "None",
  # generic controls
  "Control" = "Control", "control" = "Control", "Ctrl" = "Control", "Mock" = "Control", "Na√Øve" = "Control", "Sham" = "Control", 
  "sham operation" = "Control", "Control_diet;sham" = "Control", "No injury control" = "Control", "postmortem incubation 0 h at 25°C" = "Control",
  # vehicle controls
  "PBS" = "Control", "Control" = "Control", "saline" = "Control", "Saline" = "Control", "aCSF" = "Control", "BCD;Saline" = "Control", "AAV-STOP" = "Control", "Vehicle" = "Control",
  "Oil" = "Control", "IgG2b_isotype_control" = "Control", "inactive H133N GPLD1 overexpression" = "Control", "AAV_CaMKIIα_SaCas9;non_targeting_sgRNA" = "Control",
  "Scrambled_mimic" = "Control", "Scrambled_antagomiR" = "Control","AAV_hSyn_SH_control_gRNA" = "Control", "ATV_RSV" = "Control","Control_lenti_virus" = "Control", "AAV_GfaABC1D_ΔCre" = "Control",
  
  # tau
  "Human Tau administration" = "Tau", "AAV-Tau" = "Tau",
  # tamoxifen
  "Tamoxifen" = "Tamoxifen", "Naive;Tamoxifen" = "Tamoxifen", "Untrained;tamoxifen" = "Tamoxifen",
  # tracing
  "Rabies" = "Viral_tracing", "monosynaptic rabies tracing" = "Viral_tracing", "AAV_retrograde" = "Viral_tracing",
  "AAVrg_Cre;DMS" = "Viral_tracing", "AAVrg_Cre;MD" = "Viral_tracing", "rAAV_GFP" = "Viral_tracing", 
  "rAAV_H2B_mGreenLantern" = "Viral_tracing", 
  
  "p6NST90-hUb-mCherry-Lv13" = "Viral_reporter", "AAV_mCherry" = "Viral_reporter", "AAV_EGFP" = "Viral_reporter", "AAV_CaMKII_GFaMP6f" = "Viral_reporter", 
  "AAV_hSyn_DIO_tdTomato" = "Viral_reporter", "AAV_Syn_GFP" = "Viral_reporter", "Sham;AAV_GFP" = "Viral_reporter", 
  "AAV_GFAP_tdTomato" = "Viral_reporter", "AAV-EYFP" = "Viral_reporter", "AAV-mCherry" = "Viral_reporter", "hSyn1_SYFP2_H2B" = "Viral_reporter", 
  
  "AAV_CaMKII_Cre" = "Viral_Cre", "AAV8-hSyn-FLAG-SIK3(WT)" = "Viral_WT_gene_KI"
)

d4$Treatment_std <- d4$Treatment

i <- d4$Treatment %in% names(treat_map)
d4$Treatment_std[i] <- treat_map[d4$Treatment[i]]

# AAV barcode / STAMP
x <- d4$Treatment
i <- grepl("BARCODE|barcode|STAMP|Flash|HAtag|STARR|STICR|Spatial_tag|4sU", x, ignore.case = TRUE)
d4$Treatment_std[i] <- "Tag"

treat_df <- d4 |> group_by(GSM) %>% summarise(Treatment_std = unique(Treatment_std), .groups = "drop") |>
  group_by(Treatment_std) |> summarise(n = length(GSM))
print(treat_df[order(-treat_df$n), ], n = 100)
# # A tibble: 9 × 2
# Treatment_std        n
# <chr>            <int>
#   1 None              1386
# 2 Control            372
# 3 Tamoxifen           88
# 4 Tag                 68
# 5 Viral_tracing       53
# 6 Viral_reporter      32
# 7 Tau                  4
# 8 Viral_Cre            1
# 9 Viral_WT_gene_KI     1

d4$Sex[d4$Sex == "male"] <- "Male"
d4 |> group_by(GSM) %>% summarise(Sex = paste(unique(Sex), collapse = ";"), .groups = "drop") |>
  group_by(Sex) |> summarise(GSMs = paste(GSM, collapse = ";"), n = length(GSM))
# # A tibble: 6 × 3
# Sex         GSMs                           n
# <chr>       <chr>                        <int>
# 1 Female      GSM3746421;GSM3746422;…     485
# 2 Female;Male GSM000004                   1
# 3 Male        GSM10079388;GSM10079394;…   651
# 4 Male;Female GSM000003                   1
# 5 Mix         GSM4557211;GSM4792185;…     139
# 6 Unknown     GSM000005;GSM000006;…       728

d4$Age[d4$Age == "unknown"] <- "Unknown"
write.csv(d4, paste0("data/processed_data/", sub.project, "/4_2_10X_CH_WA_mouse_261003.csv"), row.names = F)



length(unique(d0_all_gses)) # 2249
length(unique(d0_all_gsms)) # 171609

length(unique(d1_mouse_gses)) # 2103
length(unique(d1_mouse_gsms)) # 160225

length(unique(d1$GSE)) # 1734
length(unique(d1$GSM)) # 94538

d2_10x_gsms |> unique() |> length() # 5653
d2_10x_gses |> unique() |> length() # 611

d3_CH_gsms |> unique() |> length() # 3976
d3_CH_gses |> unique() |> length() # 496

d4_WA_gsms |> unique() |> length() # 2005
d4_WA_gses |> unique() |> length() # 389


df <- data.frame(GSE = c(length(unique(d0_all_gses)), length(unique(d1_mouse_gses)), length(unique(d1$GSE)), length(d2_10x_gses), length(d3_CH_gses), length(d4_WA_gses)),
                 GSM = c(length(unique(d0_all_gsms)), length(unique(d1_mouse_gsms)), length(unique(d1$GSM)), length(d2_10x_gsms), length(d3_CH_gsms), length(d4_WA_gsms)),
                 Note = c("Curated", "Mouse", "LLM", "10X", "CTX/HIP", "WT/AD"))
write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_filter_process_261003.csv"), row.names = F)


# Others
annotated_regions <- d2 %>% group_by(GSM) %>% filter(!duplicated(UBERON_ID))
annotated_regions$Region[grepl("UBERON", annotated_regions$UBERON_ID)] |> table() |> sum() # 5589
annotated_ub <- unlist(lapply(strsplit(annotated_regions$UBERON_ID[grepl("UBERON", annotated_regions$UBERON_ID)], ";"), unlist))

ont <- readRDS(paste0("data/processed_data/", sub.project,"/3_nervous-minimal_250428.rds"))
ont_df <- ont[["graphs"]][["nodes"]][[1]][,1:2]
ont_vec <- ont_df$lbl
names(ont_vec) <- gsub("_", ":", gsub("http://purl.obolibrary.org/obo/", "", ont_df$id))
Undetermined_ub <- d2_10x_gsms |> length() - annotated_regions$Region[grepl("UBERON", annotated_regions$UBERON_ID)] |> table() |> sum() + sum(annotated_ub == "Unknown")
Undetermined_ub # 67
CNS_ub <- unique(annotated_ub)[unlist(lapply(unique(annotated_ub), function(x) x %in% names(ont_vec)))]
CNS_df <- data.frame(UBERON_ID = CNS_ub, Name = ont_vec[CNS_ub], Count = as.numeric(table(annotated_ub)[CNS_ub]))
sum(CNS_df$Count) # 5557
annotated_ub |> length() # 5939
Peripheral_ub <- length(annotated_ub) - sum(CNS_df$Count)
Peripheral_ub # 382
table(annotated_ub[!(annotated_ub %in% CNS_ub)]) |> sort()
# UBERON:0001033 UBERON:0001225 UBERON:0002241 UBERON:0002242 UBERON:0002243 UBERON:0002244 UBERON:0002247 UBERON:0002248 UBERON:0002249 UBERON:0002250 UBERON:0002251 UBERON:0002252 
# 1              1              1              1              1              1              1              1              1              1              1              1 
# UBERON:0002253 UBERON:0002254 UBERON:0002255 UBERON:0004208 UBERON:0000948 UBERON:0001236 UBERON:0001851 UBERON:0004722        Unknown UBERON:0002114 UBERON:0002369 UBERON:0000947 
# 1              1              1              1              2              2              2              2              3              4              4              8 
# UBERON:0000970 UBERON:0001103 UBERON:0001264 UBERON:0001348 UBERON:0001474 UBERON:0001911 UBERON:0002081 UBERON:0002082 UBERON:0002097 UBERON:0002107 UBERON:0003428 UBERON:0003661 
# 8              8              8              8              8              8              8              8              8              8              8              8 
# UBERON:0004765 UBERON:0002048 UBERON:0000976 UBERON:0000178 UBERON:0014454 UBERON:0002106 UBERON:0001013 UBERON:0002370 UBERON:0004539 UBERON:0002113 UBERON:0002371 
# 8              9             12             15             16             18             22             24             32             35             52 
CNS_df$Meso <- ifelse(CNS_df$UBERON_ID %in% node_edge_df$ID[node_edge_df$Mesoregion == "Hippocampus"], "Hippocampus", 
                      ifelse(CNS_df$UBERON_ID %in% node_edge_df$ID[node_edge_df$Mesoregion == "Cortex"], "Cortex", "Other"))
write.csv(CNS_df, paste0("data/figure_data/", sub.project, "/4_annotated_all_CNS_region.csv"), row.names = F)

annotated_model <- d3 %>% group_by(GSM) %>% filter(!duplicated(UBERON_ID))
-sort(-table(annotated_model$Model)) |> names()
# [1] "WT"                                             "Unknown"                                        "AD"                                             "Culture"                                       
# [5] "Epilepsy"                                       "Stroke"                                         "Seizure"                                        "Memory"                                        
# [9] "TBI"                                            "Demyelination"                                  "Social"                                         "alcohol"                                       
# [13] "Schizophrenia;Bipolar_disorder"                 "Stress"                                         "Intellectual_disability"                        "Neurogenesis"                                  
# [17] "PMI"                                            "Brain_calcification"                            "Fear_conditioning"                              "PD"                                            
# [21] "Pertubation"                                    "sensory stimulated"                             "Water restriction"                              "ASD"                                           
# [25] "DS"                                             "Immunodeficiency"                               "MG_depletion"                                   "Spared_nerve_injury"                           
# [29] "Traumatic Brain Injury"                         "Bacterial meningitis"                           "HFD"                                            "Perturbation"                                  
# [33] "Photothrombotic_stroke"                         "Space_flight"                                   "AD;Anesthesia"                                  "AD;HFD"                                        
# [37] "ALS"                                            "Anesthesia"                                     "Dietary restriction"                            "HD"                                            
# [41] "hyperoxia"                                      "Maternal alcohol"                               "Schizophrenia"                                  "Spinal_cord_injury"                            
# [45] "AD;Spinal_cord_injury"                          "Cognitive_impairment"                           "Exercise"                                       "Fear conditioning"                             
# [49] "Postpartum;Stress"                              "PT_injury"                                      "SD"                                             "Social_dominants"                              
# [53] "Social_subordinates"                            "alcohol;AD"                                     "Cerebral_organoid"                              "EAE"                                           
# [57] "Epilepsy;TDI"                                   "Ischemia"                                       "MG_depletion;SDS"                               "Neuroinflammation"                             
# [61] "Postpartum"                                     "Rett_syndrome"                                  "SDS"                                            "Social_dominance"                              
# [65] "TDI"                                            "Tuberous sclerosis complex"                     "Venezuelan_equine_encephalitis_virus_infection" "AD;DHA"                                        
# [69] "AD;DHA;fructose"                                "AD;Erbb4_KO"                                    "AD;fructose"                                    "AD;NR"                                         
# [73] "AD;NR;fructose"                                 "Adoptive_transfer"                              "Cortical_stroke"                                "Erbb4_OE"                                      
# [77] "hiPSc_implantation"                             "Hypothermia"                                    "Hypoxia"                                        "Neurodegeneration"                             
# [81] "sensory deprived"                               "Sensory_deprivation"                            "Sepsis-associated encephalopathy"               "TBI;Hypothermia"                               
# [85] "TDII"                                           "AD;Stroke"                                      "AD;Traumatic brain injury"                      "AD;Traumatic brain injury;AAV_VEGFC"           
# [89] "APA_trained"                                    "Brain_injury"                                   "Cardiac arrest"                                 "deficits_in_anxiety_like_behavior"             
# [93] "Depression"                                     "Germ_free"                                      "Irradiation"                                    "MG_depletion;TBI"                              
# [97] "Neural injury"                                  "Pregnant"                                       "Sleep cycle disturbance"                        "Sugar"                                         
# [101] "Swim stress"                                    "Vascular dementia"                              "Viral_encephalitis"                             "Visual_deprivation"                            
# [105] "AD;AAV_VEGFC"                                   "AD;Exercise"                                    "AD;Hypoxia"                                     "AxD"                                           
# [109] "B_cell_deficiency"                              "BD"                                             "CD8a_depletion"                                 "Demyelination;MG_deletion"                     
# [113] "diabete"                                        "Excercise"                                      "Fetal_growth_restriction"                       "Glioma"                                        
# [117] "Gulf_war_illness"                               "GvHD"                                           "H2O2;Culture"                                   "HFD;stroke"                                    
# [121] "MG_deletion"                                    "mTBI"                                           "PD;BoNT/A"                                      "Sleepy"                                        
# [125] "Stimulant"                                         

corrected_name <- c("WT","Unknown","Alzheimer's disease","Cell culture",
                    "Epilepsy/Seizure","Stroke/Nerve injury","Epilepsy/Seizure","Memory",
                    "Stroke","Demyelination/Neurodegeneration","Social","Alcohol",
                    "Schizophrenia + Bipolar disorder","Stress/Stimulated","Cognitive/Intellectual impairment","Other",
                    "Post mortem","Brain_calcification","Memory","Parkinson's disease",
                    "Gene pertubation","Stress/Stimulated","Diet/Water restriction","Autism spectrum disorder",
                    "Down syndrome","Immunodeficiency","Microglia deletion","Stroke/Nerve injury",
                    "Stroke/Nerve injury","Infection","Diet","Stroke/Nerve injury",
                    "Other","Alzheimer's disease + Anesthesia","Alzheimer's disease + Diet","Gene pertubation","Amyotrophic lateral sclerosis",
                    "Anesthesia","Diet/Water restriction","Huntington's disease","Hyperoxia/Hypoxia",
                    "Alcohol","Schizophrenia","Stroke/Nerve injury","Alzheimer's disease + Stroke/Nerve injury",
                    "Cognitive/Intellectual impairment","Exercise","Memory","Postpartum/Pregnant + Stress/Stimulated",
                    "Stroke/Nerve injury","Sleep deprivation","Social","Social",
                    "Alzheimer's disease + Alcohol","Cell culture","Demyelination/Neurodegeneration","Epilepsy/Seizure + Other",
                    "Stroke/Nerve injury","Microglia deletion + Stress/Stimulated","Neuroinflammation","Postpartum/Pregnant",
                    "Rett syndrome","Stress/Stimulated","Social","Unknown",
                    "Disease","Infection","Alzheimer's disease + Diet","Alzheimer's disease + Diet",
                    "Alzheimer's disease + Gene_perturnation","Alzheimer's disease + Diet","Alzheimer's disease + Diet","Alzheimer's disease + Diet",
                    "Implantation","Stroke/Nerve injury","Gene pertubation","Implantation",
                    "Hypothermia","Hyperoxia/Hypoxia","Demyelination/Neurodegeneration","Sensory deprivation",
                    "Sensory deprivation","Disease","Stroke/Nerve injury + Hypothermia","Unknown",
                    "Alzheimer's disease + Stroke/Nerve injury","Alzheimer's disease + Stroke/Nerve injury","Alzheimer's disease + Stroke/Nerve injury + Other","Other",
                    "Stroke/Nerve injury","Cardiac arrest","Other","Depression",
                    "Germ free","Irradiation","Microglia deletion + Stroke/Nerve injury","Stroke/Nerve injury",
                    "Postpartum/Pregnant","Sleep disturbance","Diet","Stress/Stimulated",
                    "Dementia","Infection","Sensory deprivation","Alzheimer's disease + Gene_perturbation",
                    "Alzheimer's disease + Exercise","Alzheimer's disease + Hyperoxia/Hypoxia","Alexander's disease","Immunodeficiency",
                    "Bipolar disorder","Immunodeficiency","Demyelination/Neurodegeneration + Microglia deletion","Diabete",
                    "Exercise","Growth restriction","Tumor/Glioma","Disease",
                    "Disease","Cell culture","Diet + Stroke/Nerve injury","Microglia deletion",
                    "Stroke/Nerve injury","Parkinson's disease + Toxin","Sleepy","Stress/Stimulated")
model_tbl <- -sort(-table(annotated_model$Model))
names(model_tbl) <- corrected_name
model_df <- as.data.frame(model_tbl) |> group_by(Var1) %>% summarise(n = sum(Freq))

write.csv(model_df, paste0("data/figure_data/", sub.project, "/4_annotated_CTX_HIP_model.csv"), row.names = F)


annotated_treat <- d3 %>% filter(!(GSM %in% d4$GSM)) %>% group_by(GSM) %>% filter(!duplicated(UBERON_ID))
-sort(-table(annotated_treat$Treatment)) |> names()
# [1] "Unknown"                                                                   "none"                                                                      "Tamoxifen"                                                                
# [4] "ad_lib"                                                                    "unknown"                                                                   "In utero lentiviral injection; Purterb-seq"                               
# [7] "SBARRO"                                                                    "Vehicle"                                                                   "alcohol"                                                                  
# [10] "Kainic acid"                                                               "Scopolamine;pilocarpine;diazepam"                                          "CPZ;Saline"                                                               
# [13] "Scopolamine;diazepam"                                                      "HFD"                                                                       "IgG"                                                                      
# [16] "AAV_pooled_22q11.2_sgRNA"                                                  "Closed skull cortical impact"                                              "Doxycycline;AAV-cfos-tTA;AAV-TRE-H2B-GFP;contextual fear conditioning"    
# [19] "LFP_measurement;FIT"                                                       "poly(I:C)"                                                                 "sensory stimulated"                                                       
# [22] "hT2AB"                                                                     "Spinal_cord_injury"                                                        "Culture"                                                                  
# [25] "Social_hierarchy"                                                          "AAV-SCH9-hypPB and gRNA library injected into lateral ventricle at E14.5"  "Chronic_restraint"                                                        
# [28] "Kainic_acid"                                                               "laerning;AAV_hSyn_CAMPARI"                                                 "SNI"                                                                      
# [31] "Traumatic Brain Injury"                                                    "AKT_inhibitior"                                                            "cGAS_inhibitor"                                                           
# [34] "DMXAA"                                                                     "Learning;Tamoxifen"                                                        "NMEC"                                                                     
# [37] "PCB"                                                                       "Social"                                                                    "Space_flight"                                                             
# [40] "TDI"                                                                       "HMGB1_inhibitors"                                                          "Isofluran"                                                                
# [43] "MCAO"                                                                      "Bumetanide"                                                                "Chronic_restraint;Acute_restraint"                                        
# [46] "Complex paradim"                                                           "EAE"                                                                       "Exercise"                                                                 
# [49] "hyperoxia"                                                                 "Ketogenic_diets"                                                           "Maternal alcohol"                                                         
# [52] "Placebo"                                                                   "Sevoflurane"                                                               "Water restriction"                                                        
# [55] "Water restriction; Motor training"                                         "iMPs"                                                                      "LV_GFP;Culture"                                                           
# [58] "Postpartum;Stress"                                                         "PT_injury"                                                                 "AAV_iβARK"                                                                
# [61] "ABX"                                                                       "Ancrod;Photothrombotic_stroke"                                             "Antibiotic_cocktail"                                                      
# [64] "BCAS"                                                                      "Cardiac arrest induced with potassium chloride"                            "Control Diet;SDS"                                                         
# [67] "Corticosterone"                                                            "dMCAO, d28"                                                                "dMCAO, d7"                                                                
# [70] "E.coli_mono_colonized"                                                     "Fos_negative;EPM_exposure"                                                 "Fos_positive;EPM_exposure"                                                
# [73] "Germ_free"                                                                 "Ketamine"                                                                  "Long-term dietary restriction"                                            
# [76] "LPS;Tamoxifen"                                                             "Methamphetamine"                                                           "PLX Diet;SDS"                                                             
# [79] "postmortem incubation 56 h at 25°C"                                        "Postpartum"                                                                "R848"                                                                     
# [82] "Saline;Photothrombotic_stroke"                                             "SD"                                                                        "TBI"                                                                      
# [85] "transient brain ischemia"                                                  "USCs treatment"                                                            "Venezuelan_equine_encephalitis_virus"                                     
# [88] "20_plex;single_scQers;SYFP"                                                "20_plexIndividual"                                                         "AAV_CaMKIIα_Erbb4"                                                        
# [91] "AAV_CaMKIIα_SaCas9;sgErbb4"                                                "AAV_hSyn_DIO_tdTomato"                                                     "Acute dietary restriction"                                                
# [94] "air"                                                                       "cecal ligation and puncture"                                               "Coiled-coil NfL"                                                          
# [97] "Control"                                                                   "Cortical_stroke"                                                           "Culture;Control"                                                          
# [100] "Culture;Sevoflurane"                                                       "DHA"                                                                       "DHA;fructose"                                                             
# [103] "dMCAO, d14"                                                                "dMCAO, d3"                                                                 "Flash_tag"                                                                
# [106] "fructose"                                                                  "Full length NfL"                                                           "HDACi;Fear conditioning"                                                  
# [109] "Hypoxia"                                                                   "KYL"                                                                       "LPS;Saline"                                                               
# [112] "MGS"                                                                       "NR"                                                                        "NR;fructose"                                                              
# [115] "PBS;Sound_visual_stimuli"                                                  "postmortem incubation 24 h at 25°C"                                        "postmortem incubation 36 h at 25°C"                                       
# [118] "postmortem incubation 48 h at 25°C"                                        "R-4APA"                                                                    "S-2MeGlu"                                                                 
# [121] "sensory deprived"                                                          "sevoflurane"                                                               "Sham;Hypothermia"                                                         
# [124] "TBI;Hypothermia"                                                           "Unilateral_partial_whisker_cauterization"                                  "Vehicle;Fear conditioning"                                                
# [127] "2,5-dimethoxy-4-iodoamphetamine"                                           "2VO"                                                                       "6_plexIndividual"                                                         
# [130] "AAV_CaMKII_Cre"                                                            "AAV_GfaABC1D_Cre"                                                          "AAV_GfaABC1D_Cre;Dark_reared"                                             
# [133] "AAV_GfaABC1D_ΔCre;Dark_reared"                                             "AAV_GFAP_CCN1"                                                             "AAV_GFAP_hM3D;CNO"                                                        
# [136] "AAV_GFAP_hM3D;Saccharin"                                                   "AAV_Syn_Cre"                                                               "AAV-SCH9-hypPB and tdTomato-KASH injected into lateral ventricle at E14.5"
# [139] "AH;HFD;STZ"                                                                "APA_trained;tamoxifen"                                                     "bilateral carotid artery stenosis"                                        
# [142] "BTK_inhibitor"                                                             "Conventionally_raised"                                                     "Cortical brain injury"                                                    
# [145] "Corticosterone;Saline"                                                     "Crotonate;sub-threshold SOR"                                               "Diphtheria toxin"                                                         
# [148] "Fear_conditioning"                                                         "GPLD1 overexpression"                                                      "HF"                                                                       
# [151] "Irradiation"                                                               "LPS"                                                                       "Maternal_postpartum_wheel_running;Group_house"                            
# [154] "MF"                                                                        "NE"                                                                        "NE;Home_cage"                                                             
# [157] "Novel_environment_exposure"                                                "optpTrkB stimulatin"                                                       "PLX5622"                                                                  
# [160] "pregnant_E13.5"                                                            "rAAV_H2B_mGreenLantern;rAAV_Sox11"                                         "RH;HFD;STZ"                                                               
# [163] "Risperidone"                                                               "saline"                                                                    "Saline;sub-threshold SOR"                                                 
# [166] "Sedentary_mother;Group_house"                                              "Setd1a CRISPR-Cas9"                                                        "sleep cycle disturbance"                                                  
# [169] "Stab_wound;Vehicle"                                                        "Swim stress"                                                               "Tamoxifen and VEGF/ASV"                                                   
# [172] "Tamoxifen;ET-1/L-NAME"                                                     "Tamoxifen;Physical injury"                                                 "TBI;PLX5622"                                                              
# [175] "TBI;Vehicle"                                                               "TIMP2"                                                                     "TNAP inhibitor SBI-425"                                                   
# [178] "Traumatic brain injury;AAV_GFP"                                            "Traumatic brain injury;AAV_VEGFC"                                          "VSV_intranasal"                                                           
# [181] "WNV"                                                                       "8% O2 for 5 hours"                                                         "AAV_CaMKII_Cre;AAV_CAG_Flex_GCaMP6f"                                      
# [184] "AAV_TIGRi_Hopx;tamoxifen"                                                  "AAV-CD47"                                                                  "AAV-SCH9-hypPB and gRNA library injected"                                 
# [187] "AAV8-hSyn-FLAG-SIK3(Ex13del)"                                              "AAV9/JeT-SLC6A1"                                                           "anesthesia and exploratory laparotomy"                                    
# [190] "Anti_CD8a_antibody"                                                        "C5_contusion;rAAV_H2B_mGreenLantern"                                       "C5_contusion;rAAV2_Sox11_H2B_mGreenLantern"                               
# [193] "CNS_GvHD_induction"                                                        "Control_diet;dMCAO_surgery"                                                "CPZ;XPro1595"                                                             
# [196] "CPZ;XPro1596"                                                              "CPZ;XPro1597"                                                              "CPZ;XPro1598"                                                             
# [199] "CPZ;XPro1599"                                                              "CPZ;XPro1600"                                                              "CPZ;XPro1601"                                                             
# [202] "CPZ;XPro1602"                                                              "CPZ;XPro1603"                                                              "CPZ;XPro1604"                                                             
# [205] "CPZ;XPro1605"                                                              "CPZ;XPro1606"                                                              "CPZ;XPro1607"                                                             
# [208] "CPZ;XPro1608"                                                              "CPZ;XPro1609"                                                              "CSF1R_inhibitor"                                                          
# [211] "dMCAO;anti_VCAM1_antibody"                                                 "dMCAO;anti_VLA4_antibody"                                                  "dMCAO;Isotype_antibody"                                                   
# [214] "Doxorubicin"                                                               "Doxorubicin;ACY-1083"                                                      "Doxycycline"                                                              
# [217] "Doxycycline;AAV-RAM-d2TTA::TRE-NLS-mKate2-WPRE"                            "EGF;FGF;4OHT"                                                              "excercise"                                                                
# [220] "Fetal_growth_restriction"                                                  "FlashTag"                                                                  "forced swimming test"                                                     
# [223] "GL261_IDH_WT_glioma_implantation"                                          "GW_chemicals"                                                              "H2O2;Culture"                                                             
# [226] "HFD;dMCAO_surgery"                                                         "HFD;sham"                                                                  "hiPSc_APOE_KO_implantation"                                               
# [229] "hiPSc_APOE3_implantation"                                                  "hiPSc_APOE4_implantation"                                                  "LPS;CSF1R_inhibitor"                                                      
# [232] "MPTP;probenecid"                                                           "MPTP;probenecid;BoNT/A"                                                    "mTBI"                                                                     
# [235] "p6NST90-hUb-mNGFR-T2A-mCherry-Lv16"                                        "Pilocarpine"                                                               "PLX5622;Tamoxifen"                                                        
# [238] "rAAV2_Sox11_H2B_mGreenLantern"                                             "Sham;AAV_VEGFC"                                                            "Sleep deprivation"                                                        
# [241] "tamoxifen"                                                                 "TBI;IMP"                                                                   "TBI;Saline"                                                               
# [244] "transfer_of_ptx_treated_aged_CD8+_T_cells"                                 "transfer_of_vehicle_treated_aged_CD8+_T_cells"                             "transfer_of_vehicle_treated_young_CD8+_T_cells"                           
# [247] "Zika virus"                                                                                                                                                                    

# organize treatment labels

treat_map <- c(
  "cecal ligation and puncture" = "Injury", "bilateral carotid artery stenosis" = "Pharmacological","transient brain ischemia" = "Injury",
  
  "Unknown" = "None", "unknown" = "None", "none" = "None", "None" = "None", "ad_lib" = "None","Nulliparous" = "None",
  "Home_cage" = "None","Group house" = "None","Single house" = "None","SPF" = "None","Conventionally_raised" = "None",
  "Vascular_enrichment" = "None","postmortem incubation 0 h at 25°C" = "None",
  
  "Control" = "Control","control" = "Control","Ctrl" = "Control","Mock" = "Control","Na√Øve" = "Control",
  "Sham" = "Control","sham operation" = "Control","No injury control" = "Control","Control_diet;sham" = "Control",
  "Placebo" = "Control","air" = "Control","IgG" = "Control","IgG2b_isotype_control" = "Control","inactive H133N GPLD1 overexpression" = "Control",
  "Vehicle" = "Control","Saline" = "Control","saline" = "Control","PBS" = "Control","aCSF" = "Control","Oil" = "Control","BCD;Saline" = "Control", "Vehicle" = "Control",
  "AAV_CaMKIIα_SaCas9;non_targeting_sgRNA" = "Control","AAV_hSyn_SH_control_gRNA" = "Control","Control_lenti_virus" = "Control","AAV_GfaABC1D_ΔCre" = "Control",
  "AAV_GfaABC1D_ΔCre;Dark_reared" = "Control","AAV-SCH9-hypPB and tdTomato-KASH injected into lateral ventricle at E14.5" = "Control","AAV-STOP" = "Control",
  "Scrambled_antagomiR" = "Control","Scrambled_mimic" = "Control","AAV_GFAP_hM3D;Saccharin" = "Control",
  
  "Postpartum" = "Postpartum", "pregnant_E13.5" = "Pregnant",
  
  "postmortem incubation 24 h at 25°C" = "Postmortem","postmortem incubation 36 h at 25°C" = "Postmortem","postmortem incubation 48 h at 25°C" = "Postmortem","postmortem incubation 56 h at 25°C" = "Postmortem",
  
  "Culture" = "Culture","Culture;Control" = "Culture",
  
  "20_plexIndividual" = "Gene perturbation","20_plex;single_scQers" = "Gene perturbation","20_plex;single_scQers;SYFP" = "Gene perturbation","6_plexIndividual" = "Gene perturbation",
  "4sU" = "Tag","Flash_tag" = "Tag","FlashTag" = "Tag","Spatial_tag" = "Tag","hSyn1_SYFP2_H2B;SYFP" = "Tag","hSyn1_SYFP2_H2B" = "Tag","AAV_HAtag" = "Tag",
  
  "Human Tau administration" = "Tau", "AAV-Tau" = "Tau",
  
  "Tamoxifen" = "Tamoxifen","tamoxifen" = "Tamoxifen", "Naive;Tamoxifen" = "Tamoxifen","Untrained;tamoxifen" = "Tamoxifen","Tamoxifen and VEGF/ASV" = "Tamoxifen + Protein treatment","TDI" = "Protein_treatment",
  
  "AAV_CaMKII_Cre;AAV_CAG_Flex_GCaMP6f" = "Viral_Cre + Viral_reporter","AAV_CaMKII_Cre" = "Viral_Cre","AAV_GfaABC1D_Cre" = "Viral_Cre","AAV_GfaABC1D_Cre;Dark_reared" = "Viral_Cre + DD","AAV_Syn_Cre" = "Viral_Cre",
  
  "Rabies" = "Viral_tracing", "monosynaptic rabies tracing" = "Viral_tracing", "SBARRO" = "Viral_tracing", "AAV_retrograde" = "Viral_tracing", "AAVrg_Cre;DMS" = "Viral_tracing","rAAV_H2B_mGreenLantern" = "Viral_tracing",
  "rAAV_H2B_mGreenLantern;rAAV_Malat_barcode" = "Viral_tracing + Tag",
  
  "AAVrg_Cre;MD" = "Viral_tracing", "STICR_lentivirus" = "Viral_tracing","rAAV_GFP" = "Viral_tracing","rAAV-EGFP-BARCODE" = "Tag","AAV_PHP.eB_EF1α_RPS2_STAMP" = "Tag",
  
  "AAV_EGFP" = "Viral_reporter","AAV_mCherry" = "Viral_reporter","AAV-mCherry" = "Viral_reporter","AAV-EYFP" = "Viral_reporter","AAV_Syn_GFP" = "Viral_reporter","AAV_hSyn_DIO_tdTomato" = "Viral_reporter",
  "AAV_GFAP_tdTomato" = "Viral_reporter","AAV_CaMKII_GFaMP6f" = "Viral_reporter","LV_GFP;Culture" = "Viral_reporter + Culture","p6NST90-hUb-mCherry-Lv13" = "Viral_reporter",
  "p6NST90-hUb-mNGFR-T2A-mCherry-Lv16" = "Viral_reporter","Sham;AAV_GFP" = "Viral_reporter",
  
  "In utero lentiviral injection; Purterb-seq" = "Viral_perturbation","AAV_pooled_22q11.2_sgRNA" = "Viral_perturbation","AAV-SCH9-hypPB and gRNA library injected into lateral ventricle at E14.5" = "Viral_perturbation",
  "AAV-SCH9-hypPB and gRNA library injected" = "Viral_perturbation","AAV_CaMKIIα_Erbb4" = "Viral_perturbation","AAV_CaMKIIα_SaCas9;sgErbb4" = "Viral_perturbation","AAV_GFAP_CCN1" = "Viral_perturbation",
  "AAV_iβARK" = "Viral_perturbation","AAV-CD47" = "Viral_perturbation","AAV8-hSyn-FLAG-SIK3(Ex13del)" = "Viral_perturbation","AAV9/JeT-SLC6A1" = "Viral_perturbation","Sham;AAV_VEGFC" = "Viral_perturbation",
  "rAAV_H2B_mGreenLantern;rAAV_Sox11" = "Viral_perturbation","rAAV2_Sox11_H2B_mGreenLantern" = "Viral_perturbation",
  
  "AAV_GFAP_hM3D;CNO" = "Chemogenetic/Optogenetic activation","optpTrkB stimulatin" = "Chemogenetic/Optogenetic activation",
  
  "Doxycycline;AAV-cfos-tTA;AAV-TRE-H2B-GFP;contextual fear conditioning" = "Fear conditioning",
  "Doxycycline;AAV-RAM-d2TTA::TRE-NLS-mKate2-WPRE" = "Fear conditioning", "AAV_TIGRi_Hopx;tamoxifen" = "Fear conditioning", "Fear_conditioning" = "Fear conditioning","Vehicle;Fear conditioning" = "Fear conditioning",
  
  "Setd1a CRISPR-Cas9" = "Genetic_perturbation","IUE for STARR-seq plasmids" = "Genetic_perturbation","GPLD1 overexpression" = "Genetic_perturbation",
  
  "EGF;FGF;4OHT" = "Protein_treatment + Tamoxifen","Coiled-coil NfL" = "Protein_treatment","Full length NfL" = "Protein_treatment","TIMP2" = "Protein_treatment","Anti_CD8a_antibody" = "Protein_treatment",
  "Antibiotic_cocktail" = "Protein_treatment","hT2AB" = "Protein_treatment",
  
  "AKT_inhibitior" = "Pharmacological","cGAS_inhibitor" = "Pharmacological","HMGB1_inhibitors" = "Pharmacological","Bumetanide" = "Pharmacological","Corticosterone" = "Pharmacological",
  "Corticosterone;Saline" = "Pharmacological","Ketamine" = "Pharmacological","Methamphetamine" = "Pharmacological","Risperidone" = "Pharmacological","R-4APA" = "Pharmacological",
  "S-2MeGlu" = "Pharmacological","2,5-dimethoxy-4-iodoamphetamine" = "Pharmacological","Doxorubicin" = "Pharmacological","Doxorubicin;ACY-1083" = "Pharmacological","Doxycycline" = "Pharmacological",
  "TNAP inhibitor SBI-425" = "Pharmacological","HDACi;Fear conditioning" = "Pharmacological","Crotonate;sub-threshold SOR" = "Pharmacological","GW_chemicals" = "Pharmacological",
  
  "PLX5622" = "Pharmacological","CSF1R_inhibitor" = "Pharmacological","PLX5622;Tamoxifen" = "Pharmacological + Tamoxifen","BTK_inhibitor" = "Pharmacological",
  
  "poly(I:C)" = "Pharmacological","DMXAA" = "Pharmacological","LPS" = "Pharmacological","LPS;Saline" = "Pharmacological","LPS;Tamoxifen" = "Pharmacological + Tamoxifen","LPS;CSF1R_inhibitor" = "Pharmacological",
  "R848" = "Pharmacological","Kainic acid" = "Pharmacological","Kainic_acid" = "Pharmacological","Scopolamine;pilocarpine;diazepam" = "Pharmacological","Scopolamine;diazepam" = "Pharmacological",
  "Pilocarpine" = "Pharmacological","CPZ;Saline" = "Pharmacological","EAE" = "Pharmacological","CPZ;XPro1595" = "Pharmacological","CPZ;XPro1596" = "Pharmacological","CPZ;XPro1597" = "Pharmacological",
  "CPZ;XPro1598" = "Pharmacological","CPZ;XPro1599" = "Pharmacological","CPZ;XPro1600" = "Pharmacological","CPZ;XPro1601" = "Pharmacological","CPZ;XPro1602" = "Pharmacological","CPZ;XPro1603" = "Pharmacological",
  "CPZ;XPro1604" = "Pharmacological","CPZ;XPro1605" = "Pharmacological","CPZ;XPro1606" = "Pharmacological","CPZ;XPro1607" = "Pharmacological","CPZ;XPro1608" = "Pharmacological","CPZ;XPro1609" = "Pharmacological",
  
  "MCAO" = "Pharmacological","BCAS" = "Pharmacological","2VO" = "Pharmacological","dMCAO, d3" = "Pharmacological","dMCAO, d7" = "Pharmacological","dMCAO, d14" = "Pharmacological","dMCAO, d28" = "Pharmacological",
  
  "Control_diet;dMCAO_surgery" = "Pharmacological","HFD;dMCAO_surgery" = "Pharmacological","H2O2;Culture" = "Pharmacological + Culture",
  "dMCAO;anti_VCAM1_antibody" = "Pharmacological + Protein_treatment","dMCAO;anti_VLA4_antibody" = "Pharmacological + Protein_treatment","dMCAO;Isotype_antibody" = "Pharmacological","Cardiac arrest induced with potassium chloride" = "Pharmacological",
  
  "Ancrod;Photothrombotic_stroke" = "Pharmacological + Injury","Saline;Photothrombotic_stroke" = "Injury","Cortical_stroke" = "Injury","Closed skull cortical impact" = "Injury","Traumatic Brain Injury" = "Injury",
  "TBI" = "Injury","mTBI" = "Injury","Cortical brain injury" = "Injury","TBI;Hypothermia" = "Injury","TBI;PLX5622" = "Injury","TBI;Vehicle" = "Injury","TBI;Saline" = "Injury","TBI;IMP" = "Injury","Traumatic brain injury;AAV_GFP" = "Injury",
  "Traumatic brain injury;AAV_VEGFC" = "Injury","Spinal_cord_injury" = "Injury","C5_contusion;rAAV_H2B_mGreenLantern" = "Injury","C5_contusion;rAAV2_Sox11_H2B_mGreenLantern" = "Injury","SNI" = "Injury",
  "Stab_wound;Vehicle" = "Injury","Tamoxifen;Physical injury" = "Tamoxifen + Injury","Irradiation" = "Irradiation","Unilateral_partial_whisker_cauterization" = "Injury",
  
  "Hypoxia" = "Hyperoxia/Hypoxia","8% O2 for 5 hours" = "Hyperoxia/Hypoxia","hyperoxia" = "Hyperoxia/Hypoxia","Sham;Hypothermia" = "Hypothermia",
  
  "Isofluran" = "Anesthesia","Sevoflurane" = "Anesthesia","sevoflurane" = "Anesthesia","Culture;Sevoflurane" = "Anesthesia","anesthesia and exploratory laparotomy" = "Anesthesia",
  
  "HFD" = "Diet","Ketogenic_diets" = "Diet","Long-term dietary restriction" = "Diet","Acute dietary restriction" = "Diet","DHA" = "Diet","DHA;fructose" = "Diet","fructose" = "Diet","NR" = "Diet","NR;fructose" = "Diet","MF" = "Diet","HF" = "Diet","HFD;sham" = "Diet",
  "AH;HFD;STZ" = "Diet","RH;HFD;STZ" = "Diet","Water restriction" = "Diet/Water restriction",
  
  "Chronic_restraint" = "Stress/Stimulated","Chronic_restraint;Acute_restraint" = "Stress/Stimulated","Postpartum;Stress" = "Stress/Stimulated","Swim stress" = "Stress/Stimulated",
  "Control Diet;SDS" = "Stress/Stimulated","PLX Diet;SDS" = "Stress/Stimulated","forced swimming test" = "Stress/Stimulated","sensory stimulated" = "Stress/Stimulated",
  "Fos_negative;EPM_exposure" = "Stress/Stimulated","Fos_positive;EPM_exposure" = "Stress/Stimulated","PBS;Sound_visual_stimuli" = "Stress/Stimulated",
  
  "Novel_environment_exposure" = "Behavior","Complex paradim" = "Behavior","APA_trained;tamoxifen" = "Behavior + Tamoxifen","Saline;sub-threshold SOR" = "Behavior","LFP_measurement;FIT" = "Social",
  "NE" = "Behavior","NE;Home_cage" = "Behavior", "Social_hierarchy" = "Social","Social" = "Social","Water restriction; Motor training" = "Behavior + Diet/Water restriction",
  
  "sensory deprived" = "Sensory deprivation","PT_injury" = "Injury","Tamoxifen;ET-1/L-NAME" = "Injury",
  
  "Learning;Tamoxifen" = "Learning","laerning;AAV_hSyn_CAMPARI" = "Learning + AAV_reporter",
  
  "Exercise" = "Exercise","excercise" = "Exercise","Maternal_postpartum_wheel_running;Group_house" = "Exercise","Sedentary_mother;Group_house" = "Exercise",
  "Sleep deprivation" = "Sleep manipulation","sleep cycle disturbance" = "Sleep manipulation","SD" = "Sleep manipulation",
  
  "ABX" = "Germ-related","E.coli_mono_colonized" = "Germ-related","Germ_free" = "Germ-related","iMPs" = "Implantation",
  
  "Venezuelan_equine_encephalitis_virus" = "Infection","VSV_intranasal" = "Infection","WNV" = "Infection","Zika virus" = "Infection","NMEC" = "Infection",
  
  "transfer_of_ptx_treated_aged_CD8+_T_cells" = "Implantation","transfer_of_vehicle_treated_aged_CD8+_T_cells" = "Implantation","transfer_of_vehicle_treated_young_CD8+_T_cells" = "Implantation",
  "GL261_IDH_WT_glioma_implantation" = "Implantation","hiPSc_APOE_KO_implantation" = "Implantation","hiPSc_APOE3_implantation" = "Implantation","hiPSc_APOE4_implantation" = "Implantation","USCs treatment" = "Implantation",
  
  "CNS_GvHD_induction" = "Disease","alcohol" = "Alcohol","Maternal alcohol" = "Alcohol","PCB" = "Alcohol","Space_flight" = "Space flight","Fetal_growth_restriction" = "Growth restriction",
  
  "Diphtheria toxin" = "Toxin","MPTP;probenecid" = "Pharmscological","MPTP;probenecid;BoNT/A" = "Pharmscological + Toxin","KYL" = "Protein_treatment","MGS" = "Stress/Stimulated"
)

annotated_treat$Treatment_std <- treat_map[annotated_treat$Treatment]
treat_df <- as.data.frame(table(annotated_treat$Treatment_std))
write.csv(treat_df, paste0("data/figure_data/", sub.project, "/4_annotated_treatment.csv"), row.names = F)
