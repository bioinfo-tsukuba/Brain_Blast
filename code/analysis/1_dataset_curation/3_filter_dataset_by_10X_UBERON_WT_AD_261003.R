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
STEP <- 3

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))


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
  read.csv("data/original_data/1_dataset_curation/manually_annotated_data/3_annotated_results_260930.csv")[,colns]
)
d1 <- d1[!duplicated(d1$GSM), ]
d1 <- subset(d1, GSM %in% d1_mouse_gsms)

write.csv(d1, paste0("data/processed_data/", sub.project, "/", STEP, "_1_all_mouse_261003.csv"), row.names = F)


## 10X sc/sn or not
d2 <- subset(d1, Platform == "10X")
d2_10x_gsms <- unique(d2$GSM)
d2_10x_gses <- unique(d2$GSE)


## (cortex or hippocampus) or not

uberons <- unlist(lapply(strsplit(d1$UBERON_ID, ";"), unlist))

# ont_full <- fromJSON(paste0("data/original_data/", "0_uberon-full_250428.json")) # download from http://obophenotype.github.io/uberon/current_release/
# ont_nervous <- fromJSON(paste0("data/original_data/", "0_nervous-minimal_250428.json")) # download from http://obophenotype.github.io/uberon/current_release/
# 
# nervous_uberon <- ont_nervous[["graphs"]][["nodes"]][[1]][["id"]][grepl("UBERON", ont_nervous[["graphs"]][["nodes"]][[1]][["id"]])]
# 
# ont_full_edge <- ont_full[["graphs"]][["edges"]][[1]]
# ont_full_edge$pred[ont_full_edge$pred != "is_a"] <- ont_full[["graphs"]][["nodes"]][[1]][["lbl"]][match(
#   ont_full_edge$pred[ont_full_edge$pred != "is_a"], ont_full[["graphs"]][["nodes"]][[1]][["id"]]
# )]
# ont_full[["graphs"]][["edges"]][[1]] <- subset(ont_full_edge, sub %in% nervous_uberon & obj %in% nervous_uberon)
# ont_full[["graphs"]][["nodes"]][[1]] <- subset(ont_full[["graphs"]][["nodes"]][[1]], id %in% nervous_uberon)
# 
# saveRDS(ont_full, paste0("data/processed_data/", STEP, "_nervous-minimal_250428.rds"))

ont <- readRDS(paste0("data/processed_data/", sub.project,"/", STEP, "_nervous-minimal_250428.rds"))

# edge <- ont[["graphs"]][["edges"]][[1]][, 1:3]
# edge <- edge[!duplicated(edge$pred), ]
# write.csv(edge, paste0("data/processed_data/", sub.project, "/", STEP, "_pred_relationship.csv")) # to create data/original_data/1_dataset_curation/0_UBERON_pred_relationship_checked.csv

relationship <- read.csv(paste0("data/original_data/", sub.project, "/0_UBERON_pred_relationship_checked.csv"))
relationship <- subset(relationship, !is.na(Manual_check))

node_edge_df <- get_graph(ont, uberons, root_node = "UBERON:0000956")

node_edge_df$Mesoregion <- "Hippocampus"
node_edge_df$Mesoregion[grepl("area", node_edge_df$Label) | grepl("cortex", node_edge_df$Label)] <- "Cortex"
node_edge_df$Mesoregion[node_edge_df$Label == "retrosplenial region"] <- "Cortex"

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


## (WT or AD) or not
d4 <- subset(d3, Model %in% c("WT", "AD"))
d4_WA_gsms <- unique(d4$GSM)
d4_WA_gses <- unique(d4$GSE)

# organize genotype labels
geno_map <- c(
  "Unknown" = "WT",
  "non_phenotypic_mutant" = "WT",
  
  # capitalization
  "5XFAD" = "5xFAD",
  "ApoE4_KI" = "APOE4_KI",
  
  # App NL-G-F notation
  "App_NL-G-F" = "AppNL-G-F",
  "APPNL-G-F" = "AppNL-G-F",
  
  # APOE capitalization in combinations
  "APP;ApoE3_KI" = "APP;APOE3_KI",
  "APP;ApoE4_KI" = "APP;APOE4_KI",
  "P301S;ApoE4_KI" = "MAPT_P301S;APOE4_KI",
  "P301S;ApoE4_KI;TREM2_KO" = "MAPT_P301S;APOE4_KI;TREM2_KO",
  
  # same components, different order
  "APOE4_KI;P301S" = "P301S;APOE4_KI",
  "APP/PS1" = "APP;PS1",
  "Tau;PS2;APP" = "TauPS2APP",
  
  # combination capitalization
  "5XFAD;PS19" = "5xFAD;PS19",
  "P301L" = "MAPT_P301L",
  "P301S" = "MAPT_P301S",
  "PS2;APP;P301L"            = "PS2;APP;MAPT_P301L",
  "PS2;APP;P301L;TREM2_KO"   = "PS2;APP;MAPT_P301L;TREM2_KO",
  "P301S;hTREM2_R47H_KI"     = "MAPT_P301S;hTREM2_R47H_KI",
  "P301S;APOE4_KI;TREM2_KO"  = "MAPT_P301S;APOE4_KI;TREM2_KO",
  "P301S;APOE4_KI"           = "MAPT_P301S;APOE4_KI",
  "P301S;APOE3_KI"           = "MAPT_P301S;APOE3_KI"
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


# organize treatment labels
treat_map <- c(
  # unknown / none
  "unknown" = "None",
  "Unknown" = "None",
  "none"    = "None",
  "None"    = "None",
  "ad_lib" = "None",
  "Home_cage" = "None",
  "Group house"  = "None",
  "Single house" = "None",
  "SPF" = "None",
  "Nulliparous" = "None",
  
  # generic controls
  "Control" = "Control",
  "control" = "Control",
  "Ctrl"    = "Control",
  "Mock"    = "Control",
  "Na√Øve"  = "Control",
  "Sham"           = "Control",
  "sham operation" = "Control",
  "Control_diet;sham" = "Control",
  "No injury control" = "Control",
  "postmortem incubation 0 h at 25°C" = "Control",
  
  # vehicle controls
  "PBS"     = "Vehicle",
  "Vehicle" = "Vehicle",
  "saline"  = "Vehicle",
  "Saline"  = "Vehicle",
  "aCSF"    = "Vehicle",
  "Oil"     = "Vehicle",
  "IgG2b_isotype_control" = "Vehicle",
  "inactive H133N GPLD1 overexpression" = "Vehicle",
  
  # tau
  "Human Tau administration" = "Tau",
  "AAV-Tau"                  = "Tau",
  
  # tamoxifen
  "Tamoxifen"       = "Tamoxifen",
  "Naive;Tamoxifen" = "Tamoxifen",
  "Untrained;tamoxifen" = "Tamoxifen",
  
  # tracing
  "Rabies"                       = "Viral_tracing",
  "monosynaptic rabies tracing"  = "Viral_tracing",
  "AAV_retrograde" = "Viral_tracing",
  
  "p6NST90-hUb-mCherry-Lv13" = "Viral_reporter",
  "AAV_CaMKIIα_SaCas9;non_targeting_sgRNA" = "Virus_other",
  "AAV_CaMKII_GFaMP6f" = "Virus_other"
)

d4$Treatment_std <- d4$Treatment

i <- d4$Treatment %in% names(treat_map)
d4$Treatment_std[i] <- treat_map[d4$Treatment[i]]

x <- d4$Treatment

# AAV + Cre
i <- grepl("AAV.*Cre", x, ignore.case = TRUE)
d4$Treatment_std[i] <- "AAV_Cre"
i <- grepl("rAAV.*Cre|AAVrg.*Cre", x, ignore.case = TRUE)
d4$Treatment_std[i] <- "Viral_tracing"

# AAV reporters
i <- grepl(
  "AAV.*(GFP|EGFP|EYFP|mCherry|tdTomato|mGreenLantern)",
  x,
  ignore.case = TRUE
)
d4$Treatment_std[i] <- "Viral_reporter"

# exception: constructs containing Cre should remain AAV_Cre
i <- grepl("AAV.*Cre|rAAV.*Cre|AAVrg.*Cre", x, ignore.case = TRUE)
d4$Treatment_std[i] <- "Viral_Cre"


# AAV barcode / STAMP
i <- grepl("BARCODE|barcode|STAMP|Flash|HAtag|STARR|STICR", x, ignore.case = TRUE)
d4$Treatment_std[i] <- "Tag"

# generic AAV, only if not standardized above
i <- grepl("AAV", x, ignore.case = TRUE) &
  !grepl("^AAV_", d4$Treatment_std)
d4$Treatment_std[i] <- "Virus_other"

(-1 * table(d4$Treatment_std)) |> sort() * (-1)
# None        Control        Vehicle    Virus_other      Tamoxifen            Tag  Viral_tracing            Tau Viral_reporter 
# 1199            191             98             68             66             51             22              3              1 

(-1 * table(d4$Generalized_genotype_std)) |> sort() * (-1)
# WT                     5xFAD                  Reporter                  APOE4_KI                       Cre 
# 984                       186                        51                        50                        49 
# Cre;Reporter                WT_gene_KI                      PS19                      flox                MAPT_P301S 
# 41                        38                        36                        35                        35 
# Other       MAPT_P301S;APOE4_KI                       APP                APP;PS1_KI                  Cre;flox 
# 21                        14                        12                        12                        12 
# Cre;flox;Reporter                 TauPS2APP                   APP;PS1       MAPT_P301S;APOE3_KI                APP;PS1dE9 
# 12                        12                        11                        11                        10 
# PS2;APP              APP;APOE3_KI              APP;APOE4_KI         AppNL-G-F;MAPT_KI                    3xTgAD 
# 10                         6                         6                         6                         4 
# 5xFAD;PS19                 APPPS1-21             flox;Reporter MAPT_P301S;hTREM2_R47H_KI                 AppNL-G-F 
# 4                         4                         4                         4                         3 
# hTREM2_R47H_KI              J20;APOE4_KI                MAPT_P301L        PS2;APP;MAPT_P301L                     APP23 
# 3                         3                         3                         3                         2 
# J20            P301S;APOE4_KI 
# 1                         1 

write.csv(d4, paste0("data/processed_data/", sub.project, "/", STEP, "_2_10X_CH_WA_mouse_261003.csv"), row.names = F)


df <- data.frame(GSE = c(length(d0_all_gses), length(d1_mouse_gses), length(d2_10x_gses), length(d3_CH_gses), length(d4_WA_gses)),
                 GSM = c(length(d0_all_gsms), length(d1_mouse_gsms), length(d2_10x_gsms), length(d3_CH_gsms), length(d4_WA_gsms)),
                 Note = c("Curated", "Mouse", "10X", "CTX/HIP", "WT/AD"))
write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_filter_process_261003.csv"), row.names = F)



sankey_df <- d4[, c("GSE", "GSM", "Model", "Generalized_Genotype_std", "Mesoregion", "scsn", "Sex", "Age")]
write.csv(sankey_df, paste0("data/figure_data/", sub.project, "/", STEP, "_metadata_sanky_250518.csv"), row.names = F)


df <- curated_GSE_10X[, c("GSM", "Model", "Genotype", "Treatment")]
df$Remained <- df$GSM %in% curated_GSE_CTXHIP$GSM

sort(unique(df$Model))
df[df$Model == "alcohol", "Model"] <- "Alcohol"
df[df$Model == "alcohol;AD", "Model"] <- "Alcohol;AD"
df[df$Model == "Alzheimer's disease", "Model"] <- "AD"
df[df$Model == "Alzheimer's disease'", "Model"] <- "AD"
df[df$Model == "WT'", "Model"] <- "WT"
df[df$Model == "Microglia_deletion", "Model"] <- "MG_depletion"
df[df$Model == "Obesity'", "Model"] <- "Obesity"
df[df$Model == "High calory'", "Model"] <- "High calory"
df[df$Model == "Foxp1cKO", "Model"] <- "Unknown"
df[df$Model == "Fear_conditioning", "Model"] <- "Fear conditioning"

write.csv(df, paste0("data/figure_data/", sub.project, "/", STEP, "_model_genotype_treatment_250518.csv"), row.names = F)

