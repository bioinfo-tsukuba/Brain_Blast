library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)
# install.packages("devtools")
devtools::install_github("davidsjoberg/ggsankey")
3
library(ggsankey)


setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")
sub.project <- "1_dataset_curation"


# on April/30, as data grows, the datasets filtered also changes
# i should have prepare curated_GSE_GSM/1_checked_GSE_GSM.csv with version numbering...
df <- read.csv(paste0("data/figure_data/", sub.project, "/3_filter_process_250518.csv"))

values <- c(df$GSE[1], df$GSE[-nrow(df)] - df$GSE[-1], df$GSE[nrow(df)])
label <- c(paste("GSE", df$Note[1]), paste0("Non-", df$Note[2 : (nrow(df))]), "Remained")

SankeyArrow(values, label)

ggsave(paste0("figure/1_data_curation/", "3_GSE_count_WT_AD_Sankey_arrow_250518.pdf"),
       width = 5.8, height = 4.2)
ggsave(paste0("figure/1_data_curation/", "3_GSE_count_WT_AD_Sankey_arrow_250518.png"),
       width = 5.8, height = 4.2)



values <- c(df$GSM[1], df$GSM[-nrow(df)] - df$GSM[-1], df$GSM[nrow(df)])
label <- c(paste("GSM", df$Note[1]), paste0("Non-", df$Note[2 : (nrow(df))]), "Remained")

SankeyArrow(values, label, trans_log = T, force = T)

ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_Sankey_arrow_250518.pdf"),
       width = 7.4, height = 6.4)
ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_Sankey_arrow_250518.png"),
       width = 7.4, height = 6.4)




node_edge_df <- read.csv(paste0("data/figure_data/", sub.project, "/3_node_edge_target_UBERON_df_250518.csv"))
node_edge_df$Color <- c("lightblue", "orange")[match(node_edge_df$Mesoregion, c("Hippocampus", "Cortex"))]

# ログスケール用にCount列を作る
node_edge_df <- node_edge_df %>%
  mutate(logCount = log10(Count + 1))  # +1 でlog(0)防止

# グラフ作成（undirected）
g_tbl <- tbl_graph(
  nodes = node_edge_df %>% dplyr::select(ID, Label, Count, logCount),
  edges = node_edge_df %>% dplyr::select(from, to),
  directed = TRUE
)

# 描画
str_first_upper <- function(x) {
  str_c(str_to_upper(str_sub(x, 1, 1)), str_sub(x, 2))
}

set.seed(42)
ggraph(g_tbl) +
  geom_edge_fan(aes(), strength = 0.5, edge_width = 0.25, alpha = 0.6) +
  geom_node_point(aes(size = logCount), fill = node_edge_df$Color, color = "gray30", shape = 21) +
  scale_size_continuous(name = "Dataset #\n(log scale)", 
                        breaks = seq(0.5, 2.5, 0.5),
                        labels = round(10 ^ seq(0.5, 2.5, 0.5) - 1)) +
  geom_node_text(aes(label = str_first_upper(Label)), repel = TRUE, size = 3) +
  theme_void() +
  theme(legend.position = "right")

ggsave(paste0("figure/1_data_curation/", "3_UBERON_graph_250518.pdf"),
       width = 5.8, height = 5)
ggsave(paste0("figure/1_data_curation/", "3_UBERON_graph_250518.png"),
       width = 5.8, height = 5)


Mesoregion_df <- read.csv(paste0("data/figure_data/", sub.project, "/3_mesoregion_WTAD_250518.csv"))
Mesoregion_df <- rbind(Mesoregion_df, data.frame(Model = "AD", Mesoregion = "Cortex;Hippocampus", Count = 0))
Mesoregion_df$Mesoregion[Mesoregion_df$Mesoregion == "Cortex;Hippocampus"] <- "Cortex+\nHippocampus"
Mesoregion_df$Mesoregion <- factor(Mesoregion_df$Mesoregion, c("Cortex", "Cortex+\nHippocampus", "Hippocampus"))
Mesoregion_df$Model <- factor(Mesoregion_df$Model, levels = c("WT", "AD"))
ggplot(Mesoregion_df, aes(Mesoregion, Count, fill = Model)) + 
  geom_bar(stat = "identity", position = position_dodge2(preserve = "single")) +
  geom_text(aes(y = Count + 30, label = Count), position = position_dodge(width = 0.9)) +
  theme_minimal() + ylab("GSM #") + scale_fill_manual(values = c("#00bfc4", "#f8766d"))

ggsave(paste0("figure/1_data_curation/", "3_mesoregion_WTAD_bar_250518.pdf"),
       width = 4.5, height = 2.7)
ggsave(paste0("figure/1_data_curation/", "3_mesoregion_WTAD_bar_250518.png"),
       width = 4.5, height = 2.7)



sankey_df <- read.csv(paste0("data/figure_data/", sub.project, "/3_metadata_sanky_250518.csv"))
sankey_df$Age <- as.numeric(sankey_df$Age)
sankey_metadata(sankey_df, width = 0.3, Color_by = "Model", flow_alpha = 0.25, box_stroke_size = 0.1)
ggsave(paste0("figure/1_data_curation/", "3_metadata_sankey_250518.pdf"),
       width = 7.7, height = 4)
ggsave(paste0("figure/1_data_curation/", "3_metadata_sankey_250518.png"),
       width = 7.7, height = 4)

sankey_metadata(sankey_df, width = 0.3, Color_by = "Model", flow_alpha = 0.75, 
                box_stroke_size = 0.1, flow_size = 0.75, fill_color = NA,
                target_GSM = c("GSM4276911", "GSM6893342")) + 
  ggtitle("Sankey diagram for GSM4276911 (AD) and GSM6893342 (WT)")
ggsave(paste0("figure/1_data_curation/", "3_metadata_sankey_example_250518.pdf"),
       width = 7, height = 3.5)
ggsave(paste0("figure/1_data_curation/", "3_metadata_sankey_example_250518.png"),
       width = 7, height = 3.5)



metadata <- read.csv(paste0("data/original_data/1_dataset_curation/3_annotated_results_10X_CTX_HIP_WT_AD_250518.csv"))
metadata$Age <- as.numeric(metadata$Age)
metadata_summary <- metadata %>% group_by(Model, Sex) %>% summarise(n = length(GSM), Age = 110)

set.seed(42)
ggplot(metadata, aes(Sex, Age, fill = Model)) + geom_split_violin(alpha = 0.5, scale = "width") + 
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75), size = 0.1) +
  geom_text(aes(label = n), metadata_summary, position = position_dodge2(width = 0.8), size = 3) +
  theme_minimal() + coord_flip() + ylab("Age (weeks)") +
  scale_fill_manual(
    values = c("WT" = "#00bfc4", "AD" = "#f8766d"),
    breaks = c("WT", "AD")  # これが legend の順序を制御
  )
ggsave(paste0("figure/1_data_curation/", "3_metadata_age_sex_violin_250518.pdf"),
       width = 4.8, height = 2.8)
ggsave(paste0("figure/1_data_curation/", "3_metadata_age_sex_violin_250518.png"),
       width = 4.8, height = 2.8)

metadata_summary <- metadata %>% group_by(Model, scsn) %>% summarise(n = length(GSM))
metadata_summary$Model <- factor(metadata_summary$Model, levels = c("WT", "AD"))
ggplot(metadata_summary, aes(scsn, n, fill = Model)) + 
  geom_bar(stat = "identity", position = position_dodge2(preserve = "single")) +
  geom_text(aes(y = n + 30, label = n), position = position_dodge(width = 0.9), size = 3) +
  theme_minimal() + ylab("GSM #") + scale_y_continuous(breaks = seq(0, 500, 100)) +
  theme(panel.grid.minor.y = element_blank()) +
  scale_fill_manual(values = c("#00bfc4", "#f8766d"))
ggsave(paste0("figure/1_data_curation/", "3_metadata_scsn_bar_250518.pdf"),
       width = 2.7, height = 2.25)
ggsave(paste0("figure/1_data_curation/", "3_metadata_scsn_bar_250518.png"),
       width = 2.7, height = 2.25)




df <- read.csv(paste0("data/figure_data/", sub.project, "/3_model_genotype_treatment_250518.csv"))

model_summary <- df %>% group_by(Model, Remained) %>% summarise(n = length(Genotype)) %>%
  group_by(Model) %>% mutate(N = sum(n))
model_summary$Rank <- rank(-model_summary$N)
model_summary_sub <- model_summary %>% group_by(Model, Rank, N) %>% summarise(n = unique(N))
ggplot(subset(model_summary, Rank < 20), aes(reorder(Model, -N), n)) + 
  geom_bar(aes(fill = Remained), stat = "identity", color = "gray30") + theme_minimal() + 
  geom_text(aes(label = n), subset(model_summary_sub, Rank < 20), nudge_y = 100, size = 4) +
  scale_fill_manual(values = c("gray98", "red")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = c(1, 1),
        legend.justification = c(1, 1), legend.background = element_rect(fill = "white", color = NA)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), name = "GSM #") +
  xlab("Top 20 counted mouse model")

ggsave(paste0("figure/1_data_curation/", "3_metadata_model_top20_250518.pdf"),
       width = 6.9, height = 2.8)
ggsave(paste0("figure/1_data_curation/", "3_metadata_model_top20_250518.png"),
       width = 6.9, height = 2.8)


df_wt <- subset(df, Remained & Model == "WT")

model_summary <- df_wt %>% group_by(Genotype) %>% summarise(n = length(Genotype))
model_summary$Genotype[model_summary$Genotype == "Apoe3_KI"] <- "APOE3_KI"
ggplot(model_summary, aes(reorder(Genotype, n), n, label = Genotype)) + geom_bar(stat = "identity") + 
  geom_text(hjust = 0, nudge_y = 25, size = 3) + theme_classic() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) + xlab("Genotype in WT") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), name = "GSM #") +
  coord_flip()
ggsave(paste0("figure/1_data_curation/", "3_metadata_WT_genotype_250518.pdf"),
       width = 4.2, height = 7.7)
ggsave(paste0("figure/1_data_curation/", "3_metadata_WT_genotype_250518.png"),
       width = 4.2, height = 7.7)

df_ad <- subset(df, Remained & Model == "AD")

model_summary <- df_ad %>% group_by(Genotype) %>% summarise(n = length(Genotype))
model_summary$Genotype <- gsub("poe", "POE", model_summary$Genotype)
model_summary$Genotype <- gsub("poE", "POE", model_summary$Genotype)
model_summary$Genotype <- gsub("X", "x", model_summary$Genotype)
model_summary$Genotype <- gsub("/", ";", model_summary$Genotype)
model_summary <- model_summary %>% group_by(Genotype) %>% summarise(n = sum(n))
ggplot(model_summary, aes(reorder(Genotype, n), n, label = Genotype)) + geom_bar(stat = "identity") + 
  geom_text(hjust = 0, nudge_y = 7, size = 3) + theme_classic() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) + xlab("Genotype in AD") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), name = "GSM #") +
  coord_flip()
ggsave(paste0("figure/1_data_curation/", "3_metadata_AD_genotype_250518.pdf"),
       width = 4.2, height = 7.7)
ggsave(paste0("figure/1_data_curation/", "3_metadata_AD_genotype_250518.png"),
       width = 4.2, height = 7.7)


df_tre <- subset(df, Remained)
unique(df_tre$Treatment)
df_tre$Treatment[df_tre$Treatment == "unknown"] <- "Unknown"
df_tre$Treatment[df_tre$Treatment == "none"] <- "None"
df_tre$Treatment[df_tre$Treatment == "Ctrl"] <- "Control"
df_tre$Treatment[df_tre$Treatment == "No injury control"] <- "Control"
df_tre$Treatment[df_tre$Treatment == "Na√Øve"] <- "Naive"
df_tre$Treatment[df_tre$Treatment == "exercise"] <- "Exercise"
treat_summary <- df_tre %>% group_by(Treatment) %>% summarise(n = length(Genotype))
ggplot(treat_summary, aes(reorder(Treatment, n), n, label = Treatment)) + geom_bar(stat = "identity") + 
  geom_text(hjust = 0, nudge_y = 7, size = 3) + theme_classic() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) + xlab("Treatment") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)), name = "GSM #") +
  coord_flip()

ggsave(paste0("figure/1_data_curation/", "3_metadata_treatment_250518.pdf"),
       width = 4.2, height = 7.7)
ggsave(paste0("figure/1_data_curation/", "3_metadata_treatment_250518.png"),
       width = 4.2, height = 7.7)
