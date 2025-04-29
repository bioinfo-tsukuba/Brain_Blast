library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)


setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")


d <- read.csv("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv")

df <- d %>% group_by(generalized_model) %>%
  summarise(Count = length(GSM))

ggplot(df, aes(reorder(generalized_model, -Count), Count, label = Count)) +
  geom_bar(stat = "identity") +
  geom_label(nudge_y = 18, label.size = 0, size = 3) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank()) +
  ylab("GSM count") + scale_y_continuous(expand = expansion(mult = c(0.015, 0.1)))

ggsave(paste0("figure/1_data_curation/", "0_GSM_count_experimental_model_bar_plot.pdf"),
       width = 6.36, height = 2.8)
ggsave(paste0("figure/1_data_curation/", "0_GSM_count_experimental_model_bar_plot.png"),
       width = 6.36, height = 2.8)




df <- read.csv(paste0("data/figure_data/", sub.project, "/3_filter_process.csv"))

values <- c(df$GSE[1], df$GSE[-nrow(df)] - df$GSE[-1], df$GSE[nrow(df)])
label <- c(paste("GSE", df$Note[1]), paste0("Non-", df$Note[2 : (nrow(df))]), "Remained")

SankeyArrow(values, label)

ggsave(paste0("figure/1_data_curation/", "3_GSE_count_WT_AD_Sankey_arrow.pdf"),
       width = 5.8, height = 4.2)
ggsave(paste0("figure/1_data_curation/", "3_GSE_count_WT_AD_Sankey_arrow.png"),
       width = 5.8, height = 4.2)



values <- c(df$GSM[1], df$GSM[-nrow(df)] - df$GSM[-1], df$GSM[nrow(df)])
label <- c(paste("GSM", df$Note[1]), paste0("Non-", df$Note[2 : (nrow(df))]), "Remained")

SankeyArrow(values, label, trans_log = T, force = T)

ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_Sankey_arrow.pdf"),
       width = 7.4, height = 6.4)
ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_Sankey_arrow.png"),
       width = 7.4, height = 6.4)



d <- read.csv("data/figure_data/1_dataset_curation/3_dataset_count_step_by_step.csv")

s0_count <- d$Count[d$Class == "GSE" & d$Step == "Step 0"]
s1_count <- d$Count[d$Class == "GSE" & d$Step == "Step 1"]
s2_count <- d$Count[d$Class == "GSE" & d$Step == "Step 2"]
s3_count <- d$Count[d$Class == "GSE" & d$Step == "Step 3"]


SankeyArrow(c(s0_count, s0_count - s1_count, s1_count - s2_count, s2_count - s3_count, s3_count),
            c("All GSE\n", "Not mouse, RNA ", "No RNA, cortex\n", "Not 10X, cortex\n", "Target "))

ggsave(paste0("figure/1_data_curation/", "3_GSE_count_step_by_step.pdf"),
       width = 7.6, height = 3)
ggsave(paste0("figure/1_data_curation/", "3_GSE_count_step_by_step.png"),
       width = 7.6, height = 3)






d <- read.csv("data/figure_data/1_dataset_curation/3_dataset_count_step_by_step.csv")

s0_count <- d$Count[d$Class == "GSM" & d$Step == "Step 0"]
s1_count <- d$Count[d$Class == "GSM" & d$Step == "Step 1"]
s2_count <- d$Count[d$Class == "GSM" & d$Step == "Step 2"]
s3_count <- d$Count[d$Class == "GSM" & d$Step == "Step 3"]


SankeyArrow(c(s1_count, s1_count - s2_count, s2_count - s3_count, s3_count),
            c("Mouse, RNA\n", "No RNA, cortex\n", "Not 10X, cortex\n", "Target "))

ggsave(paste0("figure/1_data_curation/", "3_GSM_count_step1_to_step3.pdf"),
       width = 6, height = 3)
ggsave(paste0("figure/1_data_curation/", "3_GSM_count_step1_to_step3.png"),
       width = 6, height = 3)



d <- read.csv("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv")
f <- list.files("~/brain_blast/All_seurat_object")
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

m <- subset(d, GSM %in% gsm & generalized_model %in% c("WT", "AD"))

m$sex[m$sex == "unspecified"] <- "Unknown"
m$weeks_old <- as.numeric(m$weeks_old)

m$sex <- str_to_title(m$sex)

t <- m %>% group_by(sex, generalized_model) %>%
  summarise(Count = length(GSM), position = max(weeks_old, na.rm = T) + 5)

set.seed(42)
ggplot() + 
  geom_text(aes(sex, position, label = Count, group = generalized_model),
            t, position = position_dodge(width = 1.1), size = 3) +
  geom_split_violin(aes(sex, weeks_old, color = generalized_model),
                    m, scale = "width") +
  geom_jitter(aes(sex, weeks_old, color = generalized_model), m,
              position = position_jitterdodge(jitter.width = 0.3,
                                              dodge.width = 0.75),
              size = 0.5, shape = 1) +
  theme_minimal() +
  coord_flip() +
  labs(y = "Weeks old", x = "Sex", color = "Mouse model")

ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_age_sex_distribution.pdf"),
       width = 5, height = 2)
ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_age_sex_distribution.png"),
       width = 5, height = 2)





d <- read.csv("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv")
f <- list.files("~/brain_blast/All_seurat_object")
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

m <- subset(d, GSM %in% gsm & generalized_model %in% c("WT", "AD"))

m$sex[m$sex == "unspecified"] <- "Unknown"
m$weeks_old <- as.numeric(m$weeks_old)

m <- subset(m, weeks_old < 60 & weeks_old > 7)
m <- m %>% mutate(Model = paste0(generalized_model, " (n=", 
                                 c(sum(generalized_model == "WT"), sum(generalized_model == "AD"))[
                                   1 + 1 * (generalized_model == "AD")
                                 ], ")"))

ggplot(m, aes(weeks_old, fill = Model)) +
  geom_histogram(binwidth = 2) +
  scale_x_continuous(breaks = seq(7, 52, 4)) +
  theme_minimal() +
  theme(panel.grid.minor.x = element_blank()) +
  labs(x = "Weeks old", y = "GSM count", fill = "Mouse model")

ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_age_distribution.pdf"),
       width = 5, height = 2)
ggsave(paste0("figure/1_data_curation/", "3_GSM_count_WT_AD_age_distribution.png"),
       width = 5, height = 2)





d <- read.csv("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv")
f <- list.files("~/brain_blast/All_seurat_object")
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

m <- subset(d, GSM %in% gsm & generalized_model %in% c("WT", "AD"))

w <- subset(m, generalized_model == "WT")

df <- w %>% group_by(genotype) %>%
  summarise(Count = length(GSM))

ggplot(df, aes(reorder(genotype, -Count), Count, label = Count)) +
  geom_bar(stat = "identity") +
  geom_label(nudge_y = 10, label.size = 0, size = 3) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank()) +
  ylab("GSM count") + scale_y_continuous(expand = expansion(mult = c(0.015, 0.1)))

ggsave(paste0("figure/1_data_curation/", "0_WT_GSM_count_experimental_model_bar_plot.pdf"),
       width = 6.36, height = 3.7)
ggsave(paste0("figure/1_data_curation/", "0_WT_GSM_count_experimental_model_bar_plot.png"),
       width = 6.36, height = 3.7)




d <- read.csv("data/metadata/1_dataset_curation/0_10X_mouse_cortex.csv")
f <- list.files("~/brain_blast/All_seurat_object")
gsm <- unlist(lapply(strsplit(f, "_"), function(x) x[2]))

m <- subset(d, GSM %in% gsm & generalized_model %in% c("WT", "AD"))

a <- subset(m, generalized_model == "AD")

df <- a %>% group_by(genotype) %>%
  summarise(Count = length(GSM))

ggplot(df, aes(reorder(genotype, -Count), Count, label = Count)) +
  geom_bar(stat = "identity") +
  geom_label(nudge_y = 5, label.size = 0, size = 3) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank(), plot.margin = unit(c(1, 1, 1, 6), "lines")) +
  ylab("GSM count") + scale_y_continuous(expand = expansion(mult = c(0.015, 0.1)))

ggsave(paste0("figure/1_data_curation/", "0_AD_GSM_count_experimental_model_bar_plot.pdf"),
       width = 6.36, height = 3.7)
ggsave(paste0("figure/1_data_curation/", "0_AD_GSM_count_experimental_model_bar_plot.png"),
       width = 6.36, height = 3.7)

a$weeks_old <- as.numeric(a$weeks_old)
ggplot(a, aes(weeks_old, fill = genotype)) +
  geom_histogram(color = "black", linewidth = 0.25) +
  theme_minimal() +
  theme(legend.position = "top", 
        legend.text = element_text(size = 5), 
        legend.title = element_blank(),
        legend.key.size = unit(0.5, 'line'),
        panel.grid.minor.y = element_blank()) +
  ylab("GSM count")

ggsave(paste0("figure/1_data_curation/", "0_AD_GSM_age_genotype_histogram.pdf"),
       width = 7.6, height = 2.5)
ggsave(paste0("figure/1_data_curation/", "0_AD_GSM_age_genotype_histogram.png"),
       width = 7.6, height = 2.5)




node_edge_df <- read.csv(paste0("data/figure_data/", sub.project, "/3_node_edge_target_UBERON_df.csv"))

node_edge_df$Color <- c("lightblue", "orange")[match(node_edge_df$Mesoregion, c("Hippocampus", "Cortex"))]

# ログスケール用にCount列を作る
node_edge_df <- node_edge_df %>%
  mutate(logCount = log10(Count + 1))  # +1 でlog(0)防止

# グラフ作成（undirected）
g_tbl <- tbl_graph(
  nodes = node_edge_df %>% select(ID, Label, Count, logCount),
  edges = node_edge_df %>% select(from, to),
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

ggsave(paste0("figure/1_data_curation/", "3_UBERON_graph.pdf"),
       width = 5.8, height = 5)
ggsave(paste0("figure/1_data_curation/", "3_UBERON_graph.png"),
       width = 5.8, height = 5)


