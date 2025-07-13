library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyverse)
library(patchwork)



sub.project <- "3_subtype_annotation"

setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")



d1 <- read.csv("data/figure_data/3_subtype_annotation/1_DAM1_microglia_RNA_count_meta_information.csv")

colnames(d1)[1] <- "Celltype"
d1$Celltype[d1$Celltype == "Stress_response/anti-inflammatory"] <- "Stress_response/\nanti-inflammatory"

subtype_sctype_summary(d1, target.glia = "microglia", target.subglia = "DAM1")


ggsave(paste0("figure/3_subtype_annotation/", "1_DAM1_microglia_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_DAM1_microglia_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)


# astrocyte
d1 <- read.csv("data/figure_data/3_subtype_annotation/1_GFAP-low_astrocyte_RNA_count_meta_information.csv")
colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "astrocyte", target.subglia = "GFAP-low")

ggsave(paste0("figure/3_subtype_annotation/", "1_GFAP-low_astrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_GFAP-low_astrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)


d1 <- read.csv("data/figure_data/3_subtype_annotation/1_Int1_astrocyte_RNA_count_meta_information.csv")
colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "astrocyte", target.subglia = "Int.1")

ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_astrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_astrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)



# oligodendrocyte
d1 <- read.csv("data/figure_data/3_subtype_annotation/1_Int1_oligodendrocyte_RNA_count_meta_information.csv")

colnames(d1)[1] <- "Celltype"
subtype_sctype_summary(d1, target.glia = "oligodendrocyte", target.subglia = "Int.1")

ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_oligodendrocyte_proportion_sctype_score_expression.pdf"),
       width = 12, height = 3.5)
ggsave(paste0("figure/3_subtype_annotation/", "1_Int1_oligodendrocyte_proportion_sctype_score_expression.png"),
       width = 12, height = 3.5)



df <- read.csv(paste0("data/figure_data/", sub.project, "/2_subtype_by_model.csv"))
df$Celltype <- factor(df$Celltype, c("GFAP-low", "DAM1", "Int.1"))
df$Model <- factor(df$Model, levels = c("WT", "AD"))
ggplot(df, aes(scsn, Count, fill = Model)) + 
  geom_bar(stat = "identity", position = position_dodge2()) +
  geom_text(aes(label = Count), position = position_dodge2(width = 0.9), vjust = -0.5, size = 3) +
  facet_grid(~Celltype) + scale_fill_manual(values = c("#00bfc4", "#f8766d")) + theme_minimal() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, 300)) + ylab("GSM #") +
  theme(strip.text.x = element_text(size = 11))

ggsave(paste0("figure/3_subtype_annotation/", "2_subtype_by_model.pdf"),
       width = 5.8, height = 2.3)
ggsave(paste0("figure/3_subtype_annotation/", "2_subtype_by_model.png"),
       width = 5.8, height = 2.3)



ad_gene <- read.csv("data/original_data/2_semi_automated_celltype_annotation/0_human_AD_associated_genes.csv")

df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_AST_GFAP-low.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_AST_GFAP-low_glmm_upset.pdf",
       width = 6.2, height = 4.4)
ggsave("figure/3_subtype_annotation/3_AST_GFAP-low_glmm_upset.png",
       width = 6.2, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_AST_Int1.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_AST_Int1_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/3_subtype_annotation/3_AST_Int1_glmm_upset.png",
       width = 3.8, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_MG_DAM1.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene) # "Apoe"   "Blnk"   "Cox7c"  "Ctsb"   "Picalm" "Sec61g" "Trem2"  "Bin1"  
GoI <- c("Apoe", "Ctsb", "Trem2")
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_MG_DAM1_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/3_subtype_annotation/3_MG_DAM1_glmm_upset.png",
       width = 3.8, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_gene_list_upset_ODC_Int1.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/3_subtype_annotation/3_ODC_Int1_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/3_subtype_annotation/3_ODC_Int1_glmm_upset.png",
       width = 3.8, height = 4.4)



list <- readRDS("data/processed_data/3_subtype_annotation/3_GLMM_distirbution_count_DAM1_MG.rds")
df <- subset(do.call(rbind, list[1:3]), Type == "Actual")
df <- df %>% group_by(Gene, scsn) %>% mutate(n = strsplit(scsn_with_n, "\n")[[1]][1]) %>%
  group_by(Gene) %>% mutate(n = paste0(Gene, "\n", paste(unique(n), collapse = "\n")), n = gsub("n = ", "", n))
df$Gene <- factor(df$n, unique(df$n))
stat.df <- get_stat_df(df)
df$Model <- factor(df$Model, levels = c("WT", "AD"))
set.seed(42)
ggplot(df, aes(scsn, Count, fill = Model)) +
  geom_violin(scale = "width") +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.25) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) + theme_minimal() + ylab("z score of log normalized count") +
  geom_label(aes(scsn, max_count + 0.2 * adj, label = q_value), subset(stat.df, Model == "WT"), color = NA, fill = "white") +
  geom_text(aes(scsn, max_count + 0.2 * adj, label = q_value), subset(stat.df, Model == "WT"), size = 3) +
  geom_line(aes(x, max_count + 0.1 * adj, group = scsn), stat.df) + scale_fill_manual(values = c("#00bfc4", "#f8766d")) +
  theme(strip.text.x = element_text(hjust = 0))

ggsave("figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.pdf",
       width = 6, height = 2.9)
ggsave("figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.png",
       width = 6, height = 2.9)




df <- read.csv("data/figure_data/3_subtype_annotation/3_top1000_count_info.csv")
df <- df %>% group_by(Celltype) %>% mutate(Cumsum_density = Normalized_cumsum / max(Normalized_cumsum))
df$Celltype <- factor(df$Celltype, c("GFAP-low", "DAM1", "Int.1"))
ggplot(df, aes(Index, Cumsum_density, color = Celltype)) + geom_line(linewidth = 0.5) + 
  scale_x_continuous(trans = "log10", name = "Gene index", breaks = c(1,10,100,1000,10000,32245)) +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1), name = "Cumulative density") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  scale_color_manual(values = c("#009E73", "#CC79A7", "#56B4E9")) + theme(legend.position = "top")

ggsave("figure/3_subtype_annotation/3_cumulative_density.pdf",
       width = 3.7, height = 2.3)
ggsave("figure/3_subtype_annotation/3_cumulative_density.png",
       width = 3.7, height = 2.3)




df_age_ad <- read.csv("data/figure_data/3_subtype_annotation/3_age_ad_related_genes_glmm.csv")
ggplot(df_age_ad, aes(`Age.Model`, `q_Age.Model`, shape = scsn, color = Celltype, label = Gene)) +
  geom_text_repel(color = "gray30", size = 3, max.overlaps = Inf, box.padding = 0.75) + geom_point(size = 1.5) + 
  scale_y_continuous(trans = reverse_log10_trans(), 
                     breaks = c(0.1, 0.01, 0.001, 0.0001, 0.00001), 
                     labels = parse(text = c("10^-1", "10^-2", "10^-3", "10^-4", "10^-5"))) +
  theme_minimal() +
  scale_color_manual(values = c("#009E73", "#56B4E9")) + labs(x = "Age x WT effect size", y = "negative log transformed q value")

ggsave("figure/3_subtype_annotation/3_age_ad_glmm_gene.pdf",
       width = 4.5, height = 3.2)
ggsave("figure/3_subtype_annotation/3_age_ad_glmm_gene.png",
       width = 4.5, height = 3.2)
