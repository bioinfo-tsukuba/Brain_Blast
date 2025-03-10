library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
install.packages("sjPlot")
library(sjPlot)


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






# Subtype proportion AD vs WT

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
list <- readRDS("3_3_GFAP-low_proportion_change_over_time.rds")

g1 <- plot_predict(list, print.summary = F)


setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
list <- readRDS("3_3_DAM1_proportion_change_over_time.rds")

g2 <- plot_predict(list, print.summary = F)


setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
list <- readRDS("3_3_Int.1_proportion_change_over_time.rds")

g3 <- plot_predict(list, print.summary = F)


g1 | g2 | g3


setwd("~/brain_blast/folder_for_paper/figures/output/3_subtype_analysis")
ggsave("3_3_subtype_proportion_GLMM.pdf",
       width = 12, height = 2.7)




## for Int 1 astrocyte




# subtype sctype score violin plot
setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
df <- read.csv("3_2_astrocyte_Int.1_median_subtype_score_summary.csv")
df$Cell <- gsub(" score", "\nscore", df$Cell)
n <- df %>% group_by(Celltype) %>% summarise(n = length(unique(GSM)))
label <- paste0(n$Celltype, "\nn=", n$n)

stat <- read.csv("3_2_astrocyte_Int.1_median_subtype_score_stat.csv")

stat.df <- data.frame(y = c(2.5, 3, 2.5, 3.5),
                      x = c(0.75, 0.75, 1.75, 2.25),
                      xend = c(1.25, 1.75, 2.25, 1.25),
                      xtext = c(1, 1.25, 2, 1.75),
                      label = c("***", "***", "***", "***"))

set.seed(42)
g2 <- ggplot(df) +
  geom_abline(aes(Cell, ScType_score, fill = Celltype, group = paste0(Celltype, Cell)),
              slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(Cell, ScType_score, fill = Celltype, group = paste0(Celltype, Cell)),
              width = 0.6, position = position_dodge(width = 0.75), scale = "width", linewidth = 0.25) +
  geom_jitter(aes(Cell, ScType_score, fill = Celltype, group = paste0(Celltype, Cell)),
              position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75), size = 0.1, alpha = 0.5) +
  geom_segment(aes(x, y, xend = xend, yend = y), stat.df) +
  geom_text(aes(xtext, y, label = label), stat.df, nudge_y = 0.1) +
  theme_minimal() +
  scale_fill_manual(values = c("#87C9F3", "#DFF1FD"), label = label) +
  scale_x_discrete(name = element_blank()) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = c(1,0.7),
        legend.justification = c(1,0.5)) +
  labs(y = "Median ScType Score", fill = element_blank())


setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
list <- readRDS("3_3_Int.1_astrocyte_proportion_change_over_time.rds")

g3 <- plot_predict(list, print.summary = F)









