library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
# install.packages("sjPlot")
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

list <- readRDS("data/figure_data/3_subtype_annotation/3_GFAP-low_astrocyte_proportion_change_over_time.rds")
g1 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/3_subtype_annotation/3_DAM1_microglia_proportion_change_over_time.rds")
g2 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/3_subtype_annotation/3_Int1_oligodendrocyte_proportion_change_over_time.rds")
g3 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/3_subtype_annotation/3_Int1_astrocyte_proportion_change_over_time.rds")
g4 <- plot_predict(list, print.summary = F)

g1 | g2 | g3 | g4


ggsave(paste0("figure/3_subtype_annotation/", "3_subglia_proportion_GLMM.pdf"),
       width = 15, height = 2.4)
ggsave(paste0("figure/3_subtype_annotation/", "3_subglia_proportion_GLMM.png"),
       width = 15, height = 2.4)









