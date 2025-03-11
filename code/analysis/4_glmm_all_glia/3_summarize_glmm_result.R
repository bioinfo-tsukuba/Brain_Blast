library(dplyr)
library(tidyverse)
library(ggrepel)


# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "4_glmm_all_glia"
STEP <- 3


setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))



levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI", "AWI")
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442", "#999999")



am <- read.csv(paste0("data/processed_data/", sub.project, "/2_microglia_Weeks_old_Model.csv"))
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

write.csv(df, paste0("data/processed_data/", sub.project, "/", STEP, "_microglia_Weeks_old_Model_summary.csv"), row.names = F)






am <- read.csv(paste0("data/processed_data/", sub.project, "/2_astrocyte_Weeks_old_Model.csv"))
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

write.csv(df, paste0("data/processed_data/", sub.project, "/", STEP, "_astrocyte_Weeks_old_Model_summary.csv"), row.names = F)



am <- read.csv(paste0("data/processed_data/", sub.project, "/2_oligodendrocyte_Weeks_old_Model.csv"))
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

write.csv(df, paste0("data/processed_data/", sub.project, "/", STEP, "_oligodendrocyte_Weeks_old_Model_summary.csv"), row.names = F)









