library(dplyr)
library(tidyverse)
library(ggrepel)

levels <- c("Y*W*I*", "Y*WI*", "YW*I*", "Y*W*I", "YWI*", "YW*I", "Y*WI", "YWI")
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442", "#999999")



setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")

am <- read.csv("4_2_microglia_binarized_Age_Model.csv")
am <- glmm_qval(am)

nrow(am)
sum(am$Q_Younger < 0.05)
sum(am$Q_WT < 0.05)
sum(am$Q_Younger.WT < 0.05)


df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
write.csv(df, "4_3_microglia_binarized_Age_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")

am <- read.csv("4_2_microglia_Weeks_old_Model.csv")
am <- glmm_qval(am)

nrow(am)
sum(am$Q_Younger < 0.05)
sum(am$Q_WT < 0.05)
sum(am$Q_Younger.WT < 0.05)


df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
write.csv(df, "4_3_microglia_Weeks_old_Model_summary.csv", row.names = F)







setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")

am <- read.csv("4_2_astrocyte_binarized_Age_Model.csv")
am <- glmm_qval(am)

nrow(am)
sum(am$Q_Younger < 0.05)
sum(am$Q_WT < 0.05)
sum(am$Q_Younger.WT < 0.05)


df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
write.csv(df, "4_3_astrocyte_binarized_Age_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")

am <- read.csv("4_2_astrocyte_Weeks_old_Model.csv")
am <- glmm_qval(am)

nrow(am)
sum(am$Q_Younger < 0.05)
sum(am$Q_WT < 0.05)
sum(am$Q_Younger.WT < 0.05)


df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
write.csv(df, "4_3_astrocyte_Weeks_old_Model_summary.csv", row.names = F)









setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")

am <- read.csv("4_2_oligodendrocyte_binarized_Age_Model.csv")
am <- glmm_qval(am)

nrow(am)
sum(am$Q_Younger < 0.05)
sum(am$Q_WT < 0.05)
sum(am$Q_Younger.WT < 0.05)


df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
write.csv(df, "4_3_oligodendrocyte_binarized_Age_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")

am <- read.csv("4_2_oligodendrocyte_Weeks_old_Model.csv")
am <- glmm_qval(am)

nrow(am)
sum(am$Q_Younger < 0.05)
sum(am$Q_WT < 0.05)
sum(am$Q_Younger.WT < 0.05)


df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("Y*", "Y")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "YWI"), subset(df, stat != "YWI"))


setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
write.csv(df, "4_3_oligodendrocyte_Weeks_old_Model_summary.csv", row.names = F)


















glmm_qval <- function(data) {
  pvals <- data[, grepl("P_", colnames(data))]
  
  qvals <- apply(pvals, 2, function(x) { # reference https://github.com/myles-lewis/glmmSeq/blob/master/R/glmmQvals.R
    out <- rep_len(NA, length(x))
    qv <- try(qvalue(x[!is.na(x)])$qvalues, silent = TRUE)
    if (!inherits(qv, 'try-error')) {
      out[!is.na(x)] <- qv
    } else {
      out[!is.na(x)] <- p.adjust(x[!is.na(x)], method='BH')
    }
    out
  })
  
  colnames(qvals) <- gsub("P_", "Q_", colnames(qvals))
  
  return(cbind(data, qvals))
}



