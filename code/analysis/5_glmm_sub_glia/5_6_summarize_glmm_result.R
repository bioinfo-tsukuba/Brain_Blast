
levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI", "AWI")


setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_5_DAM1_Weeks_old_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_DAM1_Weeks_old_FC_Model_summary.csv", row.names = F)



setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_5_GFAP-low_Weeks_old_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_GFAP-low_Weeks_old_FC_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_5_Int.1_Weeks_old_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_Int.1_Weeks_old_FC_Model_summary.csv", row.names = F)






setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_5_DAM1_binarized_Age_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_DAM1_binarized_Age_FC_Model_summary.csv", row.names = F)



setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_5_GFAP-low_binarized_Age_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_GFAP-low_binarized_Age_FC_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_5_Int.1_binarized_Age_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_Int.1_binarized_Age_FC_Model_summary.csv", row.names = F)








setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_2_DAM1_Weeks_old_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_DAM1_Weeks_old_Model_summary.csv", row.names = F)



setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_2_GFAP-low_Weeks_old_Model.csv")
am <- glmm_qval(am)
df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_GFAP-low_Weeks_old_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_2_Int.1_Weeks_old_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_Int.1_Weeks_old_Model_summary.csv", row.names = F)







setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_2_DAM1_binarized_Age_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)
df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_DAM1_binarized_Age_Model_summary.csv", row.names = F)



setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_2_GFAP-low_binarized_Age_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_GFAP-low_binarized_Age_Model_summary.csv", row.names = F)




setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")

am <- read.csv("5_2_Int.1_binarized_Age_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Younger, model = am$E_WT, inter = am$E_Younger.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Younger > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Younger.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Younger, Q_WT = am$Q_WT, Q_inter = am$Q_Younger.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))

setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
write.csv(df, "5_6_Int.1_binarized_Age_Model_summary.csv", row.names = F)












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



