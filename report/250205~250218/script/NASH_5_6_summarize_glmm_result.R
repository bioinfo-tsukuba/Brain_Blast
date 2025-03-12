
levels <- c("A*W*I*", "A*WI*", "AW*I*", "A*W*I", "AWI*", "AW*I", "A*WI", "AWI")


setwd("~/BB/while_repairing")

am <- read.csv("NASH_5_5_Int.1_astrocyte_Weeks_old_FC_Model.csv")
am <- glmm_qval(am)

df <- data.frame(age = am$E_Age, model = am$E_WT, inter = am$E_Age.WT, gene = am$Gene,
                 stat = paste0(c("A*", "A")[(am$Q_Age > 0.05) * 1 + 1],
                               c("W*", "W")[(am$Q_WT > 0.05) * 1 + 1],
                               c("I*", "I")[(am$Q_Age.WT > 0.05) * 1 + 1]),
                 Q_age = am$Q_Age, Q_WT = am$Q_WT, Q_inter = am$Q_Age.WT)

df$stat <- factor(df$stat, levels = levels)
df <- rbind(subset(df, stat == "AWI"), subset(df, stat != "AWI"))


write.csv(df, "NASH_5_6_Int.1_astrocyte_Weeks_old_FC_Model_summary.csv", row.names = F)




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



