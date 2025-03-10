
# microglia

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d2 <- read.csv("3_1_sub_microglia_median_sctype_score.csv")

target <- "DAM1"

df1 <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df1$Cell[df1$Cell != target] <- paste0("non-", target)
df1$Celltype[df1$Celltype != target] <- paste0("non-", target)
df1 <- df1 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))

df2 <- d2 %>% filter((Celltype != target & Cell == target) | (Celltype == target & Cell != target)) %>% 
  group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df2$Cell[df2$Cell != target] <- paste0("non-", target)
df2$Celltype[df2$Celltype != target] <- paste0("non-", target)
df2 <- df2 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df <- rbind(df1, df2)
df$Cell <- paste0(df$Cell, " score")
write.csv(df, paste0("3_2_", target, "_median_subtype_score_summary.csv"), 
          row.names = F)

stat <- aov(ScType_score ~ Celltype * Cell, df)
s <- summary(stat)[[1]]

# Pairwise t-test with Bonferroni correction
p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]

rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))


stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
                      p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
                      Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
                      Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
                      Celltype = target)
write.csv(stat.df, paste0("3_2_", target, "_median_subtype_score_stat.csv"), 
          row.names = F)

# astrocyte

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d2 <- read.csv("3_1_sub_astrocyte_median_sctype_score.csv")

target <- "GFAP-low"

df1 <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df1$Cell[df1$Cell != target] <- paste0("non-", target)
df1$Celltype[df1$Celltype != target] <- paste0("non-", target)
df1 <- df1 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))

df2 <- d2 %>% filter((Celltype != target & Cell == target) | (Celltype == target & Cell != target)) %>% 
  group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df2$Cell[df2$Cell != target] <- paste0("non-", target)
df2$Celltype[df2$Celltype != target] <- paste0("non-", target)
df2 <- df2 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df <- rbind(df1, df2)
df$Cell <- paste0(df$Cell, " score")
write.csv(df, paste0("3_2_", target, "_median_subtype_score_summary.csv"), 
          row.names = F)

stat <- aov(ScType_score ~ Celltype * Cell, df)
s <- summary(stat)[[1]]

# Pairwise t-test with Bonferroni correction
p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]

rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))


stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
                      p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
                      Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
                      Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
                      Celltype = target)
write.csv(stat.df, paste0("3_2_", target, "_median_subtype_score_stat.csv"), 
          row.names = F)


# # for preservative analysis
# 
# df <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
#   summarise(ScType_score = median(ScType_score))
# df2 <- d2 %>% filter(Celltype != Cell) %>% group_by(GSM, Celltype, Cell) %>%
#   summarise(ScType_score = max(ScType_score))
# df <- rbind(df, df2)
# df$Cell <- paste0(df$Cell, " score")
# write.csv(df, paste0("3_2_", target, "_max_subtype_score_summary.csv"), 
#           row.names = F)
# 
# stat <- aov(ScType_score ~ Celltype * Cell, df)
# s <- summary(stat)[[1]]
# 
# # Pairwise t-test with Bonferroni correction
# p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]
# 
# rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
# rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))
# 
# 
# stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
#                       p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
#                       Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
#                       Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
#                       Celltype = target)
# write.csv(stat.df, paste0("3_2_", target, "_max_subtype_score_stat.csv"), 
#           row.names = F)
# 






setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d2 <- read.csv("3_1_sub_astrocyte_median_sctype_score.csv")

target <- "Int.1"

df1 <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df1$Cell[df1$Cell != target] <- paste0("non-", target)
df1$Celltype[df1$Celltype != target] <- paste0("non-", target)
df1 <- df1 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))

df2 <- d2 %>% filter((Celltype != target & Cell == target) | (Celltype == target & Cell != target)) %>% 
  group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df2$Cell[df2$Cell != target] <- paste0("non-", target)
df2$Celltype[df2$Celltype != target] <- paste0("non-", target)
df2 <- df2 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df <- rbind(df1, df2)
df$Cell <- paste0(df$Cell, " score")
write.csv(df, paste0("3_2_astrocyte_", target, "_median_subtype_score_summary.csv"), 
          row.names = F)

stat <- aov(ScType_score ~ Celltype * Cell, df)
s <- summary(stat)[[1]]

# Pairwise t-test with Bonferroni correction
p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]

rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))


stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
                      p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
                      Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
                      Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
                      Celltype = target)
write.csv(stat.df, paste0("3_2_astrocyte_", target, "_median_subtype_score_stat.csv"), 
          row.names = F)


# # for preservative analysis
# 
# df <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
#   summarise(ScType_score = median(ScType_score))
# df2 <- d2 %>% filter(Celltype != Cell) %>% group_by(GSM, Celltype, Cell) %>%
#   summarise(ScType_score = max(ScType_score))
# df <- rbind(df, df2)
# df$Cell <- paste0(df$Cell, " score")
# write.csv(df, paste0("3_2_astrocyte_", target, "_max_subtype_score_summary.csv"), 
#           row.names = F)
# 
# stat <- aov(ScType_score ~ Celltype * Cell, df)
# s <- summary(stat)[[1]]
# 
# # Pairwise t-test with Bonferroni correction
# p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]
# 
# rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
# rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))
# 
# 
# stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
#                       p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
#                       Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
#                       Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
#                       Celltype = target)
# write.csv(stat.df, paste0("3_2_astrocyte_", target, "_max_subtype_score_stat.csv"), 
#           row.names = F)
# 
# 
# 
# 
# 
# 





# oligodendrocyte

setwd("~/brain_blast/folder_for_paper/figures/data/3_subtype_analysis")
d2 <- read.csv("3_1_sub_oligodendrocyte_median_sctype_score.csv")

target <- "Int.1"

df1 <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df1$Cell[df1$Cell != target] <- paste0("non-", target)
df1$Celltype[df1$Celltype != target] <- paste0("non-", target)
df1 <- df1 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))

df2 <- d2 %>% filter((Celltype != target & Cell == target) | (Celltype == target & Cell != target)) %>% 
  group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df2$Cell[df2$Cell != target] <- paste0("non-", target)
df2$Celltype[df2$Celltype != target] <- paste0("non-", target)
df2 <- df2 %>% group_by(GSM, Celltype, Cell) %>%
  summarise(ScType_score = median(ScType_score))
df <- rbind(df1, df2)
df$Cell <- paste0(df$Cell, " score")
write.csv(df, paste0("3_2_", target, "_median_subtype_score_summary.csv"), 
          row.names = F)

stat <- aov(ScType_score ~ Celltype * Cell, df)
s <- summary(stat)[[1]]

# Pairwise t-test with Bonferroni correction
p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]

rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))


stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
                      p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
                      Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
                      Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
                      Celltype = target)
write.csv(stat.df, paste0("3_2_", target, "_median_subtype_score_stat.csv"), 
          row.names = F)


# # for preservative analysis
# 
# df <- d2 %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
#   summarise(ScType_score = median(ScType_score))
# df2 <- d2 %>% filter(Celltype != Cell) %>% group_by(GSM, Celltype, Cell) %>%
#   summarise(ScType_score = max(ScType_score))
# df <- rbind(df, df2)
# df$Cell <- paste0(df$Cell, " score")
# write.csv(df, paste0("3_2_", target, "_max_subtype_score_summary.csv"), 
#           row.names = F)
# 
# stat <- aov(ScType_score ~ Celltype * Cell, df)
# s <- summary(stat)[[1]]
# 
# # Pairwise t-test with Bonferroni correction
# p <- pairwise.wilcox.test(df$ScType_score, interaction(df$Celltype, df$Cell), p.adjust.method = "bonferroni")[["p.value"]]
# 
# rp1 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[1]))
# rp2 <- unlist(lapply(strsplit(rownames(p), "\\."), function(x) x[2]))
# 
# 
# stat.df <- data.frame(Method = c(rep("two way ANOVA", 3), rep("pairwise Wilcoxon test", 4)),
#                       p = c(s$`Pr(>F)`[-4], p[1,1], p[2,1], p[3,2], p[3,3]),
#                       Adjusted_by = c(rep("",3), rep("bonferroni", 4)),
#                       Effect = c("Celltype", "Cell", "Celltype:Cell", rp2[1], rp1[2], rp1[3], rp2[3]),
#                       Celltype = target)
# write.csv(stat.df, paste0("3_2_", target, "_max_subtype_score_stat.csv"), 
#           row.names = F)
# 
