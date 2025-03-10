
sctype_score_pairwise_wilcoxon <- function(d, target) {
  df1 <- d %>% filter(Celltype == Cell) %>% group_by(GSM, Celltype, Cell) %>%
    summarise(ScType_score = median(ScType_score))
  df1$Cell[df1$Cell != target] <- paste0("non-", target)
  df1$Celltype[df1$Celltype != target] <- paste0("non-", target)
  df1 <- df1 %>% group_by(GSM, Celltype, Cell) %>%
    summarise(ScType_score = median(ScType_score))
  
  df2 <- d %>% filter((Celltype != target & Cell == target) | (Celltype == target & Cell != target)) %>% 
    group_by(GSM, Celltype, Cell) %>%
    summarise(ScType_score = median(ScType_score))
  df2$Cell[df2$Cell != target] <- paste0("non-", target)
  df2$Celltype[df2$Celltype != target] <- paste0("non-", target)
  df2 <- df2 %>% group_by(GSM, Celltype, Cell) %>%
    summarise(ScType_score = median(ScType_score))
  df <- rbind(df1, df2)
  df$Cell <- paste0(df$Cell, " score")
  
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
  
  return(list(summary = df, statistics = stat.df))
}
