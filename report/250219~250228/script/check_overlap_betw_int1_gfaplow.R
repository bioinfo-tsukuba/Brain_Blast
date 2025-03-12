library(dplyr)
library(ggplot2)
library(patchwork)

install.packages("ggVennDiagram")
library("ggVennDiagram")


setwd("~/BB/figures/data/5_glmm_sub_glia")
gfap_low_glmm <- read.csv("5_6_GFAP-low_Weeks_old_FC_Model_summary.csv")

setwd("~/BB/while_repairing/report/250205~250218/data")
int_one_glmm <- read.csv("NASH_5_6_Int.1_astrocyte_Weeks_old_FC_Model_summary.csv")


list <- list(int1 = int_one_glmm$gene,
             int1_sig = int_one_glmm$gene[int_one_glmm$stat != "AWI"],
             glow_sig = gfap_low_glmm$gene[gfap_low_glmm$stat != "AWI"], 
             glow = gfap_low_glmm$gene)
g <- ggVennDiagram(list, label_size = 4)
g
g <- ggplot_build(g)


target_genes <- c("Bmpr1b", "Tox", "Egfr", "Vcl", "Cdh2", "Tcf7l2", "Znrf3")

intersect(target_genes, list$int1)



d <- g[["data"]][[1]]
t <- d %>% group_by(group) %>% summarise(x = mean(x), y = mean(y))
ggplot(d, aes(x, y, fill = as.character(group), group = group)) +
  geom_polygon(color = "black") +
  geom_text(aes(label = group), t)

d <- subset(d, !(group %in% c(9, 10, 13)))
d <- merge_venn_v1(d, 1, 6)
d <- merge_venn_v1(d, 15, 12)
d <- merge_venn_v2(d, 2, 3)
d <- merge_venn_v2(d, 14, 11)
t <- d %>% group_by(group) %>% summarise(x = mean(x), y = mean(y))
t$labl <- 285
t$labl[t$group == 2] <- 10
t$labl[t$group == 14] <- 29
t$labl[t$group == 4] <- 0
t$labl[t$group == 7] <- 39
t$labl[t$group == 5] <- 58
t$labl[t$group == 8] <- 1690
t$labl[t$group == 15] <- 1730

label <- c("Int.1 n.s", "Int.1 sig", "Int.1 sig & GFAP-low sig", "Int.1 sig & GFAP-low n.s",
           "Int.1 n.s & GFAP-low sig", "Int.1 n.s & GFAP-low n.s", "GFAP-low sig", "GFAP-low n.s")
d$Labels <- label[match(d$group, c(1, 2, 4, 5, 7, 8, 14, 15))]

ggplot(d, aes(x, y, fill = label)) +
  geom_polygon(color = "black", alpha = 0.5) +
  geom_text(aes(label = labl), t) +
  labs(fill = "Comparison") +
  theme_void()

ggsave("~/BB/while_repairing/report/250219~250228/figure/venn_gfap-low_int1_genes.pdf",
       width = 4.5, height = 2.4)





merge_venn_v1 <- function(d, g1, g2) {
  s <- subset(d, group %in% c(g1, g2))
  
  s1 <- subset(d, group == g1)
  s2 <- subset(d, group == g2)
  
  int <- intersect(paste0(s1$x, s1$y), paste0(s2$x, s2$y))
  
  n1 <- which(paste0(s1$x, s1$y) %in% int == T)
  n11 <- n1[1]
  n12 <- n1[length(n1)]
  
  n2 <- which(paste0(s2$x, s2$y) %in% int == F)
  n21 <- n2[1]
  n22 <- n2[length(n2)]
  
  s <- rbind(s1[1:n11, ], s2[n21 : n22, ], s1[n12 : nrow(s1), ])
  s$group <- g1
  s <- rbind(s, subset(d, !(group %in% c(g1, g2))))
  
  return(s)
}


merge_venn_v2 <- function(d, g1, g2) {
  s <- subset(d, group %in% c(g1, g2))
  
  s1 <- subset(d, group == g1)
  s2 <- subset(d, group == g2)
  
  # ggplot(s1, aes(x, y)) + geom_path()
  # ggplot(s2, aes(x, y)) + geom_path()
  
  int <- intersect(paste0(s1$x, s1$y), paste0(s2$x, s2$y))
  
  n1 <- which(paste0(s1$x, s1$y) %in% int == T)
  n11 <- n1[1]
  n12 <- n1[length(n1)]
  
  n2 <- which(paste0(s2$x, s2$y) %in% int == T)
  
  s2 <- rbind(s2[n2, ], 
              s2[(1 + n2[length(n2)]) : nrow(s2), ],
              s2[(1 : (n2[1] - 1)), ])
  n2 <- which(paste0(s2$x, s2$y) %in% int == F)
  n21 <- n2[1]
  n22 <- n2[length(n2)]
  
  s <- rbind(s1[1:n11, ], s2[n21 : n22, ], s1[n12 : nrow(s1), ])
  ggplot(s, aes(x, y)) + geom_path()
  s$group <- g1
  s <- rbind(s, subset(d, !(group %in% c(g1, g2))))
  
  return(s)
}


