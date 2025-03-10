library(patchwork)
library(ggplot2)
library(igraph)
library(clusterProfiler)
library(org.Mm.eg.db)
install.packages("glmmTMB")
library(glmmTMB)
library(lme4)


## enrichment analysis


setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
df <- read.csv("5_6_GFAP-low_Weeks_old_Model_summary.csv")

genes <- subset(df, stat != "AWI")$gene
all_genes <- df$gene

ego <- enrichGO(
  gene=genes, 
  universe = all_genes,
  OrgDb=org.Mm.eg.db,
  ont="BP", 
  pvalueCutoff=0.01,
  qvalueCutoff=0.05,
  keyType = "SYMBOL"
)



setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
saveRDS(ego, "5_7_GFAP-low_Weeks_old_enrich.rds")



setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
df <- read.csv("5_6_GFAP-low_Weeks_old_FC_Model_summary.csv")

genes <- subset(df, stat != "AWI")$gene
all_genes <- df$gene

ego <- enrichGO(
  gene=genes, 
  universe = all_genes,
  OrgDb=org.Mm.eg.db,
  ont="BP", 
  pvalueCutoff=0.01,
  qvalueCutoff=0.05,
  keyType = "SYMBOL"
)



setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
saveRDS(ego, "5_7_GFAP-low_Weeks_old_FC_enrich.rds")



ego <- readRDS("5_7_GFAP-low_Weeks_old_FC_enrich.rds")

result <- ego@result
result1 <- subset(result, pvalue < 0.01)
result2 <- subset(result1, qvalue < 0.05)


genes <- result2$geneID[c(7,9)] # genes in tissue development and wnt signal pathway
genes <- unique(unlist(strsplit(genes, "/")))



HPA.df <- data.frame(Genes = rep(genes[-7], each = 7),
                     Cells = rep(c("EN", "IN", "OPC", "Ast", "MG", "ODC", "EC"), 20),
                     nTPM = c(5.1, 3.7, 31.1, 43.7, 14.3, 23.2, 0,
                              347.2, 418.1, 330.6, 902, 196.8, 8.3, 0,
                              903.3, 386.2, 326.9, 269.4, 268.4, 129.4, 0,
                              49.5, 2.4, 9.4, 455.8, 21.5, 2.6, 0,
                              191.1, 148.4, 427.3, 300, 45.6, 4.7, 0,
                              357.4, 970.9, 844.7, 336.3, 34.9, 210.2, 0,
                              322.7, 294.2, 371.2, 226.3, 325.6, 321.9, 0,
                              594.2, 690, 1348.5, 1452.5, 266.6, 22.7, 0,
                              496.8, 504.1, 694.3, 279.3, 122.6, 1224.8, 0,
                              60.8, 35.8, 51.4, 478.1, 78.7, 32, 0,
                              1.2, 102.4, 59.4, 140, 38.5, 1.3, 0,
                              302.4, 404, 431.1, 443.4, 326.5, 284.6, 0,
                              581.4, 635.2, 387.2, 105.6, 22.4, 1082, 0,
                              61.1, 45.5, 17.5, 53.6, 52.8, 4.3, 0,
                              300.3, 189.4, 251.4, 206.5, 102, 129, 0,
                              160.2, 226.6, 184.4, 508.7, 81.4, 40.4, 0,
                              12.6, 14, 14.1, 71.2, 27.7, 111.6, 0,
                              323, 200, 241, 374, 179.8, 167.1, 0,
                              33.9, 15.9, 180.6, 251.1, 102.9, 32.4, 0,
                              312.1, 392.1, 445.2, 362.6, 221.9, 350.4, 0))

HPA.df <- HPA.df %>% group_by(Genes) %>% mutate(scaled_TPM = nTPM / sum(nTPM))


write.csv(HPA.df, "5_7_HPA_target_gene_dataframe.csv", row.names = F)





## re glmm
setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
ego <- readRDS("5_7_GFAP-low_Weeks_old_FC_enrich.rds")
result2 <- subset(ego@result, pvalue < 0.01)

genes <- result2$geneID[c(7,9)] # genes in tissue development and wnt signal pathway
genes <- unique(unlist(strsplit(genes, "/")))

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_4_GFAP-low_log2FC_pseudobulk_list.rds")
setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
glmm_summary <- read.csv("5_6_GFAP-low_Weeks_old_FC_Model_summary.csv")

list <- list()
d <- l$pseudo.count
m <- l$metadata
m$Age <- m$weeks_old

for (i in genes) {
  Gene <- i
  m$Count <- d[i, ]
  
  g <- glmmTMB(Count ~ Age * Model + (1|GSE + GSM + sex + scsn), data = m)
  
  list[[i]] <- g
}



g1 <- plot_glmm_result(1, list, glmm_summary, d, m, "")
g2 <- plot_glmm_result(2, list, glmm_summary, d, m, "")
g3 <- plot_glmm_result(3, list, glmm_summary, d, m, "")
g4 <- plot_glmm_result(4, list, glmm_summary, d, m, "")
g5 <- plot_glmm_result(5, list, glmm_summary, d, m, "")
g6 <- plot_glmm_result(6, list, glmm_summary, d, m, "")
g7 <- plot_glmm_result(7, list, glmm_summary, d, m, "right")
g8 <- plot_glmm_result(8, list, glmm_summary, d, m, "")
g9 <- plot_glmm_result(9, list, glmm_summary, d, m, "")
g10 <- plot_glmm_result(10, list, glmm_summary, d, m, "")
g11 <- plot_glmm_result(11, list, glmm_summary, d, m, "")
g12 <- plot_glmm_result(12, list, glmm_summary, d, m, "")
g13 <- plot_glmm_result(13, list, glmm_summary, d, m, "")
g14 <- plot_glmm_result(14, list, glmm_summary, d, m, "right")
g15 <- plot_glmm_result(15, list, glmm_summary, d, m, "")
g16 <- plot_glmm_result(16, list, glmm_summary, d, m, "")
g17 <- plot_glmm_result(17, list, glmm_summary, d, m, "")
g18 <- plot_glmm_result(18, list, glmm_summary, d, m, "")
g19 <- plot_glmm_result(19, list, glmm_summary, d, m, "")
g20 <- plot_glmm_result(20, list, glmm_summary, d, m, "")
g21 <- plot_glmm_result(21, list, glmm_summary, d, m, "right")


(g1|g2|g3|g4|g5|g6|g7)/
  (g8|g9|g10|g11|g12|g13|g14)/
  (g15|g16|g17|g18|g19|g20|g21)


setwd("~/brain_blast/folder_for_paper/figures/output/5_glmm_sub_glia")
ggsave("5_7_GFAP-low_differentiation_GOs.pdf",
       width = 16.3, height = 8.3)






# for astrocyte, AD, age related genes

genes <- c("Bmpr1b", "Sox5", "Egfr", "Apc", "Tcf7l2")

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_4_GFAP-low_log2FC_pseudobulk_list.rds")
setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
glmm_summary <- read.csv("5_6_GFAP-low_Weeks_old_FC_Model_summary.csv")

list <- list()
d <- l$pseudo.count
m <- l$metadata
m$Age <- m$weeks_old

for (i in genes) {
  Gene <- i
  m$Count <- d[i, ]
  
  g <- glmmTMB(Count ~ Age * Model + (1|GSE + GSM + sex + scsn), data = m)
  
  list[[i]] <- g
}



g1 <- plot_glmm_result(1, list, glmm_summary, d, m, "") + theme(axis.title.x = element_blank())
g2 <- plot_glmm_result(2, list, glmm_summary, d, m, "") + theme(axis.title = element_blank())
g3 <- plot_glmm_result(3, list, glmm_summary, d, m, "") + theme(axis.title = element_blank())
g4 <- plot_glmm_result(4, list, glmm_summary, d, m, "") + theme(axis.title = element_blank())
g5 <- plot_glmm_result(5, list, glmm_summary, d, m, "right") + theme(axis.title = element_blank())


p1 <- g1|g2|g3|g4|g5





genes <- c("Bmpr1b", "Sox5", "Egfr", "Apc", "Tcf7l2")

setwd("~/brain_blast/folder_for_paper/analysis/data/5_glmm_sub_glia")
l <- readRDS("5_1_GFAP-low_pseudobulk_list.rds")
setwd("~/brain_blast/folder_for_paper/figures/data/5_glmm_sub_glia")
glmm_summary <- read.csv("5_6_GFAP-low_Weeks_old_Model_summary.csv")

list <- list()
d <- l$pseudo.count
m <- l$metadata
m$Age <- m$weeks_old

for (i in genes) {
  m$Count <- d[i, ]
  
  x <- m$Count
  
  disp <- (var(x, na.rm=TRUE)-mean(x, na.rm=TRUE))/(mean(x, na.rm=TRUE)**2)
  
  g <- glmer(Count ~ Age * Model + (1|GSE) + (1|GSM) + (1|sex) + (1|scsn), 
             data = m, family = MASS::negative.binomial(theta = 1/disp))
  
  list[[i]] <- g
}



g1 <- plot_glmm_result_lmer(1, list, glmm_summary, d, m, "")
g2 <- plot_glmm_result_lmer(2, list, glmm_summary, d, m, "") + theme(axis.title.y = element_blank())
g3 <- plot_glmm_result_lmer(3, list, glmm_summary, d, m, "") + theme(axis.title.y = element_blank())
g4 <- plot_glmm_result_lmer(4, list, glmm_summary, d, m, "") + theme(axis.title.y = element_blank())
g5 <- plot_glmm_result_lmer(5, list, glmm_summary, d, m, "right") + theme(axis.title.y = element_blank())


p2 <- g1|g2|g3|g4|g5


p1 / p2



setwd("~/brain_blast/folder_for_paper/figures/output/5_glmm_sub_glia")
ggsave("5_7_GFAP-low_count_vs_FC_differentiation_GOs.pdf",
       width = 10.8, height = 4.9)









plot_glmm_result <- function(i = 1, list, glmm_summary, d, m, lp = "") {
  
  i <- names(list)[i]

  new_df <- data.frame(Age = rep(seq(7, 53, 1), 2),
                       Model = rep(c("AD", "WT"), each = length(seq(7,53,1))))

  mod <- list[i][[1]]
  pre <- predict(mod, newdata = new_df, type = "response", se.fit = T, re.form = NA)
  
  new_df$pre <- pre$fit
  new_df$`95%CI` <- pre$se.fit * 1.96
  
  m$Count <- d[i, ]
  
  label <- subset(glmm_summary, gene == i)
  tag <- paste0(c("Age", "WT", "Age x WT"), ": ", 
                round(c(label[1,1], label[1,2], label[1,3]), 3), " (p=", 
                round(c(label[1,6], label[1,7], label[1,8]), 3), ")")
  tag <- paste(c("Effect size", tag), collapse = "\n")
  
  title <- paste0("Gene: ", i, "\n", tag)
  
  ggplot(mapping = aes(Age, fill = Model)) +
    geom_ribbon(aes(y = pre, ymin = pre -`95%CI`, ymax = pre + `95%CI`), new_df, alpha = 0.1) +
    geom_line(aes(y = pre, color = Model), new_df, alpha = 1) +
    geom_point(aes(y = Count, color = Model), m) +
    theme_minimal() +
    labs(y = "log2FC",
         x = "Age (weeks)") +
    theme(plot.title = element_text(size = 10),
          legend.position = lp,
          panel.grid.minor = element_blank()) +
    ggtitle(title)
  
}









plot_glmm_result_lmer <- function(i = 1, list, glmm_summary, d, m, lp = "") {
  
  i <- names(list)[i]
  
  new_df <- data.frame(Age = rep(seq(7, 53, 1), 2),
                       Model = rep(c("AD", "WT"), each = length(seq(7,53,1))))
  
  mod <- list[i][[1]]
  pre <- predict(mod, newdata = new_df, type = "response", se.fit = T, re.form = NA)
  
  new_df$pre <- pre$fit
  new_df$`95%CI` <- pre$se.fit * 1.96
  
  m$Count <- d[i, ]
  
  label <- subset(glmm_summary, gene == i)
  tag <- paste0(c("Age", "WT", "Age x WT"), ": ", 
                round(c(label[1,1], label[1,2], label[1,3]), 3), " (p=", 
                round(c(label[1,6], label[1,7], label[1,8]), 3), ")")
  tag <- paste(c("Effect size", tag), collapse = "\n")
  
  title <- paste0("Gene: ", i, "\n", tag)
  
  ggplot(mapping = aes(Age, fill = Model)) +
    geom_ribbon(aes(y = pre, ymin = pre -`95%CI`, ymax = pre + `95%CI`), new_df, alpha = 0.1) +
    geom_line(aes(y = pre, color = Model), new_df, alpha = 1) +
    geom_point(aes(y = Count, color = Model), m) +
    theme_minimal() +
    labs(y = "Median count",
         x = "Age (weeks)") +
    theme(plot.title = element_text(size = 10),
          legend.position = lp,
          panel.grid.minor = element_blank()) +
    ggtitle(title)
  
}
















