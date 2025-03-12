library(lme4)
# install.packages("sjPlot")
library(sjPlot)
# install.packages("glmmTMB")
library(glmmTMB)

library(patchwork)
library(ggplot2)
library(igraph)

install.packages("ggVennDiagram")
library(ggVennDiagram)
install.packages("ggtext")
library(ggtext)




sub.project <- "4_glmm_all_glia"

setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")




glmm_summary_list <- readRDS(paste0("data/figure_data/", sub.project, "/5_astrocyte_glmm_significant_gene_function.rds"))

integrate_venn_heatmap(glmm_summary_list, width.layout = c(1, 1, 5))

ggsave(paste0("figure/", sub.project, "/5_astrocyte_glmm_venn_heatmap.png"),
       width = 12.9, height = 2.9)
ggsave(paste0("figure/", sub.project, "/5_astrocyte_glmm_venn_heatmap.pdf"),
       width = 12.9, height = 2.9)




glmm_summary_list <- readRDS(paste0("data/figure_data/", sub.project, 
                                    "/5_microglia_glmm_significant_gene_function.rds"))

integrate_venn_heatmap(glmm_summary_list, width.layout = c(1, 1, 5))

ggsave(paste0("figure/", sub.project, "/5_microglia_glmm_venn_heatmap.png"),
       width = 12.9, height = 2.9)
ggsave(paste0("figure/", sub.project, "/5_microglia_glmm_venn_heatmap.pdf"),
       width = 12.9, height = 2.9)



glmm_summary_list <- readRDS(paste0("data/figure_data/", sub.project, 
                                    "/5_oligodendrocyte_glmm_significant_gene_function.rds"))

integrate_venn_heatmap(glmm_summary_list, width.layout = c(1, 1, 5))

ggsave(paste0("figure/", sub.project, "/5_oligodendrocyte_glmm_venn_heatmap.png"),
       width = 12.9, height = 3.4)
ggsave(paste0("figure/", sub.project, "/5_oligodendrocyte_glmm_venn_heatmap.pdf"),
       width = 12.9, height = 3.4)








genes <- c("Bmpr1b", "Tox", "Egfr", "Vcl", "Cdh2", "Tcf7l2", "Znrf3")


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
g5 <- plot_glmm_result(5, list, glmm_summary, d, m, "") + theme(axis.title = element_blank())
g6 <- plot_glmm_result(6, list, glmm_summary, d, m, "") + theme(axis.title = element_blank())
g7 <- plot_glmm_result(7, list, glmm_summary, d, m, "right") + theme(axis.title = element_blank())


g1|g2|g3|g4|g5|g6|g7

setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")
ggsave("4_3_5_7_GFAP-low_count_vs_FC_differentiation_GOs.pdf",
       width = 13.2, height = 4.8)




setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
l <- readRDS("4_1_astrocyte_pseudobulk_list.rds")
glmm_summary <- read.csv("4_3_astrocyte_Weeks_old_Model_summary.csv")

genes <- c("Slc1a2", "Gja1", "Cspg5", "Clu", "Slc1a3")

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



g1 <- plot_glmm_result_lmer(list, genes[1], glmm_summary, "")
g2 <- plot_glmm_result_lmer(list, genes[2], glmm_summary, "") + theme(axis.title.y = element_blank())
g3 <- plot_glmm_result_lmer(list, genes[3], glmm_summary, "") + theme(axis.title.y = element_blank())
g4 <- plot_glmm_result_lmer(list, genes[4], glmm_summary, "") + theme(axis.title.y = element_blank())
g5 <- plot_glmm_result_lmer(list, genes[5], glmm_summary) + theme(axis.title.y = element_blank())


g1|g2|g3|g4|g5

setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")
ggsave("4_6_astrocytes_synaptic_function.pdf",
       width = 11.2, height = 2.4)






setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
l <- readRDS("4_1_oligodendrocyte_pseudobulk_list.rds")
glmm_summary <- read.csv("4_3_oligodendrocyte_Weeks_old_Model_summary.csv")

genes <- c("Mbp", "Plp1", "Cnp", "Mobp", "Mal", "Ermn", "Gpm6b", "Cldn11", "Tubb4a")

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




g1 <- plot_glmm_result_lmer(list, genes[1], glmm_summary, "")
g2 <- plot_glmm_result_lmer(list, genes[2], glmm_summary, "") + theme(axis.title.y = element_blank())
g3 <- plot_glmm_result_lmer(list, genes[3], glmm_summary, "") + theme(axis.title.y = element_blank())
g4 <- plot_glmm_result_lmer(list, genes[4], glmm_summary, "") + theme(axis.title.y = element_blank())
g5 <- plot_glmm_result_lmer(list, genes[5], glmm_summary, "") + theme(axis.title.y = element_blank())
g6 <- plot_glmm_result_lmer(list, genes[6], glmm_summary, "") + theme(axis.title.y = element_blank())
g7 <- plot_glmm_result_lmer(list, genes[7], glmm_summary, "") + theme(axis.title.y = element_blank())
g8 <- plot_glmm_result_lmer(list, genes[8], glmm_summary, "") + theme(axis.title.y = element_blank())
g9 <- plot_glmm_result_lmer(list, genes[9], glmm_summary) + theme(axis.title.y = element_blank())

(g1|g2|g3|g4|g5) / ((g6|g7|g8|g9|plot_spacer()) + 
                      plot_layout(widths = c(1,1,1,1,0.35)))

setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")
ggsave("4_6_oligodendrocytes_myelination.pdf",
       width = 10, height = 4.3)







setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
l <- readRDS("4_1_microglia_pseudobulk_list.rds")
glmm_summary <- read.csv("4_3_microglia_Weeks_old_Model_summary.csv")

genes <- c("P2ry12", "P2ry13", "Fcrls", "Tmem119", "Cd68", 
           "Ctsb", "Ctsl", "Grn", "Lgmn")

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




g1 <- plot_glmm_result_lmer(list, genes[1], glmm_summary, "")
g2 <- plot_glmm_result_lmer(list, genes[2], glmm_summary, "") + theme(axis.title.y = element_blank())
g3 <- plot_glmm_result_lmer(list, genes[3], glmm_summary, "") + theme(axis.title.y = element_blank())
g4 <- plot_glmm_result_lmer(list, genes[4], glmm_summary, "") + theme(axis.title.y = element_blank())
g5 <- plot_glmm_result_lmer(list, genes[5], glmm_summary, "") + theme(axis.title.y = element_blank())
g6 <- plot_glmm_result_lmer(list, genes[6], glmm_summary, "") + theme(axis.title.y = element_blank())
g7 <- plot_glmm_result_lmer(list, genes[7], glmm_summary, "") + theme(axis.title.y = element_blank())
g8 <- plot_glmm_result_lmer(list, genes[8], glmm_summary, "") + theme(axis.title.y = element_blank())
g9 <- plot_glmm_result_lmer(list, genes[9], glmm_summary) + theme(axis.title.y = element_blank())

(g1|g2|g3|g4|g5) / ((g6|g7|g8|g9|plot_spacer()) + 
                      plot_layout(widths = c(1,1,1,1,0.35)))

setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")
ggsave("4_6_microglia_phagocytosis.pdf",
       width = 10, height = 4.3)











setwd("~/brain_blast/folder_for_paper/figures/data/4_glmm_all_glia")
p <- readRDS("4_6_oligodendrocyte_effect_genes.rds")

g <- levels(p[[3]][["data"]][["Gene"]])
intersect(g, alz.genes)

p + plot_layout(width = c(1,1,4))
setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")

ggsave("4_6_oligodendrocyte_genes.pdf", 
       width = 12.7, height = 3.2)

setwd("~/brain_blast/folder_for_paper/metadata")

alz.genes <- read.table("GWAS_catalog_MONDO_0004975_alzheimer_mouse.tsv", header = T)
alz.genes <- as.character(alz.genes[, 1])


setwd("~/brain_blast/folder_for_paper/figures/data/4_glmm_all_glia")
p <- readRDS("4_6_astrocyte_effect_genes.rds")

g <- levels(p[[3]][["data"]][["Gene"]])
intersect(g, alz.genes)

p + plot_layout(width = c(1,1,2.25))
setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")

ggsave("4_6_astrocyte_genes.pdf", 
       width = 10.5, height = 3.2)


setwd("~/brain_blast/folder_for_paper/figures/data/4_glmm_all_glia")
p <- readRDS("4_6_microglia_effect_genes.rds")

g <- levels(p[[3]][["data"]][["Gene"]])
intersect(g, alz.genes)

p + plot_layout(width = c(1,1,5))
setwd("~/brain_blast/folder_for_paper/figures/output/4_glmm_all_glia")

ggsave("4_6_microglia_genes.pdf", 
       width = 15, height = 3.2)










plot_glmm_result_lmer <- function(list, gene, glmm_summary, lp = "right") {
  model <- list[[gene]]
  s <- glmm_summary[glmm_summary$gene == gene, ]
  if (nrow(s) == 0) {
    s <- rep(NA, 7)
  }
  title <- paste0(gene, "\n",
                  "Age: ", paste0(round(s[1], 3), " (p=", round(s[6], 3), ")\n"), 
                  "WT: ", paste0(round(s[2], 3), " (p=", round(s[7], 3), ")\n"), 
                  "Age x WT: ", paste0(round(s[3], 3), " (p=", round(s[8], 3), ")"))
  
  
  df <- model@frame
  
  g <- plot_model(model, type = "pred", 
                  terms = c("Age", "Model"))
  
  g <- ggplot_build(g)$data
  
  d1 <- df[, c("Count", "Age", "Model")]
  d2 <- data.frame(Count = g[[1]]$y,
                   Age = g[[1]]$x,
                   Model = g[[1]]$fill,
                   ymax = g[[2]]$ymax,
                   ymin = g[[2]]$ymin)
  d2$Model <- c("AD", "WT")[match(d2$Model, unique(d2$Model))]
  
  label <- as.data.frame(table(d1$Model))
  label <- paste0(label$Var1, " (n=", label$Freq, ")")
  
  
  ggplot(mapping = aes(Age, Count, group = Model)) +
    geom_ribbon(aes(ymax = ymax, ymin = ymin, fill = Model), 
                d2, alpha = 0.15) +
    geom_line(aes(color = Model), d2, size = 1.25) +
    geom_point(aes(color = Model), d1, size = 1) +
    theme_minimal() +
    labs(x = "Age (weeks)", y = "Median norm. count",
         fill = "Mouse model", color = "Mouse model") + 
    scale_y_continuous(trans = "log10") +
    scale_color_discrete(label = label) +
    scale_fill_discrete(label = label) +
    theme(legend.position = lp,
          plot.title = element_text(size = 8),
          panel.grid.minor = element_blank()) +
    ggtitle(title)
}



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
    theme(plot.title = element_text(size = 8),
          legend.position = lp,
          panel.grid.minor = element_blank()) +
    ggtitle(title)
  
}









