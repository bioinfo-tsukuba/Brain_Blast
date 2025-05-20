library(ggplot2)
library(dplyr)
library(tidyverse)
library(patchwork)
library(ggrepel)
library(Seurat)

library(ComplexHeatmap)

# install.packages("sjPlot")
library(sjPlot)


sub.project <- "2_semi_automated_celltype_annotation"
setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")



# check quality of DDQC and ScType in UMAP space 
# for GSM5341444 in GSE175546 as it contains c("IN", "EN", "OPC", "Astrocytes", "Microglia", "ODC", "EC")

d_before <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/1_GSE175546_GSM5341444_Before_DDQC.rds")
d_after <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/1_GSE175546_GSM5341444_After_DDQC.rds")

check_ddqc_sctype_quality(d_before, d_after)

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_mt_rp_umap.pdf",
       width = 14.2, height = 3.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_mt_rp_umap.png",
       width = 14.2, height = 3.5)



cellsexid <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250519_140118/sex_summary_cellsexid.csv")
set.seed(42)
ggplot(cellsexid, aes(Sex, Median_count)) +
  geom_violin(scale = "width") + geom_jitter(aes(color = Sex), width = 0.25, size = 0.5, alpha = 0.5) + 
  theme_minimal() + scale_color_manual(values = c("pink", "skyblue", "lightgreen", "gray80")) +
  scale_x_discrete(label = c("Female", "Male", "Mix", "Unknown")) +
  facet_wrap(~Genes, ncol = 4) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_cellsexid.pdf",
       width = 9, height = 4.2)
ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_cellsexid.png",
       width = 9, height = 4.2)


sex_df_wide <- read.csv(paste0("data/figure_data/", sub.project, "/2_sex_df.csv"))
sex_df_wide <- sex_df_wide %>% group_by(Sex) %>% mutate(Sex = paste0(Sex, " (n = ", length(GSM), ")"))
ggplot(sex_df_wide, aes(log10(X + 0.01), log10(Y + 0.01))) +
  geom_point(aes(color = Sex), size = 0.5) + 
  theme_minimal() + scale_color_manual(values = c("pink", "skyblue", "lightgreen", "gray80"), name = "Sex (n = # of GSM)") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(y = expression(log[10]*"(Mean Chr.Y gene count + 0.01)"), x = expression(log[10]*"(Mean Chr.X gene count + 0.01)"))

ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_XY.pdf",
       width = 5.2, height = 3.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_XY.png",
       width = 5.2, height = 3.5)


sex_df_wide <- read.csv(paste0("data/figure_data/", sub.project, "/2_sex_df.csv"))
sex_df_wide <- sex_df_wide %>% group_by(Sex) %>% mutate(Sex = paste0(Sex, " (n = ", length(GSM), ")"))
set.seed(42)
ggplot(sex_df_wide, aes(Sex, log10(X + 0.01) - log10(Y + 0.01))) +
  geom_violin(scale = "width") + geom_jitter(aes(color = Sex), width = 0.25, size = 0.5, alpha = 0.5) + 
  theme_minimal() + scale_color_manual(values = c("pink", "skyblue", "lightgreen", "gray80"), name = "Sex (n = # of GSM)") +
  labs(y = expression(log[10]*" "*frac("Mean Chr.X gene count" + 0.01, "Mean Chr.Y gene count" + 0.01))) +
  scale_x_discrete(label = c("Female", "Male", "Mix", "Unknown")) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))

ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution.pdf",
       width = 5.2, height = 3.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution.png",
       width = 5.2, height = 3.5)

sex_df_wide <- read.csv(paste0("data/figure_data/", sub.project, "/2_sex_df.csv"))
sex_df_wide$Z <- log10(sex_df_wide$X + 0.01) - log10(sex_df_wide$Y + 0.01)
sex_df_wide_m <- subset(sex_df_wide, Sex == "Male" & Z > 2)
sex_df_wide_m$Evidence <- "in GSM web page"
sex_df_wide_m$Evidence[1] <- "in paper"

sex_df_wide_f <- subset(sex_df_wide, Sex == "Female" & Z < 2)
sex_df_wide_f$Evidence <- "in GSM web page"
sex_df_wide_f$Evidence[7:10] <- "in paper"

sex_df_wide <- rbind(sex_df_wide_m, sex_df_wide_f)
set.seed(1)
sex_df_wide$x <- rnorm(nrow(sex_df_wide), 1 * (sex_df_wide$Sex == "Male"), 0.22)
ggplot(sex_df_wide, aes(x, log10(X + 0.01) - log10(Y + 0.01))) +
  geom_point(aes(color = Evidence), size = 2) +
  theme_minimal() + 
  labs(y = expression(log[10]*" "*frac("Mean Chr.X gene count" + 0.01, "Mean Chr.Y gene count" + 0.01))) +
  scale_x_continuous(label = c(rep("", 5), "Female", "Male", rep("", 4)), breaks = seq(-5, 5, 1), name = "Sex") +
  geom_text_repel(
    aes(label = GSM),
    subset(sex_df_wide, Sex == "Male"),
    nudge_x       = 3.5 - subset(sex_df_wide, Sex == "Male")$x,
    segment.size  = 0.2,
    segment.color = "grey50",
    direction     = "y",
    hjust         = 0,
    size = 3, max.overlaps = Inf
  ) +
  geom_text_repel(
    aes(label = GSM),
    subset(sex_df_wide, Sex == "Female"),
    nudge_x       = subset(sex_df_wide, Sex == "Female")$x - 1.5,
    segment.size  = 0.2,
    segment.color = "grey50",
    direction     = "y",
    hjust         = 1,
    size = 3, max.overlaps = Inf
  )

ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_suspective.pdf",
       width = 5.8, height = 3.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_suspective.png",
       width = 5.8, height = 3.5)






# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")


# split neurons to excitatory neurons and inhibitory neurons

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250519_140118/seq_metadata_summary.csv")

neural_transcriptome_meta_figures(d)

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_UMI_population_violin_box.pdf",
       width = 12.5, height = 3)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_UMI_population_violin_box.png",
       width = 12.5, height = 3)





d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250519_140118/sctype_score_summary.csv")
g1 <- sctype_violin(d)

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250519_140118/glial_marker_median_pseudobulk_count.csv")
d <- subset(d, Celltype %in% unique(d$Cell))
g2 <- marker_violin(d)


g3 <- (g2 / plot_spacer()) + plot_layout(heights = c(50, 0.5))
g4 <- (g1 / plot_spacer()) + plot_layout(heights = c(50, 1.5))
(g4 | g3) + plot_layout(widths = c(1, 1.25))

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_sctype_score_marker_gene_violin.pdf",
       width = 12, height = 4.8)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_sctype_score_marker_gene_violin.png",
       width = 12, height = 4.8)


s <- readRDS(paste0("data/figure_data/", sub.project, "/2_seurat_object_AST.rds"))

dimplot_featureplot_metadata(s, option = "H")
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_AST.pdf",
       width = 10.7, height = 3.4)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_AST.png",
       width = 10.7, height = 3.4)


# suspective_dataset <- data.frame(GSM = c("GSE285822", "GSE213446", "GSE166261", "GSE164782", "GSE180672",
#                                          "GSE164507", "GSE140399", "GSE206368", "GSE140510", "GSE143758",
#                                          "GSE150508", "GSE143796", "GSE142267", "GSE140793", "GSE198027",
#                                          "GSE175546", "GSE256417", "GSE184933"),
#                                  Evidence = "in GSE web page",
#                                  scsn = c(rep("sn", 10), rep("sc", 8)))
# s$UMAP1 <- s@reductions$umap@cell.embeddings[, 1]
# s$UMAP2 <- s@reductions$umap@cell.embeddings[, 2]
# m <- s@meta.data
# m2 <- rbind(subset(m, scsn == "sn" & UMAP2 < -1 & UMAP1 < 1), 
#             subset(m, scsn == "sc" & UMAP2 < 0 & UMAP2 > -3 & UMAP1 < 1 & UMAP1 > -2))
# g1 <- ggplot() + 
#   geom_point(aes(UMAP1, UMAP2, color = scsn), m, alpha = 0.2, size = 0.5) + 
#   geom_point(aes(UMAP1, UMAP2, color = scsn), m2, size = 1) + 
#   geom_rect(aes(xmin = -3, xmax = -0.4, ymax = -1, ymin = -7), fill = NA, color = "black", linewidth = 0.25) +
#   geom_rect(aes(xmin = -2, xmax = -0.2, ymax = -0.75, ymin = -3), fill = NA, color = "black", linewidth = 0.25) +
#   theme_minimal()
# g2 <- ggplot(suspective_dataset)



s <- readRDS(paste0("data/figure_data/", sub.project, "/2_seurat_object_MG.rds"))

dimplot_featureplot_metadata(s, option = "H")
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_MG.pdf",
       width = 10.7, height = 3.4)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_MG.png",
       width = 10.7, height = 3.4)


s <- readRDS(paste0("data/figure_data/", sub.project, "/2_seurat_object_ODC.rds"))

dimplot_featureplot_metadata(s, option = "H")
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_ODC.pdf",
       width = 10.7, height = 3.4)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_ODC.png",
       width = 10.7, height = 3.4)



# Subtype proportion AD vs WT

list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/3_astrocyte_proportion_change_over_time.rds")
g1 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/3_microglia_proportion_change_over_time.rds")
g2 <- plot_predict(list, print.summary = F)

list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/3_oligodendrocyte_proportion_change_over_time.rds")
g3 <- plot_predict(list, print.summary = F)

g1 | g2 | g3

ggsave("figure/2_semi_automated_celltype_annotation/3_glia_proportion_GLMM.pdf",
       width = 12, height = 2.7)
ggsave("figure/2_semi_automated_celltype_annotation/3_glia_proportion_GLMM.png",
       width = 12, height = 2.7)






## after you got GO-related genes


setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
df <- read.csv("2_4_pseudocount_GFAP-low_GO_genes.csv")


df$Celltype[df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
df$Celltype[df$Celltype == "Microglial cells"] <- "MG"
df$Celltype[df$Celltype == "GABAergic neurons"] <- "IN"
df$Celltype[df$Celltype == "Astrocytes"] <- "Ast"
df$Celltype[df$Celltype == "Glutamatergic neurons"] <- "EN"
df$Celltype[df$Celltype == "Oligodendrocytes"] <- "ODC"
df$Celltype[df$Celltype == "Endothelial cells"] <- "EC"


s <- df %>% group_by(Celltype) %>%
  summarise(len = length(unique(GSM)))
s <- s %>% group_by(Celltype) %>% summarise(n = paste0("n=", max(len))) # min and max were same
label <- paste0(s$Celltype, "\n", s$n)
label <- label[c(1, 7, 4, 3, 6, 5, 2)]

df$Celltype <- factor(df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
df$Gene <- factor(df$Gene, c(as.character(gene.levels)[20:1], "Lncpint"))

df <- df %>% group_by(Gene) %>% mutate(Scaled_count = (Count - min(Count)) / (max(Count) - min(Count)))
df <- df[order(df$Celltype), ]

p1 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "OPC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "OPC")
p2 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "IN")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "IN")
p3 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "EN")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "EN")
p4 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "ODC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "ODC")
p5 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "MG")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "MG")
p6 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "EC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "EC")

p <- rbind(p1,p2,p3,p4,p5,p6)
p$q <- p.adjust(p$p, method = "BH")

p.wide <- pivot_wider(p[, -2], names_from = "Cells", values_from = "q")

for (i in 2 : 7) {
  for (k in 1 : 21) {
    x <- p.wide[k, i]
    star <- paste(c("*", "*", "*", "")[c(1, 2, 3, 4)[which(c(x < 0.001, x < 0.01, x < 0.05, x >= 0.05))]], collapse = "")
    
    if (i == 2 & k == 1) {
      stat.df <- data.frame(star = star, Cell = colnames(p.wide)[i], Gene = p.wide$Gene[k], x = (i - 2) / 5 / 2 + 0.325, Celltype = "Ast")
    } else {
      stat.df <- rbind(stat.df, data.frame(star = star, Cell = colnames(p.wide)[i], Gene = p.wide$Gene[k], x = (i - 2) / 5 / 2 + 0.325, Celltype = "Ast"))
    }
  }
}

stat.df$Celltype <- factor(stat.df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
stat.df$Cell <- factor(stat.df$Cell, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")


df1 <- subset(df, Gene %in% c(gene.levels[1 : 10], "Lncpint"))
df2 <- subset(df, Gene %in% gene.levels[11 : 20])
stat.df1 <- subset(stat.df, Gene %in% c(gene.levels[1 : 10], "Lncpint"))
stat.df2 <- subset(stat.df, Gene %in% gene.levels[11 : 20])



g2 <- ggplot(df1, 
             aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x, 1.5, label = star, color = Cell), stat.df1, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(3, 2, 1, 6, 5, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 3, 2, 1, 6, 5, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1),
        axis.title.y = element_blank()) +
  labs(x = "Celltype")



g3 <- ggplot(df2, 
             aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x, 1.5, label = star, color = Cell), stat.df2, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(3, 2, 1, 6, 5, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 3, 2, 1, 6, 5, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(x = "Celltype", y = "Min-max scaled median normalized count")

(g1 | g3 | g2) + plot_layout(widths = c(0.65, 1, 1.05))

setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_4_GFAP-low_target_gene_count_and_HPA_heatmap.pdf",
       width = 12.3, height = 6.4)








setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
df <- read.csv("2_7_pseudocount_nb_GFAP-low_GO_genes.csv")


df$Celltype[df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
df$Celltype[df$Celltype == "Microglial cells"] <- "MG"
df$Celltype[df$Celltype == "GABAergic neurons"] <- "IN"
df$Celltype[df$Celltype == "Astrocytes"] <- "Ast"
df$Celltype[df$Celltype == "Glutamatergic neurons"] <- "EN"
df$Celltype[df$Celltype == "Oligodendrocytes"] <- "ODC"
df$Celltype[df$Celltype == "Endothelial cells"] <- "EC"


s <- df %>% group_by(Celltype) %>%
  summarise(len = length(unique(GSM)))
s <- s %>% group_by(Celltype) %>% summarise(n = paste0("n=", max(len))) # min and max were same
label <- paste0(s$Celltype, "\n", s$n)
label <- label[c(1, 7, 4, 3, 6, 5, 2)]

df$Celltype <- factor(df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))


df <- df %>% group_by(Gene) %>% 
  mutate(Scaled_count = (Count - min(Count, na.rm = T)) / (max(Count, na.rm = T) - min(Count, na.rm = T)))
df <- df[order(df$Celltype), ]

p1 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "OPC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "OPC")
p2 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "IN")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "IN")
p3 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "EN")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "EN")
p4 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "ODC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "ODC")
p5 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "MG")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "MG")
p6 <- df %>% group_by(Gene) %>% filter(Celltype %in% c("Ast", "EC")) %>% summarise(p = wilcox.test(Count ~ Celltype, alternative = "greater")$p.value, Cells = "EC")

p <- rbind(p1,p2,p3,p4,p5,p6)
p$q <- p.adjust(p$p, method = "BH")

p.wide <- pivot_wider(p[, -2], names_from = "Cells", values_from = "q")

for (i in 2 : 7) {
  for (k in 1 : 20) {
    x <- p.wide[k, i]
    star <- paste(c("*", "*", "*", "")[c(1, 2, 3, 4)[which(c(x < 0.001, x < 0.01, x < 0.05, x >= 0.05))]], collapse = "")
    
    if (i == 2 & k == 1) {
      stat.df <- data.frame(star = star, Cell = colnames(p.wide)[i], Gene = p.wide$Gene[k], x = (i - 2) / 5 / 2 + 0.325, Celltype = "Ast")
    } else {
      stat.df <- rbind(stat.df, data.frame(star = star, Cell = colnames(p.wide)[i], Gene = p.wide$Gene[k], x = (i - 2) / 5 / 2 + 0.325, Celltype = "Ast"))
    }
  }
}

stat.df$Celltype <- factor(stat.df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
stat.df$Cell <- factor(stat.df$Cell, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))

# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")

gene.levels <- unique(df$Gene)

df1 <- subset(df, Gene %in% c(gene.levels[1 : 10]))
df2 <- subset(df, Gene %in% gene.levels[11 : 20])
stat.df1 <- subset(stat.df, Gene %in% c(gene.levels[1 : 10]))
stat.df2 <- subset(stat.df, Gene %in% gene.levels[11 : 20])



g2 <- ggplot(df1, 
             aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x, 1.5, label = star, color = Cell), stat.df1, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(3, 2, 1, 6, 5, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 3, 2, 1, 6, 5, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(x = "Celltype", y = "Min-max scaled median normalized count")

g2
setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_7_GFAP-low_target_gene_count_1.pdf",
       width = 4.2, height = 6.4)



g3 <- ggplot(df2, 
             aes(y = Scaled_count, fill = Celltype)) +
  geom_abline(slope = 0, intercept = 0, linewidth = 0.5, color = "gray30") +
  geom_violin(aes(0.5), scale = "width", linewidth = 0.1, width = 0.5) +
  geom_text(aes(x, 1.5, label = star, color = Cell), stat.df2, angle = 90, size = 3.5) +
  scale_color_manual(values = colorBlindGrey8[c(3, 2, 1, 6, 5, 7)]) +
  theme_classic() +
  scale_y_continuous(breaks = c(0, 1), label = c("Min", "Max"), 
                     expand = expansion(mult = c(0.1, 0.3))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)),
                     position = "top") +
  scale_fill_manual(values = colorBlindGrey8[c(4, 3, 2, 1, 6, 5, 7)]) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  facet_grid(Gene~Celltype, scales = "free_y", space='free_x', switch = "y") +
  theme(strip.placement = "outside", legend.position = "none",
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        strip.background = element_rect(color = NA),
        strip.text.y.left = element_text(angle = 0, hjust = 1)) +
  labs(x = "Celltype", y = "Min-max scaled median normalized count")

g3

setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_7_GFAP-low_target_gene_count_2.pdf",
       width = 4.2, height = 6.4)










setwd("~/brain_blast/folder_for_paper/analysis/data/4_glmm_all_glia")
effect <- read.csv("4_5_all_glia_age_model_related_genes.csv")

setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
df <- read.csv("2_5_pseudocount_all_glia_age_model_effect_genes.csv")


df$Celltype[df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
df$Celltype[df$Celltype == "Microglial cells"] <- "MG"
df$Celltype[df$Celltype == "GABAergic neurons"] <- "IN"
df$Celltype[df$Celltype == "Astrocytes"] <- "Ast"
df$Celltype[df$Celltype == "Glutamatergic neurons"] <- "EN"
df$Celltype[df$Celltype == "Oligodendrocytes"] <- "ODC"
df$Celltype[df$Celltype == "Endothelial cells"] <- "EC"


df <- df %>% group_by(Celltype, Gene) %>% 
  summarise(Count = mean(Count))
df <- df %>% group_by(Gene) %>% 
  mutate(Scaled_count = (Count - min(Count)) / (max(Count) - min(Count)))
df$Celltype <- factor(df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))



a <- subset(df, Celltype == "Ast")
df$Gene <- factor(df$Gene, levels = unique(a$Gene)[order(-a$Scaled_count)])
e <- effect[effect$Celltype == "astrocyte", ]
p1 <- my_venn(e, "none")
g1 <- my_heatmap(df, e)


a <- subset(df, Celltype == "MG")
df$Gene <- factor(df$Gene, levels = unique(a$Gene)[order(-a$Scaled_count)])
e <- effect[effect$Celltype == "microglia", ]
p2 <- my_venn(e, "none")
g2 <- my_heatmap(df, e)


a <- subset(df, Celltype == "ODC")
df$Gene <- factor(df$Gene, levels = unique(a$Gene)[order(-a$Scaled_count)])
e <- effect[effect$Celltype == "oligodendrocyte", ]
p3 <- my_venn(e, "none")
g3 <- my_heatmap(df, e)


((p1+g1+plot_layout(widths = c(1, 3.5))) / 
    (p2+g2+plot_layout(widths = c(1, 3.5))) / 
    (p3+g3+plot_layout(widths = c(1, 3.5)))) 

setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_4_4_5_glia_effect_heatmap.pdf",
       width = 7.3, height = 7.5)





# statistical test for astrocyte
setwd("~/brain_blast/folder_for_paper/figures/data/2_semi_automated_celltype_annotation")
df <- read.csv("2_5_pseudocount_all_glia_age_model_effect_genes.csv")

df$Celltype[df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
df$Celltype[df$Celltype == "Microglial cells"] <- "MG"
df$Celltype[df$Celltype == "GABAergic neurons"] <- "IN"
df$Celltype[df$Celltype == "Astrocytes"] <- "Ast"
df$Celltype[df$Celltype == "Glutamatergic neurons"] <- "EN"
df$Celltype[df$Celltype == "Oligodendrocytes"] <- "ODC"
df$Celltype[df$Celltype == "Endothelial cells"] <- "EC"

df$Celltype <- factor(df$Celltype, levels = c("Ast", "OPC", "IN", "EN", "ODC", "MG", "EC"))
df <- df %>% group_by(Gene) %>% mutate(Scaled_count = (Count - min(Count)) / (max(Count) - min(Count)))


target.genes <- c("Efr3b", "Prnp", "Selenos", "Slc25a3", "mt-Co3")
my_wilcox.test(df, "Ast", target.genes = target.genes)

setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_4_astrocyte_effect_genes_high_specificity.pdf",
       width = 4.5, height = 3)




# for microglia

target.genes <- c("0610040J01Rik", "Cfh", "Csmd3", "Dock4", "Fcgr1", "Fhit", "Ftl1", "H2-Aa",
                  "Hspa1b", "Mitf", "Nfkbiz", "Pabpc1", "Rps24", "Rps28", "Sgk1", "Unc93b1")
my_wilcox.test(df, "MG", target.genes = target.genes)


setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_4_microglia_effect_genes_high_specificity.pdf",
       width = 4.5, height = 9)


# for oligodendrocyte

target.genes <- c("Cdh20", "Grm3", "Itpk1", "Magi2", "Mrfap1", "Ninj2", "Plekhg1", "Psat1",
                  "Ptgds", "Rnf7", "Sept4", "Sox2ot", "Spcs1", "Syt11", "Tmem151a")
my_wilcox.test(df, "ODC", target.genes = target.genes)


setwd("~/brain_blast/folder_for_paper/figures/output/2_semi_automated_celltype_annotation")
ggsave("2_4_oligodendrocyte_effect_genes_high_specificity.pdf",
       width = 4.5, height = 9)



