library(ggplot2)
library(dplyr)
library(ggforce)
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
if (!("umap" %in% names(d_after@reductions))) {
  d_after <- RunUMAP(d_after, dims = 1:30)
}
if (!("umap" %in% names(d_before@reductions))) {
  d_before <- RunUMAP(d_before, dims = 1:30)
}
check_ddqc_sctype_quality(d_before, d_after)

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_mt_rp_umap.pdf",
       width = 14.9, height = 7.8)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_mt_rp_umap.png",
       width = 14.9, height = 7.8)



cellsexid <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/sex_summary_cellsexid.csv")

cellsexid.test <- subset(cellsexid, Sex %in% c("Male", "Female"))
p <- cellsexid.test %>% group_by(Genes) %>%
  summarise(p = wilcox.test(Median_count ~ Sex)$p.value)
p$p.adj <- p.adjust(p$p, method = "bonferroni")
# # A tibble: 12 × 3
# Genes             p      p.adj
# <chr>         <dbl>      <dbl>
#   1 Ddx3y      3.65e- 4   4.02e- 3
# 2 Eif2s3y    2.77e- 9   3.05e- 8
# 3 Gm42418    2.62e- 1   1   e+ 0
# 4 Kdm5d    NaN        NaN       
# 5 Lars2      2.06e- 2   2.27e- 1
# 6 Rpl35      1.08e- 2   1.19e- 1
# 7 Rpl9-ps6   5.12e-16   5.64e-15
# 8 Rps27      1.94e- 2   2.13e- 1
# 9 Rps27rt    6.34e- 7   6.98e- 6
# 10 Uba52      1.91e- 5   2.11e- 4
# 11 Uty        1.24e-11   1.37e-10
# 12 Xist       1.69e-78   1.86e-77

cellsexid <- cellsexid %>% group_by(Sex) %>% 
  mutate(Sex = paste0(Sex, "\n(n=", length(unique(GSM)), ")"))
set.seed(42)
ggplot(cellsexid, aes(Sex, Median_count)) +
  geom_violin(scale = "width") + geom_jitter(aes(color = Sex), width = 0.25, size = 0.5, alpha = 0.5) + 
  theme_minimal() + scale_color_manual(values = c("pink", "skyblue", "lightgreen", "gray80")) +
  scale_x_discrete(label = c("Female", "Male", "Mix", "Unknown")) +
  facet_wrap(~Genes, ncol = 4, scales = "free_y") + ylab("Median count (all cells in GSM datasets)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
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

set.seed(42)
g1 <- ggplot(subset(sex_df_wide, grepl("ale", Sex)), 
             aes(Sex, log10(X + 0.01) - log10(Y + 0.01))) +
  geom_violin(scale = "width") + geom_jitter(aes(color = Sex), width = 0.25, size = 0.5, alpha = 0.5) + 
  geom_rect(aes(xmin = 0.7, xmax = 1.3, ymax = 2, ymin = 1.5), fill = NA, color = "black", linewidth = 0.25) +
  geom_rect(aes(xmin = 1.7, xmax = 2.3, ymax = 2, ymin = 3.8), fill = NA, color = "black", linewidth = 0.25) +
  theme_minimal() + scale_color_manual(values = c("pink", "skyblue")) +
  labs(y = expression(log[10]*" "*frac("Mean Chr.X gene count" + 0.01, "Mean Chr.Y gene count" + 0.01))) +
  scale_x_discrete(label = c("Female", "Male")) +
  theme(legend.position = "top")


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
g2 <- ggplot(sex_df_wide, aes(x, log10(X + 0.01) - log10(Y + 0.01))) +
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
  ) + theme(legend.position = "top", axis.title.y = element_blank())
(g1 | g2) + plot_layout(width = c(1, 1.5))

ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_suspective.pdf",
       width = 5.8, height = 3.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_suspective.png",
       width = 5.8, height = 3.5)



# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#F0E442")


# split neurons to excitatory neurons and inhibitory neurons

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/seq_metadata_summary.csv")

neural_transcriptome_meta_figures(d)

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_UMI_population_violin_box.pdf",
       width = 12.5, height = 3)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_UMI_population_violin_box.png",
       width = 12.5, height = 3)





d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/sctype_score_summary.csv")
g1 <- sctype_violin(d)

d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/glial_marker_median_pseudobulk_count.csv")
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

dimplot_featureplot_metadata(s, option = "H", theta = 70)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_AST.pdf",
       width = 10.7, height = 3.6)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_AST.png",
       width = 10.7, height = 3.6)



s$UMAP1 <- s@reductions$umap@cell.embeddings[, 1]
s$UMAP2 <- s@reductions$umap@cell.embeddings[, 2]
m <- s@meta.data
m[, c("UMAP1", "UMAP2")] <- as.matrix(m[, c("UMAP1", "UMAP2")]) %*% matrix(c(cos(70 / 180 * pi), -sin(70 / 180 * pi),
                                                                             sin(70 / 180 * pi),  cos(70 / 180 * pi)),
                                                                           nrow = 2)
m2 <- rbind(subset(m, scsn == "sn" & UMAP2 < 2.5 & UMAP1 < -1.25 & UMAP2 > -2.5 & UMAP1 > -6),
            subset(m, scsn == "sc" & UMAP2 < 1.5 & UMAP2 > -2 & UMAP1 < 0.5 & UMAP1 > -2.5))
m3 <- m2 %>% group_by(GSE) %>% filter(UMAP2 == max(UMAP2))
g1 <- ggplot() +
  geom_point(aes(UMAP1, UMAP2, color = scsn), m, alpha = 0.2, size = 0.5) +
  geom_point(aes(UMAP1, UMAP2, color = scsn), m2, size = 1) +
  geom_rect(aes(xmin = -6, xmax = -1.25, ymax = 2.5, ymin = -2.5), fill = NA, color = "black", linewidth = 0.25) +
  geom_rect(aes(xmin = -2.5, xmax = 0.5, ymax = 1.5, ymin = -2), fill = NA, color = "black", linewidth = 0.25) +
  theme_minimal()
g2 <- ggplot(m2, aes(UMAP1, UMAP2, group = GSE, color = scsn)) + 
  geom_point(size = 1.5) + geom_line(linewidth = 0.5) +
  geom_text_repel(
    aes(label = GSE),
    subset(m3, scsn == "sn"), color = "black",
    nudge_x       = -8 - subset(m3, scsn == "sn")$UMAP1,
    segment.size  = 0.2,
    segment.color = "grey50",
    direction     = "y",
    hjust         = 1,
    size = 3, max.overlaps = Inf
  ) +
  geom_text_repel(
    aes(label = GSE),
    subset(m3, scsn == "sc"), color = "black",
    nudge_x       = 3 - subset(m3, scsn == "sc")$UMAP1,
    segment.size  = 0.2,
    segment.color = "grey50",
    direction     = "y",
    hjust         = 0,
    size = 3, max.overlaps = Inf
  ) + theme_minimal()
(g1 + theme(legend.position = "top")) | (g2 + theme(legend.position = "top"))

ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_scsn_AST.pdf",
       width = 7, height = 4.2)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_scsn_AST.png",
       width = 7, height = 4.2)


s <- readRDS(paste0("data/figure_data/", sub.project, "/2_seurat_object_MG.rds"))

dimplot_featureplot_metadata(s, option = "H", theta = 20)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_MG.pdf",
       width = 10.7, height = 3.6)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_MG.png",
       width = 10.7, height = 3.6)


s <- readRDS(paste0("data/figure_data/", sub.project, "/2_seurat_object_ODC.rds"))

dimplot_featureplot_metadata(s, option = "H", theta = 100)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_ODC.pdf",
       width = 10.7, height = 3.6)
ggsave("figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_ODC.png",
       width = 10.7, height = 3.6)




ad_gene <- read.csv("data/original_data/2_semi_automated_celltype_annotation/0_human_AD_associated_genes.csv")

df <- read.csv(paste0("data/figure_data/", sub.project, "/3_AST_gene_list_upset.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 3.5, add_y = 0) + labs(fill = "")
ggsave("figure/2_semi_automated_celltype_annotation/3_AST_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/2_semi_automated_celltype_annotation/3_AST_glmm_upset.png",
       width = 3.8, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_MG_gene_list_upset.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, size = 2.8) + labs(fill = "Fixed effect")
ggsave("figure/2_semi_automated_celltype_annotation/3_MG_glmm_upset_AD_genes.pdf",
       width = 5.2, height = 4.4)
ggsave("figure/2_semi_automated_celltype_annotation/3_MG_glmm_upset_AD_genes.png",
       width = 5.2, height = 4.4)


df <- read.csv(paste0("data/figure_data/", sub.project, "/3_ODC_gene_list_upset.csv"))
GoI <- unique(subset(df, Gene %in% ad_gene$Mouse)$Gene)
plot_upset(df, GoI = GoI, add_y = 0, size = 3.5) + labs(fill = "")
ggsave("figure/2_semi_automated_celltype_annotation/3_ODC_glmm_upset.pdf",
       width = 3.8, height = 4.4)
ggsave("figure/2_semi_automated_celltype_annotation/3_ODC_glmm_upset.png",
       width = 3.8, height = 4.4)


df <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/seq_metadata_summary.csv")
df_n <- df %>% group_by(Celltype) %>% summarise(n = length(GSM))
ggplot(df_n, aes(reorder(Celltype, -n), n)) + 
  geom_bar(stat = "identity", fill = "gray90", color = "gray10") + 
  geom_text(aes(label = n), nudge_y = 75) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_classic() + labs(x = "Celltype", y = "GSM #") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_dataset_num.pdf",
       width = 3.3, height = 3.4)
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_dataset_num.png",
       width = 3.3, height = 3.4)


df <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/seq_metadata_summary.csv")
df_n <- df %>% group_by(Celltype) %>% summarise(n = sum(nCell))
ggplot(df_n, aes(reorder(Celltype, -n), n)) + 
  geom_bar(stat = "identity", fill = "gray90", color = "gray10") + 
  geom_text(aes(label = n), nudge_y = 70000) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), breaks = seq(0, 1200000, 300000), labels = c("0", "3M", "6M", "9M", "12M")) +
  theme_classic() + labs(x = "Celltype", y = "Total # of cells (M: million)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_num.pdf",
       width = 5, height = 3.4)
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_num.png",
       width = 5, height = 3.4)


# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00")
total_ncell <- 6598076
df_n <- rbind(df_n, data.frame(Celltype = "Others", n = total_ncell - sum(df_n$n)))
df_n$Celltype <- c("AST", "EC", "IN", "EN", "MG", "OPC", "ODC", "Others")
df_n$Celltype <- factor(df_n$Celltype, levels = c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC", "Others"))

df_n <- df_n[match(levels(df_n$Celltype), df_n$Celltype)[nrow(df_n) : 1], ]
df_n$pos <- df_n$n / 2 + cumsum(c(0, df_n$n[-nrow(df_n)]))
df_n$label <- paste0(df_n$Celltype, "\n", round(df_n$n / total_ncell * 100, 1), "%")

ggplot() +
  geom_bar(aes(1, n, fill = Celltype), df_n, stat = "identity", position = position_stack(), color = "white", alpha = 0.75) +
  geom_text(aes(0, 0), label = "Total cell #\n6,598,076") +
  geom_text(aes(1.8, pos, label = label), df_n, lineheight = 0.9) +
  scale_fill_manual(values = c(colorBlindGrey8, "gray95")) +
  coord_polar(theta = "y") + scale_y_reverse() + theme_void() +
  theme(plot.margin = margin(0, 1, 0, 1, "lines"), legend.position = "none")
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_percentage.pdf",
       width = 4, height = 3.8)
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_percentage.png",
       width = 4, height = 3.8)



colorBlindGrey8   <- c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00")
df <- read.csv("data/figure_data/2_semi_automated_celltype_annotation/1_dataset_num_including_others.csv")
df$fill <- "Others"
df$fill[df$Celltype == "Oligodendrocyte precursor cells"] <- "OPC"
df$fill[df$Celltype == "Microglial cells"] <- "MG"
df$fill[df$Celltype == "GABAergic neurons"] <- "IN"
df$fill[df$Celltype == "Glutamatergic neurons"] <- "EN"
df$fill[df$Celltype == "Oligodendrocytes"] <- "ODC"
df$fill[df$Celltype == "Endothelial cells"] <- "EC"
df$fill[df$Celltype == "Astrocytes"] <- "AST"
df$fill <- factor(df$fill, c("EN", "IN", "OPC", "AST", "MG", "ODC", "EC", "Others"))
ggplot(df, aes(reorder(Celltype, -n_GSM), n_GSM, fill = fill)) + 
  geom_bar(stat = "identity", color = "gray10") + 
  geom_text(aes(label = n_GSM), nudge_y = 75) + 
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_classic() + labs(x = "Celltype", y = "GSM #") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = c(1, 1), legend.justification = c(1, 1),
        legend.title = element_blank(), legend.background = element_rect(fill = NA)) +
  scale_fill_manual(values = c(colorBlindGrey8, "gray95")) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE))
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_dataset_num_with_other.pdf",
       width = 11.5, height = 3.4)
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_dataset_num_with_other.png",
       width = 11.5, height = 3.4)

ggplot(df, aes(reorder(paste0(Celltype, "   \n(", gsub(" ", "",format(n_Cell, big.mark = ",")), ")"), -n_Cell), n_Cell, fill = fill)) + 
  geom_bar(stat = "identity", color = "gray10") +  
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = c(1, 1), legend.justification = c(1, 1),
        legend.title = element_blank(), legend.background = element_rect(fill = NA)) +
  scale_fill_manual(values = c(colorBlindGrey8, "gray95")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), 
                     breaks = seq(0, 3000000, 500000), 
                     labels = c("0", "0.5M", "1M", "1.5M", "2M", "2.5M", "3M")) +
  labs(x = "Celltype", y = "Total # of cells (M: million)") +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE))
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_num_with_other.pdf",
       width = 11.5, height = 3.6)
ggsave("figure/2_semi_automated_celltype_annotation/2_sctype_celltype_num_with_other.png",
       width = 11.5, height = 3.6)





d <- read.csv("data/processed_data/2_semi_automated_celltype_annotation/2_250616_142947/seq_metadata_summary.csv")
neural_transcriptome_mt_rb_ncount_figures(d)

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_UMI_mt_rb.pdf",
       width = 9, height = 3)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_UMI_mt_rb.png",
       width = 9, height = 3)



list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/1_GSM_upset.rds")

plot_upset_GSM(list, add_y = 50, linewidth = 11)

ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_gsm_upset.pdf",
       width = 14, height = 5.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_celltype_gsm_upset.png",
       width = 14, height = 5.5)



list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/3_MG_distirbution_count.rds")

df <- list$Apoe

ggplot(subset(df, Type == "Actual"), aes(scsn, Count, fill = Model)) +
  geom_violin(scale = "width") +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9), size = 0.5)

g1 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model), subset(df, Type == "Predicted"), alpha = 0.2) +
  geom_line(aes(color = Model), subset(df, Type == "Predicted"), linewidth = 1) + facet_wrap(~scsn_with_n, ncol = 1) +
  geom_point(aes(y = Count, color = Model), subset(df, Type == "Actual"), size = 1) + theme_minimal() +
  labs(y = "Normalized count (z score)", x = "Age (z score; 2 ~ 104 weeks old)") +
  theme(strip.text.x = element_text(hjust = 0, size = 10), legend.position = "none") + ggtitle(unique(df$Gene))
df <- list$Maf
g2 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model), subset(df, Type == "Predicted"), alpha = 0.2) +
  geom_line(aes(color = Model), subset(df, Type == "Predicted"), linewidth = 1) + facet_wrap(~scsn_with_n, ncol = 1) +
  geom_point(aes(y = Count, color = Model), subset(df, Type == "Actual"), size = 1) + theme_minimal() +
  labs(y = "Normalized count (z score)", x = "Age (z score; 2 ~ 104 weeks old)") +
  theme(strip.text.x = element_text(hjust = 0, size = 10), axis.title.y = element_blank(), legend.position = "none") + 
  ggtitle(unique(df$Gene))
df <- list$Snx24
g3 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model), subset(df, Type == "Predicted"), alpha = 0.2) +
  geom_line(aes(color = Model), subset(df, Type == "Predicted"), linewidth = 1) + facet_wrap(~scsn_with_n, ncol = 1) +
  geom_point(aes(y = Count, color = Model), subset(df, Type == "Actual"), size = 1) + theme_minimal() +
  labs(y = "Normalized count (z score)", x = "Age (z score; 2 ~ 104 weeks old)") +
  theme(strip.text.x = element_text(hjust = 0, size = 10), axis.title.y = element_blank()) + ggtitle(unique(df$Gene))
g1 | g2 | g3

ggsave("figure/2_semi_automated_celltype_annotation/2_MG_Apoe_Maf.pdf",
       width = 10, height = 6.2)
ggsave("figure/2_semi_automated_celltype_annotation/2_MG_Apoe_Maf.png",
       width = 10, height = 6.2)


list <- list[!(names(list) %in% c("Apoe", "Maf", "Snx24"))]
plot_list <- list()  # プロットオブジェクトを格納するリスト

for (gene_name in names(list)) {
  df <- list[[gene_name]]
  g <- ggplot(mapping = aes(Age, Count)) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model),
                data = subset(df, Type == "Predicted"), alpha = 0.2) +
    geom_line(aes(color = Model),
              data = subset(df, Type == "Predicted"), linewidth = 1) +
    geom_point(aes(y = Count, color = Model),
               data = subset(df, Type == "Actual"), size = 0.75) +
    facet_wrap(~scsn_with_n, ncol = 1) +
    labs(y = "Normalized count (z score)",
         x = "Age (z score)") +
    theme_minimal() +
    theme(strip.text.x = element_text(hjust = 0, size = 7)) +
    ggtitle(unique(df$Gene))
  
  # 2つ目以降のプロットはy軸ラベルを省略（任意）
  if (length(plot_list) >= 1) {
    g <- g + theme(axis.title.y = element_blank())
  }
  if (gene_name != names(list)[length(list)]) {
    g <- g + theme(legend.position = "none")
  }
  
  plot_list[[gene_name]] <- g
}

# patchwork で横並びに連結（3列 × 3行 にする例）
wrap_plots(plot_list, ncol = 9)

ggsave("figure/2_semi_automated_celltype_annotation/2_MG_other_genes_plot.pdf",
       width = 19, height = 4.5)
ggsave("figure/2_semi_automated_celltype_annotation/2_MG_other_genes_plot.png",
       width = 19, height = 4.5)



list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/3_ODC_distirbution_count.rds")

df <- list$Apoe
g1 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model), subset(df, Type == "Predicted"), alpha = 0.2) +
  geom_line(aes(color = Model), subset(df, Type == "Predicted"), linewidth = 1) + facet_wrap(~scsn_with_n, ncol = 1) +
  geom_point(aes(y = Count, color = Model), subset(df, Type == "Actual"), size = 1) + theme_minimal() +
  labs(y = "Normalized count (z score)", x = "Age (z score; 2 ~ 104 weeks old)") +
  theme(strip.text.x = element_text(hjust = 0, size = 10), legend.position = "none") + ggtitle(unique(df$Gene))
df <- list$`mt-Nd5`
g3 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model), subset(df, Type == "Predicted"), alpha = 0.2) +
  geom_line(aes(color = Model), subset(df, Type == "Predicted"), linewidth = 1) + facet_wrap(~scsn_with_n, ncol = 1) +
  geom_point(aes(y = Count, color = Model), subset(df, Type == "Actual"), size = 1) + theme_minimal() +
  labs(y = "Normalized count (z score)", x = "Age (z score; 2 ~ 104 weeks old)") +
  theme(strip.text.x = element_text(hjust = 0, size = 10), axis.title.y = element_blank()) + ggtitle(unique(df$Gene))
g1 | g3

ggsave("figure/2_semi_automated_celltype_annotation/2_ODC_Apoe_mtNd5.pdf",
       width = 6, height = 5.2)
ggsave("figure/2_semi_automated_celltype_annotation/2_ODC_Apoe_mtNd5.png",
       width = 6, height = 5.2)


list <- readRDS("data/figure_data/2_semi_automated_celltype_annotation/3_AST_distirbution_count.rds")

df <- list$Ptprg
g1 <- ggplot(mapping = aes(Age, Count)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Model), subset(df, Type == "Predicted"), alpha = 0.2) +
  geom_line(aes(color = Model), subset(df, Type == "Predicted"), linewidth = 1) + facet_wrap(~scsn_with_n, ncol = 1) +
  geom_point(aes(y = Count, color = Model), subset(df, Type == "Actual"), size = 1) + theme_minimal() +
  labs(y = "Normalized count (z score)", x = "Age (z score; 2 ~ 104 weeks old)") +
  theme(strip.text.x = element_text(hjust = 0, size = 10)) + ggtitle(unique(df$Gene))
g1
ggsave("figure/2_semi_automated_celltype_annotation/2_AST_Apoe_mtNd5.pdf",
       width = 3.5, height = 5.2)
ggsave("figure/2_semi_automated_celltype_annotation/2_AST_Apoe_mtNd5.png",
       width = 3.5, height = 5.2)

