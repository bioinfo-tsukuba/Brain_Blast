library(ggdendro)
library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)
library(ggrepel)
library(tidygraph)
library(ggraph)
library(ggrastr)

setwd("~/Projects/Brain_Blast")
source("code/function/figure_function.R")
sub.project <- "4_kanade"


ad_gene <- read.csv("data/original_data/4_kanade/0_ad_risk_human.csv")

plot_genes <- c("Bin1", "Apoe", "C4b", "Mrc1", "Igf1", "Grm3")
df_tra_ori <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_trajectory_samples.csv")
df_tra <- df_tra_ori[,c("Model", "age_weeks", "band", paste0("recon_", plot_genes))]
# AGE_BREAKS = [-np.inf, 0, 4, 9, 44, 78, np.inf]
# AGE_LABELS = ["Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged"]
df_tra$band_new <- "2-9"
df_tra$band_new[df_tra$band %in% c("9-13", "13-17", "17-26")] <- "9-26"
df_tra$band_new[df_tra$band %in% c("26-35", "35-44")] <- "26-44"
df_tra$band_new[df_tra$band %in% c("44-65", "65-78")] <- "44-78"
df_tra$band_new[df_tra$band %in% c("78-105")] <- "78-105"
df_tra <- df_tra %>% pivot_longer(4:9, values_to = "corr_pb", names_to = "gene") %>%
  mutate(gene = gsub("recon_", "", gene)) %>% group_by(gene, band_new) %>%
  mutate(Age = median(age_weeks))
df_tra$gene <- factor(df_tra$gene, levels = plot_genes)


g0_1 <- ggplot(subset(df_tra, gene %in% plot_genes[1:3])) +
  geom_boxplot(aes(reorder(band_new, Age), corr_pb, fill = Model, group = interaction(band_new, Model)),
               outlier.colour = NA, position = position_dodge(width = 0.7), width = 0.6) +
  facet_wrap(~gene, nrow = 1) + theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank()) +
  theme(axis.text.x = element_blank(), axis.title.x = element_blank(), legend.box.spacing = unit(0, "lines")) + 
  scale_y_continuous(breaks = seq(0,6,2)) + 
  coord_cartesian(ylim = c(0, 6)) + ylab("Corr. exp.") + theme(legend.position = "top")
g0_2 <- ggplot(subset(df_tra, gene %in% plot_genes[4:6])) +
  geom_boxplot(aes(reorder(band_new, Age), corr_pb, fill = Model, group = interaction(band_new, Model)),
               outlier.colour = NA, position = position_dodge(width = 0.7), width = 0.6) +
  facet_wrap(~gene, nrow = 1) + theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.position = "") + 
  scale_y_continuous(breaks = seq(0,3,1)) + theme(axis.text.x = element_text(size = 12)) +
  coord_cartesian(ylim = c(0, 3)) + labs(y = "Corr. exp.", x = "Age (weeks)")

df_delta_tra <- subset(read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_profiles.csv"), K == 3)
df_delta_tra$Cluster <- paste0("Cluster ", c(1,3,2)[df_delta_tra$cluster])
g0_3 <- ggplot(df_delta_tra, aes(reorder(band, band_mid), delta_mean, color = Tissue)) + geom_hline(yintercept = 0) +
  geom_ribbon(aes(ymin = delta_mean - delta_sd, ymax = delta_mean + delta_sd, fill = Tissue, group = Tissue), color = NA, alpha = 0.1) +
  theme_classic(base_size = 16) + 
  geom_point() + geom_line(aes(group = Tissue)) + facet_grid(~Cluster) +
  scale_fill_manual(values = c("orange", "lightblue")) + scale_color_manual(values = c("orange", "lightblue")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), 
        legend.box.spacing = unit(0, "lines"), legend.position = "top", strip.background = element_rect(color = NA)) + 
  labs(y = expression(Delta~"corr. exp. (AD - WT)"), x = "Age (weeks)") + theme(axis.text.x = element_text(size = 12))



load_df <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_pca.csv")
load_df %>% filter(data != "raw") %>% group_by(pc) %>% summarise(v = unique(var_explained))
# # A tibble: 3 × 2
# pc      v
# <int>  <dbl>
#   1     1 0.756 
# 2     2 0.142 
# 3     3 0.0472

df_pc <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_genes.csv")
df_tree <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_tree.csv")
df_tree$height <- 1 + df_tree$height

roots_k3 <- get_roots(3)
nodes_k3 <- setNames(lapply(roots_k3, function(x) sort(get_leaves(x))), paste0("cluster", 1:3))
genes_k3 <- lapply(nodes_k3, function(x) df_pc$gene[x + 1])

clu_col3 <- c("orange", "gray80", "skyblue")
# clu_col9 <- c("#F6BC7D", "#D55E00", "#888888", "#AAAAAA", "#CCCCCC", "#E6E6E6", "#A8D7EF", "#4A9FCC", "#0072B2")
df_pc$cluster <- sapply(df_pc$gene, function(g) which(sapply(genes_k3, function(x) g %in% x)))
# df_pc$cluster9 <- c("2d", "2a", "2c", "3b", "1b", "3a", "2b", "1a", "3c")[match(df_pc$cluster, 1:9)]
table(df_pc$cluster)

df_pc$cluster3 <- c("1", "2", "3")[match(df_pc$cluster, 1:3)]

goi <- c("P2ry12", "Igf1", "C4b", "Cntn4", "Grm3", "Tmem119", "Mrc1", "Sema6d", "Lingo1")

g1 <- ggplot(df_pc, aes(corr_pc_1, corr_pc_2)) + geom_point(aes(color = cluster3), alpha = 0.8) +
  geom_text_repel(aes(label = gene), subset(df_pc, gene %in% ad_gene$Mouse), max.overlaps = Inf, min.segment.length = 0, color = "red",
                  nudge_x = subset(df_pc, gene %in% ad_gene$Mouse)$pc_1 * 0.5, 
                  nudge_y = subset(df_pc, gene %in% ad_gene$Mouse)$pc_2 * 0.1) +
  geom_text_repel(aes(label = gene), subset(df_pc, gene %in% goi), 
                  max.overlaps = Inf, min.segment.length = 0,
                  nudge_x = subset(df_pc, gene %in% goi)$pc_1 * 0.5, 
                  nudge_y = subset(df_pc, gene %in% ad_gene$Mouse)$pc_2 * 0.1) +
  scale_color_manual(values = clu_col3, name = "Cluster") + theme_void(base_size = 16) + 
  theme(legend.position = "top", legend.box.spacing = unit(0, "lines")) +
  pca_axis2(df_pc, "corr_pc_1", "corr_pc_2", lab = "   ", " (75.6%)", " (14.2%)")



n <- max(df_tree$n_leaves)  # 480
merge <- cbind(to_hclust_id(df_tree$child_1), to_hclust_id(df_tree$child_2))
hc <- structure(list(merge = merge, height = df_tree$height, order = get_order(tail(df_tree$node, 1)), 
                     labels = as.character(0:(n - 1)), method = "reconstructed", call = match.call(), dist.method = "unknown"),
                class = "hclust")

h3 <- 16
h9 <- 7.19
col3 <- setNames(clu_col3, 1:3)
# col9 <- setNames(clu_col9, c("1a", "1b", "2a", "2b", "2c", "2d", "3a", "3b", "3c"))

dend <- as.dendrogram(hc)
# dend <- reorder(dend, wts = match(df_pc$cluster, names(col9)), agglo.FUN = mean)
dend <- reorder(dend, wts = match(df_pc$cluster, names(col3)[c(3,2,1)]), agglo.FUN = mean)
# leaf9 <- df_pc$cluster9[as.integer(labels(dend)) + 1L]
leaf9 <- df_pc$cluster3[as.integer(labels(dend)) + 1L]
leaf3 <- substr(leaf9, 1, 1)
seg <- ggdendro::segment(ggdendro::dendro_data(dend))
seg <- do.call(rbind, lapply(seq_len(nrow(seg)), function(i) {
  s <- seg[i, ]
  if (s$y == s$yend) return(s)
  cuts <- c(h3, h9)
  cuts <- cuts[cuts > min(s$y, s$yend) & cuts < max(s$y, s$yend)]
  yy <- sort(unique(c(s$y, s$yend, cuts)), decreasing = TRUE)
  data.frame(x = s$x, y = head(yy, -1), xend = s$xend, yend = tail(yy, -1))
}))
idx <- pmax(1, pmin(n, round(seg$xend)))
ymid <- (seg$y + seg$yend) / 2
# seg$color <- ifelse(ymid > h3, "gray70", ifelse(ymid > h9, col3[leaf3[idx]], col9[leaf9[idx]]))
seg$color <- ifelse(ymid > h3, "gray30", col3[leaf3[idx]])
seg$y <- pmax(seg$y, 1)
seg$yend <- pmax(seg$yend, 1)
# df_centers <- aggregate(x ~ cluster, data.frame(x = seq_len(n), cluster = leaf9), mean)
df_centers <- aggregate(x ~ cluster, data.frame(x = seq_len(n), cluster = leaf3), mean)
df_centers <- df_centers[match(names(col3), df_centers$cluster), ]
# df_cut <- data.frame(y = c(h3, h9), label = c("K=3", "K=9"))
df_cut <- data.frame(y = h3, label = "K=3")
table(df_pc$cluster3)
# 1   2   3 
# 203 178  99 
g2 <- ggplot(seg) + geom_segment(aes(x, y, xend = xend, yend = yend, color = color), linewidth = 0.5) +
  geom_segment(data = df_cut, aes(x = 0, xend = n, y = y, yend = y), inherit.aes = FALSE, linetype = "dashed") +
  geom_text(data = df_cut, aes(x = n - 10, y = y * 1.2, label = label), inherit.aes = FALSE, hjust = 0, vjust = 0) +
  scale_color_identity() + coord_flip() +
  scale_x_continuous(breaks = df_centers$x, labels = c("Cluster 1\n(gene# = 203)", "2 (178)", "3 (99)")) +
  ylim(1, 52) +
  theme_void() + theme(axis.text.y = element_text(size = 12, color = "black", margin = margin(t = 8)))


df_go <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_go.csv")
df_go <- subset(df_go, set %in% c("k3_cluster1", "k3_cluster2", "k3_cluster3"))
df_go$Cluster <- c(1:3)[match(df_go$set, c("k3_cluster1", "k3_cluster3", "k3_cluster2"))]
df_go <- df_go %>% filter(grepl("immu|activ|phago|cytok|inflam|autop|kill|death|scene|stres|interfe|lipid|chemot|maint|secre", name)) 
df_go$ratio <- df_go$k / df_go$n_set
target_go <- names(table(df_go$term))[table(df_go$term) > 1]
set.seed(42)
go_1 <- df_go %>% filter(!(term %in% target_go), grepl("negative|positive",name)) %>% group_by(Cluster) %>% 
  group_by(Cluster) %>% mutate(Rank = rank(-ratio, ties.method = "random")) %>% 
  filter(Rank %in% c(1, 3, 5, 7)) # fetch rank 1 and 5 to avoid retrieving similar GO
go_2 <- df_go %>% filter(term %in% target_go) %>% group_by(term) %>% 
  summarize(Rank = sum(ratio), Cluster = paste(Cluster, collapse = ""))
target_gos <- c(go_1$term[-1], go_2$term, go_1$term[1])
target_name <- df_go[!duplicated(df_go$term),][df_go[!duplicated(df_go$term),]$term %in% target_gos, ] |> select(name, term)
target_name <- target_name$name[match(target_gos, target_name$term)]
target_name
# [1] "positive regulation of immune system process" "negative regulation of immune system process"
# [3] "positive regulation of cell activation"       "positive regulation of leukocyte activation" 
# [5] "immune system process"                        "response to stress"                          
# [7] "response to lipid"                            "negative regulation of programmed cell death"
target_name <- c("P.R. of immune system process", 
                 "N.R. of cytokine production", "N.R. of immune system process",
                 "P.R. of cell activation", "Immune system process", 
                 "Response to stress", "Response to lipid", "N.R. of programmed cell death")
g3 <- ggplot(subset(df_go, term %in% target_gos), aes(as.character(Cluster), factor(term, target_gos))) + 
  geom_point(aes(size = 0.4), shape = 21, fill = "white") + geom_point(aes(size = k/n_set)) + theme_minimal(base_size = 16) +
  scale_y_discrete(labels = target_name) + labs(x = "Cluster", size = "Gene ratio") +
  ggtitle("Enriched GO") + theme(axis.title.y = element_blank(), plot.title = element_text(size = 16, hjust = -15),
                                   legend.box.spacing = unit(0, "lines"))


TERMS <- c("age", "AD", "age.AD", "Hipp", "age.Hipp", "Hipp.AD", "age.Hipp.AD", "sn")
NCOL  <- 18
CL    <- c("1" = "orange", "2" = "gray80", "3" = "skyblue")

D <- read.csv("~/Projects/Brain_Blast/data/figure_data/4_kanade/AT_LOTKA_s3_1_4_upset_R0_R2.csv")
# R2: Kanade 由来 cluster_k3 -> c(1,3,2) / R0: raw 由来 cluster_k3_raw -> c(3,2,1)  (b, c の振り直しと同じ)
D$cluster <- ifelse(D$layer == "R0", c(3,2,1)[D$cluster], c(1,3,2)[D$cluster])
sigcols <- paste0("sig_", TERMS)

# 有意判定を GSE クラスタロバストな BH-FDR q (p_gse 由来, < 0.05) に置き換えた版 (upset 用)
df_lmm <- read.csv("data/processed_data/4_kanade/AT_LOTKA_lmm_coef.csv")
# 元の q は Bonferroni (m = 32250) なので、GSE ロバストな p_gse に対し 層 x 項 ごとに BH (FDR) をかけ直す
df_lmm <- df_lmm %>% group_by(layer, term) %>% mutate(q_bh = p.adjust(p_gse, method = "BH")) %>% ungroup()
# raw / corrected(R2) の p_gse と BH 補正後の q を表として出力
df_lmm %>% filter(term != "Intercept") %>%
  transmute(data = ifelse(layer == "raw", "raw", "corrected"), gene, term, coef, se_gse, p_gse, q_bh) %>%
  arrange(data, term, p_gse) %>%
  write.csv("data/figure_data/4_kanade/1_lmm_p_gse_bh.csv", row.names = FALSE)
Q_TERMS <- c(age = "age", AD = "AD", age.AD = "age:AD", Hipp = "Hipp", age.Hipp = "age:Hipp",
             Hipp.AD = "Hipp:AD", age.Hipp.AD = "age:Hipp:AD", sn = "sn")
D <- do.call(rbind, lapply(c("R0", "R2"), function(l) {
  d <- filter(D, layer == l)
  q <- filter(df_lmm, layer == ifelse(l == "R0", "raw", l))
  for (t in TERMS) {
    qt <- q$q_bh[q$term == Q_TERMS[[t]]][match(d$gene, q$gene[q$term == Q_TERMS[[t]]])]
    d[[paste0("sig_", t)]] <- as.integer(!is.na(qt) & qt < 0.05)
  }
  d$n_sig_terms <- rowSums(d[sigcols]); d
}))


p1 <- wrap_elements(full = g0_3 + labs(tag = "c") + tag_theme)
p2 <- wrap_elements(full = (g0_1 + labs(tag = "a") + tag_theme) / g0_2)
p3 <- (wrap_elements(full = (g1 + labs(tag = "b") + tag_theme)) | wrap_elements(full = g2)) + plot_layout(widths = c(1.6,1))
p4 <- g3 + labs(tag = "d") + tag_theme
p <- ((p2 / p3) + plot_layout(heights = c(1.75,1)) | (p1 / g3)) + plot_layout(widths = c(2,1))

F_D_H <- 0.85; F_SPARE_H <- 0.3  # d の高さ / f が上に伸びる空き
base <- (((p2 / plot_spacer()) + plot_layout(heights = c(1.9, 1))) |
           ((p1 / ((plot_spacer() | p4) + plot_layout(widths = c(1.42,5))) / plot_spacer()) + plot_layout(heights = c(1, F_D_H, F_SPARE_H)))) + 
  plot_layout(widths = c(1, 1.05))

g4 <- wrap_elements(full = plot_layer(filter(D, layer == "R2"), "R2"))
p5 <- g4 + labs(tag = "e") + tag_theme

# AD-risk genes: age:AD interaction coefficient (LMM) forest plot
# shape_raw = FALSE: 色 = その層の cluster, 形 = q<0.05 (塗り/白抜き)           (図1)
# shape_raw = TRUE : 色 = Kanade 由来 cluster (R2), 形 = raw 由来 cluster (R0) (b と同じ ●▲■),
#                    q<0.05 は塗りつぶし/白抜き                              (図5)
plot_ad_int <- function(layer, ytext = 14, legend_inside = FALSE, shape_raw = FALSE, legend_x = .9, legend_low = FALSE) {
  coef_layer <- if (layer == "R0") "raw" else layer
  cl_of <- function(l, nm) distinct(filter(D, layer == l), gene, cluster) %>% rename(!!nm := cluster)
  df <- df_lmm %>%
    filter(layer == coef_layer, term == "age:AD", gene %in% ad_gene$Mouse) %>%
    left_join(cl_of(if (shape_raw) "R2" else layer, "cluster"), by = "gene") %>%
    { if (shape_raw) left_join(., cl_of("R0", "cluster_raw"), by = "gene") else . } %>%
    mutate(cluster = factor(cluster, levels = 1:3), sig = q_bh < 0.05,   # GSE ロバスト SE / BH(FDR) q
           lo = coef - 1.96 * se_gse, hi = coef + 1.96 * se_gse) %>%
    arrange(cluster, coef) %>% mutate(gene = factor(gene, gene))
  th <- list(theme_classic(base_size = 16), theme(axis.title.x = element_text(size = 14)),
             theme(legend.title = element_text(size = 13), legend.text = element_text(size = 12),
                   legend.background = element_blank(), axis.text.y = element_text(size = ytext)),
             if (legend_inside && legend_low) theme(legend.position = c(.02, .02), legend.justification = c(0, 0), legend.title = element_blank())
             else if (legend_inside) theme(legend.position = c(legend_x, 1), legend.justification = c(1, 1), legend.title = element_blank())
             else theme(legend.position = c(.98, .98), legend.justification = c(1, 1)))
  g <- ggplot(df, aes(coef, gene, color = cluster)) +
    geom_vline(xintercept = 0, linetype = 2, color = "gray50") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6) +
    scale_color_manual(values = CL, guide = "none") +
    scale_y_discrete(limits = rev) + labs(x = "Age:AD coef. (±95% CI)", y = NULL) + th
  if (!shape_raw) {
    return(g + geom_point(aes(shape = sig, size = sig)) +
      scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), limits = c(FALSE, TRUE), labels = c("q \u2265 0.05", "q < 0.05"), name = NULL) +
      scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 3), limits = c(FALSE, TRUE), labels = c("q \u2265 0.05", "q < 0.05"), name = NULL))
  }
  df$cluster_raw <- factor(df$cluster_raw, levels = 1:3)
  df$fillkey <- ifelse(df$sig, as.character(df$cluster), "ns")   # 有意: Kanade色で塗る / 非有意: 白抜き
  g$data <- df
  g + geom_point(aes(shape = cluster_raw, fill = fillkey), size = 3, stroke = 0.9) +
    scale_shape_manual(values = c(`1` = 21, `2` = 24, `3` = 22), guide = "none") +   # b の ●▲■ に対応する塗り可能な形
    scale_fill_manual(values = c(CL, ns = "white"), limits = c("ns", "1", "2", "3"), breaks = c("ns", "1"), labels = c("q \u2265 0.05", "q < 0.05"), name = NULL,
                      guide = guide_legend(override.aes = list(shape = 21, colour = "black", fill = c("white", "black"))))
}
g5 <- plot_ad_int("R2", legend_inside = TRUE, legend_low = TRUE)
p6 <- wrap_elements(full = g5 + labs(tag = "f") + tag_theme)

FIG_H <- 11; H_TOP <- 3; H_BOT <- 1.25
spare_in <- FIG_H * H_TOP / (H_TOP + H_BOT) * F_SPARE_H / (1 + F_D_H + F_SPARE_H)  # 空き(inch)
f_top <- (FIG_H * H_BOT / (H_TOP + H_BOT) + spare_in) / FIG_H
p <- (wrap_elements(full = base) +
  inset_element(p3, left = 0.025, bottom = 0.025, right = 0.48, top = 1 / 2.4, align_to = "full", on_top = TRUE)) /
  ((p5 | plot_spacer()) + plot_layout(widths = c(2.2, 1))) + plot_layout(heights = c(H_TOP, H_BOT))
p <- wrap_elements(full = p) +
  inset_element(p6, left = 0.665, bottom = 0, right = 1, top = f_top, align_to = "full", on_top = TRUE)
ggsave("figure/4_kanade/1_age_gene_summary.png", p, width = 11, height = FIG_H)


df_raw <- df_tra_ori[,c("Model", "age_weeks", "band", "scsn", paste0("raw_", plot_genes))]
df_raw$band_new <- "2-9"
df_raw$band_new[df_raw$band %in% c("9-13", "13-17", "17-26")] <- "9-26"
df_raw$band_new[df_raw$band %in% c("26-35", "35-44")] <- "26-44"
df_raw$band_new[df_raw$band %in% c("44-65", "65-78")] <- "44-78"
df_raw$band_new[df_raw$band %in% c("78-105")] <- "78-105"
df_raw <- df_raw %>% pivot_longer(5:10, values_to = "raw_pb", names_to = "gene") %>%
  mutate(gene = gsub("raw_", "", gene)) %>% group_by(gene, band_new) %>%
  mutate(Age = median(age_weeks))
df_raw$gene <- factor(df_raw$gene, levels = plot_genes)
df_tra <- df_tra_ori[,c("Model", "age_weeks", "band", "scsn", paste0("recon_", plot_genes))]
df_tra$band_new <- "2-9"
df_tra$band_new[df_tra$band %in% c("9-13", "13-17", "17-26")] <- "9-26"
df_tra$band_new[df_tra$band %in% c("26-35", "35-44")] <- "26-44"
df_tra$band_new[df_tra$band %in% c("44-65", "65-78")] <- "44-78"
df_tra$band_new[df_tra$band %in% c("78-105")] <- "78-105"
df_tra <- df_tra %>% pivot_longer(5:10, values_to = "corr_pb", names_to = "gene") %>%
  mutate(gene = gsub("recon_", "", gene)) %>% group_by(gene, band_new) %>%
  mutate(Age = median(age_weeks))
df_tra$gene <- factor(df_tra$gene, levels = plot_genes)

g1 <- ggplot(subset(df_tra, gene %in% plot_genes[1:3])) +
  geom_point(aes(age_weeks, corr_pb, color = Model), size = 0.5, alpha = 0.5) +
  facet_grid(~ gene + scsn) + theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank()) +
  scale_x_continuous(trans = "log10", name = "Age (week; log scale)") + ylab("Corrected expression                ") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) + 
  theme(axis.title.x = element_blank(), axis.text.x = element_blank()) +
  labs(tag = "a") + tag_theme
g2 <- ggplot(subset(df_tra, gene %in% plot_genes[4:6])) +
  geom_point(aes(age_weeks, corr_pb, color = Model), size = 0.5, alpha = 0.5) +
  facet_grid(~ gene + scsn) + theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank()) +
  scale_x_continuous(trans = "log10", name = "Age (week; log scale)") + ylab("") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1)))
g3 <- ggplot(subset(df_raw, gene %in% plot_genes[1:3])) +
  geom_point(aes(age_weeks, raw_pb, color = Model), size = 0.5, alpha = 0.5) +
  facet_grid(~ gene + scsn) + theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank()) +
  scale_x_continuous(trans = "log10", name = "Age (week; log scale)") + ylab("Raw expression                  ") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) + 
  theme(axis.title.x = element_blank(), axis.text.x = element_blank()) +
  labs(tag = "b") + tag_theme 
g4 <- ggplot(subset(df_raw, gene %in% plot_genes[4:6])) +
  geom_point(aes(age_weeks, raw_pb, color = Model), size = 0.5, alpha = 0.5) +
  facet_grid(~ gene + scsn) + theme_minimal(base_size = 16) + theme(panel.grid.minor = element_blank()) +
  scale_x_continuous(trans = "log10", name = "Age (week; log scale)") + ylab("") +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) 

p <- (g1 / g2 / g3 / g4)

ggsave("figure/4_kanade/2_corrected_and_raw.png", p, width = 11, height = 9)



class_levels <- c("EN", "IN", "OPC", "AST", "MG", "ODC", "VC")
class_colors <- setNames(c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00"), class_levels)
class_colors_other <- c(class_colors, Others = "gray95")
abbr <- read.csv(paste0("data/original_data/2_ddqc_scrublet_CMA/2_CMA_celltype_with_abbr_name.csv"))
region_colors <- c(CTX = "orange", HIP = "lightblue", Both = "gray50")
scsn_colors <- c(sc = "#E69F00", sn = "#0072B2")
age_levels <- c("Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged")
age_colors <- c(setNames(viridisLite::viridis(length(age_levels), option = "H", begin = 0, end = 0.85), age_levels))
age_levels <- age_levels[-1]
age_colors <- age_colors[-1]
sex_colors <- c(Female = "pink", Male = "skyblue", Mix = "lightgreen", Unknown = "gray80")
model_colors <- c(WT = "#00bfc4", AD = "#f8766d")
class_map <- c(exc = "EN", inh = "IN", opc = "OPC", ast = "AST", mg = "MG", odc = "ODC", vascular = "VC", other = "Others")

df <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_batch_umap.csv")
colnames(df)[9:12] <- c("umap_pca_1", "umap_pca_2", "umap_Kanade_1", "umap_Kanade_2")
df$Mesoregion_std <- "Both"
df$Mesoregion_std[df$Tissue == "Cortex"] <- "CTX"
df$Mesoregion_std[df$Tissue == "Hippocampus"] <- "HIP"
age_num <- suppressWarnings(as.numeric(df$age_weeks)) # weeks, "Unknown" -> NA
df$Age_std <- as.character(cut(age_num, breaks = c(0, 4, 9, 44, 78, Inf), labels = age_levels, right = FALSE))
df$Age_std[is.na(df$Age_std)] <- "Unknown"
df$Age_std <- factor(df$Age_std, names(age_colors))
df$Sex <- factor(df$Sex, names(sex_colors))
df$Mesoregion_std <- factor(df$Mesoregion_std, names(region_colors))
df$Model <- factor(df$Model, names(model_colors))

# GSM / GSE: too many to color, highlight randomly selected ones on top of gray background
# GSM here = "sample" (same unit as LISI; GSM5629160 is split into multiple samples)
n_highlight <- 12
highlight_colors <- RColorBrewer::brewer.pal(n_highlight, "Paired")
set.seed(42)
hl_sample <- sample(unique(df$sample), n_highlight)
hl_gse <- sample(unique(df$GSE), n_highlight)
df$sample_hl <- factor(ifelse(df$sample %in% hl_sample, df$sample, "Others"), c(hl_sample, "Others"))
df$GSE_hl <- factor(ifelse(df$GSE %in% hl_gse, df$GSE, "Others"), c(hl_gse, "Others"))

length(unique(df$sample)) # 1338
nrow(df) # 20000

covs <- list(
  list(col = "sample_hl",      lisi = "sample",     title = "GSM",        colors = c(setNames(highlight_colors, hl_sample), Others = "gray90"), bg = "Others"),
  list(col = "GSE_hl",         lisi = "GSE",        title = "GSE",        colors = c(setNames(highlight_colors, hl_gse), Others = "gray90"), bg = "Others"),
  list(col = "scsn",           lisi = "scsn",       title = "sc/sn",      colors = scsn_colors, bg = NULL),
  list(col = "Mesoregion_std", lisi = "Mesoregion", title = "Mesoregion", colors = region_colors, bg = NULL),
  list(col = "Sex",            lisi = "Sex",        title = "Sex",        colors = sex_colors, bg = "Unknown"),
  list(col = "Age_std",        lisi = "Age_std",    title = "Age",        colors = age_colors, bg = "Unknown"),
  list(col = "Model",          lisi = "Model",      title = "Model",      colors = model_colors, bg = NULL)
)
set.seed(42)
df <- df[sample(nrow(df)), ] # random drawing order so that no group is hidden behind another
covs <- lapply(covs, function(cv) { if (cv$col %in% c("sample_hl", "GSE_hl")) cv$title <- paste0(cv$title, " (", n_highlight, " random)"); cv })

g_gsm <- plot_row2(covs[[1]], "Kanade", add_tag = "a") + plot_layout(widths = c(1,10))
g_gse <- plot_row2(covs[[2]], "Kanade") + plot_layout(widths = c(1,10))
g_scsn <- plot_row2(covs[[3]], "Kanade") + plot_layout(widths = c(1,10))
g_tiss <- plot_row2(covs[[4]], "Kanade") + plot_layout(widths = c(1,10))
g_sex <- plot_row2(covs[[5]], "Kanade") + plot_layout(widths = c(1,10))
g_age <- plot_row2(covs[[6]], "Kanade", add_guide = T) + plot_layout(widths = c(1,10))
g_mod <- plot_row2(covs[[7]], "Kanade") + plot_layout(widths = c(1,10))

# mixing score median (point) and IQR (error bar) per class and all cells, PCA vs scVI
emb_colors <- c(PCA = "gray80", Kanade = "gray30")
df_lisi <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_2_1_batch_mixing.csv") %>% 
  filter(layer %in% c("raw", "R2"), seed == 0) %>% 
  select(covariate, mixing_score_median, layer, mixing_score_q25, mixing_score_q75)
df_lisi$embedding <- factor(ifelse(df_lisi$layer == "raw", "PCA", "Kanade"), c("PCA", "Kanade"))
d <- df_lisi
d$covariate <- factor(d$covariate, c("sample", "GSE", "scsn", "Tissue", "Sex", "Age_std", "Model"))
dodge <- position_dodge(width = 0.6)
g_mix <- ggplot(d, aes(covariate, mixing_score_median, color = embedding)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.3) +
  geom_errorbar(aes(ymin = mixing_score_q25, ymax = mixing_score_q75), position = dodge, width = 0.1) +
  geom_point(position = dodge, size = 2) +
  scale_color_manual(values = emb_colors, name = NULL) +
  scale_x_discrete(drop = FALSE, labels = c("GSM", "GSE", "scsn", "Tissue", "Sex", "Age", "Model")) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "\nMixing score") + theme_classic(base_size = 16) +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.justification = c(1,0.5),
        axis.text.x = element_text(angle = 45, hjust = 1)) + labs(tag = "\n\n\n\nb") + tag_theme

p <- (wrap_elements(full = g_gsm) | wrap_elements(full = g_gse) | wrap_elements(full = g_scsn)) / 
        (wrap_elements(full = g_tiss) | wrap_elements(full = g_sex) | wrap_elements(full = g_mod)) / 
  (wrap_elements(full = g_age) | ((g_mix | plot_spacer()) + plot_layout(widths = c(4,1)))) + 
  plot_layout(heights = c(1.5,1.5,1))
ggsave("figure/4_kanade/3_mix_score.png", p, width = 11, height = 10)



df_spec <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_design_samples.csv")
df_spec$Tissue[df_spec$Tissue == "Cortex"] <- "CTX"
df_spec$Tissue[df_spec$Tissue == "Hippocampus"] <- "HIP"
df_spec_cnt <- df_spec %>% group_by(band, Tissue, Model) %>% 
  summarise(n = length(sample), label = paste0(n, "\n(", sum(GSE_design == "AD+WT"), ")"))
df_spec_cnt$band <- factor(df_spec_cnt$band, c("2-4","4-9","9-13","13-17","17-26","26-35","35-44","44-65","65-78","78-105"))
g_heatmap <- df_spec_cnt %>% ggplot(aes(band, interaction(Tissue, Model))) +
  geom_tile(aes(fill = n), show.legend = F) + 
  scale_fill_gradient(low = "lightblue", high = "darkblue") +
  geom_text(aes(color = n < 20, label = label), lineheight = 0.8, show.legend = F, size = 3) + 
  scale_color_manual(values = c("white", "black")) +
  theme_minimal(base_size = 16) + labs(x = "Age (week)", y = "Tissue, Model") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(size = 12, hjust = 0.5)) +
  ggtitle("# of GSMs (that of GSE design = AD+WT)")
  

df_gen <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_design_ad_genotype.csv")
df_gen$band <- factor(df_gen$band, c("2-4","4-9","9-13","13-17","17-26","26-35","35-44","44-65","65-78","78-105"))
df_gen <- df_gen %>% group_by(band) %>% mutate(rate = n_samples / sum(n_samples))

ad_group <- tribble(
  ~Generalized_genotype_std,       ~AD_group,
  
  "5xFAD",                         "Amyloid",
  "APP",                           "Amyloid",
  "APP;PS1",                       "Amyloid",
  "APP;PS1_KI",                    "Amyloid",
  "APP;PS1dE9",                    "Amyloid",
  "APP23",                         "Amyloid",
  "AppNL-G-F",                     "Amyloid",
  "APPPS1-21",                     "Amyloid",
  "J20",                           "Amyloid",
  "PS2;APP",                       "Amyloid",
  
  "MAPT_P301L",                    "Tau",
  "MAPT_P301S",                    "Tau",
  "PS19",                          "Tau",
  
  "3xTgAD",                        "Amyloid + Tau",
  "5xFAD;PS19",                    "Amyloid + Tau",
  "AppNL-G-F;MAPT_KI",             "Amyloid + Tau",
  "hTau;APPNL-G-F",                "Amyloid + Tau",
  "PS2;APP;MAPT_P301L",            "Amyloid + Tau",
  "TauPS2APP",                     "Amyloid + Tau",
  
  "APP;APOE3_KI",                  "Amyloid + risk modifier",
  "APP;APOE4_KI",                  "Amyloid + risk modifier",
  "J20;APOE4_KI",                  "Amyloid + risk modifier",
  
  "MAPT_P301S;APOE3_KI",           "Tau + risk modifier",
  "MAPT_P301S;APOE4_KI",           "Tau + risk modifier",
  "MAPT_P301S;hTREM2_R47H_KI",     "Tau + risk modifier",
  "P301S;APOE4_KI",                "Tau + risk modifier",
  
  "APOE4_KI",                      "Risk-factor only",
  "hTREM2_R47H_KI",                "Risk-factor only",
  
  "WT",                            "Treatment-induced"
)

df_gen <- df_gen |> left_join(ad_group, by = "Generalized_genotype_std")
g_genbar <- df_gen %>% ggplot(aes(band, rate, fill = AD_group)) +
  geom_bar(stat = "identity") +
  scale_y_continuous(name = "Proportion", labels = scales::label_percent(accuracy = 1)) +
  theme_minimal(base_size = 16) + labs(x = "Age (week)", fill = "AD group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

n_gsm <- df_spec %>% group_by(GSE_design) %>% summarise(n = length(GSM))
n_gsm
# # A tibble: 3 × 2
# GSE_design     n
# <chr>      <int>
#   1 AD+WT        578
# 2 AD_only      142
# 3 WT_only      653
df_spec <- df_spec %>% group_by(GSE, GSE_design, Tissue) %>% summarise(Age_min = min(age_weeks), Age_max = max(age_weeks))
df_spec$GSE_design <- ifelse(df_spec$GSE_design == "AD+WT", "AD + WT (578)", 
                             ifelse(df_spec$GSE_design == "AD_only", "AD only (142)", "WT only (GSM # = 653)"))
df_spec$GSE_design <- factor(df_spec$GSE_design, c("WT only (GSM # = 653)", "AD + WT (578)", "AD only (142)"))
g_desing <- ggplot(df_spec, aes(reorder(GSE, Age_max), color = GSE_design)) +
  theme_classic(base_size = 16) + 
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  geom_segment(aes(y=Age_min,yend=Age_max,xend=GSE)) +
  geom_point(aes(y=Age_min), size = 0.5) + geom_point(aes(y=Age_max), size = 0.5) +
  labs(x = "GSE", y = "Age (week)", color = "GSE design")


p <- ((g_heatmap | g_genbar) / g_desing) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))

ggsave("figure/4_kanade/4_genotype_spec.png", p, width = 11, height = 6)
ggsave("figure/4_kanade/4_genotype_spec.pdf", p, width = 11, height = 6)



df_pc <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_genes.csv")
roots_k3 <- get_roots(3)
nodes_k3 <- setNames(lapply(roots_k3, function(x) sort(get_leaves(x))), paste0("cluster", 1:3))
genes_k3 <- lapply(nodes_k3, function(x) df_pc$gene[x + 1])
clu_col3 <- c("orange", "gray80", "skyblue")
df_pc$cluster <- sapply(df_pc$gene, function(g) which(sapply(genes_k3, function(x) g %in% x)))
df_pc$cluster3 <- c("1", "2", "3")[match(df_pc$cluster, 1:3)]
df_pc$cluster_k3 <- ifelse(df_pc$cluster_k3 == 1, 1, ifelse(df_pc$cluster_k3 == 2, 3, 2))
df_pc$cluster_k3_raw <- ifelse(df_pc$cluster_k3_raw == 1, 3, ifelse(df_pc$cluster_k3_raw == 2, 2, 1))
df_cm <- df_pc %>% group_by(cluster_k3, cluster_k3_raw) %>% summarise(n = length(gene)) %>%
  group_by(cluster_k3_raw) %>% mutate(ratio = n / sum(n))

table(df_pc$cluster_k3)
# 1   2   3 
# 203 178  99 
table(df_pc$cluster_k3_raw)
# 1   2   3 
# 114 154 212 
df_val <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_2_2_summary.csv")
df_val <- df_val %>% filter(comparison %in% c("raw_vs_R0", "raw_vs_R2"), seed == 0, scsn == "all")

load_df <- read.csv("data/figure_data/4_kanade/AT_LOTKA_s3_1_4_cluster_pca.csv")
load_df %>% filter(data == "raw") %>% group_by(pc) %>% summarise(v = unique(var_explained))
# # A tibble: 3 × 2
# pc     v
# <int> <dbl>
#   1     1 0.380
# 2     2 0.253
# 3     3 0.124

g1 <- ggplot(df_val, aes(factor(n_genes, c(480, 2000)), gsm_rho_median, color = comparison, ymin = gsm_rho_q25, ymax = gsm_rho_q75)) +
  geom_point(position = position_dodge(width = 0.7)) + 
  geom_errorbar(width = 0.1, position = position_dodge(width = 0.7), linewidth = 0.75) +
  theme_minimal(base_size = 16) + scale_color_discrete(labels = c("Recon.", "Corr.")) +
  labs(x = "# of genes", y = expression("Median Spearman"~rho), color = "Raw vs") +
  theme(legend.position = c(1,1), legend.justification = c(1,1)) + ggtitle("") + ylim(0.3,0.7)

g2 <- ggplot(df_pc, aes(raw_pc_1, raw_pc_2, shape = as.character(cluster_k3_raw))) + 
  geom_point(aes(color = as.character(cluster_k3)), alpha = 0.8, size = 2.5) +
  scale_color_manual(values = clu_col3, name = "Kanade-derived\ncluster") + theme_void(base_size = 16) +
  scale_shape_discrete(name = "Raw expression-\nderived cluster") +
  theme(legend.position = "right", legend.box.spacing = unit(0, "lines"),
        legend.title = element_text(size = 13), legend.text = element_text(size = 12),
        legend.key.size = unit(0.9, "lines"), legend.spacing.y = unit(0.2, "lines")) +
  pca_axis2(df_pc, "raw_pc_1", "raw_pc_2", lab = "  ", " (38.0%)", " (25.3%)") + ggtitle("")

G3_LEG_B <- -10  # Ratio 凡例の下の余白(pt)。負にすると凡例とヒートマップが近づく
g3 <- ggplot(df_cm, aes(cluster_k3, factor(cluster_k3_raw, 3:1), fill = ratio, label = n)) + 
  geom_tile() + geom_text(aes(color = ifelse(ratio < 0.6, "white", "black"))) + 
  scale_fill_viridis_c(option = "E", limits = c(0,1), breaks = seq(0,1,0.5), labels = c(0,0.5,1)) + 
  scale_color_identity() + theme_minimal(base_size = 13) + scale_x_continuous(position = "top") +
  theme(axis.title.x = element_text(vjust = 0), axis.text.x = element_text(vjust = 0)) +
  labs(fill = "Ratio", x = "Kanade cluster", y = "Raw-expr. cluster") +
  coord_fixed() + theme(legend.position = "top", legend.box.spacing = unit(0, "lines"), legend.margin = margin(t = 0, b = G3_LEG_B)) + 
  guides(fill = guide_colorbar(direction = "horizontal", barheight = unit(0.5, "lines"), 
                               barwidth = unit(5, "lines")))
g4 <- wrap_elements(full = plot_layer(filter(D, layer == "R0"), "R0", log_y = TRUE, legend_title = "Raw-derived cluster"))

H5_TOP <- 2.9; H5_BOT <- 4.25; H5_GAP <- 0.3  # inch。GAP は c(ヒートマップ)と e の間の空き
FIG5_H <- H5_TOP + H5_BOT
p <- (((wrap_elements(full = g1) | (wrap_elements(full = g2)) | g3) + 
        plot_layout(widths = c(0.8,1.12,0.5))) / ((g4 | plot_spacer()) + plot_layout(widths = c(2.2, 1)))) +
  plot_layout(heights = c(H5_TOP, H5_BOT)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = 'bold', size = 20))
p <- wrap_elements(full = p) +
  inset_element(plot_ad_int("R0", ytext = 11, legend_inside = TRUE, shape_raw = TRUE) + labs(tag = "e") + tag_theme, left = 0.665, bottom = 0, right = 1,
                top = (H5_BOT - H5_GAP) / FIG5_H, align_to = "full", on_top = TRUE)

ggsave("figure/4_kanade/5_raw_pca.png", p, width = 11, height = FIG5_H)
ggsave("figure/4_kanade/5_raw_pca.pdf", p, width = 11, height = FIG5_H)



