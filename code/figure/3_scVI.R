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
sub.project <- "3_scVI"


# UMAP (PCA / scVI) and LISI mixing score per covariate
class_levels <- c("EN", "IN", "OPC", "AST", "MG", "ODC", "VC")
class_colors <- setNames(c("#D55E00", "#0072B2", "#999999", "#009E73", "#CC79A7", "#56B4E9", "#E69F00"), class_levels)
class_colors_other <- c(class_colors, Others = "gray95")
abbr <- read.csv(paste0("data/original_data/2_ddqc_scrublet_CMA/2_CMA_celltype_with_abbr_name.csv"))
region_colors <- c(CTX = "orange", HIP = "lightblue", Both = "gray50")
scsn_colors <- c(sc = "#E69F00", sn = "#0072B2")
age_levels <- c("Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged")
age_colors <- c(setNames(viridisLite::viridis(length(age_levels), option = "H", begin = 0, end = 0.85),
                         age_levels), Unknown = "gray80")
sex_colors <- c(Female = "pink", Male = "skyblue", Mix = "lightgreen", Unknown = "gray80")
model_colors <- c(WT = "#00bfc4", AD = "#f8766d")
class_map <- c(exc = "EN", inh = "IN", opc = "OPC", ast = "AST", mg = "MG", odc = "ODC", vascular = "VC", other = "Others")

df <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_1_umap.csv")
df$Mesoregion_std <- "Both"
df$Mesoregion_std[df$Mesoregion == "Cortex"] <- "CTX"
df$Mesoregion_std[df$Mesoregion == "Hippocampus"] <- "HIP"
# reference 
# 1. The Jackson Laboratory (2017), When are mice considered old? — Mature adult 3–6か月、Middle-aged 10–14か月、Old 18–24か月を明示。
# 2. AFAR, Guidelines for Aging Rodent Research — 成熟成体は通常3–6か月であり、老化研究では複数年齢の解析が望ましいと説明。
# 3. Linking mPFC circuit maturation to the developmental regulation of emotional memory and cognitive flexibility (eLife, 2021) — 神経発達に着目したjuvenile、adolescent、young adulthoodの年齢区分。
# また、Does age matter? The impact of rodent age on study outcomes (2017) は、研究によってAdultの定義が6–20週と大きく異なることを指摘しています。
age_num <- suppressWarnings(as.numeric(df$Age)) # weeks, "Unknown" -> NA
df$Age_std <- as.character(cut(age_num, breaks = c(-Inf, 0, 4, 9, 44, 78, Inf), labels = age_levels, right = FALSE))
df$Age_std[is.na(df$Age_std)] <- "Unknown"
df$Age_std <- factor(df$Age_std, names(age_colors))
df$Sex <- factor(df$Sex, names(sex_colors))
df$Mesoregion_std <- factor(df$Mesoregion_std, names(region_colors))
df$Model <- factor(df$Model, names(model_colors))

# cell type: abbreviated name, colored by shades of its class color
ct_df <- df %>% distinct(cell_type, CL_ID, class) %>%
  left_join(abbr %>% distinct(CL_ID, abbr_name), by = "CL_ID") %>%
  mutate(abbr_name = ifelse(is.na(abbr_name), cell_type, abbr_name),
         class_label = factor(ifelse(class %in% names(class_map), class_map[class], "Unknown"), c(names(class_colors_other), "Unknown"))) %>%
  arrange(class_label, abbr_name)
ct_colors <- ct_df %>% distinct(class_label, abbr_name) %>% group_by(class_label) %>%
  mutate(color = if (class_label[1] == "Unknown") "gray90" else if (class_label[1] == "Others") colorRampPalette(c("gray30", "gray70"))(n()) else
    colorRampPalette(c(colorspace::darken(class_colors[as.character(class_label[1])], 0.4),
                       colorspace::lighten(class_colors[as.character(class_label[1])], 0.4)))(n())) %>%
  ungroup() %>% { setNames(.$color, .$abbr_name) }
df$cell_type_abbr <- factor(ct_df$abbr_name[match(df$cell_type, ct_df$cell_type)], names(ct_colors))

# GSM / GSE: too many to color, highlight randomly selected ones on top of gray background
# GSM here = "sample" (same unit as LISI; GSM5629160 is split into multiple samples)
n_highlight <- 12
highlight_colors <- RColorBrewer::brewer.pal(n_highlight, "Paired")
set.seed(42)
hl_sample <- sample(unique(df$sample), n_highlight)
hl_gse <- sample(unique(df$GSE), n_highlight)
df$sample_hl <- factor(ifelse(df$sample %in% hl_sample, df$sample, "Others"), c(hl_sample, "Others"))
df$GSE_hl <- factor(ifelse(df$GSE %in% hl_gse, df$GSE, "Others"), c(hl_gse, "Others"))

length(unique(df$GSM)) # 1851
nrow(df) # 198,325

head(df, 2)
# cell_id     sample        GSM       GSE cluster                                                   cell_type      CL_ID    class scsn
# 4801 GSM4147273:AAAGCAATCGTGGGAA GSM4147273 GSM4147273 GSE139842       0 L6 corticothalamic-projecting glutamatergic cortical neuron CL:4023042      exc   sc
# 4802 GSM4147273:AACACGTGTACTCTCC GSM4147273 GSM4147273 GSE139842       5                         vascular leptomeningeal cell (Mmus) CL:4023056 vascular   sc
# Mesoregion    Sex Model     Age umap_pca_1 umap_pca_2 umap_scvi_1 umap_scvi_2 Mesoregion_std Age_std
# 4801     Cortex Female    WT Unknown     0.9224     9.2475     14.2470      3.1682            CTX Unknown
# 4802     Cortex Female    WT Unknown     7.1591     6.2914      3.1286      1.2228            CTX Unknown

# column in df to color, LISI covariate name, row title, colors, gray (background) levels
covs <- list(
  list(col = "sample_hl",      lisi = "sample",     title = "GSM",        colors = c(setNames(highlight_colors, hl_sample), Others = "gray90"), bg = "Others"),
  list(col = "GSE_hl",         lisi = "GSE",        title = "GSE",        colors = c(setNames(highlight_colors, hl_gse), Others = "gray90"), bg = "Others"),
  list(col = "cell_type_abbr", lisi = "CL_ID",      title = "Cell type",  colors = ct_colors, bg = "Unknown"),
  list(col = "scsn",           lisi = "scsn",       title = "sc/sn",      colors = scsn_colors, bg = NULL),
  list(col = "Mesoregion_std", lisi = "Mesoregion", title = "Mesoregion", colors = region_colors, bg = NULL),
  list(col = "Sex",            lisi = "Sex",        title = "Sex",        colors = sex_colors, bg = "Unknown"),
  list(col = "Age_std",        lisi = "Age_std",    title = "Age",        colors = age_colors, bg = "Unknown"),
  list(col = "Model",          lisi = "Model",      title = "Model",      colors = model_colors, bg = NULL)
)

set.seed(42)
df <- df[sample(nrow(df)), ] # random drawing order so that no group is hidden behind another

# UMAP axis arrows at the bottom-left corner
umap_axis <- function(d, x, y, lab) {
  rx <- range(d[[x]]); ry <- range(d[[y]]); len <- 0.2
  x0 <- rx[1] - 0.02 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  list(annotate("segment", x = x0, y = y0, xend = x0 + len * diff(rx), yend = y0, linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("segment", x = x0, y = y0, xend = x0, yend = y0 + len * diff(ry), linewidth = 0.3,
                arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       annotate("text", x = x0, y = y0 - 0.04 * diff(ry), label = paste0(lab, "UMAP1"), hjust = 0, vjust = 1, size = 3.5),
       annotate("text", x = x0 - 0.04 * diff(rx), y = y0, label = paste0(lab, "UMAP2"), angle = 90, hjust = 0, vjust = 0, size = 3.5))
}
plot_umap <- function(cv, emb) {
  x <- paste0("umap_", emb, "_1"); y <- paste0("umap_", emb, "_2")
  d_bg <- df[df[[cv$col]] %in% cv$bg, ]; d_fg <- df[!df[[cv$col]] %in% cv$bg, ]
  hl <- cv$col %in% c("sample_hl", "GSE_hl") # highlighted cells are few: bigger and opaque
  n <- length(cv$colors)
  ggplot(mapping = aes(.data[[x]], .data[[y]], color = .data[[cv$col]])) +
    geom_point_rast(data = d_bg, size = 0.1, alpha = 0.1, raster.dpi = 300) +
    geom_point_rast(data = d_fg, size = ifelse(hl, 0.3, 0.1), alpha = ifelse(hl, 0.8, 0.1), raster.dpi = 300) +
    umap_axis(df, x, y, ifelse(emb == "pca", "PCA-", "scVI-")) +
    scale_color_manual(values = cv$colors, drop = FALSE, name = NULL) +
    guides(color = if (hl) "none" else guide_legend(override.aes = list(size = 3, alpha = 1), ncol = min(n, 4), byrow = TRUE)) +
    coord_fixed(clip = "off") + # clip off: keep axis labels outside the data range
    theme_void(base_size = 16) +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(0, 0, 12, 12), # only room for the axis labels (bottom, left)
          legend.text = element_text(size = ifelse(n > 8, 10, 12)), legend.key.size = unit(ifelse(n > 8, 0.6, 0.8), "lines"))
}

# mixing score median (point) and IQR (error bar) per class and all cells, PCA vs scVI
emb_colors <- c(PCA = "gray80", scVI = "gray30")
df_lisi <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_2_lisi_summary.csv") %>%
  mutate(embedding = factor(c(pca = "PCA", scvi = "scVI")[embedding], names(emb_colors)),
         stratum_label = factor(ifelse(stratum == "ALL", "All", class_map[stratum]), c(class_levels, "All")))
plot_mixing <- function(cv) {
  # cell type in OPC/AST/ODC has only one value, but neighbours are searched in all labelled cells so LISI is slightly > 1
  d <- df_lisi %>% filter(covariate == cv$lisi)
  dodge <- position_dodge(width = 0.6)
  ggplot(d, aes(stratum_label, mixing_score_median, color = embedding)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.3) +
    geom_errorbar(aes(ymin = mixing_score_q25, ymax = mixing_score_q75), position = dodge, width = 0.1) +
    geom_point(position = dodge, size = 2) +
    scale_color_manual(values = emb_colors, name = NULL) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Mixing score") +
    theme_classic(base_size = 16) +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), axis.text.x = element_text(angle = 45, hjust = 1)) +
    # cell type differs from other covariates in how neighbours are searched (title is drawn above the legend)
    (if (cv$lisi == "CL_ID") list(labs(title = "\nNeighbours searched in all\nlabelled cells (other covariates:\nwithin class)\nLower = cell types kept separate\n"),
                                  theme(plot.title = element_text(size = 12, lineheight = 0.9, vjust = 0.5))))
}

plot_row <- function(cv) {
  title <- wrap_elements(full = grid::textGrob(cv$title, rot = 90, gp = grid::gpar(fontsize = 18, fontface = "bold")))
  # UMAP legend is collected above the two UMAPs
  umaps <- (plot_umap(cv, "pca") | plot_spacer() | plot_umap(cv, "scvi")) +
    plot_layout(widths = c(1, 0.1, 1), guides = "collect") & theme(legend.position = "top")
  wrap_elements(full = (title | umaps | wrap_elements(full = plot_mixing(cv))) + plot_layout(widths = c(0.15, 2, 1)))
}
covs <- lapply(covs, function(cv) { if (cv$col %in% c("sample_hl", "GSE_hl")) cv$title <- paste0(cv$title, " (", n_highlight, " random)"); cv })
rows <- lapply(covs, plot_row)

# split into 4 figures (2 rows each) as saving one big figure is slow
# heights: UMAP (height/width ~1.1) fills its cell, plus room for its legend (cell type legend is 6 lines)
fig_rows <- list(1:2, 3:4, 5:6, 7:8) # GSM/GSE, cell type/sc-sn, mesoregion/sex, age/model
fig_heights <- list(c(1, 1), c(1.4, 1.05), c(1.05, 1.05), c(1.1, 1.05))
for (i in seq_along(fig_rows)) {
  p <- wrap_plots(rows[fig_rows[[i]]], ncol = 1, heights = fig_heights[[i]]) + plot_annotation(tag_levels = "a") & tag_theme # a, b per row
  h <- 3.5 * sum(fig_heights[[i]])
  ggsave(paste0("figure/3_scVI/5_umap_lisi_", i, ".png"), p, width = 11, height = h)
  print(i)
  # ggsave(paste0("figure/3_scVI/5_umap_lisi_", i, ".pdf"), p, width = 11, height = h)
}



# mixing score と expected の意味
{
  # 
  # LISIは、細胞1つごとに「近傍がいくつの値で構成されているか」を表す数です。近傍は30個程度(perplexity 30)を重み付きで数えます。
  # - 近傍が全部同じ値なら LISI = 1 です。
  # - 2つの値が半々なら 2、4つの値が均等なら 4 になります。
  # 
  # ただし、LISI の生の値は共変量どうしで比べられません。理由は2つあります。
  # - 上限が値の数で決まる: scsn は sc/sn の2値しかないので最大でも 2 です。一方 sample は1,985値ありますが、近傍は30個程度しか見ていないので、最大でも約30にしかなりません。
  # - 細胞数の偏り: WT 76% / AD 24% のように偏っていると、完全にランダムに混ざっても LISI は 2 に届きません。
  # 
  # そこで expected(ランダムに混ざった場合の LISI)を基準にします。
  # - 作り方は、その class 内でラベル(例: sample)だけを細胞間でシャッフルし、近傍と重みは同じまま LISI を計算し直します。その中央値が expected です。
  # - 「埋め込みに sample の情報がまったくなかったら LISI はこの値になる」という、実際に到達しうる上限の目安です。
  # - 細胞数の割合から計算する理論値は CSV の composition_inv_simpson 列に残しています。ただし sample では約1,984 になり、LISI が届く値ではないので基準には使っていません。
  # 
  # mixing score = (LISI − 1) / (expected − 1) です。
  # - 0: 近傍が自分と同じ値ばかりで、完全に分離しています。
  # - 1: ランダム並みに混ざっています。
  # - 1より大きい: ランダム以上に混ざっていることを意味します。2値で偏りのある Model では起こりえます。
  # 
  # 例として、全細胞の scVI での Age_std は LISI 中央値 2.0、expected 2.98 で、score は約 0.5 です。
  # 
  # 読み方の注意です。sample・GSE・scsn は 1 に近いほど統合がうまくいっています。Model・Age・Sex・Mesoregion は生物学的な差なので、1 にならないのが自然です。さらにこれらは GSE とかなり重なっているので、記述的な指標として見てください。
}


class_map <- c(exc = "EN", inh = "IN", opc = "OPC", ast = "AST", mg = "MG", odc = "ODC", vascular = "VC", other = "Others")
df <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_3_umap.csv")
set.seed(42)
df <- df[sample(nrow(df)), ]
df$Celltype <- class_map[df$class]
df$Celltype <- factor(df$Celltype, class_map)
df_lisi <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_3_lisi_summary.csv")
df_lisi <- df_lisi %>% filter(embedding == "scvi_class", covariate %in% c("sample", "Model"), stratum == "class_all")
df_lisi$Celltype <- class_map[df_lisi$class]
df_lisi$Celltype <- factor(df_lisi$Celltype, class_map)
n_cells <- with(subset(df_lisi, covariate == "sample"), setNames(n_cells, as.character(Celltype))) # total cells per class (UMAP csv is subsampled)
celltype_lab <- function(x) paste0(x, "\n(", ifelse(x == "EN", "cell # = 10k of ", "10k of "), scales::comma(n_cells[as.character(x)]), ")")
# UMAP axis arrows at the bottom-left corner of one facet panel only (annotate() would draw them in every panel)
umap_axis_panel <- function(d, panel) {
  d <- d[d$Celltype == panel, ]
  rx <- range(d$umap_scvi_1); ry <- range(d$umap_scvi_2); len <- 0.2
  x0 <- rx[1] - 0.02 * diff(rx); y0 <- ry[1] - 0.02 * diff(ry)
  seg <- data.frame(Celltype = factor(panel, class_map), x = x0, y = y0,
                    xend = c(x0 + len * diff(rx), x0), yend = c(y0, y0 + len * diff(ry)))
  txt <- data.frame(Celltype = factor(panel, class_map), x = c(x0, x0 - 0.04 * diff(rx)), y = c(y0 - 0.04 * diff(ry), y0),
                    label = c("scVI-UMAP1", "scVI-UMAP2"), angle = c(0, 90), vjust = c(1, 0))
  list(geom_segment(aes(x, y + 1.8, xend = xend, yend = yend + 1.8), seg, inherit.aes = FALSE, linewidth = 0.3,
                    arrow = arrow(length = unit(0.2, "lines"), type = "closed")),
       geom_text(aes(x, y + 1.8, label = label, angle = angle, vjust = vjust), txt, inherit.aes = FALSE, hjust = 0, size = 3.5))
}

g1 <- ggplot(subset(df, Celltype %in% class_map[1:4]), 
             aes(umap_scvi_1, umap_scvi_2, color = Model)) + geom_point(size = 0.1) + 
  facet_wrap(~Celltype, scales = "free", nrow = 1, labeller = as_labeller(celltype_lab)) + theme_void(base_size = 16) +
  theme(legend.position = "") + labs(tag = "a") + tag_theme
g1_lg <- ggplot() + 
  geom_point(aes(1,1:2,color = c("a", "b"))) +
  geom_text(aes(1.15, 3, label = "Model"), size = 5) +
  geom_text(aes(1.3, 1:2, label = c("AD", "WT")), size = 5) +
  theme_void() + theme(legend.position = "") + xlim(0.5, 1.75) + ylim(-1,4)
g1 <- (g1 | g1_lg) + plot_layout(widths = c(5,1))
g2 <- ggplot(subset(df, Celltype %in% class_map[5:7]), 
             aes(umap_scvi_1, umap_scvi_2, color = Model)) + geom_point(size = 0.1) + 
  umap_axis_panel(df, "MG") +
  facet_wrap(~Celltype, scales = "free", nrow = 1, labeller = as_labeller(celltype_lab)) + theme_void(base_size = 16) +
  coord_cartesian(clip = "off") + # clip off: keep axis labels outside the data range
  theme(legend.position = "", plot.margin = margin(0, 0, 12, 12))

g3 <- ggplot(df_lisi) +
  geom_point(aes(as.numeric(Celltype) - 0.1, mixing_score_median, color = covariate)) +
  geom_path(aes(as.numeric(Celltype) + 0.1, mixing_score_median, group = Celltype),
            arrow = arrow(length = unit(0.5, "lines")), linewidth = 0.5) +
  scale_x_continuous(breaks = 1:8, labels = class_map, name = "Celltype") +
  scale_color_manual(values = c("#E69F00", "#0072B2"), name = NULL, labels = c("Model", "GSM")) +
  theme_minimal(base_size = 16) + 
  theme(panel.grid.minor.x = element_blank(), 
        legend.box.background = element_rect(fill = "white", color = NA), legend.position = "top",
        legend.box.spacing = unit(0, "lines")) +
  ylab("\nMedian mixing score") + labs(tag = "b") + tag_theme


# umap facet(ncol = 1) | per decile subtype proportion facet(ncol = 1) | lisi x z correlation per GSM of c(homeostatic, ad2, ad1c9, dam2) facet(ncol = 2, nrow = 2)
# combined with above one and save as "figure/3_scVI/6_mixing_score.png", maybe height is 10 or 11?
subtype_levels <- c("Homeostatic", "AD1.c9", "AD1.c10", "AD2", "DAM1", "DAM2",
                    "Inflammation", "Enhanced_redox", "Stress", "Proliferating")
subtype_colors <- setNames(c("#0072B2", "#D55E00", "#E69F00", "#CC79A7", "#56B4E9", "#009E73",
                             "#F0E442", "#999999", "#882255", "#000000"), subtype_levels)
rho_subtypes <- c("Homeostatic", "AD2", "AD1.c9", "DAM2")

df_dom <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_4_umap_dominant.csv") # 10 dominant class, MG subsampled
set.seed(42)
df_dom <- df_dom[sample(nrow(df_dom)), ]
df_dom$dominant <- factor(df_dom$dominant, subtype_levels)
df_dom$Model <- factor(df_dom$Model, c("WT", "AD"))

g4 <- ggplot(df_dom, aes(umap_scvi_1, umap_scvi_2, color = dominant)) + geom_point(size = 0.1) +
  facet_wrap(~Model, ncol = 1, strip.position = "left") + theme_void(base_size = 16) +
  scale_color_manual(values = subtype_colors) +
  theme(legend.position = "", strip.text.y.left = element_text(angle = 90)) + labs(tag = "c") + tag_theme

# per LISI decile (1 = least mixed) proportion of dominant subtype
df_prop <- df_dom %>% count(Model, decile, dominant) %>% group_by(Model, decile) %>% mutate(frac = n / sum(n)) %>% ungroup()
g5 <- ggplot(df_prop, aes(factor(decile), frac, fill = dominant)) + geom_col(width = 0.9) +
  facet_wrap(~Model, ncol = 1) +
  scale_fill_manual(values = subtype_colors, name = "Dominant\nsubtype") +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  theme_minimal(base_size = 16) +
  theme(panel.grid = element_blank(), legend.key.size = unit(0.8, "lines"), legend.text = element_text(size = 11)) +
  xlab("LISI decile (low → high mixing)") + ylab("Proportion") + labs(tag = "d") + tag_theme

# per-sample proportion of dominant subtype in LISI decile 1, WT vs AD (Welch t-test)
df_d1 <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_4_dominant_composition_by_sample.csv") %>%
  filter(decile == 1, dominant %in% rho_subtypes) %>%
  mutate(dominant = factor(dominant, rho_subtypes), Model = factor(Model, c("WT", "AD")))
df_d1$dominant <- factor(df_d1$dominant, c("Homeostatic", "AD2", "DAM2", "AD1.c9"))
df_d1_p <- df_d1 %>% group_by(dominant) %>% summarise(p = t.test(proportion ~ Model)$p.value * 10, .groups = "drop") # bonferroni correction for 10 subtypes
df_d1_p
# # A tibble: 4 × 2
# dominant           p
# <fct>          <dbl>
#   1 Homeostatic 1.91e- 3
# 2 AD2         2.54e-10
# 3 DAM2        2.62e-42
# 4 AD1.c9      5.76e-20
df_d1_p$label <- c("p=0.002", rep("p<0.001", 3))
g6 <- ggplot(df_d1, aes(Model, proportion, fill = Model)) +
  geom_violin(color = NA, alpha = 0.5, scale = "width") +
  geom_jitter(aes(color = Model), width = 0.15, height = 0, size = 0.3, alpha = 0.4, color = "black") +
  geom_text(aes(1.5, 1.08, label = label), df_d1_p, inherit.aes = FALSE, size = 3.5) +
  facet_wrap(~dominant, nrow = 2) +
  scale_fill_manual(values = model_colors) + scale_color_manual(values = model_colors) +
  scale_y_continuous(labels = scales::percent, breaks = c(0, 0.5, 1)) +
  coord_cartesian(ylim = c(0, 1.12)) +
  theme_minimal(base_size = 16) + theme(legend.position = "", panel.grid.minor = element_blank()) +
  xlab(NULL) + ylab("Proportion in decile 1 per GSM") + labs(tag = "e") + tag_theme

g_row3 <- (wrap_elements(full = g4 + ggtitle("")) | g5 | g6) + plot_layout(widths = c(1, 1.1, 1.3))
p2 <- (g1 / ((g2 | wrap_elements(full = g3) | plot_spacer()) + plot_layout(widths = c(1.7, 0.925, 0.05))) / g_row3) +
  plot_layout(heights = c(1, 1, 1.5))
ggsave("figure/3_scVI/2_mixing_score.png", p2, width = 11, height = 10)


# line plot ad vs wt for each subtype, facet(scale free, nrow = 2, legend top)
df_ln <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_4_decile_lines.csv")
df_ln$subtype <- factor(df_ln$subtype, subtype_levels)
df_ln$Model <- factor(df_ln$Model, c("WT", "AD"))
# ribbon: range of z_mean over leave-one-GSE-out
g7 <- ggplot(df_ln, aes(decile, z_mean, color = Model, fill = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_ribbon(aes(ymin = z_mean_LOO_GSE_min, ymax = z_mean_LOO_GSE_max), color = NA, alpha = 0.25) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.2) +
  facet_wrap(~subtype, scales = "free_y", nrow = 2) +
  scale_color_manual(values = model_colors) + scale_fill_manual(values = model_colors) +
  scale_x_continuous(breaks = c(1, 5, 10)) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top", legend.title = element_blank(),
        panel.grid.minor = element_blank(), legend.box.spacing = unit(0, "lines")) +
  xlab("LISI decile (low → high mixing)") + ylab("Mean subtype z-score") + labs(tag = "a") + tag_theme

# per-sample rho by AD_group for all subtypes; y label = group + n samples
ad_group_levels <- c("WT", "Amyloid", "Tau", "Amyloid + Tau", "Amyloid + risk modifier",
                     "Tau + risk modifier", "Risk-factor only", "Treatment-induced")
df_rho_all <- read.csv("data/figure_data/3_scVI/AT_LOTKA_s2_3_4_sample_rho.csv")
n_group <- df_rho_all %>% distinct(sample, AD_group) %>% count(AD_group)
n_group <- setNames(paste0(n_group$AD_group, ifelse(n_group$AD_group == "WT", " (GSM # = ", " ("), scales::comma(n_group$n), ")"), n_group$AD_group)
df_rho_all$subtype <- factor(df_rho_all$subtype, subtype_levels)
df_rho_all$Model <- factor(df_rho_all$Model, c("WT", "AD"))
df_rho_all$AD_group <- factor(df_rho_all$AD_group, rev(ad_group_levels)) # WT on top
df_rho_med <- df_rho_all %>% group_by(subtype, AD_group, Model) %>% summarise(rho = median(rho), .groups = "drop")

g8 <- ggplot(df_rho_all, aes(rho, AD_group, color = Model)) +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "gray50") +
  geom_jitter(height = 0.2, width = 0, size = 0.4, alpha = 0.4) +
  geom_point(data = df_rho_med, shape = 124, size = 6, color = "black") + # median
  facet_wrap(~subtype, nrow = 2) +
  scale_color_manual(values = model_colors) +
  scale_y_discrete(labels = n_group) +
  scale_x_continuous(breaks = c(-0.5, 0, 0.5)) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "", panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 10, lineheight = 0.8)) +
  xlab("Within-sample Spearman ρ (LISI vs z)") + ylab(NULL) + labs(tag = "b") + tag_theme

p3 <- (wrap_elements(full = g7) / g8) + plot_layout(heights = c(1, 0.9))
ggsave("figure/3_scVI/3_decile_subtype_z.png", p3, width = 11, height = 9)
