# UpSet (ggplot2 + patchwork) from data/figure/s3_1_4_upset_R0_R2.csv
# Same layout as s3_1_4_lmm_fig_upset.py: top NCOL intersections + "none" (far right), bars stacked by cluster, dot matrix below.
# Usage (repo root): Rscript script/s3_1_4_lmm_fig_upset.R   -> data/processed/s3_kanade/analysis/lmm/upset_{R0,R2}_gg.png
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(readr)})

CSV   <- "data/figure/s3_1_4_upset_R0_R2.csv"
OUT   <- "data/processed/s3_kanade/analysis/lmm"
TERMS <- c("age", "AD", "age:AD", "Hipp", "age:Hipp", "Hipp:AD", "age:Hipp:AD", "sn")
NCOL  <- 18
CL    <- c("1" = "#7a5cc2", "2" = "#e0a526", "3" = "#2a9d8f")

D <- read_csv(CSV, show_col_types = FALSE)
sigcols <- paste0("sig_", TERMS)

plot_layer <- function(d, layer) {
  cl_name <- if (layer == "R0") "cluster_k3_raw" else "cluster_k3"
  d <- d %>% mutate(key = do.call(paste, c(across(all_of(sigcols)), sep = "")),
                    cluster = factor(cluster, levels = 1:3))
  n_none <- sum(d$n_sig_terms == 0)
  cnt <- d %>% count(key, cluster, .drop = FALSE) %>% complete(key, cluster, fill = list(n = 0))
  none_key <- strrep("0", length(TERMS))
  top <- cnt %>% filter(key != none_key) %>% group_by(key) %>% summarise(tot = sum(n), .groups = "drop") %>%
    filter(tot > 0) %>% arrange(desc(tot)) %>% slice_head(n = NCOL)
  keys <- c(top$key, none_key)
  cnt <- cnt %>% filter(key %in% keys) %>% mutate(x = match(key, keys))
  tot <- cnt %>% group_by(x) %>% summarise(tot = sum(n), .groups = "drop")
  nx <- length(keys)

  pb <- ggplot(cnt, aes(x, n, fill = cluster)) +
    geom_col(width = .62, colour = "white", linewidth = .3) +
    geom_text(data = tot, aes(x, tot, label = tot), inherit.aes = FALSE, vjust = -.4, size = 3) +
    scale_fill_manual(values = CL, name = paste0("bar fill = ", cl_name), drop = FALSE) +
    scale_x_continuous(limits = c(.5, nx + .5), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, .08))) +
    labs(y = "genes in intersection", x = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = c(.9, .8))

  sizes <- colSums(d[sigcols])
  grid <- expand.grid(x = seq_len(nx), t = seq_along(TERMS)) %>%
    mutate(on = mapply(function(x, t) substr(keys[x], t, t) == "1", x, t))
  segs <- grid %>% filter(on) %>% group_by(x) %>% filter(n() > 1) %>% summarise(lo = min(t), hi = max(t), .groups = "drop")
  pm <- ggplot(grid, aes(x, t)) +
    geom_point(aes(colour = on), size = 3.2) +
    geom_segment(data = segs, aes(x = x, xend = x, y = lo, yend = hi), inherit.aes = FALSE, linewidth = .8, colour = "#222222") +
    annotate("label", x = nx, y = (length(TERMS) + 1) / 2, label = "none", label.size = 0, size = 3.3) +
    scale_colour_manual(values = c(`TRUE` = "#222222", `FALSE` = "#dddddd"), guide = "none") +
    scale_x_continuous(limits = c(.5, nx + .5), expand = c(0, 0)) +
    scale_y_reverse(breaks = seq_along(TERMS), labels = sprintf("%s  (%d)", TERMS, sizes[sigcols])) +
    labs(x = NULL, y = NULL) + theme_void(base_size = 11) +
    theme(axis.text.y = element_text(hjust = 1, margin = margin(r = 4)))

  (pb / pm) + plot_layout(heights = c(3.6, 2.2)) +
    plot_annotation(title = sprintf("%s: genes significant per term (Bonferroni x32250 < 0.05, GSM random effect only), top %d intersections + none; %d/%d genes significant in no term",
                                    layer, nx - 1, n_none, nrow(d)),
                    theme = theme(plot.title = element_text(size = 10)))
}

for (ly in c("R0", "R2")) {
  p <- plot_layer(filter(D, layer == ly), ly)
  ggsave(file.path(OUT, sprintf("upset_%s_gg.png", ly)), p, width = 12, height = 6.6, dpi = 140)
}
