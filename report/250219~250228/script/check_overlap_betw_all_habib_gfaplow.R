setwd("~/BB/while_repairing/report/250205~250218/data")
d_habib <- read.csv("GFAP-low_Weeks_old_FC_Model_summary.csv")


setwd("~/BB/figures/data/5_glmm_sub_glia")
gfap_low_glmm <- read.csv("5_6_GFAP-low_Weeks_old_FC_Model_summary.csv")


list <- list(habib = d_habib$gene,
             habib_sig = d_habib$gene[d_habib$stat != "AWI"],
             all_sig = gfap_low_glmm$gene[gfap_low_glmm$stat != "AWI"], 
             all = gfap_low_glmm$gene)
g <- ggVennDiagram(list, label_size = 4)
g
g <- ggplot_build(g)


target_genes <- c("Bmpr1b", "Tox", "Egfr", "Vcl", "Cdh2", "Tcf7l2", "Znrf3")

intersect(target_genes, list$habib)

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
t$labl <- 22
t$labl[t$group == 2] <- 1
t$labl[t$group == 14] <- 61
t$labl[t$group == 4] <- 2
t$labl[t$group == 7] <- 5
t$labl[t$group == 5] <- 23
t$labl[t$group == 8] <- 145
t$labl[t$group == 15] <- 3310

label <- c("Hip n.s", "Hip sig", "Hip sig & Ctx sig", "Hip sig & Ctx n.s",
           "Hip n.s & Ctx sig", "Hip n.s & Ctx n.s", "Ctx sig", "Ctx n.s")
d$Comparison <- label[match(d$group, c(1, 2, 4, 5, 7, 8, 14, 15))]

ggplot(d, aes(x, y)) +
  geom_polygon(aes(fill = Comparison), color = "black", alpha = 0.5) +
  geom_text(aes(label = labl), t) +
  labs(fill = "Comparison") +
  theme_void()

ggsave("~/BB/while_repairing/report/250219~250228/figure/venn_all_habib_genes.pdf",
       width = 4.25, height = 2.4)


