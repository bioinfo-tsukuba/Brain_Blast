library(data.table)


# define which sub project you are running !!!
sub.project <- "2_ddqc_scrublet_CMA"
STEP <- "1"

setwd("~/Projects/Brain_Blast")
dir.create(paste0("data/figure_data/", sub.project), showWarnings = F, recursive = T)


### 2026 Oct 16

# Figure data for the cell-count transition and singlet vs doublet comparison
# input: 1_1_gsm_summary.tsv (1 row = 1 sample, output of ddqc / scrublet / CMA pipeline)
df <- fread(paste0("data/processed_data/", sub.project, "/AT_LOTKA_1_1_gsm_summary.tsv"))
meta <- read.csv("data/processed_data/1_dataset_curation/6_metadata_261003.csv")
df <- subset(df, GSM %in% meta$GSM[meta$DL_status == "Target"])
nrow(df)
# 1985
length(unique(df$GSM))
# 1851


## 1. cell-count transition: original -> cell calling -> ddqc -> scrublet

# "original" is an estimate (raw and filtered matrices are pooled)
# - filtered matrix: author-called cells = n_input
# - raw matrix     : barcodes above the low-UMI prefilter = n_input - n_low_umi_barcodes
df[, n_original := ifelse(raw_matrix, n_input - n_low_umi_barcodes, n_input)]

stages <- c(original = "n_original_barcodes_ge1_count", cell_calling = "n_after_cell_calling",
            ddqc = "n_after_ddqc", scrublet = "n_final")

# per sample (long): for the per-sample boxplot
d1 <- melt(df[, c("GSM", "sample", "raw_matrix", "Mesoregion", stages), with = F],
           id.vars = c("GSM", "sample", "raw_matrix", "Mesoregion"),
           variable.name = "stage", value.name = "n_cells")
d1[, stage := factor(names(stages)[match(stage, stages)], levels = names(stages))]
write.csv(d1, paste0("data/figure_data/", sub.project, "/", STEP, "_cell_count_per_sample.csv"), row.names = F)

# total: for the bar plot
d2 <- d1[, .(n_cells = sum(n_cells)), by = stage]
d2[, pct_of_original := 100 * n_cells / n_cells[stage == "original"]]
d2
# stage   n_cells pct_of_original
# 1:     original 551461253      100.000000
# 2: cell_calling  16030128        2.906846
# 3:         ddqc  12857149        2.331469
# 4:     scrublet  12495151        2.265826
write.csv(d2, paste0("data/figure_data/", sub.project, "/", STEP, "_cell_count_total.csv"), row.names = F)


## 2. ddqc (fail vs pass) and scrublet (doublet vs singlet): within-sample difference

# ddqc thresholds (per leiden cluster, MAD = 1.4826 * median|x - median|)
# - nUMI, nGenes        : lower bound only (median - 2 MAD)
# - pct_mt, pct_ribo    : upper bound only (median + 2 MAD)
# -> each metric is one-sided, so fail - pass has a consistent sign per metric
# difference: nGenes / nUMI = log2(test / ref), pct_mt / pct_ribo = test - ref (per-sample medians)
comps <- list(ddqc = c(ref = "ddqc_pass", test = "ddqc_fail"),
              scrublet = c(ref = "singlet", test = "doublet"))
metrics <- c("nGenes", "nUMI", "pct_mt", "pct_ribo")

d3 <- rbindlist(lapply(names(comps), function(st) {
  rbindlist(lapply(metrics, function(m) {
    ref <- df[[paste0(comps[[st]]["ref"], "_", m, "_median")]]
    test <- df[[paste0(comps[[st]]["test"], "_", m, "_median")]]
    n_test <- if (st == "ddqc") df$n_after_gene_filter - df$n_after_ddqc else df$n_doublet
    test[n_test == 0] <- NA
    data.table(GSM = df$GSM, sample = df$sample, raw_matrix = df$raw_matrix, Mesoregion = df$Mesoregion,
               step = st, metric = m, n_test = n_test, ref_median = ref, test_median = test,
               diff_type = ifelse(m %in% c("nGenes", "nUMI"), "log2_ratio", "difference"),
               diff = if (m %in% c("nGenes", "nUMI")) log2(pmax(test, 1) / pmax(ref, 1)) else test - ref)
  }))
}))
d3[, step := factor(step, levels = names(comps))]
d3[, metric := factor(metric, levels = metrics)]

# all samples are kept; diff = NA when there is no doublet / no mt or ribo gene in features
d3[, .(n = .N, n_non_na = sum(!is.na(diff)), median_diff = median(diff, na.rm = T)), by = .(step, metric)]
# step   metric    n n_non_na median_diff
# 1:     ddqc   nGenes 1985     1985 -0.37902452
# 2:     ddqc     nUMI 1985     1985 -0.57208201
# 3:     ddqc   pct_mt 1985     1962  0.64412120
# 4:     ddqc pct_ribo 1985     1978  0.19476993
# 5: scrublet   nGenes 1985     1707  0.54334955
# 6: scrublet     nUMI 1985     1707  0.77420025
# 7: scrublet   pct_mt 1985     1686  0.00000000
# 8: scrublet pct_ribo 1985     1700 -0.01559583
write.csv(d3, paste0("data/figure_data/", sub.project, "/", STEP, "_ddqc_scrublet_within_sample_diff.csv"), row.names = F)
