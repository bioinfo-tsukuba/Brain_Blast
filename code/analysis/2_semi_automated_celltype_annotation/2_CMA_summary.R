library(data.table)


# define which sub project you are running !!!
sub.project <- "2_ddqc_scrublet_CMA"
STEP <- "2"

setwd("~/Projects/Brain_Blast")
dir.create(paste0("data/figure_data/", sub.project), showWarnings = F, recursive = T)


### 2026 Oct 17

# Figure data for the CMA (CellMarkerAccordion) cell-type annotation
# input (1 row = 1 sample x cluster / cell class, output of ddqc / scrublet / CMA pipeline)
# - 1_1_cluster_summary.tsv          : assigned cell type / class per leiden cluster
# - 1_1_cma_scores.tsv.gz            : CMA q75 score of every candidate cell type per cluster
# - 2_2_class_qc.tsv                 : nUMI / nGene per sample x cell class
# - 2_2_marker_expression_vote.tsv.gz: marker gene expression per sample x cell class
in_dir <- paste0("data/processed_data/", sub.project, "/")
out_prefix <- paste0("data/figure_data/", sub.project, "/", STEP, "_")
meta <- read.csv("data/processed_data/1_dataset_curation/6_metadata_261003.csv")
target_gsm <- meta$GSM[meta$DL_status == "Target"]

# cell class -> figure label (endothelial + leptomeningeal cells are merged as vascular cells, VC)
class_labels <- c(exc = "EN", inh = "IN", opc = "OPC", ast = "AST", mg = "MG", odc = "ODC", vascular = "VC",
                  other = "Others", Unknown = "Others")
main_classes <- names(class_labels)[1:7]

clu <- fread(paste0(in_dir, "AT_LOTKA_1_1_cluster_summary.tsv"))[GSM %in% target_gsm]
sco <- fread(cmd = paste0("zcat ", in_dir, "AT_LOTKA_1_1_cma_scores.tsv.gz"))[GSM %in% target_gsm]
sco[, cluster := as.character(cluster)] # cluster_summary also has "unclustered"
qc <- fread(paste0(in_dir, "AT_LOTKA_2_2_class_qc.tsv"))[GSM %in% target_gsm]
vote <- fread(cmd = paste0("zcat ", in_dir, "AT_LOTKA_2_2_marker_expression_vote.tsv.gz"))[GSM %in% target_gsm]
uniqueN(clu$sample)
# 1985


## 1. total cell # per assigned cell type (with other / Unknown) and per cell class

d1 <- clu[, .(n_cells = sum(n_cells), n_samples = uniqueN(sample)), by = .(assigned_cell_type, assigned_CL_ID, assigned_class)]
d1[, class_label := class_labels[assigned_class]]
d1 <- d1[order(-n_cells)]
write.csv(d1, paste0(out_prefix, "celltype_cell_count.csv"), row.names = F)

d2 <- d1[, .(n_cells = sum(n_cells)), by = class_label]
d2[, pct := 100 * n_cells / sum(n_cells)]
d2
# class_label n_cells       pct
# 1:          MG 1612605 12.905846
# 2:      Others 2147737 17.188564
# 3:         AST 1195437  9.567207
# 4:          EN 3082314 24.668081
# 5:         ODC 1000029  8.003337
# 6:          IN 2429627 19.444559
# 7:         OPC  457243  3.659364
# 8:          VC  570159  4.563042
write.csv(d2, paste0(out_prefix, "class_cell_count.csv"), row.names = F)


## 2. per-sample median nUMI and proportion per cell class

# proportion is computed among the 7 main classes (other / Unknown excluded)
d3 <- qc[cell_class %in% main_classes, .(GSM, sample, Mesoregion, scsn, cell_class, n_cells, nUMI_median, nGene_median)]
d3[, class_label := class_labels[cell_class]]
d3[, n_cells_main := sum(n_cells), by = sample]
d3[, proportion := n_cells / n_cells_main]
d3[, has_all_classes := uniqueN(cell_class) == length(main_classes), by = sample]
d3[, .(n_samples = uniqueN(sample)), by = class_label]
# class_label n_samples
# 1:          EN      1798
# 2:          IN      1869
# 3:         AST      1747
# 4:         ODC      1482
# 5:         OPC      1628
# 6:          MG      1682
# 7:          VC      1515
uniqueN(d3$sample[d3$has_all_classes]) # 942
write.csv(d3, paste0(out_prefix, "class_umi_proportion_per_sample.csv"), row.names = F)


## 3. CMA score: identified class (cluster) x target class

# per cluster: best q75 score among candidate cell types of each target class
# per sample x identified class: cell-weighted median over the clusters assigned to that class
s <- sco[class %in% main_classes, .(score = max(q75_score)), by = .(sample, cluster, target_class = class)]
s <- merge(s, clu[assigned_class %in% main_classes, .(sample, cluster, n_cells, identified_class = assigned_class)],
           by = c("sample", "cluster"))
wmedian <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
d4 <- s[, .(score = wmedian(score, n_cells), n_clusters = .N, n_cells = sum(n_cells)),
        by = .(sample, identified_class, target_class)]
d4 <- merge(d4, unique(clu[, .(sample, GSM)]), by = "sample")
d4[, identified_label := class_labels[identified_class]]
d4[, target_label := class_labels[target_class]]
d4[, .(n_samples = uniqueN(sample)), by = identified_label]
# identified_label n_samples
# 1:               EN      1798
# 2:              OPC      1628
# 3:               MG      1682
# 4:              AST      1747
# 5:              ODC      1482
# 6:               IN      1869
# 7:               VC      1515
write.csv(d4, paste0(out_prefix, "cma_score_per_sample.csv"), row.names = F)


## 4. marker gene expression: cell class x marker class (top 5 markers per class)

d5 <- vote[cell_class %in% main_classes & marker_class %in% main_classes,
           .(GSM, sample, Mesoregion, scsn, cell_class, marker_class, marker_rank, gene, n_cells, median, mean, detected_frac)]
d5[, class_label := class_labels[cell_class]]
d5[, marker_label := class_labels[marker_class]]
d5[, .(n_samples = uniqueN(sample)), by = class_label]
# class_label n_samples
# 1:          EN      1798
# 2:          IN      1868
# 3:         AST      1747
# 4:         ODC      1481
# 5:         OPC      1627
# 6:          MG      1682
# 7:          VC      1515
write.csv(d5, paste0(out_prefix, "marker_expression_per_sample.csv"), row.names = F)
