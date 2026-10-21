# BiocManager::install("GEOquery")
# n
library(GEOquery)
library(data.table)
library(xml2)
library(Matrix)
library(R.utils)
library(rhdf5)
options(timeout = 36000)  # large GSE files fail with the default 60 s

# define which sub project you are running !!!
# otherwise, you will import wrong codes
sub.project <- "1_dataset_curation"
STEP <- 6

setwd("~/Projects/Brain_Blast")
source(paste0("code/function/", sub.project, "/", STEP, "_function_analysis.R"))

out_path <- paste0("data/original_data/", sub.project, "/GSM_data_temp")


### 2026 Oct 8

df <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE_GSM/single_paired_info_with_status.csv"))

## .tar at GSM level
gse_tar <- c("GSE155397", "GSE234278", "GSE247594", "GSE304499", "GSE311230", "GSE314470", "GSE314471", "GSE286865",
             "GSE147262", "GSE164782", "GSE206664", "GSE245339", "GSE253570", "GSE290858", "GSE298814", "GSE300690",
             "GSE286603", "GSE286614", "GSE286617", "GSE286648", "GSE286707", "GSE286725", "GSE286749", "GSE286764",
             "GSE286767", "GSE286792", "GSE286798", "GSE286830", "GSE286851", "GSE286857", "GSE286861", "GSE247594")
gse_encode <- gse_tar[grepl("^GSE286", gse_tar)]

# barcodes / features (genes) / matrix (or .h5) inside tar. If several, *filtered* is used
# 261003_archive: GSE164782 -> wt_cortex_filtered_feature_bc_matrix/, GSE147262 -> C-SynCre.Il17raflfl/,
#                 GSE234278 -> one folder per GSM
gse <- setdiff(gse_tar, gse_encode)
gsms <- df$GSM[df$GSE %in% gse]
df <- get_tar_per_gsm(gsms, df, out_path, skip_quiet = T)

# 2026 Oct 13, for GSE300690 and GSE311230, i manually crated raw barcode, features, matrix gz files because of need of additional untar in tar


gsms <- df$GSM[df$GSE %in% gse_encode]
df <- get_tar_per_gsm(gsms, df, out_path, pattern = "ENCFF[0-9A-Z]+_sparse_gene_count_matrix_of_unique_reads", skip_quiet = T)

## .h5 at GSM level
gse_h5 <- c("GSE153162", "GSE167497", "GSE175546", "GSE184933", "GSE185063", "GSE217854", "GSE221215",
            "GSE242153", "GSE252835", "GSE254780", "GSE264452", "GSE271769", "GSE272373", "GSE293751",
            "GSE153824", "GSE190593", "GSE195518", "GSE196771", "GSE224398", "GSE229259", "GSE230873", "GSE247268",
            "GSE261436", "GSE269061", "GSE272706", "GSE297916", "GSE299937", "GSE300762", "GSE304010", "GSE314609",
            "GSE318570", "GSE322712", "GSE348719")

# if both filtered and raw h5 exist, raw is used. No barcode filtering (e.g. min UMI) is applied here
# (261003_archive used filtered except GSE261436, and filtered raw h5 by > 200 UMI for some GSEs)
# raw h5 only: GSE167497, GSE175546, GSE190593, GSE229259, GSE318570
# GSE153824 (*_processed.h5), GSE185063 (SE#_SA#.h5), GSE230873 may not be 10X h5 -> Failed with "Not a 10X h5"
gsms <- df$GSM[df$GSE %in% gse_h5]
df <- get_h5_per_gsm(gsms, df, out_path, skip_quiet = T)


## csv at GSM level
# GSE161605: *_raw_counts.csv.gz
# GSE171095: *.csv.gz and *dr.csv.gz
# GSE270385, GSE270386: *_3DE_genematrix.csv.gz
# GSE140793: *.tab.gz
# GSE138381: *_seurat_lognorm_counts_CLUSTERSORTED.txt.gz (normalized)
# GSE180294: *_seurat_counts.csv.gz
# GSE190399: *_Seurat_count_matrix.csv.gz
# GSE211534: matrix_sample-*_cluster-*.csv.gz (split by cluster, GSM6475208 has no file)
# GSE263398: *_Expression_matrix.txt.gz (also processed_files.tar.gz in GSE)
# GSE283595: *.csv.gz (e.g. a2_938.csv.gz)
# GSE230333: only GSM7213984 and GSM7213986 (*_matrix.csv.gz), the others are in gse_bfm
gse_csv <- c("GSE161605", "GSE171095", "GSE270385", "GSE270386",
             "GSE140793", "GSE138381", "GSE180294", "GSE190399", "GSE211534", "GSE263398", "GSE283595")

# first column = genes, cells x genes table is transposed automatically (Xkr4, Gapdh, ... in colnames)
# duplicated genes are summed (same as 261003_archive)
# GSE270385, GSE270386: ENSMUSG IDs are kept as they are (261003_archive converted them to symbols by biomaRt)
gsms <- df$GSM[df$GSE %in% setdiff(gse_csv, "GSE171095")]
df <- get_table_per_gsm(gsms, df, out_path, skip_quiet = T)
df <- no_count_data_gsm("GSM6475208", df)

# GSE171095: *_[0-9].csv.gz is used and *dr.csv.gz is skipped (what dr means is not checked yet)
gsms <- df$GSM[df$GSE == "GSE171095"]
df <- get_table_per_gsm(gsms, df, out_path, pattern = "_[0-9]+\\.csv\\.gz$", skip_quiet = T)

# GSE230333: GSM7213984 and GSM7213986 (Failed in the bfm section above)
df <- get_table_per_gsm(c("GSM7213984", "GSM7213986"), df, out_path, skip_quiet = T)


## put together in GSE (no GSM-level supplementary files)
# GSE143758: UMIcounts csv/txt
# GSE150284: counttable txt
# GSE151723: count_matrix txt
# GSE158096: raw_counts.dge.txt + metadata
# GSE163775: counts.h5ad + cell_metadata
# GSE172382: barcodes / genes / matrix (only one GSM in ref_df)
# GSE180138: processed_data_files.tar.gz per condition
# GSE182762, GSE182764: filtered/raw h5
# GSE185182: barcodes / features / matrix
# GSE198835: barcodes / features / RNAcounts.mtx (Brain and Adipose)
# GSE281850: expression_matrix.tsv + cell_metadata
# GSE283483: filtered_feature_bc_matrix.h5 per sample + raw_counts txt
# GSE104156: digital_expression.csv
# GSE120960: processed_singleCell.csv
# GSE130653: UMI_count_table.txt + meta_data (D1Tom and GTE)
# GSE140816: barcodes / genes / matrix (CTL and EXP)
# GSE150934: mbrain_singlecell_all.csv
# GSE160523: rawCount.tsv + meta_data
# GSE171326: raw_cell_x_gene.tsv + metadata
# GSE190800, GSE233763, GSE278644, GSE306263: barcodes / features / matrix (+ metadata)
# GSE190940: *.csv per sample (P14NR, P17NR, ...)
# GSE197341: expression_matrix.mtx + genes.txt + CellIDS.txt + metadata
# GSE198640: COUNTS_FILTERED_P56_WT.h5ad
# GSE202579: *_rawcounts.tsv + Metadata csv
# GSE205511: barcodes / features / matrix (ast_fc and ast_mb) + meta
# GSE205936: Normalized_count_young_and_old_DG.csv (normalized)
# GSE210747: Mouse_cortex_DGEM.tsv (others are ATAC)
# GSE211088: snRNA_txt.zip
# GSE218309: rawcounts.tsv
# GSE220871: Cluster*_*.csv (split by cluster) -> no count data
# GSE239477: *_filtered_feature_bc_matrix.h5 per sample (8 GSMs also have GSM-level h5)
# GSE245367: hpc.L2.counts.RNA.tsv + metadata
# GSE256140: sleepseq_barcodes / features / matrix + meta
# GSE288761: adata_CX3_*.h5ad (split by cell type)
# GSE314068: Sample*_filtered_feature_bc_matrix.h5 per sample
# GSE327428: SingleCell.h5ad and Singlenuc.h5ad
# GSE333807: frontal / hippo filtered_feature_bc_matrix.h5 (multiome, also seurat rds)
# GSE338196: Matrix_data_snRNAseq_Hipp.xlsx
gse_merged <- c("GSE143758", "GSE150284", "GSE151723", "GSE158096", "GSE163775", "GSE172382", "GSE180138",
                "GSE182762", "GSE182764", "GSE185182", "GSE198835", "GSE281850", "GSE283483",
                "GSE104156", "GSE120960", "GSE130653", "GSE140816", "GSE150934", "GSE160523", "GSE171326", "GSE190800",
                "GSE190940", "GSE197341", "GSE198640", "GSE202579", "GSE205511", "GSE205936", "GSE210747", "GSE211088",
                "GSE218309", "GSE220871", "GSE233763", "GSE239477", "GSE245367", "GSE256140", "GSE278644", "GSE288761",
                "GSE306263", "GSE314068", "GSE327428", "GSE333807", "GSE338196")
gsms <- df$GSM[df$GSE %in% gse_merged]

# correspondence between GSM and cell ID below is based on
# code/261003_archive/analysis/1_dataset_curation/5_create_seurat_object.R and GSM titles in GEO (checked 2026 Oct 9)
# "(inferred)" = the cell ID does not exactly match the GSM title
sample_prefix <- function(x) sub("_[ACGT]+(-[0-9]+)?$", "", x)  # e.g. CRTX_7mWT341_AAACCTGCAGACGCTC-1 -> CRTX_7mWT341


# GSE143758
gse <- "GSE143758"
# Crtx astrocytes (same as 261003_archive)
f <- get_gse_file(gse, out_path, "GSE143758_Admouse_Crtx_7-10m_Astrocytes_UMIcounts.csv.gz")
key <- c(CRTX_7mAD343 = "GSM4276916", CRTX_10mAD135 = "GSM4276917", CRTX_7mWT341 = "GSM4276918", CRTX_10mWT124 = "GSM4276919")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))
# Hippocampus 7m all nuclei: EZ.Batch1_HipR-* only
f <- get_gse_file(gse, out_path, "GSE143758_Admouse_Hippocampus_7m_AllNuclei_UMIcounts.txt.gz")
key <- c("EZ.Batch1_HipR-WT-G1-4w" = "GSM4276904", "EZ.Batch1_HipR-WT-G3-2w" = "GSM4276905",
         "EZ.Batch1_HipR-AD-G1-4w" = "GSM4276906", "EZ.Batch1_HipR-AD-G3-2w" = "GSM4276907")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))
# Hippocampus astrocytes time course (EZ.Batch1_HipR-* is the astrocyte subset of the file above, not used)
f <- get_gse_file(gse, out_path, "GSE143758_Admouse_Hippocampus_3TimeCourses_Astrocytes_WT_AD_Aging.csv.gz")
key <- c("HipR-WT-G1-13m" = "GSM4276910", "HipR-AD-G1-13m" = "GSM4276911", "HipR-WT-G2-14m" = "GSM4276914",
         M15 = "GSM4276920", M206 = "GSM4276921", M208 = "GSM4276922", M680 = "GSM4276924",
         M704 = "GSM4276925", M721 = "GSM4276926", M766 = "GSM4276927")
key_inferred <- c(
  # title HipR-*-2m vs cell ID HipR-*-8w
  "HipR-WT-G1-8w" = "GSM4276908", "HipR-AD-G1-8w" = "GSM4276909", "HipR-WT-G2-8w" = "GSM4276912", "HipR-AD-G2-8w" = "GSM4276913",
  # title WT_M768_13.3m, but M768 is not in the file and M268 is the only remaining ID
  M268 = "GSM4276923",
  # title HIP_6wWT330 vs cell ID WT-Hip-6w-S331 (Untreated = 5xFAD)
  "WT-Hip-6w-S331" = "GSM4276893", "Untreated-Hip-6w-S331" = "GSM4276894",
  "WT-Hip-4m-S185" = "GSM4276895", "Untreated-Hip-4m-S186" = "GSM4276896",
  "Wt-Hip-7m-S341" = "GSM4276897", "Untreated-Hip-7m-S343" = "GSM4276898",
  "Wt-Hip-10m-S124" = "GSM4276899", "Untreated-Hip-10m-S135" = "GSM4276900")
key <- c(key, key_inferred)
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))
# NP40.Batch* (6 IDs, e.g. NP40.Batch1_Wt-Hip-S2-R) cannot be linked to the 5 GSM titles below
df <- unknown_correspondence_gsm(c("GSM4276891", "GSM4276892", "GSM4276901", "GSM4276902", "GSM4276903"), df)

# GSE312361: GEX_mBC_oBC_matrices.tar.gz
gsms <- df$GSM[df$GSE == "GSE312361"]
df <- unknown_correspondence_gsm(gsms, df)

# GSE150284: Y1 / Y2 / O1 / O2 in Converted_counttable (Native = GSM4544743-46 are scRecounter_success)
gse <- "GSE150284"
f <- get_gse_file(gse, out_path, "GSE150284_Converted_counttable.txt.gz")
key <- c(Y1 = "GSM4544747", Y2 = "GSM4544748", O1 = "GSM4544749", O2 = "GSM4544750")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))


# GSE150934: wt / 2m / 6m / 9m
gse <- "GSE150934"
f <- get_gse_file(gse, out_path, "GSE150934_mbrain_singlecell_all.csv.gz")
key <- c(wt = "GSM4561523", "2m" = "GSM4561524", "6m" = "GSM4561525", "9m" = "GSM4561526")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))


# GSE158096
gse <- "GSE158096"
# P60: P60_Lower_Rep1_<barcode>-1 (dataset in metadata)
f <- get_gse_file(gse, out_path, "GSE158096_scRNA_Cx3cr1_GFP_P60_raw_counts.dge.txt.gz")
key <- c(P60_Lower_Rep1 = "GSM5808124", P60_Middle_Rep1 = "GSM5808125", P60_Upper_Rep1 = "GSM5808126",
         P60_Lower_Rep2 = "GSM5808127", P60_Middle_Rep2 = "GSM5808128", P60_Upper_Rep2 = "GSM5808129")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))
# P14: L14_1__<barcode> (L14_1 etc. are written in the GSM description)
f <- get_gse_file(gse, out_path, "GSE158096_scRNA_Cx3cr1_GFP_raw_counts.dge.txt.gz")
key <- c(L6_1 = "GSM4792190", L5_1 = "GSM4792191", L14_1 = "GSM4792192",
         L6_2 = "GSM4792193", L5_2 = "GSM4792194", L14_2 = "GSM4792195")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, function(y) sub("__.*$", "", y)))
# snRNA: cell IDs are WT_Male / WT_Female, but sex is not in GSM / BioSample of Fezf2WT_rep1 / rep2
# (261003_archive assigned them by order)
df <- unknown_correspondence_gsm(c("GSM4792185", "GSM4792186"), df)


# GSE160523: AD1.<barcode> / AD2.<barcode> (ADAM1 / ADAM2 are not targets)
gse <- "GSE160523"
f <- get_gse_file(gse, out_path, "GSE160523_rawCount.tsv.gz")
key <- c(AD1 = "GSM4874796", AD2 = "GSM4874797")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, function(y) sub("\\..*$", "", y)))


# GSE190940: one csv (cells x genes) per condition
# cell IDs: <barcode>-1-P8_1a-P8 (nr), <barcode>-1-P28_dr_1a (dr / dl)
gse <- "GSE190940"
titles <- c(GSM5754061 = "P8_nr_1_a", GSM5754062 = "P8_nr_1_b", GSM5754063 = "P8_nr_2_a", GSM5754064 = "P8_nr_2_b",
            GSM5754065 = "P14_nr_1_a", GSM5754066 = "P14_nr_1_b", GSM5754067 = "P14_nr_2_a", GSM5754068 = "P14_nr_2_b",
            GSM5754069 = "P17_nr_1_a", GSM5754070 = "P17_nr_1_b", GSM5754071 = "P17_nr_2_a", GSM5754072 = "P17_nr_2_b",
            GSM5754073 = "P21_nr_1_a", GSM5754074 = "P21_nr_1_b", GSM5754075 = "P21_nr_2_a", GSM5754076 = "P21_nr_2_b",
            GSM5754077 = "P28_nr_1_a", GSM5754078 = "P28_nr_1_b", GSM5754079 = "P28_nr_2_a", GSM5754080 = "P28_nr_2_b",
            GSM5754081 = "P38_nr_1_a", GSM5754082 = "P38_nr_2_a", GSM5754083 = "P38_nr_2_b",
            GSM5754084 = "P28_dr_1_a", GSM5754085 = "P28_dr_1_b", GSM5754086 = "P28_dr_3_a", GSM5754087 = "P28_dr_3_b",
            GSM5754088 = "P28_dl_1_a", GSM5754089 = "P28_dl_1_b", GSM5754090 = "P28_dl_2_a", GSM5754091 = "P28_dl_2_b",
            GSM5754092 = "P38_dr_1_a", GSM5754093 = "P38_dr_1_b", GSM5754094 = "P38_dr_2_a", GSM5754095 = "P38_dr_2_b")
# P8_nr_1_a -> P8_1a-P8, P28_dr_1_a -> P28_dr_1a
key <- ifelse(grepl("_nr_", titles),
              sub("^P([0-9]+)_nr_([0-9])_([ab])$", "P\\1_\\2\\3-P\\1", titles),
              sub("_([ab])$", "\\1", titles))
key <- setNames(names(titles), key)
for (f in paste0("GSE190940_", c("P8NR", "P14NR", "P17NR", "P21NR", "P28NR", "P38NR", "P28DR", "P28DL", "P38DR"), ".csv.gz")) {
  m <- read_table_counts(get_gse_file(gse, out_path, f))
  cell_gsm <- cells_to_gsm(colnames(m), key, function(y) sub("^[ACGT]+(-1)?[-_]", "", y))
  df <- split_counts_by_gsm(df, out_path, m, cell_gsm)
}
rm(m)


# GSE198640: ".h5ad" is actually a cellranger v2 10X h5 (genome group "unknown"), GSM titles are P56_WT_YL01 / YL08 / YL10 / YL12
# cell IDs YL_P56_WT_01_<barcode> / _08_ / _10_ / _12_
gse <- "GSE198640"
x <- read_10x_h5(.gunzip_keep(get_gse_file(gse, out_path, "GSE198640_CLOCKSEQ_COUNTS_FILTERED_P56_WT.h5ad.gz")))
key <- c("01" = "GSM5954173", "08" = "GSM5954174", "10" = "GSM5954175", "12" = "GSM5954176")
cell_gsm <- cells_to_gsm(colnames(x$m), key, function(y) sub("^YL_P56_WT_([0-9]+)_.*$", "\\1", y))
df <- split_counts_by_gsm(df, out_path, x$m, cell_gsm, x$ids, x$names)
rm(x)


# GSE198835: Brain_* bfm, cell IDs are <mouse ID>_<barcode> (same as 261003_archive)
gse <- "GSE198835"
x <- read_bfm_counts(get_gse_file(gse, out_path, "GSE198835_Brain_barcodes.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE198835_Brain_features.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE198835_Brain_All_RNAcounts.mtx.gz"),
                     header = TRUE)
key <- c("32" = "GSM5957722", "447" = "GSM5957725", "451" = "GSM5957726", "453" = "GSM5957727", "458" = "GSM5957728",
         "462" = "GSM5957729", "467" = "GSM5957732", "468" = "GSM5957733", "470" = "GSM5957734", "636" = "GSM5957741",
         "640" = "GSM5957743", "69" = "GSM5957747", "862" = "GSM5957748", "976" = "GSM5957749")
cell_gsm <- cells_to_gsm(colnames(x$m), key, function(y) sub("_.*$", "", y))
df <- split_counts_by_gsm(df, out_path, x$m, cell_gsm, x$ids, x$names)
rm(x)


# GSE202579: Library FACS_1st_GM / FACS_2nd_GM in metadata (same as 261003_archive)
# rawcounts columns (AAACGAACACCACATA.1) and metadata rows (AAACGAACACCACATA-1) are in the same order
gse <- "GSE202579"
m <- read_table_counts(get_gse_file(gse, out_path, "GSE202579_10X_WT.FACS_allctype_rawcounts.tsv.gz"), transpose = FALSE)
meta <- data.table::fread(get_gse_file(gse, out_path, "GSE202579_Metadata_allctypes_WTLibs.csv.gz"), data.table = FALSE)
stopifnot(identical(gsub("\\.", "-", colnames(m)), meta[[1]]))
key <- c(FACS_1st_GM = "GSM6124717", FACS_2nd_GM = "GSM6124719")
df <- split_counts_by_gsm(df, out_path, m, unname(key[meta$Library]))


# GSE205936: <barcode>-young / <barcode>-old (normalized count)
gse <- "GSE205936"
m <- read_table_counts(get_gse_file(gse, out_path, "GSE205936_Normalized_count_young_and_old_DG.csv.gz"))
key <- c(young = "GSM6235845", old = "GSM6235846")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("^.*-", "", y)))


# GSE233763: animal in meta_CIE_data.csv (animal number is written in GSM titles, control only)
# 261003_archive assigned GSMs by the order of animals
gse <- "GSE233763"
x <- read_bfm_counts(get_gse_file(gse, out_path, "GSE233763_barcodes.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE233763_features.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE233763_matrix.mtx.gz"))
meta <- data.table::fread(get_gse_file(gse, out_path, "GSE233763_meta_CIE_data.csv.gz"), data.table = FALSE)
stopifnot(nrow(meta) == ncol(x$m))
key <- c("19" = "GSM7434367", "24" = "GSM7434368", "22" = "GSM7434370", "29" = "GSM7434373",
         "17" = "GSM7434374", "5" = "GSM7434375", "20" = "GSM7434376", "21" = "GSM7434377")
cell_gsm <- unname(key[as.character(meta$animal)])
cell_gsm[meta$group != "control"] <- NA
colnames(x$m) <- meta[[1]]  # barcodes with sample suffix
df <- split_counts_by_gsm(df, out_path, x$m, cell_gsm, x$ids, x$names)
rm(x)


# GSE239477: *_filtered_feature_bc_matrix.h5 per sample in GSE (sample ID = GSM title, same as 261003_archive)
gse <- "GSE239477"
key <- c(A0 = "GSM7665862", A1 = "GSM7665864", A2 = "GSM7665866", A3 = "GSM7665868", A4 = "GSM7665870", A6 = "GSM7665872",
         A9 = "GSM7665874", A10 = "GSM7665876", A11 = "GSM7665878", A1W = "GSM7665880", A2W = "GSM7665882",
         P1 = "GSM7665888", P2 = "GSM7665890", P4 = "GSM7665892", P5 = "GSM7665894", P6 = "GSM7665896", P7 = "GSM7665898",
         P8 = "GSM7665900", P9 = "GSM7665902", P10 = "GSM7665904", P11 = "GSM7665906", P1W = "GSM7665908",
         T1 = "GSM7665913", T4 = "GSM7665915", T5 = "GSM7665917", T6 = "GSM7665919", T7 = "GSM7665921",
         N1 = "GSM7665923", N4 = "GSM7665925", N6 = "GSM7665927", N7 = "GSM7665929", N2W = "GSM7665931")
names(key) <- paste0(gse, "_", names(key), "_filtered_feature_bc_matrix.h5")
df <- get_h5_per_gse_file(gse, df, out_path, key)
# A3W, A4W, A5W, A6W, P4W, P5W, P6W, N6W (10x Single Cell 3' v3.1) have h5 at GSM level
gsms <- c("GSM7665884", "GSM7665885", "GSM7665886", "GSM7665887", "GSM7665910", "GSM7665911", "GSM7665912", "GSM7665933")
df <- get_h5_per_gsm(gsms, df, out_path, skip_quiet = T)


# GSE256140: CS_A1 / A2 / A5 / A6 (Condition CS in sleepseq_meta), SD samples are not targets
# GSM titles are "CS, replicate 1-4" -> assigned in order (inferred, same as 261003_archive)
gse <- "GSE256140"
x <- read_bfm_counts(get_gse_file(gse, out_path, "GSE256140_sleepseq_barcodes.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE256140_sleepseq_features.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE256140_sleepseq_matrix.mtx.gz"))
key <- c(CS_A1 = "GSM8086289", CS_A2 = "GSM8086290", CS_A5 = "GSM8086291", CS_A6 = "GSM8086292")
df <- split_counts_by_gsm(df, out_path, x$m, cells_to_gsm(colnames(x$m), key, sample_prefix), x$ids, x$names)
rm(x)


# GSE104156: Drop-seq raw counts, cell IDs <GSM title>_<barcode> (Cortex_E18.5_TGGCCAGAGTACGCCC)
# CGE / MGE / Subcortex samples are not targets
gse <- "GSE104156"
f <- get_gse_file(gse, out_path, "GSE104156_digital_expression.csv.gz")
key <- c(Cortex_E18.5 = "GSM2790899", Cortex_P10 = "GSM2790901")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))


# GSE151723: Ctl.F1_<barcode> (other GSMs are scRecounter_success or not targets)
# header has no row-name field (handled by fread in split_table_by_gsm)
gse <- "GSE151723"
f <- get_gse_file(gse, out_path, "GSE151723_count_matrix.txt.gz")
key <- c(Ctl.F1 = "GSM4589118")
df <- split_table_by_gsm(df, out_path, f, function(x) cells_to_gsm(x, key, sample_prefix))


# GSE163775: raw counts h5ad (/X, integer), sample IF1 ... IF8 (= GSM titles) in cell_metadata
# (barcode suffix -1 ... -8 = IF1 ... IF8). metadata rows are in a different order -> matched by cell ID
# genes are ENSMUSG IDs
gse <- "GSE163775"
m <- read_h5ad_counts(get_gse_file(gse, out_path, "GSE163775_VIS_P14_10X.pass_qc.counts.h5ad.gz"))
meta <- data.table::fread(get_gse_file(gse, out_path, "GSE163775_VIS_P14_10X.pass_qc.cell_metadata.csv.gz"), data.table = FALSE)
stopifnot(setequal(colnames(m), meta[[1]]))
key <- c(IF1 = "GSM4987000", IF3 = "GSM4987002", IF5 = "GSM4987004", IF7 = "GSM4987006")
df <- split_counts_by_gsm(df, out_path, m, unname(key[meta$sample[match(colnames(m), meta[[1]])]]))
rm(m)


# GSE204759: All_<barcode>-N, N = 1-8 in GSM order (timePoint in metadata: 1-2 = P7, 3-5 = P1, 6-8 = P21,
# replicate order within the same time point is not written)
gse <- "GSE204759"
m <- read_rds_object(get_gse_file(gse, out_path, "GSE204759_mouse_scRNA_raw_counts.rds.gz"))
key <- setNames(paste0("GSM6190", 698:705), 1:8)
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("^.*-", "", y)))
rm(m)


# GSE306263: orig.ident in metadata (barcode suffix _1.._8), GR-Con = AAV dCre ("del"), GR-KO = Cre ("cre")
# NR GR-Con replicate 1 / 2 = NR_del_M / NR_del_F (same condition, replicate order is not written)
gse <- "GSE306263"
x <- read_bfm_counts(get_gse_file(gse, out_path, "GSE306263_barcodes.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE306263_features.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE306263_matrix.mtx.gz"))
meta <- data.table::fread(get_gse_file(gse, out_path, "GSE306263_metadata.tsv.gz"), data.table = FALSE, select = 1:2)
stopifnot(identical(meta$barcode, colnames(x$m)))
key <- c(NR_del_M = "GSM9196021", NR_del_F = "GSM9196022")
df <- split_counts_by_gsm(df, out_path, x$m, unname(key[meta$orig.ident]), x$ids, x$names)
rm(x)


# GSE314068: Sample<N>_filtered_feature_bc_matrix.h5 (multiome, Gene Expression only)
# Sample N is in the ATAC fragment file name of the paired GSM (Gene Expression GSM = ATAC GSM - 1)
gse <- "GSE314068"
key <- c(Sample4 = "GSM9381032", Sample5 = "GSM9381034", Sample6 = "GSM9381036", Sample11 = "GSM9381046",
         Sample12 = "GSM9381048", Sample13 = "GSM9381050", Sample14 = "GSM9381052")
names(key) <- paste0(gse, "_", names(key), "_filtered_feature_bc_matrix.h5")
df <- get_h5_per_gse_file(gse, df, out_path, key)
# ATAC GSMs (fragment files only)
df <- no_count_data_gsm(c("GSM9381033", "GSM9381035", "GSM9381037", "GSM9381047", "GSM9381049", "GSM9381051", "GSM9381053", "GSM6824894"), df)


# GSE327428: s<N>_<barcode> (orig.ident = Sample N), Singlenuc.h5ad / SingleCell.h5ad (microglia), raw counts in /X
# each sample has 2 GSMs (nextseq / novaseq runs of the same library) -> the same cells are exported to both GSMs
gse <- "GSE327428"
titles <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE/", gse, ".csv"))
titles <- titles[titles$GSM %in% df$GSM[df$GSE == gse], ]
type <- c(Singlenuc = "single nuclei", SingleCell = "single cell for microglia")
for (k in names(type)) {
  m <- read_h5ad_counts(get_gse_file(gse, out_path, paste0(gse, "_", k, ".h5ad")))
  for (s in c("nextseq", "novaseq")) {
    t <- titles[grepl(type[k], titles$GSM_title) & grepl(s, titles$GSM_title), ]
    key <- setNames(t$GSM, paste0("s", sub("^Sample ([0-9]+) .*$", "\\1", t$GSM_title)))
    df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, sample_prefix))
  }
}
rm(m)
# microglia Sample 16 is not in SingleCell.h5ad
df <- no_count_data_gsm(c("GSM9656686", "GSM9656687"), df)


# GSE172382: cellranger aggr of 2 libraries (-1 / -2), 18-month-old (target) vs young -> which suffix is which is not written
df <- unknown_correspondence_gsm("GSM5253828", df)


# No raw count data
# GSE197341: log-normalized expression_matrix only
# GSE120960: log1p(CP10k) processed_singleCell.csv only
# GSE211088: non-integer (EM) counts in snRNA_txt.zip
# GSE312503: DS*_counts_matrix.rds are ShadowArray pointers to the authors' local HDF5, Partek exported.h5 is normalized
# GSE338196: DE tables (xlsx) only
# GSE317892: averaged normalized expression per genotype / cluster (xlsx) only
# GSE140816: CTL / EXP bfm are unfiltered single libraries per condition (4 GSMs each cannot be separated)
df <- no_count_data_gsm(df$GSM[df$GSE %in% c("GSE197341", "GSE120960", "GSE211088", "GSE312503", "GSE338196", "GSE317892", "GSE140816") &
                                 df$DL_status %in% c("", NA)], df)


# GSE205511: ast_fc bfm (all cell types despite the name), cell IDs wtfc_<barcode> / tgfc_<barcode>
# only frontal cortex wildtype is a target (ast_mb is not used)
gse <- "GSE205511"
x <- read_bfm_counts(get_gse_file(gse, out_path, "GSE205511_ast_fc_barcodes.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE205511_ast_fc_features.tsv.gz"),
                     get_gse_file(gse, out_path, "GSE205511_ast_fc_matrix.mtx.gz"))
key <- c(wtfc = "GSM6214030")
df <- split_counts_by_gsm(df, out_path, x$m, cells_to_gsm(colnames(x$m), key, function(y) sub("_.*$", "", y)), x$ids, x$names)
rm(x)


# GSE333807: <sample>_<barcode> (sample = GSM title, e.g. fctx_WT2 / hippo_WT1), multiome Gene Expression only
gse <- "GSE333807"
x <- read_10x_h5(get_gse_file(gse, out_path, "GSE333807_frontal_filtered_feature_bc_matrix.h5"))
key <- c(WT2 = "GSM9773659", WT3 = "GSM9773658", WT4 = "GSM9773657", WT5 = "GSM9773656", WT6 = "GSM9773655")
df <- split_counts_by_gsm(df, out_path, x$m, cells_to_gsm(colnames(x$m), key, sample_prefix), x$ids, x$names)
x <- read_10x_h5(get_gse_file(gse, out_path, "GSE333807_hippo_filtered_feature_bc_matrix.h5"))
key <- c(WT1 = "GSM9773646", WT2 = "GSM9773645", WT3 = "GSM9773644", WT4 = "GSM9773643")
df <- split_counts_by_gsm(df, out_path, x$m, cells_to_gsm(colnames(x$m), key, sample_prefix), x$ids, x$names)
rm(x)


# GSE210747: <barcode>-1___<protocol> (10x_complex / 10x_no_perm / TST, others are scRecounter_success)
# header has no gene column, whole table is read (small)
gse <- "GSE210747"
m <- read_table_counts(get_gse_file(gse, out_path, "GSE210747_Mouse_cortex_DGEM.tsv.gz"), transpose = FALSE)
key <- c("10x_complex" = "GSM6436473", "10x_no_perm" = "GSM6436475", TST = "GSM6436479")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("^.*___", "", y)))
rm(m)


# GSE218309: PFCR<n>_<barcode>-1, PFCR number is in GSM titles (alcohol samples are not targets)
# fread(nrows = 1) fails on this file (very long header line) -> read the whole table
gse <- "GSE218309"
m <- read_table_counts(get_gse_file(gse, out_path, "GSE218309_rawcounts.tsv.gz"), transpose = FALSE)
key <- c(PFCR12 = "GSM6739130", PFCR13 = "GSM6739131", PFCR14 = "GSM6739132", PFCR21 = "GSM6739135",
         PFCR26 = "GSM6739136", PFCR27 = "GSM6739137", PFCR28 = "GSM6739138", PFCR36 = "GSM6739142")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, sample_prefix))
rm(m)


# GSE281850: <barcode>-1-<group>, group A = Sham GFP Right (metadata) = GSM8631081 "Sham-GFP, rep1"
gse <- "GSE281850"
m <- read_table_counts(get_gse_file(gse, out_path, "GSE281850_expression_matrix.tsv.gz"))
key <- c(A = "GSM8631081")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("^.*-", "", y)))
rm(m)


# GSE283483: snRNA_HC_rep1 has GSM-level h5 (240212-Ctrl-2-HIP), rep2 (GSM9059629) is 250220-Ctrl-3-HIP h5 in GSE
# (multiome h5, Gene Expression only). bulk CA1/CA3/DG raw_counts txt is not used
gse <- "GSE283483"
df <- get_h5_per_gsm("GSM8663291", df, out_path)
key <- c("GSE283483_250220-Ctrl-3-HIP_filtered_feature_bc_matrix.h5" = "GSM9059629")
df <- get_h5_per_gse_file(gse, df, out_path, key)


# GSE288761: adata_CX3_cell_types.h5ad (all cells, other h5ad are subsets), cell ID <Condition>_<region>_<hashtag>-<number>
# CX3_Ctrl_Cort = Ctrl_Cort_A0451 + Ctrl_Cort_A0452 (2 hashed mice). raw/var/_index is 0, 1, ... -> gene names from raw/var/features
gse <- "GSE288761"
f <- get_gse_file(gse, out_path, "GSE288761_adata_CX3_cell_types.h5ad")
m <- read_h5ad_counts(f)
rownames(m) <- as.character(rhdf5::h5read(f, "/raw/var/features"))
key <- c(Ctrl_Cort = "GSM8774896")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("_A045[12]-.*$", "", y)))
rm(m)


## Seurat / SCE object only (.rds) in GSE
# GSE204759: mouse_scRNA_raw_counts.rds + metadata txt
# GSE249644: counts.rds + meta.rds
# GSE295077: *.counts.rds + *.meta.rds
# GSE312503: DS*_counts_matrix.rds (also Partek exported zip)
# GSE341480: *_countmatrix.rds + *_metadata.rds
# GSE277718: gene_matrix.rds + snRNAseq_metadata.csv (also ATAC peak_matrix.rds)
# GSE249268: Final_aging_OPC_cds_mm106.rds (monocle cds, also kallistobus spliced / unspliced zip)
# GSE198357, GSE236519, GSE253250, GSE278199: Seurat object
gse_rds <- c("GSE169510", "GSE187332", "GSE222785", "GSE288849", "GSE292260",
             "GSE198357", "GSE204759", "GSE236519", "GSE249268", "GSE249644", "GSE253250", "GSE277718", "GSE278199",
             "GSE295077", "GSE312503", "GSE341480")
gsms <- df$GSM[df$GSE %in% gse_rds]

# Seurat (v4 or v5) / SCE objects need SeuratObject / SummarizedExperiment to be installed

# GSE187332: orig.ident -> GSM in order of unique(orig.ident) (same as 261003_archive, check the printed table)
gse <- "GSE187332"
for (k in c("DH", "FC")) {
  obj <- read_rds_object(get_gse_file(gse, out_path, paste0(gse, "_", k, "_final_seurat_object.RDS.gz")))
  m <- object_counts(obj)
  id <- as.character(object_meta(obj)$orig.ident)
  rm(obj)
  gsm <- if (k == "DH") paste0("GSM56678", 90:95) else paste0("GSM5667", 896:901)
  stopifnot(length(unique(id)) == length(gsm))
  print(data.frame(orig.ident = unique(id), GSM = gsm))  # RNA.DH.03.rep1, RNA.DH.03.rep2, RNA.DH.10.rep1, ... in GEO
  df <- split_counts_by_gsm(df, out_path, m, gsm[match(id, unique(id))])
}
rm(m)


# GSE222785: sample GH / SI (same as 261003_archive, GSM6932275 title is "SH astrocyte")
gse <- "GSE222785"
obj <- read_rds_object(get_gse_file(gse, out_path, "GSE222785_SI_integrated_seurat_astrocyteonly_res0.3.rds.gz"))
m <- object_counts(obj)
id <- as.character(object_meta(obj)$sample)
rm(obj)
key <- c(GH = "GSM6932274", SI = "GSM6932275")
df <- split_counts_by_gsm(df, out_path, m, unname(key[id]))


# GSE278199: Microglia_cells.rds + OPC_cells.rds, cell ID prefix N1NA ... N9NA, N10 ... N15 = rep1 ... rep15 (same as 261003_archive)
# only rep5 - rep15 (GSM8541681 - GSM8541691) are targets
gse <- "GSE278199"
m <- .cbind_union(lapply(c("GSE278199_Microglia_cells.rds.gz", "GSE278199_OPC_cells.rds.gz"), function(f) {
  object_counts(read_rds_object(get_gse_file(gse, out_path, f)))
}))
key <- setNames(paste0("GSM85416", 77:91), c(paste0("N", 1:9, "NA"), paste0("N", 10:15)))
prefix <- function(y) paste0(substr(y, 1, 2), suppressWarnings(as.numeric(substr(y, 3, 3))))
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, prefix))
rm(m)


# GSE198357: seq_folder YC167 / YC168 (= GSM titles, ctrl / cKO), YC168 (cKO) is not a target
gse <- "GSE198357"
obj <- read_rds_object(get_gse_file(gse, out_path, "GSE198357_Gabbr1_integrated_seurat_labelled_mergedNueorns_nomicroglia.rds.gz"))
m <- object_counts(obj)
id <- as.character(object_meta(obj)$seq_folder)
rm(obj)
key <- c(YC167_raw_feature_bc_matrix = "GSM5945537")
df <- split_counts_by_gsm(df, out_path, m, unname(key[id]))


# GSE236519: per_gene Safe_H = "SH control array experiment" (arrayed_screen_hSyn, suffix _1)
gse <- "GSE236519"
obj <- read_rds_object(get_gse_file(gse, out_path, "GSE236519_arrayed_screen_hSyn.rds.gz"))
m <- object_counts(obj)
id <- as.character(object_meta(obj)$per_gene)
rm(obj)
key <- c(Safe_H = "GSM7549417")
df <- split_counts_by_gsm(df, out_path, m, unname(key[id]))


# GSE253250: genotype wt_eml1 = Eml1lox/lox (condition Ctl), eml1_het / eml1_iso are cKO (not targets)
gse <- "GSE253250"
obj <- read_rds_object(get_gse_file(gse, out_path, "GSE253250_P23_final.RDS.gz"))
m <- object_counts(obj)
id <- as.character(object_meta(obj)$genotype)
rm(obj)
key <- c(wt_eml1 = "GSM8016985")
df <- split_counts_by_gsm(df, out_path, m, unname(key[id]))
rm(m)


# GSE169510: SCE, sample_id SEQ00015_1-4 (= cell ID prefix 1_-4_), condition FST / CTRL / FST / CTRL
# CTRL_1 / CTRL_2 = SEQ00015_2 / _4 (same condition, replicate order is not written). FST is not a target
gse <- "GSE169510"
obj <- read_rds_object(get_gse_file(gse, out_path, "GSE169510_snRNAseq.SCE.final.rds.gz"))
m <- object_counts(obj)
id <- as.character(object_meta(obj)$sample_id)
rd <- SummarizedExperiment::rowData(obj)
rm(obj)
key <- c(SEQ00015_2 = "GSM5208043", SEQ00015_4 = "GSM5208045")
df <- split_counts_by_gsm(df, out_path, m, unname(key[id]), rd$ID, rd$Symbol)
rm(m)


# GSE249268: monocle3 cds (monocle3 is not installed -> slots are read directly)
# sample_id in colData = GSM title (OPC, P30, Female, 13 -> P30F-13, 3_16 -> P720F-316, 6_8 -> P720M-68)
# cell numbers are the same as "# of_cells_in_the_final_dataset" in GSM characteristics
gse <- "GSE249268"
obj <- read_rds_object(get_gse_file(gse, out_path, "GSE249268_Final_aging_OPC_cds_mm106.rds.gz"))
m <- obj@assays@data$counts
dimnames(m) <- list(names(obj@rowRanges), rownames(obj@colData))
genes <- as.character(S4Vectors::mcols(obj@rowRanges)$gene_short_name)
genes[is.na(genes) | genes == ""] <- rownames(m)[is.na(genes) | genes == ""]
id <- as.character(obj@colData$sample_id)
rm(obj)
key <- c("P30F-13" = "GSM7932612", "P30F-2" = "GSM7932613", "P30M-1" = "GSM7932614", "P30M-10" = "GSM7932615",
         "P30M-17" = "GSM7932616", "P30M-4" = "GSM7932617", "P180F-2" = "GSM7932618", "P180F-3" = "GSM7932619",
         "P180F-4" = "GSM7932620", "P180M-1" = "GSM7932621", "P360F-2" = "GSM7932622", "P360F-5" = "GSM7932623",
         "P360M-1" = "GSM7932624", "P360M-13" = "GSM7932625", "P360M-8" = "GSM7932626", "P720F-2" = "GSM7932627",
         "P720F-316" = "GSM7932628", "P720F-9" = "GSM7932629", "P720M-10" = "GSM7932630", "P720M-68" = "GSM7932631")
df <- split_counts_by_gsm(df, out_path, m, unname(key[id]), rownames(m), genes)
rm(m)


# GSE249644: cell ID prefix D21-8115 ... D21-8122 (libraryID in meta.rds)
# linked to GSM by SRA submitted bam names (GSM7956765 NS_1 = D21_8117.possorted_genome_bam.bam). ST_* are not targets
gse <- "GSE249644"
m <- object_counts(read_rds_object(get_gse_file(gse, out_path, "GSE249644_counts.rds.gz")))
key <- c("D21-8117" = "GSM7956765", "D21-8118" = "GSM7956766", "D21-8121" = "GSM7956769", "D21-8122" = "GSM7956770")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("\\..*$", "", y)))
rm(m)


# GSE277718: Library_ID in snRNAseq_metadata (multiome__-1..8 = 10X multiome, GEX__-1..4 = 10X RNA, Parse_* not in GEO)
# Library_ID is unique for Animal_ID / Origin / Treatment, which are written in GSM titles (also checked by SRA fastq names)
gse <- "GSE277718"
m <- object_counts(read_rds_object(get_gse_file(gse, out_path, "GSE277718_gene_matrix.rds.gz")))
meta <- data.table::fread(get_gse_file(gse, out_path, "GSE277718_snRNAseq_metadata.csv.gz"), data.table = FALSE)
stopifnot(identical(meta[[1]], colnames(m)))
key <- c("multiome__-2" = "GSM8528423", "multiome__-3" = "GSM8528424", "multiome__-4" = "GSM8528425",
         "GEX__-3" = "GSM8528432", "GEX__-4" = "GSM8528433")
df <- split_counts_by_gsm(df, out_path, m, unname(key[meta$Library_ID]))
rm(m)


# GSE288849: cell ID prefix WT1 / WT2 / XP1 / XP2 (= orig.ident), raw_counts_all_cells is used (genes are ENSMUSG IDs)
# only WT1 (GSM8776782) is a target (WT2 = GSM8776784 is scRecounter_success, XP = HARE5Hs/Hs)
gse <- "GSE288849"
m <- object_counts(read_rds_object(get_gse_file(gse, out_path, "GSE288849_seurat_obj_all_samples_raw_counts_all_cells.Rds.gz")))
key <- c(WT1 = "GSM8776782")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("_.*$", "", y)))
rm(m)


# GSE292260: multiome Seurat object, RNA assay only. cell ID prefix P5 / P10 / P15 / P28 (= sample_pycistopic)
# only granule cell lineage (GCsAll) cells are in the object
gse <- "GSE292260"
m <- object_counts(read_rds_object(get_gse_file(gse, out_path, "GSE292260_combined_GCsAll_snMO_GEX_ATAC.rds")))
key <- c(P5 = "GSM8854297", P10 = "GSM8854298", P15 = "GSM8854299", P28 = "GSM8854300")
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("_.*$", "", y)))
rm(m)


# GSE295077: cell ID prefix sample1 ... sample16 (= meta.rds), sample number = GSM order (checked by SRA fastq names, e.g. 11_S22 = 5xFAD.All.4)
# *.Vas.* (vascular enrichment) are not targets
gse <- "GSE295077"
m <- object_counts(read_rds_object(get_gse_file(gse, out_path, "GSE295077_mouse.5xFAD.Jan2023.counts.rds")))
key <- c(sample1 = "GSM8941775", sample2 = "GSM8941776", sample3 = "GSM8941777", sample4 = "GSM8941778", 
         sample5 = "GSM8941779", sample6 = "GSM8941780", sample7 = "GSM8941781", sample8 = "GSM8941782",
         sample9 = "GSM8941783", sample10 = "GSM8941784", sample11 = "GSM8941785", sample12 = "GSM8941786",
         sample13 = "GSM8941787", sample14 = "GSM8941788", sample15 = "GSM8941789", sample16 = "GSM8941790")
key <- key[key %in% df$GSM[df$GSE == gse & df$DL_status %in% c("", "Failed")]]
df <- split_counts_by_gsm(df, out_path, m, cells_to_gsm(colnames(m), key, function(y) sub("_.*$", "", y)))
rm(m)


# GSE341480: orig.ident = GSM title without ", Transcriptome library" ("-" -> "_", e.g. ST16-C -> ST16_C)
gse <- "GSE341480"
m <- object_counts(read_rds_object(get_gse_file(gse, out_path, "GSE341480_p4_forebrain_lineage_countmatrix.rds")))
meta <- read_rds_object(get_gse_file(gse, out_path, "GSE341480_p4_forebrain_lineage_metadata.rds"))
stopifnot(identical(rownames(meta), colnames(m)))
titles <- read.csv(paste0("data/original_data/", sub.project, "/curated_GSE/", gse, ".csv"))
titles <- titles[titles$GSM %in% df$GSM[df$GSE == gse] & grepl(", Transcriptome library$", titles$GSM_title), ]
key <- setNames(titles$GSM, gsub("-", "_", sub(", Transcriptome library$", "", titles$GSM_title)))
df <- split_counts_by_gsm(df, out_path, m, unname(key[as.character(meta$orig.ident)]))
rm(m, meta)



## unknown
# GSE281619: alevin output (quants.mat + cols/rows) at GSM level
# GSE225464: velocyto output only (*_spliced / *_unspliced .mtx at GSM level, atlas rds in GSE)
# GSE232703: GSM7372105 has both B1_* bfm and cortex_raw_feature_bc_matrix.h5
# GSE237494: barcodes / features in GSE but *.matrix.mtx.gz at GSM level
# GSE318233: GSM9490621 has Hippocampus_1/2/3 bfm (multiple samples in one GSM)
# Unknown links between GSM ID and cell ID (261003_archive)
# GSE130653: cell IDs D1Tom_* / GTE_*, GSE171326: only condition in metadata, GSE245367: 68 cells for 4 GSMs?
# GSE278644, GSE190800, GSE185182, GSE180138 (1941 cells for 16 GSMs), GSE182762, GSE182764: barcodes without sample ID
# (GSE169510 is in the Seurat / SCE section, GSE317892 is in No raw count data)

gse_unknown <- c("GSE281619", "GSE211099", "GSE225464", "GSE232703", "GSE237494",
                 "GSE130653", "GSE171326", "GSE245367", "GSE278644", "GSE318233",
                 "GSE190800", "GSE185182", "GSE180138", "GSE182762", "GSE182764")

# GSE211099: barcodes / features / matrix per condition in GSE
df <- unknown_correspondence_between_GSM_and_cellbarcode(gse_unknown, out_path, df)

