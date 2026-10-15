# Brain Blast


<details><summary>Folder structure tips</summary>

Suppose you are interested in how to make / reproduce supplementary figure 1b (`3_GSE_count_WT_AD_Sankey_arrow_250518.png`), you may first start from searching parent folder name. 

```bash
./figure
├── 1_data_curation
│   ├── 3_GSE_count_WT_AD_Sankey_arrow_250518.png
│   ├── ...
```

Here, the figure is under `1_*`, so, you can go to `code/figure/1_*.R` to obtain a script.

```bash
./code
├── analysis # the code to perform all the analytical process and prepare data for plots
│   ├── 1_dataset_curation
│   │   ├── 3_filter_dataset_by_10X_UBERON_WT_AD_250518.R
│   
├── figure
│   ├── 1_data_curation_250518.R # ← script to make figures in ./figure/1_dataset_curation
│   
└── function
    ├── 1_dataset_curation
    │   ├── ...
    │    
    └── figure_function.R # ← script gathering all the functiona for plots
```

Then, to get to original data to plot, you can do `ctrl / cmd +f` with `"3_GSE_count_WT_AD_Sankey_arrow_250518.png"` and search the (mostly csv) name like, `"3_filter_process_250518.csv"`. 


```bash
./data/figure_data
├── 1_dataset_curation
│   ├── 3_filter_process_250518.csv
│   ├── ...
│   
├── 2_semi_automated_celltype_annotation
│   ├── 1_dataset_num_including_others.csv
│   ├── ...
│   
└── 3_subtype_annotation
    ├── 1_DAM1_microglia_median_sctype_score.csv
    ├── ...
```

The data for plots are stored as similar folder structures as `code` and `data`. So, you can go to `data/figure_data/1_dataset_curation/3_filter_process_250518.csv` whose parent folder name is same as the one you are interested in.

`0_` prefix within `data` and `figure` indicates that they are generated outside this work. The references are below:  
- `data/metadata/0_reference_genes.csv`: https://alleninstitute.github.io/abc_atlas_access/_downloads/e5de21874094520f9e487a226dd9f48b/gene_list.html
- `data/metadata/0_sex_reference_genes_CellSexID.csv`: https://doi.org/10.1101/2024.12.02.626449
- `data/metadata/0_sex_reference_genes.csv`: biomaRt

</details>



## Overview
This study focus is to connect glial transcriptomic profiles with mice and experimental metadata  

Methods graphical abstract: 
![](figure/0_supplementary_figure_8_i_wanted_to_use.png)

Logo & illustration links  
- GEO & NCBI: https://www.ncbi.nlm.nih.gov/geo/  
- ssREAD: https://bmblx.bmi.osumc.edu/ssread/  
- R: https://www.r-project.org/logo/  
- ScType: https://sctype.app/logo.png  
- a boy typing fast (only bioinfo lab member): https://chatgpt.com/share/e/687439fd-8678-8001-9711-e3618a1df121  
- a woman typing peacefully (only bioinfo lab member): https://chatgpt.com/share/e/68743a27-8a4c-8001-88ca-bb4f2f979004  
- cells (only bioinfo lab member): https://chatgpt.com/share/e/687439fd-8678-8001-9711-e3618a1df121  


## Figure links

### Main figures

- Figure 1　
[b](figure/1_data_curation/3_GSM_count_WT_AD_Sankey_arrow_250518.png)　
[c](figure/1_data_curation/3_metadata_model_top20_250518.png)　
[d](figure/1_data_curation/3_UBERON_graph_250518.png)　
[e](figure/1_data_curation/3_mesoregion_WTAD_bar_250518.png)　
[f](figure/1_data_curation/3_metadata_age_sex_violin_250518.png)　
[g](figure/1_data_curation/3_metadata_scsn_bar_250518.png)

- Figure 2　
[a-b](figure/2_semi_automated_celltype_annotation/2_celltype_sctype_score_marker_gene_violin.png)　
[c-f](figure/2_semi_automated_celltype_annotation/2_celltype_UMI_population_violin_box.png)

- Figure 3　
[a](figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution.png)　
[b-g](figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_AST.png)

- Figure 4　
[a](figure/2_semi_automated_celltype_annotation/3_MG_glmm_upset.png)　
[b](figure/2_semi_automated_celltype_annotation/3_AST_glmm_upset.png)　
[c](figure/2_semi_automated_celltype_annotation/3_ODC_glmm_upset.png)　
[d](figure/2_semi_automated_celltype_annotation/3_AD_genes_glmm_violin_MG.png)　
[e](figure/2_semi_automated_celltype_annotation/3_age_ad_glmm_gene.png)

- Figure 5　
[a](figure/3_subtype_annotation/1_DAM1_microglia_proportion_sctype_score_expression.png)　
[b](figure/3_subtype_annotation/1_GFAP-low_astrocyte_proportion_sctype_score_expression.png)　
[c](figure/3_subtype_annotation/1_Int1_oligodendrocyte_proportion_sctype_score_expression.png)　
[d](figure/3_subtype_annotation/3_MG_DAM1_glmm_upset.png)　
[e](figure/3_subtype_annotation/3_AST_GFAP-low_glmm_upset.png)　
[f](figure/3_subtype_annotation/3_ODC_Int1_glmm_upset.png)


### Supplementary figures

- Figure 1　
[b](figure/1_data_curation/3_GSE_count_WT_AD_Sankey_arrow_250518.png)　
[c](figure/1_data_curation/3_metadata_WT_genotype_250518.png)　
[d](figure/1_data_curation/3_metadata_AD_genotype_250518.png)　
[e](figure/1_data_curation/3_metadata_treatment_250518.png)

- Figure 2　
[a](figure/1_data_curation/0_GSE167497_GSM5106143_original.png)　
[b](figure/1_data_curation/0_GSE212351_GSM6528450_original.png)　
[c](figure/1_data_curation/0_GSE213446_GSM6586233_original.png)

- Figure 3　
[a-d](figure/2_semi_automated_celltype_annotation/2_celltype_mt_rp_umap.png)

- Figure 4　
[a](figure/2_semi_automated_celltype_annotation/2_sctype_celltype_num.png)　
[b](figure/2_semi_automated_celltype_annotation/2_sctype_celltype_dataset_num_with_other.png)　
[c](figure/2_semi_automated_celltype_annotation/2_sctype_celltype_percentage.png)　
[d-f](figure/2_semi_automated_celltype_annotation/2_celltype_UMI_mt_rb.png)　
[g](figure/2_semi_automated_celltype_annotation/2_celltype_gsm_upset.png)

- Figure 5　
[a](figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_XY.png)　
[b](figure/2_semi_automated_celltype_annotation/2_sex_gene_count_cellsexid.png)　
[c-d](figure/2_semi_automated_celltype_annotation/2_sex_gene_count_distribution_suspective.png)　
[e-f](figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_AST.png)　
[g-h](figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_scsn_AST.png)　
[i](figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_MG.png)　
[j](figure/2_semi_automated_celltype_annotation/2_pseudobulk_umap_metadata_ODC.png)

- Figure 6　
[a](figure/2_semi_automated_celltype_annotation/3_cumulative_density.png)　
[b](figure/2_semi_automated_celltype_annotation/3_AD_genes_glmm_violin_AST_Nrxn1.png)　
[c](figure/2_semi_automated_celltype_annotation/3_AD_genes_glmm_violin_ODC.png)

- Figure 7　
[a-b](figure/3_subtype_annotation/1_GFAP-low_astrocyte_proportion_sctype_score_expression.png)　
[c-d](figure/3_subtype_annotation/1_DAM1_microglia_proportion_sctype_score_expression.png)　
[e-f](figure/3_subtype_annotation/1_Int1_oligodendrocyte_proportion_sctype_score_expression.png)　
[g](figure/3_subtype_annotation/2_subtype_by_model.png)　
[h](figure/3_subtype_annotation/3_cumulative_density.png)　
[i](figure/3_subtype_annotation/3_AD_genes_glmm_violin_MG_DAM1.png)　
[j](figure/3_subtype_annotation/3_age_ad_glmm_gene.png)

- [Figure 8](figure/0_supplementary_figure_8.png)


## Data links

The [Google spreadsheet](https://docs.google.com/spreadsheets/d/1WYaGi5YGql0ukYKZSJLZSROx4VcK2l3mZVqNQsno5eY/edit?gid=1770349507#gid=1770349507) contains supplementary data 1 to 6


## System specifications

```bash
$ ./sys_summary.sh
CPU Information:
CPU(s):                               32
Model name:                           Intel(R) Xeon(R) Gold 6326 CPU @ 2.90GHz
Thread(s) per core:                   1
Socket(s):                            2
Memory Information:
Mem:           251Gi        36Gi       105Gi        26Mi       109Gi       212Gi
Disk Information:
/dev/sdc        3.6T  2.6T  822G  77% /home
Operating System:
Linux hpc.local 5.15.0-125-generic #135-Ubuntu SMP Fri Sep 27 13:53:58 UTC 2024 x86_64 x86_64 x86_64 GNU/Linux
Graphics Card Information:
03:00.0 VGA compatible controller: ASPEED Technology, Inc. ASPEED Graphics Family (rev 52)
31:00.0 VGA compatible controller: NVIDIA Corporation GA102 [GeForce RTX 3090] (rev a1)
4b:00.0 VGA compatible controller: NVIDIA Corporation GA102 [GeForce RTX 3090] (rev a1)
```