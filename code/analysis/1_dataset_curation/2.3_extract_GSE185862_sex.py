import sys
import pandas as pd

# GSE185862 の各 replicate (barcode suffix: L8TX_180712_01_H01 など) の sex を
# GSE185862_metadata_10x.csv.gz から抽出し、sample_group_mapping 経由で GSM に紐付ける
# usage: python 2.3_extract_GSE185862_sex.py <metadata_10x.csv.gz> <sample_group_mapping.csv.gz>
meta_path, mapping_path = sys.argv[1], sys.argv[2]
gse_path = "/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE/GSE185862.csv"
output_path = "/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE_GSM/GSE185862.csv"

meta = pd.read_csv(meta_path, usecols=["sample_name", "donor_sex_label", "expected_i1_fastq"])
meta["replicate"] = meta["sample_name"].str.split("-", n=1).str[1]
meta["sample"] = meta["expected_i1_fastq"].str.replace(r"_S\d+_L\d+_I1_\d+\.fastq\.gz$", "", regex=True)

# replicate ごとに sex / sample が一意か確認
rep = meta.groupby("replicate").agg(
    sex=("donor_sex_label", lambda x: ";".join(sorted(x.dropna().unique()))),
    sample=("sample", lambda x: ";".join(sorted(x.dropna().unique()))),
    n_cells=("sample_name", "size"),
).reset_index()
multi = rep[rep["sex"].str.contains(";") | rep["sample"].str.contains(";")]
if len(multi) > 0:
    print(f"Warning: {len(multi)} replicates with multiple sex/sample values")
    print(multi)

mapping = pd.read_csv(mapping_path)
gsm = pd.read_csv(gse_path, usecols=["GSE", "GSM", "GSM_title"])
gsm = gsm.merge(mapping, left_on="GSM_title", right_on="sample_group", how="left")

result = rep.merge(gsm[["GSE", "GSM", "sample"]], on="sample", how="left")
n_missing = result["GSM"].isna().sum()
if n_missing > 0:
    print(f"Warning: {n_missing} replicates without GSM")

# synthetic GSM: GSM 内で replicate をアルファベット順に並べた連番 (GSM5629156_1, _2, ...)
result = result.sort_values(["GSM", "replicate"])
result["synthetic_GSM"] = result["GSM"] + "_" + (result.groupby("GSM").cumcount() + 1).astype(str)
result = result[["GSE", "GSM", "synthetic_GSM", "replicate", "sex", "n_cells"]]
result.to_csv(output_path, index=False)

print(result["sex"].value_counts(dropna=False))
print(f"GSMs: {result['GSM'].nunique()}")
print(f"Saved: {output_path} ({len(result)} rows)")
