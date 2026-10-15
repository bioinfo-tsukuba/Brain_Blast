import pandas as pd

# GSE99888 の各GSMについて、Characteristics の "developmental stage: p" 直後の数値を抽出
input_path = "/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE/GSE99888.csv"
output_path = "/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE_GSM/GSE99888_age.csv"

df = pd.read_csv(input_path)

df["age"] = df["Characteristics"].str.extract(r"developmental stage: p(\d+)", expand=False)

# 抽出できなかったGSMを確認
n_missing = df["age"].isna().sum()
if n_missing > 0:
    print(f"Warning: {n_missing} GSMs without 'developmental stage: pXX'")

result = df[["GSE", "GSM", "age"]]
result.to_csv(output_path, index=False)

print(result["age"].value_counts(dropna=False))
print(f"Saved: {output_path} ({len(result)} rows)")
