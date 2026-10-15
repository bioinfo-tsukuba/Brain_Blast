import pandas as pd

# GSE95315 の各GSMについて、Characteristics の "postnatal day: " 直後の2桁の数値を抽出
input_path = "/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE/GSE95315.csv"
output_path = "/home/iharuto/Projects/Brain_Blast/data/original_data/1_dataset_curation/curated_GSE_GSM/GSE95314_age.csv"

df = pd.read_csv(input_path)

df["age"] = df["Characteristics"].str.extract(r"postnatal day: (\d{2})", expand=False)

# 抽出できなかったGSMを確認
n_missing = df["age"].isna().sum()
if n_missing > 0:
    print(f"Warning: {n_missing} GSMs without 'postnatal day: XX'")

result = df[["GSE", "GSM", "age"]]
result.to_csv(output_path, index=False)

print(result["age"].value_counts(dropna=False))
print(f"Saved: {output_path} ({len(result)} rows)")
