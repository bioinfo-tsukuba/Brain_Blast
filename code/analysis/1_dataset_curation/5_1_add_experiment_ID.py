import os
import re
import time
import pandas as pd
import requests
from tqdm import tqdm

# 4_2_10X_CH_WA_mouse_261003.csv の各GSMに対応する一意なexperiment ID (SRX/ERX/DRX) を付与する
# GEO SOFT (targ=gsm) の "!Sample_relation = SRA: ...?term=SRXxxxx" から取得
# GSE95315, GSE99888, GSE104323 はダミーGSMのため curated_GSE からGSMを取得する
# さらに SRA (E-utilities esummary) から各experimentの LibraryLayout (SINGLE/PAIRED) を取得する

base_dir = "/home/iharuto/Projects/Brain_Blast/data"
input_path = f"{base_dir}/processed_data/1_dataset_curation/4_2_10X_CH_WA_mouse_261003.csv"
curated_dir = f"{base_dir}/original_data/1_dataset_curation/curated_GSE"
cache_dir = f"{base_dir}/original_data/1_dataset_curation/GSM_experiment_ID_cache"
output_path = f"{base_dir}/original_data/1_dataset_curation/curated_GSE_GSM/5_1_single_paired_info.csv"

curated_GSEs = ["GSE95315", "GSE99888", "GSE104323"]
exp_pattern = re.compile(r"\b([SED]RX\d+)\b")
os.makedirs(cache_dir, exist_ok=True)


def fetch_soft(acc, targ):
    url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
    params = {"acc": acc, "targ": targ, "form": "text", "view": "brief"}
    for i in range(5):
        try:
            r = requests.get(url, params=params, timeout=600)
            r.raise_for_status()
            return r.text
        except requests.RequestException as e:
            print(f"Retry {i + 1} for {acc}: {e}")
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"Failed to fetch {acc}")


def parse_soft(text):
    # GSMごとにexperiment IDを抽出 {GSM: [SRX, ...]}
    res = {}
    gsm = None
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            gsm = line.split("=", 1)[1].strip()
            res.setdefault(gsm, [])
        elif gsm and line.startswith("!Sample_relation"):
            for exp in exp_pattern.findall(line):
                if exp not in res[gsm]:
                    res[gsm].append(exp)
    return res


def load_cache(cache_path):
    if not os.path.exists(cache_path):
        return {}
    c = pd.read_csv(cache_path, dtype=str).fillna("")
    return {g: (e.split(";") if e else []) for g, e in zip(c["GSM"], c["Experiment_ID"])}


def save_cache(res, cache_path):
    pd.DataFrame({"GSM": list(res), "Experiment_ID": [";".join(v) for v in res.values()]}).to_csv(cache_path, index=False)


def get_gse_map(gse):
    # GSE単位で取得し、キャッシュに保存
    cache_path = f"{cache_dir}/{gse}.csv"
    if os.path.exists(cache_path):
        return load_cache(cache_path)
    res = parse_soft(fetch_soft(gse, "gsm"))
    save_cache(res, cache_path)
    time.sleep(0.5)
    return res


# GSE-GSM 対応表の作成
df = pd.read_csv(input_path)
gsm_df = df.loc[~df["GSE"].isin(curated_GSEs), ["GSE", "GSM"]]
curated_df = pd.concat([pd.read_csv(f"{curated_dir}/{gse}.csv", usecols=["GSE", "GSM"]) for gse in curated_GSEs])
gsm_df = pd.concat([gsm_df, curated_df]).drop_duplicates().reset_index(drop=True)
print(f"{gsm_df['GSE'].nunique()} GSEs, {gsm_df['GSM'].nunique()} GSMs")

# experiment ID の取得
gsm2exp = {}
for gse in tqdm(gsm_df["GSE"].unique()):
    gsm2exp.update(get_gse_map(gse))

# GSE単位のSOFTに含まれないGSM (SuperSeries等) はGSM単位で取得
gsm_cache_path = f"{cache_dir}/_GSM_self.csv"
gsm_cache = load_cache(gsm_cache_path)
missing = [g for g in gsm_df["GSM"].unique() if g not in gsm2exp and g not in gsm_cache]
for gsm in tqdm(missing):
    gsm_cache[gsm] = parse_soft(fetch_soft(gsm, "self")).get(gsm, [])
    save_cache(gsm_cache, gsm_cache_path)
    time.sleep(0.5)
gsm2exp.update({g: e for g, e in gsm_cache.items() if g not in gsm2exp})

# GEO上にSRAリンクが無いGSMは E-utilities でSRAを直接検索
def search_sra(gsm):
    eutils = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    ids = requests.get(f"{eutils}/esearch.fcgi", params={"db": "sra", "term": f"{gsm}[All Fields]", "retmode": "json"}, timeout=60).json()["esearchresult"]["idlist"]
    if not ids:
        return []
    time.sleep(0.4)
    summary = requests.get(f"{eutils}/esummary.fcgi", params={"db": "sra", "id": ",".join(ids), "retmode": "json"}, timeout=60).json()["result"]
    exps = []
    for uid in summary["uids"]:
        for exp in re.findall(r'Experiment acc="([SED]RX\d+)"', summary[uid]["expxml"]):
            if exp not in exps:
                exps.append(exp)
    return exps


sra_cache_path = f"{cache_dir}/_SRA_search.csv"
sra_cache = load_cache(sra_cache_path)
no_exp = [g for g in gsm_df["GSM"].unique() if not gsm2exp.get(g) and g not in sra_cache]
for gsm in tqdm(no_exp):
    sra_cache[gsm] = search_sra(gsm)
    save_cache(sra_cache, sra_cache_path)
    time.sleep(0.4)
for g, e in sra_cache.items():
    if not gsm2exp.get(g):
        gsm2exp[g] = e

# 手動修正: SRX7571191 は非公開のため SRX9670669 を採用
gsm2exp["GSM4274734"] = ["SRX9670669"]

gsm_df["Experiment_ID"] = gsm_df["GSM"].map(lambda g: ";".join(gsm2exp.get(g, [])) or pd.NA)


# LibraryLayout の取得: experiment ID をまとめて esearch -> esummary し、expxml から抽出
def fetch_layouts(exps):
    eutils = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    term = " OR ".join(f"{e}[ACCN]" for e in exps)
    ids = requests.post(f"{eutils}/esearch.fcgi", data={"db": "sra", "term": term, "retmax": 10000, "retmode": "json"}, timeout=120).json()["esearchresult"]["idlist"]
    res = {e: "" for e in exps}
    if not ids:
        return res
    time.sleep(0.4)
    summary = requests.post(f"{eutils}/esummary.fcgi", data={"db": "sra", "id": ",".join(ids), "retmode": "json"}, timeout=120).json()["result"]
    for uid in summary["uids"]:
        xml = summary[uid]["expxml"]
        exp = re.search(r'Experiment acc="([SED]RX\d+)"', xml)
        layout = re.search(r"<LIBRARY_LAYOUT>\s*<(SINGLE|PAIRED)", xml)
        if exp and layout and exp.group(1) in res:
            res[exp.group(1)] = layout.group(1)
    return res


layout_cache_path = f"{cache_dir}/_LibraryLayout.csv"
if os.path.exists(layout_cache_path):
    c = pd.read_csv(layout_cache_path, dtype=str).fillna("")
    exp2layout = dict(zip(c["Experiment_ID"], c["LibraryLayout"]))
else:
    exp2layout = {}
all_exps = sorted({e for v in gsm_df["Experiment_ID"].dropna() for e in v.split(";")})
todo = [e for e in all_exps if not exp2layout.get(e)]
batch_size = 200
for i in tqdm(range(0, len(todo), batch_size)):
    for r in range(5):
        try:
            exp2layout.update(fetch_layouts(todo[i:i + batch_size]))
            break
        except (requests.RequestException, KeyError, ValueError) as e:
            print(f"Retry {r + 1} for batch {i}: {e}")
            time.sleep(5 * (r + 1))
    pd.DataFrame({"Experiment_ID": list(exp2layout), "LibraryLayout": list(exp2layout.values())}).to_csv(layout_cache_path, index=False)
    time.sleep(0.4)


def get_layout(exps):
    if pd.isna(exps):
        return pd.NA
    # 複数experimentの場合は重複を除いて ";" で連結
    layouts = [l for l in dict.fromkeys(exp2layout.get(e, "") for e in exps.split(";")) if l]
    return ";".join(layouts) or pd.NA


gsm_df["LibraryLayout"] = gsm_df["Experiment_ID"].map(get_layout)

# 確認
n_na = gsm_df["Experiment_ID"].isna().sum()
n_multi = gsm_df["Experiment_ID"].str.contains(";", na=False).sum()
n_dup = gsm_df["Experiment_ID"].dropna().duplicated().sum()
print(f"No experiment ID: {n_na} GSMs")
print(f"Multiple experiment IDs: {n_multi} GSMs")
print(f"Duplicated experiment IDs: {n_dup}")
print(gsm_df["Experiment_ID"].str[:3].value_counts(dropna=False))
print(gsm_df["LibraryLayout"].value_counts(dropna=False))

# experiment ID が見つからなかったGSMを先頭に配置
gsm_df = gsm_df.sort_values("Experiment_ID", key=lambda x: x.notna(), kind="stable")
gsm_df[["GSE", "GSM", "Experiment_ID", "LibraryLayout"]].to_csv(output_path, index=False)
print(f"Saved: {output_path} ({len(gsm_df)} rows)")
