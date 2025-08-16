import pandas as pd
import random
from openai import OpenAI
import sys
import os
import json
import textwrap
from dotenv import load_dotenv
from tqdm import tqdm
from tqdm import tqdm
from datetime import datetime

# import OpenAI API key
load_dotenv()

api_key = os.getenv('OPENAI_API_KEY')
client = OpenAI(api_key=api_key)

def extract_age_info(text, target = "age"):
    prompt = f"""
    You are an information extraction assistant. 
    Given a single json-style text containing key–value pairs (e.g., "attribute related to age: embryonic/postnatal/postmortem day x; attribute related to sex: male and female; ..."),
    determine:
    1. Whether one of any attributes **related** to biological {target} is present. Note, sometimes, attibute name doesn't include {target} itself, it could be a substitutive name. Return boolean true/false in field "{target}".
    2. If the attribute related to {target} is present, return the **exact** key string and **exact** value string as they appear in the text (fields "key" and "value").
    Do not infer or normalize; copy the key name or value.
    If no attribute related to {target} is present, return NA for "key" and "value".
    Return the result strictly in the following JSON schema:

    {{
    "{target}": boolean,
    "key": string or NA,
    "value": string or NA
    }}

    Text:
    {text}
    """

    completion = client.chat.completions.create(
        model="gpt-4o",
        messages=[{"role": "user", "content": prompt}],
        temperature=0,
        response_format={"type": "json_object"}  # JSONで返すよう指示
    )

    # JSONとしてパース
    result = json.loads(completion.choices[0].message.content)
    return result

# --- 逐次処理＆逐次保存 ---
def save_out():
    # 毎回きれいに整形して上書き保存（クラッシュ対策で一時ファイル経由も可）
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out_data, f, ensure_ascii=False, indent=2)

# --- 入出力パス ---
in_path  = "../../../data/metadata/1_dataset_curation/6_biosample_attributes.json"
out_path = "../../../data/metadata/1_dataset_curation/7_GSM_BioSample_LLM_ver2.json"

log_path = "../../../data/metadata/1_dataset_curation/7_log"
os.makedirs(log_path, exist_ok=True)  # フォルダが無ければ作る
log_file = os.path.join(log_path, "llm_results_log_ver2.ndjson")  # NDJSON形式


# JSONファイル読み込み
with open(in_path, "r", encoding="utf-8") as f:
    data = json.load(f)

first4_keys = ["GSM", "SAMN", "age_available_GSM", "sex_available_GSM"]

for item in data:
    rest_items = []
    for k, v in item.items():
        if k in first4_keys:
            continue
        # 文字列かリストか判定
        if isinstance(v, str):
            val = v.strip()
        elif isinstance(v, list) and len(v) > 0:
            val = str(v[0]).strip()
        else:
            val = "NA"
        rest_items.append(f"{k}: {val}")

    text_info = "; ".join(rest_items) if rest_items else "NA"
    item["merged_info"] = text_info

# --- 既存出力のロード（あれば） ---
if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
    try:
        with open(out_path, "r", encoding="utf-8") as f:
            out_data = json.load(f)
    except json.JSONDecodeError:
        # 壊れていたら空から作り直す
        out_data = []
else:
    out_data = []

# 既に保存済みのSAMN集合
existing_samn = { rec.get("SAMN") for rec in out_data if isinstance(rec, dict) }
existing_gsm = { rec.get("GSM") for rec in out_data if isinstance(rec, dict) }

for item in tqdm(data, desc="processing"):
    samn = item.get("SAMN")
    gsm = item.get("GSM")
    if samn in existing_samn and gsm in existing_gsm:
        # すでに処理済み → スキップ
        continue

    # コピーして編集、merged_infoを外す
    rec = dict(item)
    text = rec.pop("merged_info", "NA")

    # デフォルト値（テキストがNAのとき用）
    rec.setdefault("age_available_BioSample", False)
    rec.setdefault("age_key_BioSample", None)
    rec.setdefault("age_value_BioSample", None)
    rec.setdefault("sex_available_BioSample", False)
    rec.setdefault("sex_key_BioSample", None)
    rec.setdefault("sex_value_BioSample", None)

    if text != "NA":
        # LLM抽出
        age_result = extract_age_info(text, target="age")
        sex_result = extract_age_info(text, target="sex")

        # ログレコード作成
        log_record = {
            "GSM": gsm,
            "SAMN": samn,
            "age_result": age_result,
            "sex_result": sex_result
        }
        # 追記（1行1 JSONオブジェクト）
        with open(log_file, "a", encoding="utf-8") as f:
            f.write(json.dumps(log_record, ensure_ascii=False) + "\n")

        rec["age_available_BioSample"] = bool(age_result.get("age", False))
        rec["age_key_BioSample"]       = age_result.get("key")
        rec["age_value_BioSample"]     = age_result.get("value")

        rec["sex_available_BioSample"] = bool(sex_result.get("sex", False))
        rec["sex_key_BioSample"]       = sex_result.get("key")
        rec["sex_value_BioSample"]     = sex_result.get("value")

    # 1件追加 → その場で保存
    out_data.append(rec)
    existing_samn.add(samn)
    save_out()

