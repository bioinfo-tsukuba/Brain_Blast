#!/usr/bin/env bash
set -euo pipefail

# ---------- 1) conda のシェルフックを読み込む ----------
CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"   # ★これが必須
conda activate langc

# echo "[DEBUG] python  : $(which python)"
# echo "[DEBUG] env     : ${CONDA_DEFAULT_ENV:-<none>}"   # → langc になっているはず

# ---------- 2) メイン処理 ----------
WORKDIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation"
INFILE="$WORKDIR/temp_GSE/$1"
OUTFILE="$WORKDIR/temp_langc/$1"

touch "$OUTFILE"

export INFILE OUTFILE

python3 - <<'PY' || { echo "[ERROR] Python crashed ($?)" >&2; exit 1; }
import os, sys, pandas as pd
from datetime import datetime
from dotenv import load_dotenv
from openai import OpenAI

# --------- A) path を通して module を先に読み込む ----------
sys.path.append("/home/iharuto/Projects/Brain_Blast/code/function/1_dataset_curation")
import function_analysis                     # ← 先にインポート

# --------- B) OpenAI client を作成してモジュールに渡す ----------
load_dotenv("/home/iharuto/.env")            # OPENAI_API_KEY を読む
client = OpenAI()                            # env 変数で自動認識
function_analysis.client = client            # ★ 注入ポイント

# 好みで: from function_analysis import process_df
process_df = function_analysis.process_df

# --------- C) データ処理 ----------
import_path = os.environ["INFILE"]
export_path = os.environ["OUTFILE"]

df  = pd.read_csv(import_path)
out = process_df(df)
out["Process_date"] = datetime.now().strftime("%y%m%d_%H%M%S")
out.to_csv(export_path, index=False)
PY

echo "[INFO] Done processing $(basename "$1")"
tmux kill-session -t "$(tmux display-message -p '#S')"
