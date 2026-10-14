"""Convert Gemma label=1 unlabeled predictions into the manual-annotation template format.

Reads outputs/unlabeled_prediction/prediction_cache.jsonl (rows for the frozen prompt only),
keeps every GSM of each GSE with at least one label=1 GSM (parse errors count as 1, same rule
as 06_predict_unlabeled.py), fills GSE / GSM / GSE_link / Study_link / Study_title from the
input metadata, writes the Gemma label into Note as "gemma_label=<0|1>", and leaves the
manually annotated template columns empty.

Usage:
    python script/07_format_pass_gemma.py
"""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from llm_classifier.data import KEY, TEST_CSV  # noqa: E402
from llm_classifier.utils import REPO_ROOT, read_json  # noqa: E402

FILLED_COLS = ["GSE_link", "Study_link", "Study_title"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default="outputs/unlabeled_prediction/prediction_cache.jsonl")
    ap.add_argument("--input", default=str(TEST_CSV))
    ap.add_argument("--template", default="data/0_example_template.csv")
    ap.add_argument("--selection", default="outputs/prompt_optimization/selected_generation.json")
    ap.add_argument("--out", default="outputs/unlabeled_prediction/pass_gemma.csv")
    args = ap.parse_args()

    prompt_hash = read_json(REPO_ROOT / args.selection)["prompt_hash"]
    with open(REPO_ROOT / args.cache) as f:
        pred = pd.DataFrame([r for r in map(json.loads, f) if r["prompt_hash"] == prompt_hash])
    assert len(pred), f"no cached predictions for prompt {prompt_hash}"
    assert not pred.duplicated(KEY).any(), "duplicate GSE/GSM in prediction cache"

    err = pred["parse_error"].astype(bool)
    pred["gemma_label"] = pred["pred_label_raw"].fillna(1).astype(int).where(~err, 1)
    passed_gse = set(pred.loc[pred["gemma_label"] == 1, "GSE"])

    # every GSM of a passing GSE, including GSMs Gemma labeled 0 (or has not predicted yet)
    all_meta = pd.read_csv(args.input, dtype=str, usecols=KEY + FILLED_COLS, keep_default_na=False).drop_duplicates(KEY)
    meta = all_meta[all_meta["GSE"].isin(passed_gse)]
    out = meta.merge(pred[KEY + ["gemma_label"]], on=KEY, how="left", validate="1:1")
    out["Note"] = out["gemma_label"].map(lambda x: "" if pd.isna(x) else f"gemma_label={int(x)}")
    columns = pd.read_csv(REPO_ROOT / args.template, nrows=0).columns
    out = out.reindex(columns=columns).sort_values(KEY)

    out_path = REPO_ROOT / args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_path, index=False)
    print(f"predictions: {len(pred)} ({int(err.sum())} parse errors) | passing GSE: {len(passed_gse)} | "
          f"GSM rows: {len(out)} ({out['Note'].value_counts().to_dict()}) -> {out_path}")

    # progress: a GSE is complete when all of its GSMs have a cached prediction
    done = all_meta.merge(pred[KEY], on=KEY, how="left", indicator=True)["_merge"].eq("both")
    gse_done = done.groupby(all_meta["GSE"].to_numpy()).all()
    print(f"progress | GSE: {int(gse_done.sum())} / {len(gse_done)} ({gse_done.mean():.1%}) | "
          f"GSM: {int(done.sum())} / {len(done)} ({done.mean():.1%})")


if __name__ == "__main__":
    main()
