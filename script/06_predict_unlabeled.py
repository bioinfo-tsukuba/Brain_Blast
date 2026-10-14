"""Predict labels for the unlabeled dataset with the frozen final prompt (resumable).

Uses prompts/final_prompt.txt and the frozen inference configuration recorded in
outputs/prompt_optimization/selected_generation.json. Output label = Gemma's raw label
(parse errors are kept as label 1 so they are not silently discarded).

Usage:
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=0 python script/06_predict_unlabeled.py --model $MODEL
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from llm_classifier.data import TEST_CSV, load_metadata  # noqa: E402
from llm_classifier.inference import GemmaVLLM, PredictionCache, classify  # noqa: E402
from llm_classifier.prompt import prompt_id  # noqa: E402
from llm_classifier.utils import REPO_ROOT, file_hash, model_display_name, read_json, write_json, write_run_log  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True)
    ap.add_argument("--input", default=str(TEST_CSV))
    ap.add_argument("--selection", default="outputs/prompt_optimization/selected_generation.json")
    ap.add_argument("--out-dir", default="outputs/unlabeled_prediction")
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()

    sel = read_json(REPO_ROOT / args.selection)
    cfg = sel["inference_config"]
    template = (REPO_ROOT / sel["frozen_prompt"]).read_text()
    assert prompt_id(template) == sel["prompt_hash"], "frozen prompt changed after selection"

    out = REPO_ROOT / args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    df = load_metadata(args.input)
    assert not df["GSM"].duplicated().any(), "duplicate GSMs in input; deduplicate it first"
    if args.limit:
        df = df.head(args.limit)
    print(f"rows: {len(df)} | GSE: {df['GSE'].nunique()} | generation {sel['selected_generation']} prompt", flush=True)

    gemma = GemmaVLLM(args.model, max_model_len=cfg["max_model_len"], max_new_tokens=cfg["max_new_tokens"],
                      gpu_memory_utilization=cfg["gpu_memory_utilization"], seed=cfg["seed"],
                      kv_cache_dtype=cfg["kv_cache_dtype"])
    write_run_log("06_predict_unlabeled", {"args": vars(args), "gemma": gemma.params, "prompt_hash": sel["prompt_hash"],
                                           "input_hash": file_hash(args.input)})

    # process GSEs with the fewest GSMs first so whole GSEs finish early; outputs keep the input order
    gse_size = df.groupby("GSE")["GSM"].transform("size")
    order = pd.DataFrame({"n": gse_size, "GSE": df["GSE"]}).sort_values(["n", "GSE"], kind="stable").index
    # cache is keyed by prompt hash, so it only resumes this prompt's predictions
    pred = classify(df.loc[order], template, gemma, PredictionCache(out / "prediction_cache.jsonl"),
                    chunk_size=cfg["batch_cap"], desc="unlabeled")
    pred.index = order
    pred = pred.loc[df.index].reset_index(drop=True)
    err = pred["parse_error"].astype(bool)
    pred["pred_label"] = pred["pred_label_raw"].fillna(1).astype(int).where(~err, 1)
    pred["model_name"] = model_display_name(args.model)
    cols = ["GSE", "GSM", "pred_label", "pred_label_raw", "confidence_raw", "assay_10x_sc_or_sn", "target_anatomy",
            "wt_or_ad_sample", "failure_reasons", "parse_error", "prompt_hash", "model_name"]
    pred[cols].to_csv(out / "predictions.csv", index=False)

    gse = pred.groupby("GSE").agg(n_GSM=("GSM", "size"), n_positive=("pred_label", "sum"))
    gse["positive_rate"] = gse["n_positive"] / gse["n_GSM"]
    gse.sort_values(["n_positive", "positive_rate"], ascending=False).to_csv(out / "gse_summary.csv")
    summary = {"rows": len(pred), "predicted_positive": int(pred["pred_label"].sum()),
               "parse_errors": int(err.sum()), "gse_with_positive": int((gse["n_positive"] > 0).sum()),
               "selected_generation": sel["selected_generation"], "prompt_hash": sel["prompt_hash"]}
    write_json(out / "summary.json", summary)
    print(summary)


if __name__ == "__main__":
    main()
