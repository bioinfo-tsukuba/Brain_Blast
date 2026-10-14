"""One-time evaluation of the frozen final prompt on the held-out test split (CLAUDE.md section 12).

Uses prompts/final_prompt.txt and the frozen inference configuration recorded in
outputs/prompt_optimization/selected_generation.json. A fresh prediction cache is used (no legacy
test caches are read). Refuses to run twice unless --force.

Usage:
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=0 python script/05_evaluate_test.py --model $MODEL
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from llm_classifier.data import SPLITS_CSV, TRAIN_CSV, load_split  # noqa: E402
from llm_classifier.evaluate import evaluate_predictions  # noqa: E402
from llm_classifier.inference import GemmaVLLM, PredictionCache, classify  # noqa: E402
from llm_classifier.prompt import prompt_id  # noqa: E402
from llm_classifier.utils import REPO_ROOT, file_hash, now, read_json, write_json, write_run_log  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True)
    ap.add_argument("--selection", default="outputs/prompt_optimization/selected_generation.json")
    ap.add_argument("--out-dir", default="outputs/test_evaluation")
    ap.add_argument("--force", action="store_true", help="allow re-running the test evaluation")
    args = ap.parse_args()

    out = REPO_ROOT / args.out_dir
    if (out / "test_metrics.json").exists() and not args.force:
        sys.exit(f"test already evaluated ({out / 'test_metrics.json'}). Use --force only if intended.")
    out.mkdir(parents=True, exist_ok=True)
    cache_path = out / "test_cache.jsonl"
    cache_path.unlink(missing_ok=True)

    sel_path = REPO_ROOT / args.selection
    sel = read_json(sel_path)
    cfg = sel["inference_config"]
    template = (REPO_ROOT / sel["frozen_prompt"]).read_text()
    assert prompt_id(template) == sel["prompt_hash"], "frozen prompt changed after selection"

    gemma = GemmaVLLM(args.model, max_model_len=cfg["max_model_len"], max_new_tokens=cfg["max_new_tokens"],
                      gpu_memory_utilization=cfg["gpu_memory_utilization"], seed=cfg["seed"],
                      kv_cache_dtype=cfg["kv_cache_dtype"])
    test_df = load_split("prompt_holdout")
    pred = classify(test_df, template, gemma, PredictionCache(cache_path), chunk_size=cfg["batch_cap"], desc="test")
    m = evaluate_predictions(pred)
    write_json(out / "test_metrics.json", {
        "selected_generation": sel["selected_generation"], "prompt_hash": sel["prompt_hash"],
        "positive_class": 1, "inference_config": cfg, "evaluated_at": now(), **m})
    pred.drop(columns="raw_output", errors="ignore").to_csv(out / "test_predictions.csv", index=False)
    sel["test_evaluated"] = True
    write_json(sel_path, sel)
    print(f"test (gen {sel['selected_generation']}): accuracy={m['accuracy']:.4f} precision={m['precision']:.4f} "
          f"recall={m['recall']:.4f} F1={m['F1']:.4f} TP={m['TP']} FP={m['FP']} TN={m['TN']} FN={m['FN']} "
          f"parse_errors={m['parse_error_count']}")
    write_run_log("05_evaluate_test", {"args": vars(args), "gemma": gemma.params, "prompt_hash": sel["prompt_hash"],
                                       "train_hash": file_hash(TRAIN_CSV), "splits_hash": file_hash(SPLITS_CSV)})


if __name__ == "__main__":
    main()
