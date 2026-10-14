"""Fix the best_so_far prompt and candidate rule, then evaluate ONCE on the untouched prompt_holdout.

Steps:
  1. best_so_far prompt from outputs/prompt_optimization/history.csv -> outputs/prompt_eval/best_prompt.txt
  2. threshold / rescue-rule table on prompt_opt_eval (best prompt's cached predictions); rule fixed there
  3. single Gemma run on prompt_holdout; metrics for the raw label and the fixed rule; FN/FP export

Refuses to run twice unless --force (the holdout is meant to be looked at once).

Usage:
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=0 python script/03_evaluate_holdout.py --model <gemma path>
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from llm_classifier.data import SPLITS_CSV, TRAIN_CSV, load_split  # noqa: E402
from llm_classifier.evaluate import (apply_rule, confusion_metrics, deployment_estimate,  # noqa: E402
                                     evaluate_predictions, recall_targets_table, rule_name, select_rule,
                                     threshold_table)
from llm_classifier.inference import BOOL_KEYS, GemmaVLLM, PredictionCache, classify  # noqa: E402
from llm_classifier.prompt import prompt_id  # noqa: E402
from llm_classifier.prompt_optimizer import selection_key  # noqa: E402
from llm_classifier.utils import REPO_ROOT, model_display_name, file_hash, write_json, write_run_log  # noqa: E402

WT_PAT = r"\b(?:wild[- ]?type|WT|control|\+/\+|littermate)\b"


def error_category(r) -> str:
    """Heuristic FN/FP category from Gemma's own criterion booleans."""
    if r["parse_error"]:
        return "output_parse_error"
    failed = [k for k in BOOL_KEYS if r[k] is False]
    if r["true_label"] == 1:
        if failed == ["wt_or_ad_sample"] and pd.Series([r["Characteristics"] + " " + r["GSM_title"]]).str.contains(
                WT_PAT, case=False, regex=True).iloc[0]:
            return "study_vs_sample_confusion"
        if "insufficient_evidence" in str(r["failure_reasons"]):
            return "insufficient_metadata"
    mapping = {"assay_10x_sc_or_sn": "assay_error", "target_anatomy": "anatomy_error",
               "wt_or_ad_sample": "genotype_error"}
    if len(failed) == 1:
        return mapping[failed[0]]
    if r["true_label"] == 0 and r["pred_label_raw"] == 1:
        return "accepted_all_criteria"
    return "other" if not failed else "multiple:" + "+".join(mapping[f] for f in failed)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True)
    ap.add_argument("--history", default="outputs/prompt_optimization/history.csv")
    ap.add_argument("--opt-cache", default="outputs/prompt_optimization/prediction_cache.jsonl")
    ap.add_argument("--out-dir", default="outputs/prompt_eval")
    ap.add_argument("--min-recall", type=float, default=0.98)
    ap.add_argument("--max-model-len", type=int, default=16384)
    ap.add_argument("--max-new-tokens", type=int, default=256)
    ap.add_argument("--gpu-memory-utilization", type=float, default=0.90)
    ap.add_argument("--random-seed", type=int, default=42)
    ap.add_argument("--force", action="store_true", help="allow re-running the holdout evaluation")
    args = ap.parse_args()

    out = REPO_ROOT / args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    if (out / "holdout_metrics.json").exists() and not args.force:
        sys.exit("holdout already evaluated (outputs/prompt_eval/holdout_metrics.json). Use --force only if intended.")

    # 1. fix the prompt
    history = pd.read_csv(REPO_ROOT / args.history).to_dict("records")
    best = max(history, key=selection_key)
    template = (REPO_ROOT / best["prompt_path"]).read_text()
    assert prompt_id(template) == best["prompt_hash"], "prompt file changed after evaluation"
    (out / "best_prompt.txt").write_text(template)
    print(f"best_so_far: {best['prompt_path']} (opt_eval F1={best['F1']:.4f})")

    gemma = GemmaVLLM(args.model, max_model_len=args.max_model_len, max_new_tokens=args.max_new_tokens,
                      gpu_memory_utilization=args.gpu_memory_utilization, seed=args.random_seed)

    # 2. fix the deployment rule on prompt_opt_eval
    eval_df = load_split("prompt_opt_eval")
    eval_pred = classify(eval_df, template, gemma, PredictionCache(REPO_ROOT / args.opt_cache), desc="opt_eval")
    table = threshold_table(eval_pred)
    table.to_csv(out / "threshold_table.csv", index=False)
    recall_targets_table(table).to_csv(out / "recall_targets_opt_eval.csv", index=False)
    rule = select_rule(table, args.min_recall)
    write_json(out / "selected_rule.json", {"rule": rule, "rule_name": rule_name(rule),
                                            "selected_on": "prompt_opt_eval", "min_recall": args.min_recall,
                                            "prompt_hash": best["prompt_hash"], "prompt_path": best["prompt_path"],
                                            "opt_eval": table[table["rule"] == rule_name(rule)].iloc[0].to_dict()})
    print(f"rule fixed on prompt_opt_eval: {rule_name(rule)}")

    # 3. one-time holdout evaluation
    hold_df = load_split("prompt_holdout")
    hold_pred = classify(hold_df, template, gemma, PredictionCache(out / "holdout_cache.jsonl"), desc="holdout")
    hold_pred["final_candidate"] = apply_rule(hold_pred, rule)
    raw_m = evaluate_predictions(hold_pred)
    rule_m = confusion_metrics(hold_pred["true_label"], hold_pred["final_candidate"])
    metrics = {
        "prompt_path": best["prompt_path"], "prompt_hash": best["prompt_hash"],
        "optimization_F1": best["F1"],
        "holdout_raw_label": raw_m,
        "holdout_selected_rule": {"rule": rule_name(rule), **rule_m},
        "optional_deployment_estimate_raw_label": deployment_estimate(raw_m["recall"], raw_m["FPR"]),
        "optional_deployment_estimate_selected_rule": deployment_estimate(rule_m["recall"], rule_m["FPR"]),
        "note": "Benchmark is class-balanced (~1:1). Precision/F1 are benchmark values; deployment "
                "estimates are assumption-based and reported separately.",
    }
    write_json(out / "holdout_metrics.json", metrics)
    hold_pred.assign(model_name=model_display_name(args.model), prompt_version=best["prompt_path"]).drop(
        columns="raw_output").to_csv(out / "best_prompt_holdout_predictions.csv", index=False)

    full = hold_df.merge(hold_pred.drop(columns=["true_label"]), on=["GSE", "GSM"])
    full["true_label"] = full["Label"]
    raw_pos = full["pred_label_raw"].fillna(-1).eq(1) & ~full["parse_error"].astype(bool)
    fn = full[(full["true_label"] == 1) & ~raw_pos].copy()
    fp = full[(full["true_label"] == 0) & (raw_pos | full["parse_error"].astype(bool))].copy()
    for df, name in [(fn, "false_negatives"), (fp, "false_positives")]:
        df["error_category"] = [error_category(r) for r in df.to_dict("records")]
        df["kept_by_rule"] = df["final_candidate"]
        df.drop(columns=["Label"]).to_csv(out / f"{name}.csv", index=False)
        print(f"{name} (raw label): {len(df)}  by category: {df['error_category'].value_counts().to_dict()}")

    for title, m in [("raw label", raw_m), (f"rule {rule_name(rule)}", rule_m)]:
        print(f"holdout [{title}] F1={m['F1']:.4f} precision={m['precision']:.4f} recall={m['recall']:.4f} "
              f"specificity={m['specificity']:.4f} FPR={m['FPR']:.4f} "
              f"TP={m['TP']} FP={m['FP']} TN={m['TN']} FN={m['FN']}")

    write_run_log("03_evaluate_holdout", {"args": vars(args), "gemma": gemma.params, "prompt_hash": best["prompt_hash"],
                                          "rule": rule, "train_hash": file_hash(TRAIN_CSV),
                                          "splits_hash": file_hash(SPLITS_CSV)})


if __name__ == "__main__":
    main()
