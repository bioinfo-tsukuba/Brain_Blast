"""Generation-wise optimization of the Gemma prompt (CLAUDE.md sections 5-11, 15-17).

Starts from scratch every time: the current-run output locations are wiped and nothing from
earlier runs is loaded. Gemma runs with the frozen inference configuration from 01.1.
Gen 0 = zero-shot seed prompt; gen g = instruction revised by Claude from gen g-1 TRAIN info
+ few-shot block rebuilt from gen g-1 TRAIN errors (<= 5 pos, <= 5 neg). Every generation is
scored on the full train and validation splits; the final prompt is selected on validation F1
and frozen. The test split (prompt_holdout) is never loaded.

Usage:
    CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=0 python script/02_optimize_prompts.py \\
        --model $MODEL --generations 10
"""

import argparse
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from llm_classifier.claude_client import ClaudeCLI  # noqa: E402
from llm_classifier.data import KEY, SPLITS_CSV, TRAIN_CSV, load_split  # noqa: E402
from llm_classifier.inference import GemmaVLLM  # noqa: E402
from llm_classifier.prompt import prompt_id, validate_template  # noqa: E402
from llm_classifier.prompt_optimizer import POSITIVE_LABEL, GenerationOptimizer, select_generation  # noqa: E402
from llm_classifier.utils import REPO_ROOT, file_hash, now, read_json, write_json, write_run_log  # noqa: E402


def pre_run_leakage_checks(train_df, val_df):
    # Only the split assignment is read here (no holdout labels).
    s = pd.read_csv(SPLITS_CSV, dtype={"GSE": str, "GSM": str}, usecols=["GSE", "GSM", "split"])
    assert s.groupby("GSE")["split"].nunique().max() == 1, "LEAKAGE: a GSE occurs in more than one split"
    assert not set(train_df["GSE"]) & set(val_df["GSE"]), "LEAKAGE: GSE shared by train and validation"
    holdout = set(zip(*[s.loc[s["split"] == "prompt_holdout", k] for k in KEY]))
    for name, df in (("train", train_df), ("validation", val_df)):
        assert not set(zip(df["GSE"], df["GSM"])) & holdout, f"LEAKAGE: test rows in {name}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True, help="Gemma model path or HF id (vLLM)")
    ap.add_argument("--seed-prompt", default="prompts/seed_prompt.txt")
    ap.add_argument("--inference-config", default="outputs/inference_benchmark/selected_config.json")
    ap.add_argument("--generations", type=int, default=10)
    ap.add_argument("--random-seed", type=int, default=42)
    ap.add_argument("--claude-model", default=None, help="passed to `claude --model`; default = CLI default")
    ap.add_argument("--claude-timeout", type=int, default=900)
    ap.add_argument("--n-error-examples", type=int, default=8, help="train FN / FP shown to Claude per class")
    ap.add_argument("--max-instruction-chars", type=int, default=9000)
    ap.add_argument("--select-tol", type=float, default=0.005, help="val-F1 tolerance for 'similar' generations")
    ap.add_argument("--out-dir", default="outputs/prompt_optimization")
    ap.add_argument("--prompt-dir", default="prompts/generations")
    args = ap.parse_args()

    out_dir, prompt_dir = REPO_ROOT / args.out_dir, REPO_ROOT / args.prompt_dir
    for d in (out_dir, prompt_dir):  # start from scratch: no artifacts from earlier runs are kept or read
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)

    cfg = read_json(REPO_ROOT / args.inference_config)
    seed_template = (REPO_ROOT / args.seed_prompt).read_text()
    if problems := validate_template(seed_template):
        sys.exit(f"seed prompt invalid: {problems}")

    train_df = load_split("prompt_opt_train")
    val_df = load_split("prompt_opt_eval")
    pre_run_leakage_checks(train_df, val_df)
    print(f"train: {len(train_df)} rows ({int(train_df['Label'].sum())} pos) | "
          f"validation: {len(val_df)} rows ({int(val_df['Label'].sum())} pos) | positive class = {POSITIVE_LABEL}",
          flush=True)
    print(f"frozen inference config: kv_cache_dtype={cfg['kv_cache_dtype']} "
          f"gpu_memory_utilization={cfg['gpu_memory_utilization']} batch_cap={cfg['batch_cap']} "
          f"max_model_len={cfg['max_model_len']}", flush=True)

    gemma = GemmaVLLM(args.model, max_model_len=cfg["max_model_len"], max_new_tokens=cfg["max_new_tokens"],
                      gpu_memory_utilization=cfg["gpu_memory_utilization"], seed=cfg["seed"],
                      kv_cache_dtype=cfg["kv_cache_dtype"])
    claude = ClaudeCLI(model=args.claude_model, timeout=args.claude_timeout)
    write_run_log("02_optimize_prompts", {
        "args": vars(args), "gemma": gemma.params, "inference_config": cfg, "claude": claude.params,
        "seed_prompt_hash": file_hash(REPO_ROOT / args.seed_prompt),
        "train_hash": file_hash(TRAIN_CSV), "splits_hash": file_hash(SPLITS_CSV),
        "fewshot_seed_rule": "random_seed + generation",
        "fewshot_type": "Claude-written synthetic analogues of the selected train errors (8-gram overlap check)",
    })

    opt = GenerationOptimizer(gemma, claude, train_df, val_df, out_dir, prompt_dir, batch_cap=cfg["batch_cap"],
                              seed=args.random_seed, n_error_examples=args.n_error_examples,
                              max_instruction_chars=args.max_instruction_chars)
    history = opt.run(seed_template, args.generations)

    # ---- select on validation, freeze (test is NOT touched here)
    sel = select_generation(history, tol=args.select_tol)
    gen = int(sel["generation"])
    final = (prompt_dir / f"gen_{gen:02d}.txt").read_text()
    frozen = REPO_ROOT / "prompts" / "final_prompt.txt"
    frozen.write_text(final)
    write_json(out_dir / "selected_generation.json", {
        "selected_generation": gen, "prompt_hash": prompt_id(final), "frozen_prompt": str(frozen.relative_to(REPO_ROOT)),
        "rule": f"max validation F1; within {args.select_tol} -> fewest few-shot examples, shortest prompt, earliest",
        "val_F1": float(sel["val_F1"]), "train_F1": float(sel["train_F1"]),
        "n_fewshot_pos": int(sel["n_fewshot_pos"]), "n_fewshot_neg": int(sel["n_fewshot_neg"]),
        "inference_config": cfg, "frozen_at": now(), "test_evaluated": False,
    })
    cols = ["generation", "n_fewshot_pos", "n_fewshot_neg", "prompt_chars",
            "train_accuracy", "train_precision", "train_recall", "train_F1",
            "val_accuracy", "val_precision", "val_recall", "val_F1"]
    print("\n" + history[cols].round(4).to_string(index=False))
    print(f"\nselected generation {gen} (val F1={sel['val_F1']:.4f}); frozen prompt -> {frozen}")


if __name__ == "__main__":
    main()
