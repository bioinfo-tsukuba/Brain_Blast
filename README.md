# cell-io-BrainBlast: Gemma candidate filter with Claude prompt optimization

Predicts `Label` (10x sc/snRNA-seq × hippocampus/cortex × WT/control-or-AD-model, judged per GSM) from GEO metadata with a local Gemma 4 31B, so that only the retained candidates in the 93,897-row test set need manual annotation. See `CLAUDE.md` for the full spec.

## Setup

```bash
conda activate gemma-vllm
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=0   # A100 80GB
MODEL=/data01/iharuto/huggingface/hub/models--google--gemma-4-31B-it/snapshots/842da3794eaa0b77d5f08bae87a17459d91ff475
```

The `claude` CLI must be logged in (it is called non-interactively with no tools, from an empty temp dir).

## Pipeline

```bash
# 1. GSE-grouped split of the balanced train benchmark (~60/20/20, seed 42) -> outputs/splits/splits.csv
python script/01_prepare_splits.py

# 2. 20 generations of Claude-driven prompt optimization, fitness = F1 on prompt_opt_eval
#    (resumable: rerun the same command after an interruption)
python script/02_optimize_prompts.py --model $MODEL --generations 20 --candidates-per-generation 3

# 3. fix best_so_far prompt + candidate rule (rule chosen on prompt_opt_eval: recall >= 0.98, min FPR),
#    then evaluate ONCE on prompt_holdout
python script/03_evaluate_holdout.py --model $MODEL

# 4. apply to all test rows (resumable)
python script/04_predict_test.py --model $MODEL
```

Smoke test (seed prompt only, 40 eval rows, no Claude calls):

```bash
python script/02_optimize_prompts.py --model $MODEL --generations 0 --limit 40 \
  --out-dir outputs/smoke --prompt-dir outputs/smoke/prompts --figure outputs/smoke/f1_by_generation.png
```

## Outputs

| Path | Content |
|---|---|
| `prompts/generations/gen_XX_candidate_YY.txt` (+ `.json`) | every prompt; sidecar has Claude's change summary |
| `outputs/prompt_optimization/history.csv` | per candidate: F1, precision, recall, specificity, FPR, TP/FP/TN/FN, parse errors, flags |
| `outputs/prompt_optimization/f1_by_generation.csv` | generation-best and best-so-far F1 (+ recall/FPR/confusion counts) |
| `figure/f1_by_generation.png`, `figure/recall_fpr_by_generation.png` | learning curves |
| `outputs/prompt_optimization/claude/` | exact Claude requests and responses |
| `outputs/prompt_eval/` | best prompt, threshold table + selected rule (opt_eval), holdout metrics, FN/FP |
| `outputs/test_prediction/` | `test_predictions.csv`, `gse_summary.csv`, `candidate_summary.json` |
| `logs/` | reproducibility logs (model, params, prompt/input hashes, seed, date) |

## Metric notes

- The train benchmark is intentionally balanced (1,708 / 1,708). Precision and F1 are benchmark values, not natural-prevalence values. `holdout_metrics.json` adds assumption-based deployment estimates separately.
- Parse errors are never imputed: in metrics they count as misclassified; in deployment they are kept as candidates.
