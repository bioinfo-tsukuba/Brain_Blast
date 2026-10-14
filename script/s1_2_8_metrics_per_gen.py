"""Precision / recall / F1 tables (positive class = 1) for plotting elsewhere.

data/figure/s8_prf_per_gen.csv        - train and validation metrics per generation (= epoch), long format
                                         columns: generation, split, metric, value
data/figure/s8_prf_gen{N}_test.csv    - test metrics of the frozen selected prompt (generation N)
                                         columns: generation, n, metric, value
"""

import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data/figure"
METRICS = ["precision", "recall", "F1"]
SPLITS = ["train", "val"]


def per_gen(hist):
    long = hist.melt(id_vars="generation", value_vars=[f"{s}_{m}" for s in SPLITS for m in METRICS],
                     var_name="key", value_name="value")
    long[["split", "metric"]] = long["key"].str.split("_", n=1, expand=True)
    return long[["generation", "split", "metric", "value"]].sort_values(["generation", "split", "metric"])


def test_table(m):
    return pd.DataFrame({"generation": m["selected_generation"], "n": m["n"], "metric": METRICS,
                         "value": [m[k] for k in METRICS]})


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    hist = pd.read_csv(REPO / "outputs/prompt_optimization/history.csv")
    per_gen(hist).to_csv(OUT / "s8_prf_per_gen.csv", index=False)
    test_path = REPO / "outputs/test_evaluation/test_metrics.json"
    if not test_path.exists():
        sys.exit("test metrics not available yet")
    m = json.loads(test_path.read_text())
    test_table(m).to_csv(OUT / f"s1_2_8_prf_gen{m['selected_generation']}_test.csv", index=False)
