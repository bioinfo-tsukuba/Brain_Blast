from pathlib import Path

import numpy as np
import pandas as pd

from .utils import REPO_ROOT

TRAIN_CSV = REPO_ROOT / "data" / "3_3_train_261003.csv"
TEST_CSV = REPO_ROOT / "data" / "3_3_test_261003.csv"
SPLITS_CSV = REPO_ROOT / "outputs" / "splits" / "splits.csv"

KEY = ["GSE", "GSM"]

# Never shown to the LLM.
EXCLUDED_COLS = {"GSE", "GSM", "GSE_link", "Study_link", "Organism", "Dataset_citation", "Label"}

# Metadata columns shown to the LLM, in display order.
PROMPT_COLS = [
    "Study_title",
    "Overall_summary",
    "Overall_design",
    "Characteristics",
    "GSM_title",
    "GSM_source",
    "Growth_protocol",
    "Treatment_protocol",
    "Extract_protocol",
]

SPLIT_NAMES = ["prompt_opt_train", "prompt_opt_eval", "prompt_holdout"]


def is_index_col(name) -> bool:
    name = str(name).strip()
    return name == "" or name == "X" or name.startswith("Unnamed:")


def load_metadata(path) -> pd.DataFrame:
    """Load a GEO metadata CSV with key columns, prompt columns, and Label if present.

    Missing / NA / NaN / None become empty strings. The source file is never modified.
    """
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    df = df[[c for c in df.columns if not is_index_col(c)]]
    for col in PROMPT_COLS:
        if col not in df.columns:
            df[col] = ""
        df[col] = df[col].fillna("").replace({"NA": "", "NaN": "", "nan": "", "None": ""})
    keep = KEY + PROMPT_COLS + (["Label"] if "Label" in df.columns else [])
    df = df[keep].copy()
    if "Label" in df.columns:
        df["Label"] = df["Label"].astype(int)
    if df.duplicated(KEY).any():
        raise ValueError(f"duplicate (GSE, GSM) keys in {path}")
    return df.reset_index(drop=True)


def grouped_split(df: pd.DataFrame, fractions=(0.6, 0.2, 0.2), seed: int = 42) -> pd.Series:
    """Assign each GSE to one split, keeping per-split positive/negative counts near target.

    Greedy: GSEs are visited in random order and each goes to the split that minimises the
    squared relative deviation from the per-class targets. (Largest-first would push the few
    very large studies into the small eval/holdout splits and leave them with few GSEs.)
    """
    rng = np.random.default_rng(seed)
    counts = df.groupby("GSE")["Label"].agg(pos="sum", n="size")
    counts["neg"] = counts["n"] - counts["pos"]
    counts = counts.iloc[rng.permutation(len(counts))]

    frac = np.asarray(fractions, dtype=float)
    frac = frac / frac.sum()
    target = np.outer(frac, [counts["pos"].sum(), counts["neg"].sum()])
    current = np.zeros_like(target)
    assignment = {}
    for gse, row in counts.iterrows():
        add = np.array([row["pos"], row["neg"]], dtype=float)
        costs = []
        for s in range(len(frac)):
            trial = current.copy()
            trial[s] += add
            costs.append((((trial - target) / target.clip(min=1)) ** 2).sum())
        best = int(np.argmin(costs))
        current[best] += add
        assignment[gse] = SPLIT_NAMES[best]
    return df["GSE"].map(assignment)


def load_split(name: str, train_csv=TRAIN_CSV, splits_csv=SPLITS_CSV) -> pd.DataFrame:
    if name not in SPLIT_NAMES:
        raise ValueError(name)
    df = load_metadata(train_csv)
    splits = pd.read_csv(splits_csv, dtype={"GSE": str, "GSM": str})
    df = df.merge(splits[KEY + ["split"]], on=KEY, how="left", validate="1:1")
    if df["split"].isna().any():
        raise ValueError("some train rows have no split; rerun script/01_prepare_splits.py")
    return df[df["split"] == name].drop(columns="split").reset_index(drop=True)
