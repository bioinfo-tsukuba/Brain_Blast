import numpy as np
import pandas as pd


def _div(a, b):
    return float(a) / b if b else float("nan")


def confusion_metrics(y_true, y_pred) -> dict:
    y_true = np.asarray(y_true, dtype=int)
    y_pred = np.asarray(y_pred, dtype=int)
    tp = int(((y_true == 1) & (y_pred == 1)).sum())
    fp = int(((y_true == 0) & (y_pred == 1)).sum())
    tn = int(((y_true == 0) & (y_pred == 0)).sum())
    fn = int(((y_true == 1) & (y_pred == 0)).sum())
    n = len(y_true)
    recall = _div(tp, tp + fn)
    precision = _div(tp, tp + fp)
    specificity = _div(tn, tn + fp)
    f1 = _div(2 * tp, 2 * tp + fp + fn)
    f2 = _div(5 * tp, 5 * tp + 4 * fn + fp)
    return {
        "n": n,
        "n_positive": int(y_true.sum()),
        "prevalence": _div(y_true.sum(), n),
        "TP": tp,
        "FP": fp,
        "TN": tn,
        "FN": fn,
        "recall": recall,
        "precision": precision,
        "specificity": specificity,
        "FPR": _div(fp, fp + tn),
        "NPV": _div(tn, tn + fn),
        "F1": f1,
        "F2": f2,
        "accuracy": _div(tp + tn, n),
        "balanced_accuracy": (recall + specificity) / 2,
        "predicted_positive_rate": _div(tp + fp, n),
    }


def evaluate_predictions(pred: pd.DataFrame) -> dict:
    """Benchmark metrics for raw labels. Parse errors are counted as misclassified."""
    y = pred["true_label"].to_numpy(dtype=int)
    err = pred["parse_error"].to_numpy(dtype=bool)
    raw = pred["pred_label_raw"].fillna(0).to_numpy(dtype=int)
    y_pred = np.where(err, 1 - y, raw)
    return {**confusion_metrics(y, y_pred), "parse_error_count": int(err.sum())}


def ranking_score(pred: pd.DataFrame) -> np.ndarray:
    """Heuristic ranking score from the self-reported confidence (not a calibrated probability)."""
    conf = pred["confidence_raw"].astype(float).fillna(0.5).clip(0, 1).to_numpy()
    lab = pred["pred_label_raw"].fillna(0).to_numpy(dtype=int)
    return np.where(lab == 1, conf, 1 - conf)


def _only_insufficient(reasons: str) -> bool:
    parts = [r.strip() for r in str(reasons or "").split(";") if r.strip()]
    return bool(parts) and all(r == "insufficient_evidence" for r in parts)


def apply_rule(pred: pd.DataFrame, rule: dict) -> np.ndarray:
    """Deployment decision: 1 = keep for manual annotation. Parse errors are always kept."""
    err = pred["parse_error"].to_numpy(dtype=bool)
    lab = pred["pred_label_raw"].fillna(0).to_numpy(dtype=int)
    kind = rule["kind"]
    if kind == "raw_label":
        keep = lab == 1
    elif kind == "score_threshold":
        keep = ranking_score(pred) >= rule["threshold"]
    elif kind == "rescue_insufficient_evidence":
        keep = (lab == 1) | pred["failure_reasons"].map(_only_insufficient).to_numpy(dtype=bool)
    else:
        raise ValueError(kind)
    return (keep | err).astype(int)


def candidate_rules(pred: pd.DataFrame) -> list[dict]:
    rules = [{"kind": "raw_label"}, {"kind": "rescue_insufficient_evidence"}]
    thresholds = np.unique(np.concatenate([np.round(ranking_score(pred), 4), np.linspace(0, 1, 101)]))
    rules += [{"kind": "score_threshold", "threshold": float(t)} for t in thresholds]
    return rules


def rule_name(rule: dict) -> str:
    if rule["kind"] == "score_threshold":
        return f"score>={rule['threshold']:.4f}"
    return rule["kind"]


def threshold_table(pred: pd.DataFrame) -> pd.DataFrame:
    y = pred["true_label"].to_numpy(dtype=int)
    rows = []
    for rule in candidate_rules(pred):
        m = confusion_metrics(y, apply_rule(pred, rule))
        rows.append({"rule": rule_name(rule), "kind": rule["kind"], "threshold": rule.get("threshold"),
                     **{k: m[k] for k in ["recall", "precision", "specificity", "FPR", "F1",
                                          "TP", "FP", "TN", "FN", "predicted_positive_rate"]}})
    return pd.DataFrame(rows)


def select_rule(table: pd.DataFrame, min_recall: float = 0.98) -> dict:
    """Among rules with recall >= min_recall, the lowest FPR (ties: higher recall, then raw_label)."""
    ok = table[table["recall"] >= min_recall]
    if ok.empty:
        ok = table[table["recall"] == table["recall"].max()]
    best = ok.sort_values(["FPR", "recall"], ascending=[True, False], kind="stable").iloc[0]
    rule = {"kind": best["kind"]}
    if best["kind"] == "score_threshold":
        rule["threshold"] = float(best["threshold"])
    return rule


def recall_targets_table(table: pd.DataFrame, targets=(0.95, 0.98, 0.99, 0.995)) -> pd.DataFrame:
    rows = []
    for t in targets:
        r = select_rule(table, t)
        row = table[table["rule"] == rule_name(r)].iloc[0].to_dict()
        rows.append({"min_recall": t, "achieved": bool(row["recall"] >= t), **row})
    return pd.DataFrame(rows)


def deployment_estimate(recall: float, fpr: float, prevalences=(0.005, 0.01, 0.02, 0.05)) -> list[dict]:
    """Optional, assumption-based estimate at prevalence pi. Not a benchmark metric."""
    out = []
    for pi in prevalences:
        retention = pi * recall + (1 - pi) * fpr
        out.append({"assumed_prevalence": pi, "expected_retention": retention,
                    "expected_precision": _div(pi * recall, retention)})
    return out
