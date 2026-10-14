"""Create the GSE-grouped prompt_opt_train / prompt_opt_eval / prompt_holdout split (~60/20/20).

Usage:
    python script/01_prepare_splits.py [--random-seed 42] [--force]
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from llm_classifier.data import KEY, SPLIT_NAMES, SPLITS_CSV, TRAIN_CSV, grouped_split, load_metadata  # noqa: E402
from llm_classifier.utils import file_hash, write_run_log  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", default=str(TRAIN_CSV))
    ap.add_argument("--out", default=str(SPLITS_CSV))
    ap.add_argument("--fractions", type=float, nargs=3, default=[0.6, 0.2, 0.2])
    ap.add_argument("--random-seed", type=int, default=42)
    ap.add_argument("--force", action="store_true", help="overwrite an existing split file")
    args = ap.parse_args()

    out = Path(args.out)
    if out.exists() and not args.force:
        sys.exit(f"{out} exists; the split must stay fixed across generations. Use --force to overwrite.")

    df = load_metadata(args.train)
    df["split"] = grouped_split(df, args.fractions, args.random_seed)
    out.parent.mkdir(parents=True, exist_ok=True)
    df[KEY + ["Label", "split"]].to_csv(out, index=False)

    assert df.groupby("GSE")["split"].nunique().max() == 1, "a GSE spans multiple splits"
    summary = (df.groupby("split").agg(n=("Label", "size"), n_pos=("Label", "sum"), n_gse=("GSE", "nunique"))
               .reindex(SPLIT_NAMES))
    summary["n_neg"] = summary["n"] - summary["n_pos"]
    summary["frac_rows"] = (summary["n"] / summary["n"].sum()).round(3)
    print(summary.to_string())
    write_run_log("01_prepare_splits", {"train": args.train, "train_hash": file_hash(args.train),
                                        "fractions": args.fractions, "random_seed": args.random_seed,
                                        "summary": summary.reset_index().to_dict("records")})


if __name__ == "__main__":
    main()
