#!/usr/bin/env python3
"""s3_2_2: Microglia expression fidelity and sc/sn counterfactual checks.

Uses SAVED Kanade result.h5ad files; NO retraining or modification of h5ad.
All generated files are data/figure/s3_2_2_* (S3_FIGURE_DIR overrides).

1. Gene sets (user 2026-10-23, replaces the top-N 500 / 1000 / 1500 / 2000 by mean raw expression):
     cluster  the genes of s3_1_4_cluster_genes.csv (s3_1_3 robust |Delta| >= 0.25 genes, ~480)
     hvg2k    all 2,000 HVGs used for Kanade
2. At the CELL level, calculate across-gene Spearman correlations within each
   gene set. Zero-expression ties receive average ranks
   (scipy.stats.rankdata); constant vectors yield NaN.
3. Summarize per GSM (median and IQR of cell-level values), independently per
   seed and gene set. Also summarize the GSM-median distributions by seed x
   scsn (sc, sn and all = sc + sn GSMs together).

Comparisons:
  raw_vs_R0      (reconstruction fidelity)
  raw_vs_R2      (final output vs observed expression; R2 = batch -> 0, scsn -> cell-fraction-weighted
                  mean of the sc/sn latent centroids, sex -> midpoint)
  R0_vs_R2       (additional correction after reconstruction)
  delta_R2_vs_R0 = rho(raw,R2) - rho(raw,R0)     [PER CELL before median]

Outputs:
  s3_2_2_seed{seed}_gsm_rho.csv       one row / GSM x gene set x comparison x seed
  s3_2_2_gsm_rho.csv                 combined long table (all seeds)
  s3_2_2_summary.csv                 between-GSM median / IQR by seed x scsn (sc / sn / all) x gene set

The 'raw' layer here is raw_logcp10k_hvg (not raw UMI counts). Spearman
ranking is unchanged by monotone log1p/CP10K within each cell.

Runs must contain raw_logcp10k_hvg, R0, R2 and GSM/scsn in obs. Correlation
differences are NOT proof of biological correction accuracy (GSE, sex, age
and other confounding remains).

By default, take up to 200 uniformly sampled cells PER GSM with a fixed
GSM-specific selection seed. This avoids the huge cost of ranking 2,000 genes
for every cell in a multi-million-cell dataset, and gives GSMs equal weight.
Set --cells-per-gsm 0 to use ALL cells (potentially very slow/large).

Usage from repository root (tools/kanade-env):
  python script/s3_2_2_expression_fidelity.py
  python script/s3_2_2_expression_fidelity.py --cells-per-gsm 500
  python script/s3_2_2_expression_fidelity.py --overwrite
  python script/s3_2_2_expression_fidelity.py --runs RUN_SEED0 RUN_SEED1 RUN_SEED2

Inputs: S3_KANADE_DIR/runs/<run>/result.h5ad, S3_FIGURE_DIR/s3_1_4_cluster_genes.csv
Outputs: S3_FIGURE_DIR/s3_2_2_*.csv
"""

import argparse
import hashlib
import os
import re
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata

REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("S3_KANADE_DIR", REPO / "data/processed/s3_kanade"))
DEFAULT_RUN_GLOB = "cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed*_batchGSE"
FIGURE_DIR = Path(os.environ.get("S3_FIGURE_DIR", REPO / "data/figure"))
CLUSTER_GENES = FIGURE_DIR / "s3_1_4_cluster_genes.csv"
LAYERS = {"raw": "raw_logcp10k_hvg", "R0": "R0", "R2": "R2"}
PAIRS = (
    ("raw_vs_R0", "raw", "R0"),
    ("raw_vs_R2", "raw", "R2"),
    ("R0_vs_R2", "R0", "R2"),
)
DELTAS = (
    ("delta_R2_vs_R0", "raw_vs_R2", "raw_vs_R0"),
)
META = ("sample", "GSE", "scsn", "Tissue", "Model", "Sex", "age_weeks")


def log(*args):
    print(*args, file=sys.stderr, flush=True)


def get_runs(runs_dir, run_glob, explicit_runs):
    if explicit_runs:
        dirs = [Path(x) if Path(x).is_dir() else runs_dir / x for x in explicit_runs]
    else:
        dirs = sorted(p for p in runs_dir.glob(run_glob) if p.is_dir())
    if not dirs:
        raise FileNotFoundError(f"No matching runs in {runs_dir} (glob={run_glob})")
    seen, runs = set(), []
    for d in dirs:
        m = re.search(r"(?:^|_)seed(\d+)(?=_|$)", d.name)
        if not m:
            raise ValueError(f"Cannot parse seed from {d.name}")
        seed = int(m.group(1))
        if seed in seen:
            raise ValueError(f"Duplicate seed {seed}: explicitly select one run per seed")
        path = d / "result.h5ad"
        if not path.is_file():
            raise FileNotFoundError(path)
        seen.add(seed)
        runs.append((seed, d))
    return sorted(runs)


def load_metadata_and_genes(f):
    from anndata.io import read_elem

    obs = read_elem(f["obs"])
    missing = [x for x in ("sample", "scsn") if x not in obs]
    if missing:
        raise KeyError(f"Missing obs columns: {missing}")
    if not obs.index.is_unique:
        raise ValueError("Cell identifiers in obs must be unique")
    var = read_elem(f["var"])
    genes = pd.Index(var.index.astype(str), name="gene")
    if not genes.is_unique:
        raise ValueError("var gene names are not unique")
    missing_layers = [name for name in LAYERS.values() if name not in f["layers"]]
    if missing_layers:
        raise KeyError(f"Missing layers {missing_layers} in result.h5ad")
    obs = obs.copy()
    for col in META:
        if col not in obs:
            obs[col] = np.nan
        if col != "age_weeks":
            obs[col] = obs[col].astype("string").fillna("Unknown").astype(str)
    return obs, genes


def selected_indices(obs, max_cells, sample_seed):
    """Same random subset of cell IDs for a GSM across runs, if IDs match."""
    ids = np.asarray(obs.index.astype(str))
    groups = obs.groupby("sample", sort=True, observed=True).indices
    result = {}
    for sample, ix in groups.items():
        ix = np.asarray(ix, dtype=np.int64)
        if max_cells > 0 and len(ix) > max_cells:
            # Sort by stable cell ID before sampling; stable across reordered h5ad.
            ix = ix[np.argsort(ids[ix], kind="stable")]
            digest = hashlib.sha256(f"{sample_seed}|{sample}".encode("utf-8")).digest()
            rng = np.random.default_rng(int.from_bytes(digest[:8], "little"))
            ix = rng.choice(ix, size=max_cells, replace=False)
        result[str(sample)] = np.sort(ix)
    return result


def read_rows(f, layer, rows):
    """Load only chosen cells. Handles dense and CSR/CSC h5ad layers."""
    from anndata.io import sparse_dataset

    node = f["layers"][LAYERS[layer]]
    if isinstance(node, h5py.Group):
        x = sparse_dataset(node)[rows]
        x = x.toarray()
    else:
        x = node[rows, :]
    return np.asarray(x, dtype=np.float32)


def gene_sets(seed, run_dir, cluster_csv):
    """name -> column indices into the run's var_names (HVG order kept)."""
    with h5py.File(run_dir / "result.h5ad", "r") as f:
        _, genes = load_metadata_and_genes(f)
    cluster = pd.read_csv(cluster_csv).gene.astype(str)
    if not cluster.is_unique:
        raise ValueError(f"Duplicate genes in {cluster_csv}")
    missing = sorted(set(cluster) - set(genes))
    if missing:
        raise ValueError(f"{len(missing)} cluster genes not in the HVGs of seed {seed}: {missing[:10]}")
    sets = {"cluster": np.flatnonzero(genes.isin(cluster)), "hvg2k": np.arange(len(genes))}
    log("Gene sets:", {k: len(v) for k, v in sets.items()})
    return sets, genes


def rank_z(x):
    """Per-cell centered and unit-norm average Spearman ranks; all-tie rows NaN."""
    ranks = rankdata(x, axis=1, method="average").astype(np.float64)
    ranks -= ranks.mean(axis=1, keepdims=True)
    norm = np.linalg.norm(ranks, axis=1, keepdims=True)
    return np.divide(ranks, norm, out=np.full_like(ranks, np.nan), where=norm > 0)


def correlations_for_cells(X, cols):
    z = {name: rank_z(matrix[:, cols]) for name, matrix in X.items()}
    rhos = {}
    for name, left, right in PAIRS:
        # np.sum (not nansum): propagate undefined correlations for constant cells
        rhos[name] = np.clip(np.sum(z[left] * z[right], axis=1), -1, 1)
    for name, pos, neg in DELTAS:
        rhos[name] = rhos[pos] - rhos[neg]
    return rhos


def safe_quantiles(x):
    a = np.asarray(x, dtype=np.float64)
    a = a[np.isfinite(a)]
    if not len(a):
        return 0, np.nan, np.nan, np.nan
    return len(a), *np.quantile(a, [0.5, 0.25, 0.75]).tolist()


def gsm_metadata(obs, rows, gsm):
    small = obs.iloc[rows]
    result = {"sample": gsm}
    for col in META:
        if col == "sample":
            continue
        vals = pd.unique(small[col].dropna().astype(str))
        # Every GSM should correspond to one covariate value; never silently
        # assign a mixed group to a single label.
        if len(vals) > 1:
            raise ValueError(f"sample={gsm} has multiple {col} labels: {vals[:10]}")
        result[col] = vals[0] if len(vals) else "Unknown"
    return result


def process_seed(seed, run_dir, genes_ref, sets, args):
    log(f"Seed {seed}: {run_dir.name}")
    records = []
    t0 = time.monotonic()
    with h5py.File(run_dir / "result.h5ad", "r") as f:
        obs, genes = load_metadata_and_genes(f)
        if not genes.equals(genes_ref):
            raise ValueError(f"HVG list/order differs for seed {seed}; cannot reuse gene sets")
        indices = selected_indices(obs, args.cells_per_gsm, args.sample_seed)
        for i, (gsm, rows) in enumerate(indices.items(), start=1):
            info = gsm_metadata(obs, rows, gsm)
            X = {layer: read_rows(f, layer, rows) for layer in LAYERS}
            # Avoid repeated HDF5 reads: compute all gene sets from the same cell subset.
            for set_name, cols in sets.items():
                per_cell = correlations_for_cells(X, cols)
                raw = X["raw"][:, cols]
                base = {
                    "seed": seed, "run": run_dir.name, **info,
                    "n_cells_sampled": len(rows), "gene_set": set_name, "n_genes": len(cols),
                    "raw_zero_fraction": float(np.mean(raw == 0)),
                    "raw_detected_genes_median": float(np.median((raw > 0).sum(axis=1))),
                    "cells_per_gsm_cap": args.cells_per_gsm,
                    "sample_seed": args.sample_seed,
                }
                for comparison, values in per_cell.items():
                    n_valid, med, q25, q75 = safe_quantiles(values)
                    records.append({**base, "comparison": comparison,
                                    "n_cells_valid": n_valid, "rho_median": med,
                                    "rho_q25": q25, "rho_q75": q75})
            if i % 50 == 0 or i == len(indices):
                log(f"  {i:,}/{len(indices):,} GSMs, {time.monotonic()-t0:.0f}s")
    return pd.DataFrame(records)


def grouped_summary(data):
    rows = []
    data = pd.concat([data, data.assign(scsn="all")], ignore_index=True)
    for (seed, scsn, gene_set, n, comparison), d in data.groupby(
            ["seed", "scsn", "gene_set", "n_genes", "comparison"], sort=True, dropna=False):
        n_valid, med, q25, q75 = safe_quantiles(d.rho_median)
        rows.append({"seed": seed, "scsn": scsn, "gene_set": gene_set, "n_genes": n,
                     "comparison": comparison, "n_GSM": len(d),
                     "n_GSM_valid": n_valid, "gsm_rho_median": med,
                     "gsm_rho_q25": q25, "gsm_rho_q75": q75,
                     "raw_zero_fraction_median": float(d.raw_zero_fraction.median()),
                     "raw_detected_genes_median": float(d.raw_detected_genes_median.median())})
    return pd.DataFrame(rows)


def atomic_csv(df, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    try:
        df.to_csv(tmp, index=False, float_format="%.7g")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()
    log(f"Wrote {path} ({len(df):,} rows)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-dir", type=Path, default=BASE / "runs")
    ap.add_argument("--run-glob", default=DEFAULT_RUN_GLOB)
    ap.add_argument("--runs", nargs="+", help="Run names or full directory paths")
    ap.add_argument("--figure-dir", type=Path, default=FIGURE_DIR)
    ap.add_argument("--cells-per-gsm", type=int, default=200,
                    help="Maximum number of sampled cells per GSM (0 = all)")
    ap.add_argument("--sample-seed", type=int, default=42)
    ap.add_argument("--cluster-genes", type=Path, default=CLUSTER_GENES,
                    help="CSV with a 'gene' column (default: s3_1_4_cluster_genes.csv)")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite only s3_2_2_* output files")
    args = ap.parse_args()
    if args.cells_per_gsm < 0:
        ap.error("--cells-per-gsm must be >=0")
    runs = get_runs(args.runs_dir, args.run_glob, args.runs)
    paths = [args.figure_dir / "s3_2_2_gsm_rho.csv",
             args.figure_dir / "s3_2_2_summary.csv"]
    paths += [args.figure_dir / f"s3_2_2_seed{seed}_gsm_rho.csv" for seed, _ in runs]
    existing = [p for p in paths if p.exists()]
    if existing and not args.overwrite:
        raise FileExistsError(f"Refusing to overwrite {existing}; use --overwrite")
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    sets, genes_ref = gene_sets(*runs[0], args.cluster_genes)
    frames = []
    for seed, run_dir in runs:
        df = process_seed(seed, run_dir, genes_ref, sets, args)
        atomic_csv(df, args.figure_dir / f"s3_2_2_seed{seed}_gsm_rho.csv")
        frames.append(df)
    all_data = pd.concat(frames, ignore_index=True)
    atomic_csv(all_data, args.figure_dir / "s3_2_2_gsm_rho.csv")
    atomic_csv(grouped_summary(all_data), args.figure_dir / "s3_2_2_summary.csv")
    log("Finished. All output data are GSM-level summaries; per-cell rhos are not written.")


if __name__ == "__main__":
    main()
