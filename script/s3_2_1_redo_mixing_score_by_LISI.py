#!/usr/bin/env python3
"""s3_2_1: Re-evaluate Kanade expression-layer mixing with the s2_3_2 LISI method.

No training, no changes to existing h5ad / evaluations. Reads previously saved
runs/<run>/result.h5ad; writes ONLY data/figure/s3_2_1_batch_mixing.csv.
One output row per training seed x expression layer x metadata covariate.

Method faithfully follows script/s2_3_2_lisi.py (no cell-type grouping: all cells
in these runs are microglia):
  - PCA(30, random_state=0) of each complete expression layer, as in s3_1_2.
  - Exact Euclidean kNN, self excluded, k=3*perplexity (default 90).
  - Harmony-style local kernel P_ij = exp(-beta_i * distance_ij), with beta_i
    calibrated so entropy(P_i) = log(perplexity).
  - LISI_i = 1 / sum_category (sum_j P_ij * [label_j=category])**2.
  - expected_lisi = median LISI after ONE random permutation of the labels,
    reusing the SAME kNN and kernel weights.
  - mixing_score_i = (LISI_i - 1) / (expected_lisi - 1).
  - Summarize the *per-cell* mixing scores by median and IQR (not the ratio
    calculated from two summary medians).
  - For unknown metadata, exclude those cells BEFORE recomputing the kNN,
    just like s2_3_2.

Metadata: sample, GSE, scsn, Tissue, Sex, Model, Age_std (age_weeks binned
as in s2_3_2). No cell type, CL_ID or other cell-identity evaluation.

Default runs: cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed*_batchGSE.

Usage (from repository root, using tools/kanade-env):
  python script/s3_2_1_redo_mixing_score_by_LISI.py
  python script/s3_2_1_redo_mixing_score_by_LISI.py --overwrite
  python script/s3_2_1_redo_mixing_score_by_LISI.py --runs RUN_SEED0 RUN_SEED1 RUN_SEED2
  python script/s3_2_1_redo_mixing_score_by_LISI.py --knn-device cpu  # slow for large N

Override paths with S3_KANADE_DIR (input root), S3_FIGURE_DIR (output dir),
--runs-dir, --output. Use --run-glob to change default run selection.

This computes *exact* full-data kNN/PCA, and can be time- and memory-intensive
for hundreds of thousands of cells. CUDA is strongly recommended for kNN.
"""

import argparse
import gc
import os
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA


REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("S3_KANADE_DIR", REPO / "data/processed/s3_kanade"))
RUNS_DIR = BASE / "runs"
OUTPUT = Path(os.environ.get("S3_FIGURE_DIR", REPO / "data/figure")) / "s3_2_1_batch_mixing.csv"
RUN_GLOB = "cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed*_batchGSE"
COVARIATES = ["sample", "GSE", "scsn", "Tissue", "Sex", "Model", "Age_std"]
LAYERS = ["raw", "R0", "R1", "R2", "R2sn", "R2sc"]  # those present are used (current s3_1_1: raw, R0, R2)
AGE_BREAKS = [-np.inf, 0, 4, 9, 44, 78, np.inf]
AGE_LABELS = ["Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged"]


def log(*args):
    print(*args, file=sys.stderr, flush=True)


def get_runs(runs_dir, run_glob, explicit_runs):
    if explicit_runs:
        dirs = [Path(x) if Path(x).is_dir() else runs_dir / x for x in explicit_runs]
    else:
        dirs = sorted(x for x in runs_dir.glob(run_glob) if x.is_dir())
    if not dirs:
        raise ValueError(f"No runs found in {runs_dir} (glob={run_glob!r})")
    result = []
    seen = set()
    for d in dirs:
        match = re.search(r"(?:^|_)seed(\d+)(?=_|$)", d.name)
        if match is None:
            raise ValueError(f"Cannot extract seed from run directory name: {d.name}")
        seed = int(match.group(1))
        if seed in seen:
            raise ValueError(f"Duplicate seed {seed}; explicitly choose runs using --runs")
        if not (d / "result.h5ad").is_file():
            raise FileNotFoundError(d / "result.h5ad")
        seen.add(seed)
        result.append((seed, d))
    return sorted(result, key=lambda x: x[0])


def age_bin(ages):
    ages = pd.to_numeric(ages, errors="coerce")
    bins = pd.cut(ages, AGE_BREAKS, labels=AGE_LABELS, right=False)
    return bins.astype("string").fillna("Unknown").astype(str)


def metadata_from_h5(f):
    # Load only obs, not X or all reconstructed layers at once.
    from anndata.io import read_elem

    obs = read_elem(f["obs"])
    for col in COVARIATES[:-1]:
        if col not in obs:
            raise KeyError(f"result.h5ad obs lacks {col!r}")
    if "age_weeks" not in obs:
        raise KeyError("result.h5ad obs lacks 'age_weeks' for Age_std")
    meta = obs[COVARIATES[:-1]].copy()
    for cov in COVARIATES[:-1]:
        meta[cov] = meta[cov].astype("string").fillna("Unknown").astype(str)
        meta[cov] = meta[cov].replace({"": "Unknown", "nan": "Unknown", "None": "Unknown", "NA": "Unknown"})
    meta["Age_std"] = age_bin(obs["age_weeks"])
    return meta


def pca_layer(f, layer, n_pcs):
    """Match s3_1_2 PCA(n_components=30, random_state=0) on ALL cells."""
    from anndata.io import sparse_dataset

    name = "raw_logcp10k_hvg" if layer == "raw" else layer
    obj = f["layers"][name]
    if isinstance(obj, h5py.Group):
        X = sparse_dataset(obj).to_memory()
        if sp.issparse(X):
            X = X.toarray()
    else:
        X = obj[:]
    X = np.asarray(X, dtype=np.float32, order="C")
    if n_pcs >= min(X.shape):
        raise ValueError(f"n_pcs={n_pcs} must be < min(shape)={min(X.shape)}")
    pcs = PCA(n_components=n_pcs, random_state=0).fit_transform(X)
    del X
    gc.collect()
    return np.ascontiguousarray(pcs, dtype=np.float32)


def knn_idx_dist(z, k, device, chunk):
    """Self-excluded exact Euclidean kNN, as in s2_3_2; CUDA/CPU selection."""
    n = len(z)
    if n <= k:
        raise ValueError(f"Need > k={k} known cells, got {n}")
    if device == "cpu":
        from sklearn.neighbors import NearestNeighbors
        nn = NearestNeighbors(n_neighbors=k + 1, algorithm="brute", metric="euclidean")
        dist, idx = nn.fit(z).kneighbors(z, return_distance=True)
        # Explicitly remove self, including when vectors have tied distances.
        keep = idx != np.arange(n)[:, None]
        if np.all(keep.sum(1) == k):
            return (idx[keep].reshape(n, k).astype(np.int32),
                    dist[keep].reshape(n, k).astype(np.float32))
        out_idx = np.empty((n, k), dtype=np.int32)
        out_dist = np.empty((n, k), dtype=np.float32)
        for i in range(n):
            out_idx[i] = idx[i, keep[i]][:k]
            out_dist[i] = dist[i, keep[i]][:k]
        return out_idx, out_dist


    import torch

    dev = torch.device(device)
    if dev.type != "cuda" or not torch.cuda.is_available():
        raise RuntimeError(f"CUDA device {device!r} not available; use --knn-device cpu")
    # Preserve exact distance calculation rather than allowing TF32 approximations.
    torch.backends.cuda.matmul.allow_tf32 = False
    with torch.no_grad():
        zt = torch.as_tensor(z, device=dev, dtype=torch.float32)
        sq = (zt * zt).sum(1)
        idx = np.empty((n, k), dtype=np.int32)
        dist = np.empty((n, k), dtype=np.float32)
        for s in range(0, n, chunk):
            end = min(s + chunk, n)
            q = zt[s:end]
            d2 = sq[s:end, None] - 2 * q @ zt.T + sq[None, :]
            d2[torch.arange(end - s, device=dev), torch.arange(s, end, device=dev)] = float("inf")
            v, i = torch.topk(d2, k, dim=1, largest=False)
            idx[s:end] = i.cpu().numpy().astype(np.int32)
            dist[s:end] = v.clamp_min(0).sqrt().cpu().numpy()
            del d2, v, i
            if s == 0 or end == n or (s // chunk) % 100 == 0:
                log(f"    exact kNN: {end:,}/{n:,} cells")
        del zt, sq
    return idx, dist


def kernel_weights(dist, perplexity, tol=1e-5, n_iter=50):
    """Port of s2_3_2 kernel_weights(): exp(-distance * beta), perplexity entropy."""
    d = np.asarray(dist, dtype=np.float64)
    n = len(d)
    beta = np.ones(n)
    bmin, bmax = np.full(n, -np.inf), np.full(n, np.inf)
    log_u = np.log(perplexity)
    done = np.zeros(n, bool)
    for _ in range(n_iter):
        P = np.exp(-d * beta[:, None])
        sP = P.sum(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            H = np.where(sP > 0, np.log(sP) + beta * (d * P).sum(1) / sP, 0.0)
        diff = H - log_u
        done |= np.abs(diff) < tol
        up = (diff > 0) & ~done
        dn = (diff <= 0) & ~done
        bmin[up] = beta[up]
        beta[up] = np.where(np.isinf(bmax[up]), beta[up] * 2, (beta[up] + bmax[up]) / 2)
        bmax[dn] = beta[dn]
        beta[dn] = np.where(np.isinf(bmin[dn]), beta[dn] / 2, (beta[dn] + bmin[dn]) / 2)
        if done.all():
            break
    P = np.exp(-d * beta[:, None])
    sP = P.sum(1, keepdims=True)
    return np.divide(P, sP, out=np.zeros_like(P), where=sP > 0)


def simpson_lisi(idx, P, codes, rows_per_chunk=4096):
    """Same formula as s2_3_2 simpson_lisi(), chunked to avoid n_cells*n_samples RAM."""
    codes = np.asarray(codes, dtype=np.int32)
    n, k = idx.shape
    n_cat = int(codes.max()) + 1
    result = np.empty(n, dtype=np.float64)
    for s in range(0, n, rows_per_chunk):
        t = min(s + rows_per_chunk, n)
        b = t - s
        w = np.zeros((b, n_cat), dtype=np.float64)
        labs = codes[idx[s:t]]
        np.add.at(w, (np.repeat(np.arange(b), k), labs.ravel()), P[s:t].ravel())
        simpson = (w * w).sum(1)
        result[s:t] = np.where(simpson > 0, 1.0 / simpson, np.nan)
    return result


def summary_for_covariate(z, values, cov, k, perplexity, rng, graph_cache, device, knn_chunk, lisi_chunk):
    known = (values != "Unknown")
    sub = np.flatnonzero(known)
    v = values[sub]
    n_values = len(np.unique(v))
    result = {"covariate": cov, "n_cells": len(sub),
              "n_cells_unknown": len(values) - len(sub), "n_values": n_values}
    for name in ["lisi_median", "lisi_q25", "lisi_q75", "lisi_mean", "expected_lisi",
                 "composition_inv_simpson", "mixing_score_median", "mixing_score_q25", "mixing_score_q75"]:
        result[name] = np.nan
    if len(sub) <= k or n_values <= 1:
        return result

    # As in s2_3_2, recompute neighbours after removing unknown values.
    # Cache the graph/kernel for identical known masks across covariates.
    mask_key = known.tobytes()
    if mask_key not in graph_cache:
        log(f"  {cov}: calculate kNN on {len(sub):,} known cells")
        idx, dist = knn_idx_dist(z[sub], k, device, knn_chunk)
        P = kernel_weights(dist, perplexity)
        graph_cache[mask_key] = (idx, P)
        del dist
    idx, P = graph_cache[mask_key]

    codes = pd.factorize(v, sort=False)[0].astype(np.int32)
    observed = simpson_lisi(idx, P, codes, lisi_chunk)
    expected = float(np.median(simpson_lisi(idx, P, rng.permutation(codes), lisi_chunk)))
    p = np.bincount(codes) / len(codes)
    composition_inv = float(1 / (p * p).sum())
    scores = (observed - 1) / (expected - 1) if expected > 1 else np.full_like(observed, np.nan)
    result.update({
        "lisi_median": float(np.median(observed)),
        "lisi_q25": float(np.quantile(observed, 0.25)),
        "lisi_q75": float(np.quantile(observed, 0.75)),
        "lisi_mean": float(np.mean(observed)),
        "expected_lisi": expected,
        "composition_inv_simpson": composition_inv,
        "mixing_score_median": float(np.median(scores)),
        "mixing_score_q25": float(np.quantile(scores, 0.25)),
        "mixing_score_q75": float(np.quantile(scores, 0.75)),
    })
    return result


def process_run(seed, run_dir, args):
    rows = []
    h5ad = run_dir / "result.h5ad"
    log(f"SEED {seed}: {h5ad}")
    with h5py.File(h5ad, "r") as f:
        meta = metadata_from_h5(f)
        n = len(meta)
        log(f"  {n:,} microglia, columns: {list(meta.columns)}")
        layers_in_file = set(f["layers"].keys())
        layer_names = [L for L in LAYERS if ("raw_logcp10k_hvg" if L == "raw" else L) in layers_in_file]
        for layer_idx, layer in enumerate(layer_names):
            log(f"  LAYER {layer}: PCA({args.n_pcs})")
            z = pca_layer(f, layer, args.n_pcs)
            # Exactly one permutation per covariate, reproducible across runs.
            rng = np.random.default_rng([args.permutation_seed, LAYERS.index(layer), 0])
            graph_cache = {}
            for cov in COVARIATES:
                out = summary_for_covariate(
                    z, meta[cov].to_numpy(), cov, args.k, args.perplexity, rng,
                    graph_cache, args.knn_device, args.knn_chunk, args.lisi_chunk,
                )
                out = {"seed": seed, "run": run_dir.name, "layer": layer,
                       "n_pcs": args.n_pcs, "perplexity": args.perplexity, "k": args.k,
                       "permutation_seed": args.permutation_seed, **out}
                rows.append(out)
                log(f"    {cov}: LISI={out['lisi_median']:.4g}, "
                    f"expected={out['expected_lisi']:.4g}, "
                    f"mixing={out['mixing_score_median']:.4g}")
            del z, graph_cache
            gc.collect()
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--runs-dir", type=Path, default=RUNS_DIR, help="directory holding saved training runs")
    p.add_argument("--run-glob", default=RUN_GLOB, help="glob to select runs (unless --runs is used)")
    p.add_argument("--runs", nargs="+", metavar="RUN", help="explicit run directory names or paths")
    p.add_argument("--output", type=Path, default=OUTPUT, help="only generated file")
    p.add_argument("--overwrite", action="store_true", help="replace an existing output CSV")
    p.add_argument("--n-pcs", type=int, default=30, help="PCA dimensions per expression layer")
    p.add_argument("--perplexity", type=float, default=30.0, help="same as s2_3_2 (default 30)")
    p.add_argument("--permutation-seed", type=int, default=0)
    p.add_argument("--knn-device", default="auto", help="auto, cpu, or cuda:0, cuda:1, ...")
    p.add_argument("--knn-chunk", type=int, default=1024, help="GPU query chunk size")
    p.add_argument("--lisi-chunk", type=int, default=4096, help="rows per chunk when calculating Simpson index")
    args = p.parse_args()
    if args.perplexity < 2 or args.n_pcs < 1:
        p.error("perplexity must be >=2 and n-pcs >=1")
    args.k = int(3 * args.perplexity)  # exactly s2_3_2
    if args.knn_device == "auto":
        import torch
        args.knn_device = "cuda:0" if torch.cuda.is_available() else "cpu"
    if args.knn_chunk < 1 or args.lisi_chunk < 1:
        p.error("chunk sizes must be positive")
    if args.output.exists() and not args.overwrite:
        p.error(f"{args.output} already exists (pass --overwrite)")
    runs = get_runs(args.runs_dir, args.run_glob, args.runs)
    log(f"runs={[(s, d.name) for s, d in runs]}, k={args.k}, device={args.knn_device}")
    rows = []
    for seed, d in runs:
        rows.extend(process_run(seed, d, args))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, index=False, float_format="%.7g")
    log(f"WROTE ONLY {args.output} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
