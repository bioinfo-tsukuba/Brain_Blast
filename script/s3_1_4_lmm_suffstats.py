"""Cell-level sufficient statistics per sample x gene for the 480 genes of analysis/gene_clusters.csv.

For y_ij (cell j of sample i): n_i, mean_i, SSW_i = sum_j (y_ij - mean_i)^2.
Layers: raw = raw_logcp10k_hvg (cell-level log1p CP10K, seed 0 file), R2 = mean over the 3 seeds of the cell-level R2 layer.
For a random intercept per sample and sample-level fixed effects only, (mean_i, n_i, SSW_i) are sufficient for the
cell-level LMM (exact), so the LMM is fitted in s2_fit.py without touching the 5 GB layers again.
Usage: tools/kanade-env/bin/python script/s3_1_4_lmm_1_suffstats.py
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem, sparse_dataset
from tqdm import tqdm

REPO = Path(__file__).resolve().parents[1]
BASE = REPO / "data/processed/s3_kanade"
RUN = "cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed{}_batchGSE"
OUT = REPO / "data/processed/s3_kanade/analysis/lmm"
OUT.mkdir(parents=True, exist_ok=True)
CHUNK = 50000

genes = pd.read_csv(BASE / "analysis/gene_clusters.csv").gene.to_numpy()  # the 480 genes selected by s3_1_3 cmd_clusters
h = [h5py.File(BASE / "runs" / RUN.format(s) / "result.h5ad", "r") for s in range(3)]
var = read_elem(h[0]["var"]).index
gi = var.get_indexer(genes)
assert (gi >= 0).all()
order = np.argsort(gi)  # h5py fancy indexing needs increasing indices
gsorted = gi[order]
obs = read_elem(h[0]["obs"])
samples = pd.Index(sorted(obs["sample"].unique()))
codes = samples.get_indexer(obs["sample"])
n = np.bincount(codes, minlength=len(samples)).astype(np.float64)
raw = sparse_dataset(h[0]["layers"]["raw_logcp10k_hvg"])
N = len(obs)
S = {k: np.zeros((len(samples), len(genes))) for k in ["raw_s1", "raw_s2", "R2_s1", "R2_s2"]}
for i in tqdm(range(0, N, CHUNK), desc="chunks"):
    j = min(i + CHUNK, N)
    M = sp.csr_matrix((np.ones(j - i), (codes[i:j], np.arange(j - i))), shape=(len(samples), j - i))
    xr = sp.csr_matrix(raw[i:j])[:, gi].toarray().astype(np.float64)
    xs = np.zeros_like(xr)
    for f in h:
        blk = np.empty((j - i, len(genes)), np.float32)
        blk[:, order] = f["layers"]["R2"][i:j][:, gsorted]
        xs += blk
    xs /= 3
    S["raw_s1"] += M @ xr
    S["raw_s2"] += M @ (xr * xr)
    S["R2_s1"] += M @ xs
    S["R2_s2"] += M @ (xs * xs)
for L in ["raw", "R2"]:
    mean = S[f"{L}_s1"] / n[:, None]
    ssw = np.maximum(S[f"{L}_s2"] - n[:, None] * mean ** 2, 0)
    np.save(OUT / f"{L}_mean.npy", mean)
    np.save(OUT / f"{L}_ssw.npy", ssw)
np.save(OUT / "n_cells.npy", n)
pd.Series(samples).to_csv(OUT / "samples_order.csv", index=False, header=False)
pd.Series(genes).to_csv(OUT / "genes_order.csv", index=False, header=False)
print("done", len(samples), "samples", len(genes), "genes", N, "cells")
