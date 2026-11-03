"""expr ~ log10(age) * Tissue * Model + (1 | GSM), REML, per gene x layer (raw / R2), from s1 sufficient statistics.

Exact reduction of the cell-level LMM: sample means ybar_i ~ N(X b, su2 + se2 / n_i), SSW ~ se2 chi2(N - m).
Coding: age = log10(age_weeks) - log10(20); Tissue Cortex -0.5 / Hippocampus +0.5; Model WT -0.5 / AD +0.5, scsn sc -0.5 / sn +0.5 as an additive fixed effect (effect
coding: 'age' = mean slope per log10 unit, 'AD' = mean AD - WT at 20 w, interactions = differences).
p: Wald t, df = m - p (model-based, GSM only). p_gse: GSE-cluster-robust (CR1) sandwich SE, df = G - 1 (sensitivity).
q / q_gse: Bonferroni, p x 32250 (capped at 1). Samples: Tissue in Cortex / Hippocampus (the 44 'Both' samples dropped).
Usage: tools/kanade-env/bin/python script/s3_1_4_lmm_2_fit.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
st = pd.read_csv(REPO / "data/processed/s3_kanade/analysis/pb/samples.csv", index_col=0)
samples = pd.read_csv(D / "samples_order.csv", header=None)[0]
genes = pd.read_csv(D / "genes_order.csv", header=None)[0].to_numpy()
st = st.loc[samples]
keep = st.Tissue.isin(["Cortex", "Hippocampus"]).to_numpy()
st = st[keep]
n = np.load(D / "n_cells.npy")[keep]
a = np.log10(st.age_weeks.to_numpy()) - np.log10(20)
t = np.where(st.Tissue == "Hippocampus", 0.5, -0.5)
m = np.where(st.Model == "AD", 0.5, -0.5)
sn = np.where(st.scsn == "sn", 0.5, -0.5)  # additive covariate (user 2026-11-02)
X = np.column_stack([np.ones_like(a), a, t, m, a * t, a * m, t * m, a * t * m, sn])
TERMS = ["Intercept", "age", "Hipp", "AD", "age:Hipp", "age:AD", "Hipp:AD", "age:Hipp:AD", "sn"]
nS, p = X.shape
gse = pd.Index(st.GSE.unique()).get_indexer(st.GSE)
G = gse.max() + 1
dfN = n.sum() - nS


def fit(y, ssw):
    SSW = ssw.sum()

    def nll(th):
        se2, su2 = np.exp(th)
        v = su2 + se2 / n
        w = 1 / v
        A = X.T @ (X * w[:, None])
        b = np.linalg.solve(A, X.T @ (w * y))
        r = y - X @ b
        return 0.5 * (dfN * np.log(se2) + SSW / se2 + np.log(v).sum() + np.linalg.slogdet(A)[1] + (w * r * r).sum())

    best = None
    for s0 in (np.log(0.5), np.log(0.01)):  # two starts for su2 (boundary near 0)
        o = minimize(nll, [np.log(SSW / dfN), s0], method="L-BFGS-B", bounds=[(-12, 8), (-18, 8)])
        if best is None or o.fun < best.fun:
            best = o
    se2, su2 = np.exp(best.x)
    w = 1 / (su2 + se2 / n)
    A = X.T @ (X * w[:, None])
    Ai = np.linalg.inv(A)
    b = Ai @ (X.T @ (w * y))
    r = y - X @ b
    # CR1 sandwich by GSE
    U = np.zeros((G, p))
    np.add.at(U, gse, X * (w * r)[:, None])
    V = Ai @ (U.T @ U) @ Ai * (G / (G - 1)) * ((nS - 1) / (nS - p))
    return b, np.sqrt(np.diag(Ai)), np.sqrt(np.diag(V)), se2, su2


rows = []
for L in ["raw", "R2"]:
    Y = np.load(D / f"{L}_mean.npy")[keep]
    S = np.load(D / f"{L}_ssw.npy")[keep]
    for j, g in enumerate(genes):
        b, se, se_g, se2, su2 = fit(Y[:, j].astype(np.float64), S[:, j])
        for k, term in enumerate(TERMS):
            rows.append(dict(layer=L, gene=g, term=term, coef=b[k], se=se[k], se_gse=se_g[k],
                             p=2 * stats.t.sf(abs(b[k] / se[k]), nS - p),
                             p_gse=2 * stats.t.sf(abs(b[k] / se_g[k]), G - 1),
                             sigma_cell=np.sqrt(se2), sigma_gsm=np.sqrt(su2)))
    print(L, "done", flush=True)
R = pd.DataFrame(rows)


N_TESTS = 32250  # Bonferroni factor (user 2026-11-02: all mouse genes)
for c in ["p", "p_gse"]:
    R["q" + c[1:]] = np.minimum(R[c] * N_TESTS, 1)
R.to_csv(D / "lmm_coef.csv", index=False, float_format="%.5g")
print("samples", nS, "GSE", G, "cells", int(n.sum()))
