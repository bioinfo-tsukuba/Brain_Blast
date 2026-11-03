"""Does the Kanade correction (R2) force biologically odd gene-age / gene-AD effects? Validation of lmm_coef.csv.

A concordance  : raw vs R2 coefficient per term (rank r, sign agreement, R2/raw slope among R2-significant genes).
B permutation  : GSE-block null. Within each GSE the age / Model values are shuffled among its samples (kills within-GSE signal), then the
                 GSE means are permuted across GSEs; variance components fixed at the full-fit values; calibration of p and p_gse per layer.
                 (A first version kept the true within-GSE Model deviations, which carry real AD signal in R2, so it was not a null.)
C leave-one-GSE-out : for R2 q_gse < .05 genes (age, age:AD, AD), coefficient range when each GSE is dropped (fixed variance comp.).
D gene table   : R2-significant genes with raw coef / p_gse, expression level, neural fraction, flags -> gene_validation.csv.
E known genes  : DAM / homeostatic / ambient markers.
Usage: tools/kanade-env/bin/python script/s3_1_4_lmm_7_validate_correction.py > script/s3_1_4_lmm_7_validate.out
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from tqdm import tqdm

REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_columns", 30)
R = pd.read_csv(D / "lmm_coef.csv")
C = pd.read_csv(REPO / "data/figure/s3_1_4_cluster_genes.csv")[["gene", "cluster_k3", "cluster_k3_raw", "k3_neural_frac"]]
TERMS = ["age", "AD", "age:AD", "Hipp", "age:Hipp", "Hipp:AD", "age:Hipp:AD"]
W = {k: R.pivot(index="gene", columns=["layer", "term"], values=k) for k in ["coef", "p", "p_gse", "q_gse", "q", "se_gse"]}
genes = list(W["coef"].index)

print("=== A. raw vs R2 concordance (480 genes) ===")
rows = []
for t in TERMS:
    c0, c2 = W["coef"]["raw", t], W["coef"]["R2", t]
    sig = W["q_gse"]["R2", t] < .05
    strong_opp = sig & (np.sign(c0) != np.sign(c2)) & (W["p"]["raw", t] < .05)
    both = sig & (W["q_gse"]["raw", t] < .05)
    rows.append(dict(term=t, spearman=stats.spearmanr(c0, c2)[0], slope_R2_on_raw=np.polyfit(c0, c2, 1)[0],
                     n_R2_sig_gse=int(sig.sum()), n_raw_sig_gse=int((W["q_gse"]["raw", t] < .05).sum()), n_both=int(both.sum()),
                     sign_agree_among_R2sig=(np.sign(c0) == np.sign(c2))[sig].mean() if sig.any() else np.nan,
                     n_R2sig_raw_opposite_p05=int(strong_opp.sum()),
                     median_abs_R2_over_raw_both=(c2.abs() / c0.abs())[both].median() if both.any() else np.nan))
print(pd.DataFrame(rows).round(3).to_string(index=False))

print("\n=== B. GSE-block permutation null (calibration) ===")
st = pd.read_csv(REPO / "data/processed/s3_kanade/analysis/pb/samples.csv", index_col=0)
samples = pd.read_csv(D / "samples_order.csv", header=None)[0]
keep = st.loc[samples].Tissue.isin(["Cortex", "Hippocampus"]).to_numpy()
st = st.loc[samples][keep]
n = np.load(D / "n_cells.npy")[keep]
a0 = np.log10(st.age_weeks.to_numpy()) - np.log10(20)
t = np.where(st.Tissue == "Hippocampus", .5, -.5)
m0 = np.where(st.Model == "AD", .5, -.5)
sn = np.where(st.scsn == "sn", .5, -.5)
gse = pd.Index(st.GSE.unique()).get_indexer(st.GSE)
G, nS = gse.max() + 1, len(st)
gcnt = np.bincount(gse)


def shuf(x):
    y = x.copy()
    for h in range(G):
        i = np.flatnonzero(gse == h)
        y[i] = rng.permutation(x[i])
    return y - gmean(y)[gse] + rng.permutation(gmean(y))[gse]


def design(a, m):
    return np.column_stack([np.ones_like(a), a, t, m, a * t, a * m, t * m, a * t * m, sn])


def wls(X, y, w):
    A = X.T @ (X * w[:, None])
    Ai = np.linalg.inv(A)
    b = Ai @ (X.T @ (w * y))
    r = y - X @ b
    U = np.zeros((G, X.shape[1]))
    np.add.at(U, gse, X * (w * r)[:, None])
    V = Ai @ (U.T @ U) @ Ai * (G / (G - 1)) * ((nS - 1) / (nS - X.shape[1]))
    return b, np.sqrt(np.diag(Ai)), np.sqrt(np.diag(V))


def gmean(x):
    return np.bincount(gse, x) / gcnt


vc = R.drop_duplicates(["layer", "gene"]).set_index(["layer", "gene"])[["sigma_cell", "sigma_gsm"]]
rng = np.random.default_rng(0)
NP = 100
K = {"age": 1, "AD": 3, "age:AD": 5}
res = []
for L in ["raw", "R2"]:
    Y = np.load(D / f"{L}_mean.npy")[keep]
    for _ in tqdm(range(NP), desc=f"perm {L}"):
        a = shuf(a0)
        m = shuf(m0)
        X = design(a, m)
        for j, g in enumerate(genes):
            se2, su2 = vc.loc[(L, g)].sigma_cell ** 2, vc.loc[(L, g)].sigma_gsm ** 2
            b, se, seg = wls(X, Y[:, j], 1 / (su2 + se2 / n))
            for term, k in K.items():
                res.append((L, term, 2 * stats.t.sf(abs(b[k] / se[k]), nS - 9), 2 * stats.t.sf(abs(b[k] / seg[k]), G - 1)))
P = pd.DataFrame(res, columns=["layer", "term", "p", "p_gse"])
out = P.groupby(["layer", "term"]).agg(frac_p05=("p", lambda x: (x < .05).mean()), frac_pgse05=("p_gse", lambda x: (x < .05).mean()),
                                         frac_pgse01=("p_gse", lambda x: (x < .01).mean()),
                                         n_bonf_gse=("p_gse", lambda x: (x * 32250 < .05).sum()), n_bonf_gsm=("p", lambda x: (x * 32250 < .05).sum()))
print(f"{NP} permutations x 480 genes; nominal 0.05 / 0.01 expected\n", out.round(4))

if os.environ.get("ONLY_B"):
    raise SystemExit
print("\n=== C. leave-one-GSE-out, R2 q_gse<.05 genes ===")
Y2 = np.load(D / "R2_mean.npy")[keep]
Y0 = np.load(D / "raw_mean.npy")[keep]
gidx = {g: i for i, g in enumerate(pd.read_csv(D / "genes_order.csv", header=None)[0])}
X = design(a0, m0)
loo = []
for term, k in K.items():
    sel = W["q_gse"]["R2", term][W["q_gse"]["R2", term] < .05].index
    for g in tqdm(sel, desc=f"LOGO {term}"):
        out_ = {}
        for L, Y in [("R2", Y2), ("raw", Y0)]:
            se2, su2 = vc.loc[(L, g)].sigma_cell ** 2, vc.loc[(L, g)].sigma_gsm ** 2
            w = 1 / (su2 + se2 / n)
            full = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * Y[:, gidx[g]]))[k]
            bs = []
            for h in range(G):
                i = gse != h
                Xi = X[i]
                bs.append(np.linalg.solve(Xi.T @ (Xi * w[i, None]), Xi.T @ (w[i] * Y[i, gidx[g]]))[k])
            bs = np.array(bs)
            out_[L] = (full, bs.min(), bs.max(), int((np.sign(bs) != np.sign(full)).sum()))
        loo.append(dict(term=term, gene=g, R2_coef=out_["R2"][0], R2_min=out_["R2"][1], R2_max=out_["R2"][2], R2_nflip=out_["R2"][3],
                        raw_coef=out_["raw"][0], raw_min=out_["raw"][1], raw_max=out_["raw"][2], raw_nflip=out_["raw"][3]))
LOO = pd.DataFrame(loo)
LOO.to_csv(D / "logo_R2sig.csv", index=False, float_format="%.4g")
print(LOO.groupby("term").agg(n=("gene", "size"), genes_with_any_flip=("R2_nflip", lambda x: (x > 0).sum()),
                              max_flip=("R2_nflip", "max"), raw_any_flip=("raw_nflip", lambda x: (x > 0).sum())))

print("\n=== D. R2-significant gene table ===")
mean_raw = pd.Series(np.average(Y0, axis=0, weights=n), index=pd.read_csv(D / "genes_order.csv", header=None)[0])
mean_r2 = pd.Series(np.average(Y2, axis=0, weights=n), index=mean_raw.index)
rows = []
for term in ["age", "age:AD", "AD"]:
    for g in W["q_gse"]["R2", term][W["q_gse"]["R2", term] < .05].index:
        rows.append(dict(term=term, gene=g, R2_coef=W["coef"]["R2", term][g], R2_q_gse=W["q_gse"]["R2", term][g],
                         raw_coef=W["coef"]["raw", term][g], raw_p_gse=W["p_gse"]["raw", term][g], raw_p=W["p"]["raw", term][g],
                         mean_raw=mean_raw[g], mean_R2=mean_r2[g]))
T = pd.DataFrame(rows).merge(C, on="gene")
T["raw_opposite"] = np.sign(T.raw_coef) != np.sign(T.R2_coef)
T["R2_over_raw"] = T.R2_coef / T.raw_coef
T["flag"] = np.select([T.raw_opposite & (T.raw_p < .05), T.raw_opposite, T.raw_p_gse > .5], ["opposite_sig_raw", "opposite_raw", "raw_null"], "")
T.to_csv(D / "gene_validation.csv", index=False, float_format="%.4g")
print(T.groupby("term").apply(lambda d: pd.Series(dict(n=len(d), raw_opposite=d.raw_opposite.sum(), opposite_sig_raw=(d.flag == "opposite_sig_raw").sum(),
      raw_null_p_gse_gt_half=(d.raw_p_gse > .5).sum(), raw_p_gse_lt05=(d.raw_p_gse < .05).sum(), med_R2_over_raw=d.R2_over_raw.abs().median(),
      med_mean_raw=d.mean_raw.median(), neural_frac_median=d.k3_neural_frac.median())), include_groups=False).round(3))
print("overall median mean_raw of 480 genes:", round(mean_raw.median(), 4))
for term in ["age", "age:AD"]:
    d = T[T.term == term].sort_values("R2_q_gse")
    print(f"\n-- {term}: flagged genes (opposite in raw, or raw p_gse>.5) --")
    print(d[d.flag != ""][["gene", "R2_coef", "raw_coef", "raw_p_gse", "mean_raw", "k3_neural_frac", "cluster_k3", "flag"]].round(4).to_string(index=False))

print("\n=== E. known genes (coef; * = q_gse<.05) ===")
known = {"DAM up": ["Apoe", "Trem2", "Lpl", "Cst7", "Spp1", "Cd74", "Itgax", "Axl", "Cd68", "Tyrobp", "Ctsd", "Cd9"],
         "homeostatic": ["P2ry12", "Tmem119", "Cx3cr1", "Hexb", "Sall1", "Csf1r", "Selplg"],
         "IEG/dissociation": ["Fos", "Jun", "Junb", "Egr1", "Hspa1a", "Ccl3", "Ccl4"],
         "neuronal/ambient": ["Snap25", "Syt1", "Gad1", "Slc17a7", "Plp1", "Mbp", "Gfap", "Aqp4"]}
for grp, gl in known.items():
    gl = [g for g in gl if g in genes]
    d = pd.DataFrame({f"{L}:{t}": [f"{W['coef'][L, t][g]:+.3f}{'*' if W['q_gse'][L, t][g] < .05 else ''}" for g in gl] for L in ["raw", "R2"]
                      for t in ["age", "AD", "age:AD"]}, index=gl)
    print(f"\n{grp}\n", d.to_string())
