"""Why GSE-robust: (A) GSE share of residual variance, (B) SE inflation, (C) % genes significant by cluster."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
BL, OR, INK = "#2a6fbb", "#d9822b", "#333333"
R = pd.read_csv(REPO/"data/processed/s3_kanade/analysis/lmm/lmm_coef.csv")  # made by script/s3_1_4_run_lmm.py
C = pd.read_csv(REPO/"data/figure/s3_1_4_cluster_genes.csv")[["gene","cluster_k3","cluster_k3_raw"]]
st = pd.read_csv(REPO/"data/processed/s3_kanade/analysis/pb/samples.csv", index_col=0)
samples = pd.read_csv(D/"samples_order.csv", header=None)[0]; st = st.loc[samples]
keep = st.Tissue.isin(["Cortex","Hippocampus"]).to_numpy(); st = st[keep]
a = np.log10(st.age_weeks.to_numpy())-np.log10(20); t = np.where(st.Tissue=="Hippocampus",.5,-.5); m = np.where(st.Model=="AD",.5,-.5)
X = np.column_stack([np.ones_like(a),a,t,m,a*t,a*m,t*m,a*t*m])
g = pd.Index(st.GSE.unique()).get_indexer(st.GSE)
def icc(y):  # share of the residual (after fixed effects) variance that is between GSEs
    r = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    gm = pd.Series(r).groupby(g).transform("mean").to_numpy()
    return (gm**2).sum() / (r**2).sum()
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw=dict(width_ratios=[1,1,1.25]))
# A
for L, c in [("raw",OR),("R2",BL)]:
    Y = np.load(D/f"{L}_mean.npy")[keep]
    v = np.array([icc(Y[:, j]) for j in range(Y.shape[1])])
    ax[0].hist(v, bins=np.linspace(0,1,26), color=c, alpha=.75, label=f"{'corrected (R2)' if L=='R2' else 'raw'}  median {np.median(v):.2f}")
ax[0].set_xlabel("share of leftover variance that is between GSEs"); ax[0].set_ylabel("genes")
ax[0].set_title("A  samples from one GSE look alike", loc="left", fontsize=11); ax[0].legend(frameon=False, fontsize=9)
# B
terms = ["age","AD","age:AD","age:Hipp:AD"]
W = R.assign(ratio=R.se_gse/R.se); W = W[W.term.isin(terms)]
pos = np.arange(len(terms))
for k,(L,c) in enumerate([("raw",OR),("R2",BL)]):
    vals = [W[(W.layer==L)&(W.term==x)].ratio.to_numpy() for x in terms]
    bp = ax[1].boxplot(vals, positions=pos+(k-.5)*.36, widths=.3, patch_artist=True, showfliers=False,
        medianprops=dict(color="white"), boxprops=dict(facecolor=c, color=c), whiskerprops=dict(color=c), capprops=dict(color=c))
ax[1].axhline(1, color=INK, lw=1, ls="--"); ax[1].set_xticks(pos, terms)
ax[1].set_ylabel("SE (GSE-robust) / SE (GSM only)"); ax[1].set_title("B  the honest error bar is wider", loc="left", fontsize=11)
ax[1].text(.02,.97,"1 = no change", transform=ax[1].transAxes, va="top", fontsize=9, color=INK)
# C  age:AD, corrected, cluster_k3
d = R[(R.term=="age:AD")].merge(C, on="gene")
x0 = 0; labs=[]
for L, cf, c0 in [("R2","cluster_k3",BL),("raw","cluster_k3_raw",OR)]:
    for k in [1,2,3]:
        e = d[(d.layer==L)&(d[cf]==k)]
        for j,(col,al) in enumerate([("q",.35),("q_gse",1)]):
            ax[2].bar(x0+j*.38-.19, (e[col]<.05).mean()*100, .36, color=c0, alpha=al)
        labs.append(f"{'cor' if L=='R2' else 'raw'}\nk{k}"); x0 += 1
    x0 += .6
ax[2].set_xticks([i+(0.6 if i>=3 else 0) for i in range(6)], labs, fontsize=9)
ax[2].set_ylabel("% genes with age:AD Bonferroni<0.05"); ax[2].set_title("C  age:AD: pale = GSM only, solid = GSE-robust", loc="left", fontsize=11)
ax[2].text(.02,.97,"cor = corrected, clusters = cluster_k3\nraw = raw, clusters = cluster_k3_raw", transform=ax[2].transAxes, va="top", fontsize=8.5)
for x in ax: x.spines[["top","right"]].set_visible(False)
fig.tight_layout(); fig.savefig(D/"gse_robust.png", dpi=150)
