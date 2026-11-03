"""UpSet of genes significant (Bonferroni x32250 < 0.05, GSM random effect only) per LMM term; pie above each intersection = cluster composition."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
CL = {1: "#7a5cc2", 2: "#e0a526", 3: "#2a9d8f"}
TERMS = ["age","AD","age:AD","Hipp","age:Hipp","Hipp:AD","age:Hipp:AD","sn"]
NCOL = 18
C = pd.read_csv(REPO/"data/figure/s3_1_4_cluster_genes.csv")[["gene","cluster_k3","cluster_k3_raw"]].set_index("gene")
R = pd.read_csv(D/"lmm_coef.csv")
for L, cf, ttl in [("R2","cluster_k3","corrected (R2)"),("raw","cluster_k3_raw","raw")]:
    d = R[(R.layer==L)&R.term.isin(TERMS)]
    sig = d.assign(s=d.q<.05).pivot(index="gene", columns="term", values="s")[TERMS]
    cl = C.loc[sig.index, cf]
    key = sig.apply(lambda r: tuple(r.to_numpy()), axis=1)
    cnt = pd.DataFrame({"key": key, "cl": cl}).groupby(["key","cl"]).size().unstack(fill_value=0).reindex(columns=[1,2,3], fill_value=0)
    cnt = cnt[[any(k) for k in cnt.index]]  # drop the 'none' combination
    n_none = int((~sig.any(axis=1)).sum())
    cnt = cnt.loc[cnt.sum(axis=1).sort_values(ascending=False).index[:NCOL]]
    none = cl[~sig.any(axis=1)].value_counts().reindex([1, 2, 3], fill_value=0)
    cnt = pd.concat([cnt, pd.DataFrame([none.to_numpy()], columns=cnt.columns,  # 'none' bar at the far right
                                       index=pd.Index([(False,) * len(TERMS)], tupleize_cols=False))])
    n = len(cnt); cw = .62; W = max(n*cw + 2.6, 12); H = 6.6
    fig = plt.figure(figsize=(W, H)); L0 = 2.2/W; wA = n*cw/W
    axb = fig.add_axes([L0, 2.7/H, wA, 3.6/H]); axm = fig.add_axes([L0, .4/H, wA, 2.2/H])
    for i, (k, row) in enumerate(cnt.iterrows()):
        bot = 0
        for c in [1, 2, 3]:
            axb.bar(i, row[c], .62, bottom=bot, color=CL[c], edgecolor="white", linewidth=.8); bot += row[c]
        axb.text(i, row.sum()+cnt.sum(axis=1).max()*.015, int(row.sum()), ha="center", fontsize=9)
        idx = [j for j, v in enumerate(k) if v]
        axm.scatter([i]*len(TERMS), range(len(TERMS)), s=70, color="#dddddd", zorder=2)
        axm.scatter([i]*len(idx), idx, s=70, color="#222222", zorder=3)
        if not idx: axm.text(i, (len(TERMS)-1)/2, "none", ha="center", va="center", fontsize=10, color="#222222", bbox=dict(fc="white", ec="none", pad=2), zorder=5)
        if len(idx) > 1: axm.plot([i, i], [min(idx), max(idx)], color="#222222", lw=2, zorder=3)
    axb.set_xlim(-.5, n-.5); axb.set_xticks([]); axb.set_ylabel("genes in intersection")
    axb.spines[["top","right"]].set_visible(False)
    axm.set_xlim(-.5, n-.5); axm.set_ylim(len(TERMS)-.5, -.5); axm.set_xticks([])
    sizes = sig.sum()
    axm.set_yticks(range(len(TERMS)), [f"{t}  ({sizes[t]})" for t in TERMS]); axm.tick_params(length=0)
    for s in axm.spines.values(): s.set_visible(False)
    fig.suptitle(f"{ttl}: genes significant per term (Bonferroni x32250 < 0.05, GSM random effect only), top {n-1} intersections + none; {n_none}/{len(sig)} genes significant in no term",
                 x=.01, ha="left", fontsize=11)
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=CL[c], label=f"{cf} = {c}") for c in CL], loc="upper right",
               bbox_to_anchor=(.86, .93), frameon=False, title="bar fill = cluster")
    fig.savefig(D/f"upset_{L}.png", dpi=140)
