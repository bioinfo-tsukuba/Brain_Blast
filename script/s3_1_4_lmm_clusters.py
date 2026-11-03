"""Cluster x effect-pattern summaries of lmm_coef.csv (cluster_k3 = corrected-pattern Ward, cluster_k3_raw = raw-pattern Ward)."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
C = pd.read_csv(REPO/"data/figure/s3_1_4_cluster_genes.csv")[["gene","cluster_k3","cluster_k3_raw"]]
R = pd.read_csv(D/"lmm_coef.csv").merge(C, on="gene")
TERMS = ["age","AD","age:AD","age:Hipp","age:Hipp:AD","Hipp","Hipp:AD"]
rows, kw = [], []
for cf in ["cluster_k3","cluster_k3_raw"]:
    for (L, term), d in R[R.term.isin(TERMS)].groupby(["layer","term"]):
        for k, e in d.groupby(cf):
            rows.append(dict(cluster_col=cf, cluster=k, layer=L, term=term, n=len(e), mean_coef=e.coef.mean(),
                median_coef=e.coef.median(), frac_pos=(e.coef>0).mean(), frac_sig=(e.q<.05).mean(),
                frac_sig_gse=(e.q_gse<.05).mean(), frac_sig_pos=((e.q<.05)&(e.coef>0)).mean(),
                frac_sig_neg=((e.q<.05)&(e.coef<0)).mean()))
        g = [e.coef.to_numpy() for _, e in d.groupby(cf)]
        H, pk = stats.kruskal(*g)
        kw.append(dict(cluster_col=cf, layer=L, term=term, kruskal_H=H, p=pk, eta2_H=(H-len(g)+1)/(len(d)-len(g))))
S = pd.DataFrame(rows); K = pd.DataFrame(kw)
S.to_csv(D/"cluster_effect_summary.csv", index=False, float_format="%.4g")
K.to_csv(D/"cluster_effect_kruskal.csv", index=False, float_format="%.4g")
# pattern class per gene: sign of significant (q<.05) age and age:AD
def cls(w):
    c = lambda t: ("+" if w.loc[t].coef>0 else "-") if w.loc[t].q<.05 else "0"
    return f"age{c('age')}|age:AD{c('age:AD')}"
P = []
for (L, g), d in R[R.term.isin(["age","age:AD"])].groupby(["layer","gene"]):
    w = d.set_index("term"); P.append(dict(layer=L, gene=g, pattern=cls(w)))
P = pd.DataFrame(P).merge(C, on="gene"); P.to_csv(D/"gene_pattern.csv", index=False)
out = []
for cf in ["cluster_k3","cluster_k3_raw"]:
    for L, d in P.groupby("layer"):
        ct = pd.crosstab(d.pattern, d[cf]); chi = stats.chi2_contingency(ct)
        print(f"\n{L} x {cf}  chi2 p={chi[1]:.2g}"); print(ct)
        t = ct.reset_index().melt("pattern", var_name="cluster", value_name="n"); t["layer"]=L; t["cluster_col"]=cf; out.append(t)
pd.concat(out).to_csv(D/"cluster_pattern_counts.csv", index=False)
pd.set_option("display.width",200)
print(K.pivot_table(index=["layer","term"], columns="cluster_col", values=["eta2_H","p"]).round(4))
print(R.groupby(["layer","term"]).apply(lambda d: pd.Series({"n_q05": (d.q<.05).sum(), "n_q05_gse": (d.q_gse<.05).sum()})).unstack(0))
print(R.drop_duplicates(["layer","gene"]).groupby("layer")[["sigma_cell","sigma_gsm"]].median())
