"""GO BP enrichment of R2 / raw q_gse<.05 genes per term x direction (background = the 480 genes). Reuses s3_1_3 go_sets/enrich."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd
import s3_1_3_tissue_age_analysis as s
REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
R = pd.read_csv(D/"lmm_coef.csv")
uni = R.gene.unique()
sets, names = s.go_sets(uni)
annot = set().union(*sets.values())
out = []
for L in ["R2", "raw"]:
    for term in ["age", "AD", "age:AD", "Hipp"]:
        d = R[(R.layer == L) & (R.term == term) & (R.q_gse < .05)]
        for sgn, e in [("up", d[d.coef > 0]), ("down", d[d.coef < 0])]:
            if len(e) < 5: continue
            r = s.enrich(e.gene, annot, sets, names, f"{L}|{term}|{sgn}")
            r["n_hits"] = len(e); out.append(r.head(8)[["set","name","k","K_term","fold","p","q","n_hits","genes"]]) if len(r) else None
O = pd.concat(out); O.to_csv(D/"go_sig_genes.csv", index=False, float_format="%.3g")
pd.set_option("display.width", 250, "display.max_colwidth", 70)
print(O.drop(columns="genes").round(4).to_string(index=False))
for term in ["age", "AD", "age:AD"]:
    for sgn in ["up", "down"]:
        d = R[(R.layer=="R2")&(R.term==term)&(R.q_gse<.05)]; d = d[(d.coef>0) if sgn=="up" else (d.coef<0)].sort_values("coef", key=abs, ascending=False)
        print(f"\nR2 {term} {sgn} (n={len(d)}):", " ".join(d.gene))
