"""Check s2_fit against statsmodels MixedLM on raw cell-level values (2 genes)."""
import h5py, numpy as np, pandas as pd, scipy.sparse as sp, statsmodels.formula.api as smf
from anndata.io import read_elem, sparse_dataset
from pathlib import Path
REPO = Path(__file__).resolve().parents[1]
D = REPO / "data/processed/s3_kanade/analysis/lmm"  # all LMM intermediates / results / figures
f = h5py.File(REPO/"data/processed/s3_kanade/runs/cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed0_batchGSE/result.h5ad")
obs = read_elem(f["obs"]); var = read_elem(f["var"]).index
raw = sparse_dataset(f["layers"]["raw_logcp10k_hvg"])[:]
R = pd.read_csv(D/"lmm_coef.csv")
ok = obs.Tissue.isin(["Cortex","Hippocampus"]).to_numpy()
df = pd.DataFrame({"s": obs["sample"].to_numpy(), "a": np.log10(obs.age_weeks.to_numpy())-np.log10(20),
    "t": np.where(obs.Tissue=="Hippocampus",.5,-.5), "m": np.where(obs.Model=="AD",.5,-.5)})[ok]
for g in ["Apoe","Abi3bp"]:
    df["y"] = np.asarray(sp.csr_matrix(raw)[:, var.get_loc(g)].todense()).ravel()[ok]
    r = smf.mixedlm("y ~ a*t*m", df, groups=df.s).fit(reml=True)
    ref = R[(R.layer=="raw")&(R.gene==g)].set_index("term").coef
    print(g); print(pd.DataFrame({"sm": r.fe_params.to_numpy(), "mine": ref.to_numpy()}, index=ref.index).round(4))
