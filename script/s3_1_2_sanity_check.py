"""s3_1_2: sanity checks of one or more s3_1_1 train runs (not a research question; CLAUDE.md §6).

Ported 2026-10-19 from test/kanade_GSM/mg_age_ad/code/mg3_eval.py (logic unchanged; paths only). Output root
data/processed/s3_kanade/ (env var S3_KANADE_DIR overrides). Usage (tools/kanade-env):
  python script/s3_1_2_sanity_check.py <run> [<run> ...]      -> runs/<run>/eval/, runs/eval_compare.csv

Per run (runs/<run>/result.h5ad), written to runs/<run>/eval/:
  block_activity.csv    per latent block: posterior-mean SD per dimension, number of active dims (SD > 0.1)
  variance_decomposition.csv  per layer: within- and between-sample variance (summed over HVGs), ratio to R0
  numeric.json          cell order = input h5ad order; expm1(model layers) rows sum to 1e4; raw_logcp10k_hvg rows sum
                        to 1e4 (cells with HVG counts); R0 vs raw per-cell Spearman over genes (median)
  predictors.csv        each supervised latent block -> its own target, linear probe fit on train cells, scored on
                        val cells (balanced accuracy for Model / scsn, R^2 for age_z / tissue_z)
  leakage.csv           latent blocks (Model, age_z, tissue_z, sex_z, scsn, unsupervised, batch, bio = Model+age+tissue+unsup)
                        and raw PCA: scsn probe (balanced acc, train->val), kNN (k=15) same-sample / same-GSE fraction
                        divided by its random expectation (sum p_i^2)
  markers.csv           a priori microglia marker list (homeostatic / activation / IFN / proliferation, those among
                        the HVGs): per-sample mean of raw_logcp10k_hvg vs R0 / R2 -> Pearson r across samples,
                        SD ratio (R2 / raw across samples), mean ratio
  ieg.json              mean log CP10K of the immediate-early / dissociation genes (IEG) per layer, all / sc / sn cells
  genewise.csv          all HVGs: across-sample Pearson r raw vs R2 pseudobulk mean and SD ratio
  within_study_ad.csv   main adoption criterion (user 2026-10-19): within-study AD - WT difference. Stratum = GSE x
                        Tissue x age_weeks x scsn with >= 1 AD and >= 1 WT sample; per layer (raw + model layers)
                        Delta_g = mean over AD samples - mean over WT samples of the per-sample mean of the layer
                        (log CP10K, HVGs). Per stratum: Pearson r of Delta_layer vs Delta_raw (and vs Delta_R0) over
                        all HVGs, OLS slope Delta_layer ~ Delta_ref (through the origin) over all HVGs and over the
                        a priori marker list (MARKERS). Slopes vs raw are attenuated by raw sampling noise equally for
                        every layer; slopes vs R0 (model reconstruction) are not, so they measure the shrinkage caused
                        by the removal itself.
  within_study_age.csv  same for the within-study age slope: stratum = GSE x Tissue x scsn x Model with >= 3 distinct
                        ages; per gene OLS slope of the per-sample mean on log2(age_weeks)
  fig/loss.png, fig/markers.png
eval_compare.csv (runs/) stacks the main numbers of every evaluated run.
Model layers = those of R0, R1, R2, R2sn, R2sc present in result.h5ad (current s3_1_1: R0, R2 with R2 = batch -> 0,
scsn -> cell-fraction-weighted sc/sn mean latent, sex -> midpoint).
Env: tools/kanade-env
"""
import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.metrics import balanced_accuracy_score, r2_score
from sklearn.neighbors import NearestNeighbors
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("S3_KANADE_DIR", REPO / "data/processed/s3_kanade"))
RUNS = BASE / "runs"
K = 15
MARKERS = {
    "homeostatic": ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Csf1r", "Hexb", "Fcrls", "Siglech", "Gpr34", "Selplg"],
    "activation": ["Apoe", "Cst7", "Lpl", "Itgax", "Clec7a", "Spp1", "Cd9", "Trem2", "Tyrobp", "Axl", "Ccl3", "Cd74"],
    "ifn": ["Ifit3", "Ifitm3", "Isg15", "Irf7"],
    "proliferation": ["Mki67", "Top2a"],
}
# dissociation-induced immediate-early / stress genes (ex vivo activation of sc microglia)
IEG = ["Fos", "Fosb", "Jun", "Junb", "Egr1", "Atf3", "Dusp1", "Hspa1a", "Hspa1b", "Ier2", "Klf2", "Klf4", "Nr4a1",
       "Zfp36", "Rhob"]
MODEL_LAYERS = ["R0", "R1", "R2", "R2sn", "R2sc"]  # evaluated when present (current s3_1_1 writes R0 / R2 only)
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e5e5e5"
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def model_layers(r):
    return [x for x in MODEL_LAYERS if x in r.layers]


def dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def knn_idx(X):
    nn = NearestNeighbors(n_neighbors=K + 1).fit(X)
    return nn.kneighbors(X, return_distance=False)[:, 1:]


def same_frac(idx, labels):
    lab = np.asarray(labels)
    f = (lab[idx] == lab[:, None]).mean()
    p = pd.Series(lab).value_counts(normalize=True).to_numpy()
    return float(f), float(f / (p ** 2).sum())


def probe_cls(X, y, tr):
    m = LogisticRegression(max_iter=2000, class_weight="balanced").fit(X[tr], y[tr])
    return float(balanced_accuracy_score(y[~tr], m.predict(X[~tr])))


def probe_reg(X, y, tr):
    m = LinearRegression().fit(X[tr], y[tr])
    return float(r2_score(y[~tr], m.predict(X[~tr])))


def _origin_slope(y, x):
    d = float((x * x).sum())
    return float((x * y).sum() / d) if d > 0 else np.nan


def _corr(y, x):
    return float(np.corrcoef(x, y)[0, 1]) if x.std() > 0 and y.std() > 0 else np.nan


def _compare(eff, strata_meta, genes, out_csv, prefix, layers):
    """eff: layer -> (n_strata x genes) effect matrix. Writes per-stratum rows, returns summary dict."""
    mk = np.isin(genes, [g for gl in MARKERS.values() for g in gl])
    rows = []
    for i, meta in enumerate(strata_meta):
        for L in layers:
            row = dict(meta, layer=L)
            for ref in ["raw", "R0"]:
                y, x = eff[L][i], eff[ref][i]
                row[f"r_vs_{ref}"] = _corr(y, x)
                row[f"slope_vs_{ref}"] = _origin_slope(y, x)
                row[f"slope_vs_{ref}_markers"] = _origin_slope(y[mk], x[mk])
            if "Apoe" in genes:
                row["Apoe"] = float(eff[L][i][list(genes).index("Apoe")])
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    summ = {f"{prefix}_n_strata": len(strata_meta),
            f"{prefix}_n_GSE": len({m["GSE"] for m in strata_meta})}
    if not len(df):
        return summ
    for L in layers:
        x = df[df.layer == L]
        for c in ["r_vs_raw", "slope_vs_raw", "slope_vs_raw_markers", "r_vs_R0", "slope_vs_R0", "slope_vs_R0_markers"]:
            if c.split("_vs_")[1].split("_")[0] == L:  # self-comparison
                continue
            summ[f"{prefix}_{L}_{c}_median"] = float(x[c].median())
    return summ


def within_study(r, out):
    """Within-study AD - WT difference and within-study age slope, per layer (see module docstring)."""
    o = r.obs
    layers = ["raw"] + model_layers(r)
    smp = o["sample"].astype(str).values
    G = pd.get_dummies(smp).astype(float)
    W = sp.csr_matrix(G.to_numpy() / G.to_numpy().sum(0)).T
    pb = {L: dense(W @ (r.layers["raw_logcp10k_hvg"] if L == "raw" else r.layers[L])).astype(np.float64)
          for L in layers}
    meta = (o[["sample", "GSE", "Tissue", "age_weeks", "scsn", "Model"]].astype(str)
            .drop_duplicates("sample").set_index("sample").loc[G.columns])
    meta["age_weeks"] = meta.age_weeks.astype(float)
    genes = np.asarray(r.var_names)
    summ = {}

    # AD - WT within GSE x Tissue x age x scsn
    eff, sm = {L: [] for L in layers}, []
    for key, g in meta.groupby(["GSE", "Tissue", "age_weeks", "scsn"]):
        ad_i = np.flatnonzero(meta.index.isin(g.index[g.Model == "AD"]))
        wt_i = np.flatnonzero(meta.index.isin(g.index[g.Model == "WT"]))
        if len(ad_i) == 0 or len(wt_i) == 0:
            continue
        sm.append({"GSE": key[0], "Tissue": key[1], "age_weeks": key[2], "scsn": key[3],
                   "n_AD": len(ad_i), "n_WT": len(wt_i)})
        for L in layers:
            eff[L].append(pb[L][ad_i].mean(0) - pb[L][wt_i].mean(0))
    eff = {L: np.array(v) for L, v in eff.items()}
    summ.update(_compare(eff, sm, genes, out / "within_study_ad.csv", "wsAD", layers))

    # age slope within GSE x Tissue x scsn x Model (>= 3 distinct ages)
    eff, sm = {L: [] for L in layers}, []
    for key, g in meta.groupby(["GSE", "Tissue", "scsn", "Model"]):
        if g.age_weeks.nunique() < 3:
            continue
        idx = np.flatnonzero(meta.index.isin(g.index))
        x = np.log2(meta.age_weeks.values[idx])
        x = x - x.mean()
        sm.append({"GSE": key[0], "Tissue": key[1], "scsn": key[2], "Model": key[3], "n_samples": len(idx),
                   "n_ages": int(g.age_weeks.nunique())})
        for L in layers:
            y = pb[L][idx]
            eff[L].append((x[:, None] * (y - y.mean(0))).sum(0) / (x * x).sum())
    eff = {L: np.array(v) for L, v in eff.items()}
    summ.update(_compare(eff, sm, genes, out / "within_study_age.csv", "wsAge", layers))
    return summ


def evaluate(run):
    d = RUNS / run
    out = d / "eval"
    (out / "fig").mkdir(parents=True, exist_ok=True)
    man = json.loads((d / "model_manifest.json").read_text())
    r = ad.read_h5ad(d / "result.h5ad")
    o = r.obs
    tr = (o.split.astype(str) == "train").values
    dims = json.loads(r.uns["kanade_dims"])
    Z = r.obsm["Z_mu"]
    summary = {"run": run, "unsup_dim": man["unsupervised_dim"], "epoch_used": man["epoch_used"],
               "epochs_run": man["epochs_run"], "best_val_criterion": man["best_val_criterion"]}

    # numeric checks
    src = ad.read_h5ad(REPO / man["input"]["h5ad"], backed="r")
    num = {"cell_order_matches_input": bool((src.obs_names == r.obs_names).all())}
    rng = np.random.default_rng(0)
    pick = np.sort(rng.choice(r.n_obs, min(2000, r.n_obs), replace=False))
    for L in model_layers(r):
        s = np.expm1(r.layers[L][pick].astype(np.float64)).sum(1)
        num[f"{L}_rowsum_maxabsdev_from_1e4"] = float(np.abs(s - 1e4).max())
    raw = dense(r.layers["raw_logcp10k_hvg"][pick]).astype(np.float64)
    s = np.expm1(raw).sum(1)
    num["raw_rowsum_maxabsdev_from_1e4_nonzero"] = float(np.abs(s[s > 0] - 1e4).max())
    num["R0_vs_raw_cell_spearman_median"] = float(np.median([spearmanr(raw[i], r.layers["R0"][pick[i]]).statistic
                                                            for i in range(0, len(pick), 4)]))
    (out / "numeric.json").write_text(json.dumps(num, indent=1))
    summary.update(num)

    # predictors on their own block
    targets = {"Model": ("c", o.Model.astype(str).values), "age_z": ("r", o.age_z.values),
               "tissue_z": ("r", o.tissue_z.values), "scsn": ("c", o.scsn.astype(str).values)}
    if "sex_z" in dims:
        targets["sex_z"] = ("r", o.sex_z.values)
    pr = []
    for k, (t, y) in targets.items():
        X = Z[:, slice(*dims[k])]
        v = probe_cls(X, y, tr) if t == "c" else probe_reg(X, y, tr)
        pr.append({"block": k, "target": k, "metric": "balanced_acc" if t == "c" else "R2", "val": v})
        summary[f"pred_{k}"] = v
    pd.DataFrame(pr).to_csv(out / "predictors.csv", index=False)

    # latent block activity (posterior-mean SD per dimension; active = SD > 0.1)
    act = []
    for k, (i0, i1) in dims.items():
        sd = Z[:, i0:i1].std(0)
        act.append({"block": k, "dim": i1 - i0, "n_active_sd_gt_0.1": int((sd > 0.1).sum()),
                    "sd_per_dim": ";".join(f"{x:.3f}" for x in sd)})
        summary[f"active_{k}"] = int((sd > 0.1).sum())
    pd.DataFrame(act).to_csv(out / "block_activity.csv", index=False)

    # within- / between-sample variance of each expression layer (sum over HVGs, per cell)
    codes = pd.factorize(o["sample"].astype(str))[0]
    vd = []
    for L in ["raw_logcp10k_hvg"] + model_layers(r):
        x = dense(r.layers[L]).astype(np.float64)
        m = pd.DataFrame(x).groupby(codes).transform("mean").to_numpy()
        vd.append({"layer": L, "within_sample_var": float(((x - m) ** 2).sum() / len(x)),
                   "between_sample_var": float(((m - m.mean(0)) ** 2).sum() / len(x))})
    vd = pd.DataFrame(vd)
    vd["within_over_R0"] = vd.within_sample_var / vd.set_index("layer").at["R0", "within_sample_var"]
    vd["between_over_R0"] = vd.between_sample_var / vd.set_index("layer").at["R0", "between_sample_var"]
    vd.to_csv(out / "variance_decomposition.csv", index=False)
    for _, x in vd.iterrows():
        if x.layer in model_layers(r) and x.layer != "R0":
            summary[f"{x.layer}_within_over_R0"] = x.within_over_R0
            summary[f"{x.layer}_between_over_R0"] = x.between_over_R0

    # leakage
    raw_all = r.layers["raw_logcp10k_hvg"]
    pca_raw = PCA(30, random_state=0).fit_transform(dense(raw_all))
    blocks = {k: Z[:, slice(*dims[k])] for k in ["Model", "age_z", "tissue_z", "sex_z", "scsn", "unsupervised_dim",
                                                 "batch_effect"] if k in dims}
    blocks["bio"] = np.hstack([blocks[k] for k in ["Model", "age_z", "tissue_z", "unsupervised_dim"]])
    blocks["raw_pca30"] = pca_raw
    lk = []
    for k, X in blocks.items():
        idx = knn_idx(X)
        row = {"block": k, "dim": X.shape[1], "scsn_probe_bal_acc": probe_cls(X, o.scsn.astype(str).values, tr)}
        for lab in ["sample", "GSE"]:
            f, ratio = same_frac(idx, o[lab].astype(str).values)
            row[f"knn_same_{lab}"], row[f"knn_same_{lab}_over_random"] = f, ratio
        lk.append(row)
    lk = pd.DataFrame(lk)
    lk.to_csv(out / "leakage.csv", index=False)
    for _, x in lk.iterrows():
        if x.block in ("unsupervised_dim", "bio"):
            summary[f"leak_{x.block}_scsn_acc"] = x.scsn_probe_bal_acc
            summary[f"leak_{x.block}_sample_over_random"] = x.knn_same_sample_over_random

    # marker retention / smoothing (sample-level means)
    smp = o["sample"].astype(str).values
    G = pd.get_dummies(smp).astype(float)
    W = sp.csr_matrix(G.to_numpy() / G.to_numpy().sum(0)).T  # samples x cells, row = mean weights
    pb = {"raw": dense(W @ raw_all).astype(np.float64)}
    for L in model_layers(r):
        pb[L] = dense(W @ r.layers[L]).astype(np.float64)
    genes = r.var_names
    mk = []
    for grp, gl in MARKERS.items():
        for g in gl:
            if g not in genes:
                continue
            j = genes.get_loc(g)
            row = {"group": grp, "gene": g, "raw_mean": pb["raw"][:, j].mean()}
            for L in model_layers(r):
                row[f"{L}_r_vs_raw"] = float(np.corrcoef(pb["raw"][:, j], pb[L][:, j])[0, 1])
                row[f"{L}_sd_ratio"] = float(pb[L][:, j].std() / pb["raw"][:, j].std())
                row[f"{L}_mean_ratio"] = float(pb[L][:, j].mean() / pb["raw"][:, j].mean())
            mk.append(row)
    mk = pd.DataFrame(mk)
    mk.to_csv(out / "markers.csv", index=False)
    summary["markers_R2_r_median"] = float(mk.R2_r_vs_raw.median())
    summary["markers_R2_sd_ratio_median"] = float(mk.R2_sd_ratio.median())
    for L in ["R2sn", "R2sc"]:
        if f"{L}_r_vs_raw" in mk:
            summary[f"markers_{L}_r_median"] = float(mk[f"{L}_r_vs_raw"].median())
            summary[f"markers_{L}_sd_ratio_median"] = float(mk[f"{L}_sd_ratio"].median())
    # dissociation-induced immediate-early genes (sc >> sn in raw): mean log CP10K of the set per layer
    ig = [g for g in IEG if g in genes]
    jj = [genes.get_loc(g) for g in ig]
    sc_ = (o.scsn.astype(str) == "sc").values
    ieg = {"genes": ig}
    for L in ["raw"] + model_layers(r):
        x = dense((raw_all if L == "raw" else r.layers[L])[:, jj]).astype(np.float64).mean(1)
        ieg[L] = {"all": float(x.mean()), "sc": float(x[sc_].mean()), "sn": float(x[~sc_].mean())}
        summary[f"ieg_{L}_mean"] = ieg[L]["all"]
    (out / "ieg.json").write_text(json.dumps(ieg, indent=1))
    rs = [np.corrcoef(pb["raw"][:, j], pb["R2"][:, j])[0, 1] if pb["raw"][:, j].std() > 0 else np.nan
          for j in range(len(genes))]
    gw = pd.DataFrame({"gene": genes, "raw_mean": pb["raw"].mean(0), "R2_r_vs_raw": rs,
                       "R2_sd_ratio": pb["R2"].std(0) / np.where(pb["raw"].std(0) > 0, pb["raw"].std(0), np.nan)})
    gw.to_csv(out / "genewise.csv", index=False)
    summary["genewise_R2_r_median"] = float(gw.R2_r_vs_raw.median())
    summary["genewise_R2_sd_ratio_median"] = float(gw.R2_sd_ratio.median())

    summary.update(within_study(r, out))

    # figures
    h = pd.read_csv(d / "loss_history.csv")
    fig, axes = plt.subplots(1, 4, figsize=(14, 3))
    for ax, c in zip(axes, ["recon", "kl", "pred", "batch"]):
        ax.plot(h.epoch, h[f"train_{c}"], color=SLOTS[0], lw=2, label="train")
        ax.plot(h.epoch, h[f"val_{c}"], color=SLOTS[1], lw=2, label="val")
        ax.axvline(man["epoch_used"], color=MUTED, lw=1, ls="--")
        ax.set_title(c, fontsize=10)
        ax.grid(color=GRID)
        for s_ in ["top", "right"]:
            ax.spines[s_].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle(f"{run}: loss per cell (dashed = epoch used)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig/loss.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 3.5))
    x = np.arange(len(mk))
    ax.bar(x - .2, mk.R0_r_vs_raw, .38, color=SLOTS[0], label="R0 (no removal)")
    ax.bar(x + .2, mk.R2_r_vs_raw, .38, color=SLOTS[1], label="R2 (batch + sc/sn removed)")
    ax.set_xticks(x, mk.gene, rotation=60, fontsize=8)
    ax.set_ylabel("Pearson r with raw\n(sample means)", fontsize=9)
    ax.set_ylim(min(0, mk[["R0_r_vs_raw", "R2_r_vs_raw"]].min().min()), 1)
    ax.grid(axis="y", color=GRID)
    for s_ in ["top", "right"]:
        ax.spines[s_].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    ax.set_title(f"{run}: marker agreement with raw log CP10K across samples", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig/markers.png", dpi=130)
    plt.close(fig)
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    return summary


def within_only(run):
    out = RUNS / run / "eval"
    summary = json.loads((out / "summary.json").read_text())
    summary.update(within_study(ad.read_h5ad(RUNS / run / "result.h5ad"), out))
    (out / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    return summary


def main():
    p = argparse.ArgumentParser()
    p.add_argument("runs", nargs="+")
    p.add_argument("--within-only", action="store_true",
                   help="only (re)compute within_study_*.csv and merge into the run's existing summary.json")
    a = p.parse_args()
    rows = [within_only(x) if a.within_only else evaluate(x) for x in a.runs]
    cmp_path = RUNS / "eval_compare.csv"
    new = pd.DataFrame(rows)
    if cmp_path.exists():
        old = pd.read_csv(cmp_path)
        new = pd.concat([old[~old.run.isin(new.run)], new], ignore_index=True)
    new.to_csv(cmp_path, index=False)
    print(new.T.to_string())


if __name__ == "__main__":
    main()
