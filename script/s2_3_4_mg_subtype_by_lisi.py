"""Microglia: are the cells that sit away from the other Model (low per-cell Model LISI in the mg-only scVI of
s2_3_3) DAM-like, or another Green et al. 2024 subtype? And is that driven by a few GSEs / samples or by genotype?

Reverse view of test/scVI/code/mg_dam_check.py (x = DAM decile, y = mixing): here x = decile of the per-cell Model
LISI, computed separately within WT cells and within AD cells (decile 1 = lowest LISI = neighbourhood almost only
the cell's own Model), y = Green 2024 microglia subtype scores. For AD cells, decile 1 = "far from WT"; for WT
cells, decile 1 = "far from AD" (is Homeostatic highest there?).

Inputs (read-only):
  data/processed/s2_ddqc_scrublet_CMA/s2_3_3_scVI_only/mg/counts.h5ad             raw counts, mg cache (500/sample)
  .../mg/<run>/lisi_per_cell.csv  column lisi_class_all_scvi_class_Model          per-cell Model LISI (s2_3_3)
  .../mg/<run>/umap.csv                                                           cell metadata (+ Age_std)
  data/original/0_green_GS_2024_glial_subtype.csv  Celltype == "Microglial cells"  geneSymbolmore1 = up,
                                                                                   geneSymbolmore2 = down markers
                                                                                   (listed in marker_audit.csv,
                                                                                   not used in the score)
  data/original/6_metadata_261003.csv              Generalized_genotype_std by GSM
  AD_GROUP below (user table 2026-10-19); an AD genotype missing from it -> "unmapped"

Scores per cell: log1p(CP10k) (library = all genes of the cache); raw score = mean(up genes present); down genes
are left out so that every subtype is scored the same way (only DAM1 has down genes). Centred on the WT median of the cell's GSE (GSEs with >= --min-wt-ref WT cells), otherwise on the
WT median of the same scsn; then divided by the SD of the centred score over all WT cells -> z (WT-relative units,
comparable across subtypes). Dominant subtype = argmax z over subtypes; "none" if the max z < --dominant-min.
Ties in LISI (e.g. many cells at exactly 1) are broken at random (rng = default_rng(seed)) before the deciles.

Analyses (all cells of one Model at a time):
  A decile curves      mean z by LISI decile x subtype; sensitivity: (i) leave-one-GSE-out (deciles recomputed,
                       min / max over the left-out GSEs), (ii) only GSEs with both WT and AD mg cells, (iii) deciles
                       computed within each GSE (GSE x Model with >= --min-gse-cells cells) then pooled, (iv) only
                       Age_std Adolescent..Aged (AD has ~no Embryonic / Postnatal microglia; LISI itself is not
                       recomputed, so the neighbourhoods still contain the young WT cells)
  B composition        dominant-subtype fraction by decile
  C concentration      per decile: n GSE, n sample, top GSE and its share, inverse Simpson of GSE / sample; per GSE:
                       share of its cells in decile 1 (expected 0.1); Age_std / scsn / Mesoregion / Sex by decile
  D per-sample rho     Spearman(LISI, z) within each sample (>= --min-cells cells); summarised by Model, AD_group,
                       genotype, GSE. Test unit = GSE (median of its samples' rho), Wilcoxon vs 0, so cells and
                       samples of one study are not counted as independent
  E genotype           AD cells: mean z by pooled-AD decile and by within-AD_group decile, per AD_group / genotype
Genotype and AD_group are confounded with GSE (most GSEs carry one AD genotype); D reports n_GSE for every group.

Output: data/processed/s2_ddqc_scrublet_CMA/s2_3_4_mg_subtype_by_lisi/<run>/ (+ fig/), summary copy
data/figure/s2_3_4_decile_summary.csv. An existing output is never overwritten without --overwrite.
Figure data (subtypes with >= --min-markers up genes in the cache only; rebuilt from the run outputs, so
--figure-data-only re-creates them without re-running the analysis):
  data/figure/s2_3_4_umap_dominant.csv      --umap-n WT + --umap-n AD cells (uniform random, seed), scVI UMAP,
                                            dominant = argmax z over these subtypes (no threshold; z_max kept)
  data/figure/s2_3_4_umap_marker_expression.csv.gz  ALL microglia, one row/cell: metadata, scVI UMAP,
                                            and expr_<gene> = log1p(CP10k) for every UP marker used for subtype
                                            scoring (union across subtypes; DOWN genes are not used in scoring).
                                            Library size is calculated over ALL genes in counts.h5ad, matching scores.
  data/figure/s2_3_4_sample_rho.csv         per-sample (GSM_k) Spearman rho, long format (fig 5, all these subtypes)
  data/figure/s2_3_4_sample_rho_summary.csv by Model / AD_group, GSE = test unit (as D_sample_rho_summary.csv)
  data/figure/s2_3_4_decile_lines.csv       A_decile_curves.csv rows of these subtypes (fig 2)
  data/figure/s2_3_4_dominant_composition.csv  dominant-subtype counts / fractions by Model x decile (fig 3; dominant
                                            over ALL subtypes as in the figure, plot_category = top 7 / other / none)
  data/figure/s2_3_4_dominant_composition_by_sample.csv  same per sample (GSM_k) x decile: raw proportion of each
                                            dominant label among the sample's cells in that decile (zeros kept)
Environment: /data01/iharuto/miniconda3/envs/cell-io-venv
Usage: python script/s2_3_4_mg_subtype_by_lisi.py [--run hvg1000_latent30_seed0]
Export only the cell x UMAP x marker-expression CSV from an existing run:
       python script/s2_3_4_mg_subtype_by_lisi.py --marker-expression-only
"""

import argparse
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s2_3_2_lisi as s32  # noqa: E402

REPO = s32.REPO
MG = REPO / "data/processed/s2_ddqc_scrublet_CMA/s2_3_3_scVI_only/mg"
GREEN = REPO / "data/original/0_green_GS_2024_glial_subtype.csv"
META = REPO / "data/original/6_metadata_261003.csv"
OUT_ROOT = REPO / "data/processed/s2_ddqc_scrublet_CMA/s2_3_4_mg_subtype_by_lisi"
FIG_CSV = REPO / "data/figure/s2_3_4_decile_summary.csv"
FIG_DIR = REPO / "data/figure"
LISI_COL = "lisi_class_all_scvi_class_Model"
MODELS = ["WT", "AD"]
COL_MODEL = {"WT": "#2a78d6", "AD": "#eb6834"}
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
GRAY, LIGHT_GRAY = "#8c8c8c", "#cfcfcf"

AD_GROUP = {
    "5xFAD": "Amyloid", "APP": "Amyloid", "APP;PS1": "Amyloid", "APP;PS1_KI": "Amyloid", "APP;PS1dE9": "Amyloid",
    "APP23": "Amyloid", "AppNL-G-F": "Amyloid", "APPPS1-21": "Amyloid", "J20": "Amyloid", "PS2;APP": "Amyloid",
    "MAPT_P301L": "Tau", "MAPT_P301S": "Tau", "PS19": "Tau",
    "3xTgAD": "Amyloid + Tau", "5xFAD;PS19": "Amyloid + Tau", "AppNL-G-F;MAPT_KI": "Amyloid + Tau",
    "hTau;APPNL-G-F": "Amyloid + Tau", "PS2;APP;MAPT_P301L": "Amyloid + Tau", "TauPS2APP": "Amyloid + Tau",
    "APP;APOE3_KI": "Amyloid + risk modifier", "APP;APOE4_KI": "Amyloid + risk modifier",
    "J20;APOE4_KI": "Amyloid + risk modifier",
    "MAPT_P301S;APOE3_KI": "Tau + risk modifier", "MAPT_P301S;APOE4_KI": "Tau + risk modifier",
    "MAPT_P301S;hTREM2_R47H_KI": "Tau + risk modifier", "P301S;APOE4_KI": "Tau + risk modifier",
    "APOE4_KI": "Risk-factor only", "hTREM2_R47H_KI": "Risk-factor only",
    "WT": "Treatment-induced",
}
GROUP_ORDER = ["WT", "Amyloid", "Tau", "Amyloid + Tau", "Amyloid + risk modifier", "Tau + risk modifier",
               "Risk-factor only", "Treatment-induced", "unmapped"]
KEY_SUBTYPES = ["Homeostatic", "DAM1", "DAM2"]
# Age_std categories that hold AD microglia (AD has ~no Embryonic / Postnatal cells; Unknown left out)
AGE_OVERLAP = ["Adolescent", "Adult", "Middle aged", "Aged"]


# ------------------------------------------------------------------------------------------------------ inputs
def markers(var_names):
    g = pd.read_csv(GREEN, encoding="utf-8-sig", dtype=str)
    g = g[g.Celltype == "Microglial cells"]
    split = (lambda s: list(dict.fromkeys(x.strip() for x in s.split(",") if x.strip())) if isinstance(s, str) else [])
    sets, audit = {}, []
    vs = set(var_names)
    for _, r in g.iterrows():
        up, down = split(r.geneSymbolmore1), split(r.geneSymbolmore2)
        sets[r.Subtype] = ([x for x in up if x in vs], [x for x in down if x in vs])
        audit.append({"subtype": r.Subtype, "n_up": len(up), "n_up_present": len(sets[r.Subtype][0]),
                      "n_down": len(down), "n_down_present": len(sets[r.Subtype][1]),
                      "up_present": ",".join(sets[r.Subtype][0]), "down_present": ",".join(sets[r.Subtype][1]),
                      "missing": ",".join(x for x in up + down if x not in vs)})
    audit = pd.DataFrame(audit)
    empty = audit.subtype[audit.n_up_present == 0].tolist()
    if empty:
        sys.exit(f"subtypes without any up gene in the cache: {empty}")
    return sets, audit


def load(a):
    import anndata as ad
    t0 = time.time()
    run = MG / a.run
    meta = pd.read_csv(run / "umap.csv", dtype=str, keep_default_na=False, index_col="cell_id",
                       usecols=["cell_id", "sample", "GSM", "GSE", "cell_type", "scsn", "Mesoregion", "Sex", "Model",
                                "Age", "Age_std"])
    lisi = pd.read_csv(run / "lisi_per_cell.csv", usecols=["cell_id", LISI_COL], index_col="cell_id")[LISI_COL]
    if not lisi.index.equals(meta.index):
        sys.exit("lisi_per_cell.csv and umap.csv cell order differ")
    adata = ad.read_h5ad(MG / "counts.h5ad")
    if not adata.obs_names.equals(meta.index):
        sys.exit("counts.h5ad and umap.csv cell order differ")
    if set(meta.cell_type) != {"microglial cell"}:
        sys.exit(f"unexpected cell types: {meta.cell_type.value_counts().to_dict()}")
    sets, audit = markers(adata.var_names)
    genes = sorted({x for up, _ in sets.values() for x in up})
    lib = np.asarray(adata.X.sum(1)).ravel()
    X = adata[:, genes].X.toarray()
    del adata
    obs = meta.copy()
    obs["lisi"] = lisi.to_numpy()
    obs["lib"] = lib
    g = pd.read_csv(META, usecols=["GSM", "Generalized_genotype_std"], dtype=str).drop_duplicates()
    if g.GSM.duplicated().any():
        sys.exit("metadata: GSM with more than one genotype")
    obs = obs.reset_index().merge(g, on="GSM", how="left", validate="m:1").set_index("cell_id")
    obs["genotype"] = np.where(obs.Model == "WT", "WT", obs.Generalized_genotype_std.fillna("NA"))
    obs["AD_group"] = np.where(obs.Model == "WT", "WT", obs.genotype.map(AD_GROUP).fillna("unmapped"))
    print(f"{len(obs)} microglia, {len(genes)} marker genes in cache ({time.time() - t0:.0f}s)", flush=True)
    return obs, pd.DataFrame(X, columns=genes, index=obs.index), sets, audit


def score(obs, X, sets, a):
    logn = np.log1p(X.to_numpy() / obs.lib.to_numpy()[:, None] * 1e4)
    logn = pd.DataFrame(logn, columns=X.columns, index=X.index)
    wt = (obs.Model == "WT").to_numpy()
    n_wt_gse = obs[wt].groupby("GSE").size()
    ref_gse = n_wt_gse[n_wt_gse >= a.min_wt_ref].index
    use_gse = obs.GSE.isin(ref_gse).to_numpy()
    raw, z = {}, {}
    for s, (up, _) in sets.items():
        r = logn[up].mean(1)
        raw[s] = r
        med_gse = r[wt].groupby(obs.GSE[wt]).median()
        med_scsn = r[wt].groupby(obs.scsn[wt]).median()
        ref = np.where(use_gse, obs.GSE.map(med_gse), obs.scsn.map(med_scsn))
        c = r.to_numpy() - ref
        z[s] = c / np.std(c[wt])
    Z = pd.DataFrame(z, index=obs.index)
    centring = {"n_GSE_ref_own_WT": int(len(ref_gse)), "n_cells_ref_own_GSE": int(use_gse.sum()),
                "n_cells_ref_scsn_WT": int((~use_gse).sum())}
    return Z, pd.DataFrame(raw, index=obs.index), centring


# ---------------------------------------------------------------------------------------------------- analysis
def deciles(v, rng):
    """1..10 by rank of v; ties broken at random."""
    o = np.lexsort((rng.random(len(v)), v))
    d = np.empty(len(v), int)
    d[o] = np.arange(len(v)) * 10 // len(v) + 1
    return d


def add_deciles(obs, a):
    obs["decile"] = 0
    obs["decile_withinGSE"] = 0
    for i, m in enumerate(MODELS):
        rows = np.where(obs.Model == m)[0]
        obs.iloc[rows, obs.columns.get_loc("decile")] = deciles(obs.lisi.to_numpy()[rows],
                                                                np.random.default_rng([a.seed, i]))
        for j, (g, d) in enumerate(obs.iloc[rows].groupby("GSE")):
            if len(d) >= a.min_gse_cells:
                r = obs.index.get_indexer(d.index)
                obs.iloc[r, obs.columns.get_loc("decile_withinGSE")] = deciles(
                    d.lisi.to_numpy(), np.random.default_rng([a.seed, i, j]))
    return obs


def decile_curves(obs, Z, a):
    subs = list(Z.columns)
    both = obs.groupby("GSE").Model.nunique()
    both = set(both[both == 2].index)
    rows = []
    for i, m in enumerate(MODELS):
        o, z = obs[obs.Model == m], Z[obs.Model == m]
        base = z.groupby(o.decile).mean()
        med = z.groupby(o.decile).median()
        wg = z[o.decile_withinGSE > 0].groupby(o.decile_withinGSE[o.decile_withinGSE > 0]).mean()
        sel = o.GSE.isin(both).to_numpy()
        d_both = deciles(o.lisi.to_numpy()[sel], np.random.default_rng([a.seed, i, 99]))
        bo = z[sel].groupby(d_both).mean()
        sa = o.Age_std.isin(AGE_OVERLAP).to_numpy()
        d_age = deciles(o.lisi.to_numpy()[sa], np.random.default_rng([a.seed, i, 98]))
        ao = z[sa].groupby(d_age).mean()
        loo = []
        for j, g in enumerate(sorted(o.GSE.unique())):
            k = (o.GSE != g).to_numpy()
            dd = deciles(o.lisi.to_numpy()[k], np.random.default_rng([a.seed, i, 1000 + j]))
            loo.append(z[k].groupby(dd).mean().to_numpy())
        loo = np.stack(loo)
        n = o.groupby("decile").size()
        lisi_med = o.groupby("decile").lisi.median()
        for dec in range(1, 11):
            for si, s in enumerate(subs):
                rows.append({"Model": m, "decile": dec, "subtype": s, "n_cells": int(n[dec]),
                             "lisi_median": float(lisi_med[dec]), "z_mean": base.at[dec, s],
                             "z_median": med.at[dec, s], "z_mean_LOO_GSE_min": loo[:, dec - 1, si].min(),
                             "z_mean_LOO_GSE_max": loo[:, dec - 1, si].max(),
                             "z_mean_bothModel_GSEs": bo.at[dec, s], "z_mean_ageOverlap": ao.at[dec, s],
                             "z_mean_withinGSE_decile": wg.at[dec, s]})
    return pd.DataFrame(rows), {"n_GSE_both_models": len(both),
                                "n_GSE_per_model": obs.groupby("Model").GSE.nunique().to_dict()}


def composition(obs, Z, a):
    top = Z.idxmax(1).where(Z.max(1) >= a.dominant_min, "none")
    obs["dominant"] = top
    t = obs.groupby(["Model", "decile"]).dominant.value_counts(normalize=True).rename("frac").reset_index()
    return t


def strata_composition(obs):
    rows = []
    for col in ["Age_std", "scsn", "Mesoregion", "Sex"]:
        t = obs.groupby(["Model", "decile"])[col].value_counts(normalize=True).rename("frac").reset_index()
        rows.append(t.rename(columns={col: "value"}).assign(covariate=col))
    return pd.concat(rows)[["covariate", "Model", "decile", "value", "frac"]]


def inv_simpson(x):
    p = x.value_counts(normalize=True).to_numpy()
    return float(1 / (p ** 2).sum())


def concentration(obs):
    rows = []
    for m in MODELS:
        o = obs[obs.Model == m]
        for dec, d in [(0, o)] + list(o.groupby("decile")):
            vc = d.GSE.value_counts()
            rows.append({"Model": m, "decile": dec if dec else "all", "n_cells": len(d), "n_GSE": d.GSE.nunique(),
                         "n_sample": d["sample"].nunique(), "invSimpson_GSE": inv_simpson(d.GSE),
                         "invSimpson_sample": inv_simpson(d["sample"]), "top_GSE": vc.index[0],
                         "top_GSE_share": float(vc.iloc[0] / len(d)),
                         "top5_GSE_share": float(vc.iloc[:5].sum() / len(d))})
    conc = pd.DataFrame(rows)
    g = obs.groupby(["GSE", "Model"]).agg(
        n_cells=("lisi", "size"), n_sample=("sample", "nunique"), frac_decile1=("decile", lambda x: (x == 1).mean()),
        frac_decile10=("decile", lambda x: (x == 10).mean()), lisi_median=("lisi", "median"),
        genotypes=("genotype", lambda x: "+".join(sorted(set(x)))),
        AD_groups=("AD_group", lambda x: "+".join(sorted(set(x)))),
        scsn=("scsn", lambda x: "+".join(sorted(set(x)))),
        Mesoregion=("Mesoregion", lambda x: "+".join(sorted(set(x))))).reset_index()
    nm = obs.groupby("GSE").Model.nunique()
    g["GSE_has_both_models"] = g.GSE.map(nm == 2)
    return conc, g.sort_values(["Model", "frac_decile1"], ascending=[True, False])


def sample_rho(obs, Z, a):
    from scipy.stats import spearmanr, wilcoxon
    n = obs.groupby("sample").size()
    ok = n[n >= a.min_cells].index
    rows = []
    for smp, d in obs[obs["sample"].isin(ok)].groupby("sample"):
        z = Z.loc[d.index]
        r = {"sample": smp, "GSE": d.GSE.iat[0], "Model": d.Model.iat[0], "genotype": d.genotype.iat[0],
             "AD_group": d.AD_group.iat[0], "scsn": d.scsn.iat[0], "Mesoregion": d.Mesoregion.iat[0],
             "Age": d.Age.iat[0], "Age_std": d.Age_std.iat[0], "n_cells": len(d), "lisi_median": d.lisi.median()}
        for s in Z.columns:
            r[f"rho_{s}"] = spearmanr(d.lisi, z[s]).statistic if z[s].nunique() > 1 else np.nan
            r[f"z_mean_{s}"] = z[s].mean()
        rows.append(r)
    sr = pd.DataFrame(rows)
    summ = []
    for by in ["Model", "AD_group", "genotype"]:
        for key, d in sr.groupby(["Model", by] if by != "Model" else ["Model"]):
            key = key if isinstance(key, tuple) else (key,)
            for s in Z.columns:
                x = d[f"rho_{s}"].dropna()
                gx = d.groupby("GSE")[f"rho_{s}"].median().dropna()
                p = wilcoxon(gx).pvalue if len(gx) >= 6 and (gx != 0).any() else np.nan
                summ.append({"level": by, "Model": key[0], "group": key[-1], "subtype": s, "n_sample": len(x),
                             "n_GSE": len(gx), "rho_median_samples": x.median(), "frac_samples_rho_lt0": (x < 0).mean(),
                             "rho_median_GSE": gx.median(), "frac_GSE_rho_lt0": (gx < 0).mean(),
                             "wilcoxon_p_GSE_unit": p})
    per_gse = sr.groupby(["GSE", "Model"]).agg(
        n_sample=("sample", "size"), genotypes=("genotype", lambda x: "+".join(sorted(set(x)))),
        **{f"rho_median_{s}": (f"rho_{s}", "median") for s in Z.columns}).reset_index()
    return sr, pd.DataFrame(summ), per_gse


def genotype_curves(obs, Z, a):
    o, z = obs[obs.Model == "AD"], Z[obs.Model == "AD"]
    rows = []
    for level in ["AD_group", "genotype"]:
        for gi, (g, d) in enumerate(o.groupby(level)):
            zz = z.loc[d.index]
            within = deciles(d.lisi.to_numpy(), np.random.default_rng([a.seed, 7, gi, len(level)]))
            pooled_frac = d.decile.value_counts(normalize=True)
            for kind, dec in [("pooled_AD_decile", d.decile.to_numpy()), ("within_group_decile", within)]:
                m = zz.groupby(dec).mean()
                n = pd.Series(dec).value_counts()
                for dv in m.index:
                    for s in Z.columns:
                        rows.append({"level": level, "group": g, "decile_kind": kind, "decile": int(dv),
                                     "subtype": s, "z_mean": m.at[dv, s], "n_cells": int(n[dv]),
                                     "n_cells_group": len(d), "n_sample": d["sample"].nunique(),
                                     "n_GSE": d.GSE.nunique(),
                                     "frac_cells_in_pooled_decile": float(pooled_frac.get(dv, 0))
                                     if kind == "pooled_AD_decile" else np.nan})
    return pd.DataFrame(rows)


# -------------------------------------------------------------------------------------------------------- plots
def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)


def plots(fig_dir, curves, comp, conc, sr, gc, subs, strata):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    plt.rcParams.update({"font.size": 9})
    fig_dir.mkdir(parents=True, exist_ok=True)
    dec = np.arange(1, 11)
    cmap = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0f0f0", "#d6542a"])

    # 1 heatmap subtype x decile, WT | AD
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    M = {m: curves[curves.Model == m].pivot(index="subtype", columns="decile", values="z_mean").loc[subs]
         for m in MODELS}
    v = max(np.nanquantile(np.abs(x.to_numpy()), .99) for x in M.values())
    for ax, m in zip(axs, MODELS):
        im = ax.imshow(M[m].to_numpy(), cmap=cmap, vmin=-v, vmax=v, aspect="auto")
        for (i, j), x in np.ndenumerate(M[m].to_numpy()):
            ax.text(j, i, f"{x:.2f}", ha="center", va="center", fontsize=6.5, color="#222222")
        ax.set_xticks(range(10), dec)
        ax.set_yticks(range(len(subs)), subs)
        ax.set_xlabel(f"{m} cells: Model LISI decile (1 = only {m} neighbours)")
        ax.set_title(f"{m} microglia", fontsize=10)
    fig.colorbar(im, ax=axs, shrink=.7, label="mean subtype score (z, WT-centred per GSE)")
    fig.suptitle("Green 2024 microglia subtype scores by Model-mixing decile (mg-only scVI)", fontsize=11)
    fig.savefig(fig_dir / "1_decile_heatmap.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # 2 small multiples per subtype: pooled (LOO-GSE band), within-GSE deciles, both-Model GSEs
    nc = 4
    nr = int(np.ceil(len(subs) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.2 * nc, 2.5 * nr), sharex=True)
    for ax, s in zip(axs.ravel(), subs):
        for m in MODELS:
            d = curves[(curves.Model == m) & (curves.subtype == s)].sort_values("decile")
            ax.fill_between(d.decile, d.z_mean_LOO_GSE_min, d.z_mean_LOO_GSE_max, color=COL_MODEL[m], alpha=.18, lw=0)
            ax.plot(d.decile, d.z_mean, color=COL_MODEL[m], lw=2, marker="o", ms=3.5, label=f"{m} pooled deciles")
            ax.plot(d.decile, d.z_mean_withinGSE_decile, color=COL_MODEL[m], lw=1.2, ls="--",
                    label=f"{m} within-GSE deciles")
            ax.plot(d.decile, d.z_mean_bothModel_GSEs, color=COL_MODEL[m], lw=1.2, ls=":",
                    label=f"{m} WT+AD GSEs only")
            ax.plot(d.decile, d.z_mean_ageOverlap, color=COL_MODEL[m], lw=1.2, ls="-.",
                    label=f"{m} Adolescent-Aged only")
        ax.axhline(0, color=GRAY, lw=.8)
        ax.set_title(s, fontsize=9)
        ax.set_xticks(dec)
        style(ax)
    for ax in axs.ravel()[len(subs):]:
        ax.axis("off")
    h, l = axs.ravel()[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, frameon=False, fontsize=8)
    fig.supxlabel("Model LISI decile within the cell's Model (1 = only own-Model neighbours)", y=.06)
    fig.supylabel("mean z (band = leave-one-GSE-out range)")
    fig.tight_layout(rect=(0, .1, 1, 1))
    fig.savefig(fig_dir / "2_decile_lines_by_subtype.png", dpi=150)
    plt.close(fig)

    # 3 dominant subtype composition (top 7 by overall frequency, rest -> other)
    tot = comp[comp.dominant != "none"].groupby("dominant").frac.sum().sort_values(ascending=False)
    keep = list(tot.index[:7])
    c = comp.assign(cat=comp.dominant.where(comp.dominant.isin(keep + ["none"]), "other"))
    c = c.groupby(["Model", "decile", "cat"]).frac.sum().unstack(fill_value=0)
    cats = keep + ["other", "none"]
    c = c.reindex(columns=cats, fill_value=0)
    colors = SLOTS[:len(keep)] + [GRAY, LIGHT_GRAY]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, m in zip(axs, MODELS):
        d = c.loc[m]
        bottom = np.zeros(len(d))
        for k, col in zip(cats, colors):
            ax.bar(d.index, d[k], bottom=bottom, color=col, width=.8, edgecolor="white", lw=1, label=k)
            bottom += d[k].to_numpy()
        ax.set_xticks(dec)
        ax.set_title(f"{m} microglia", fontsize=10)
        ax.set_xlabel("Model LISI decile (1 = only own-Model neighbours)")
        style(ax)
    axs[0].set_ylabel("fraction of cells (dominant subtype)")
    axs[1].legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(fig_dir / "3_dominant_subtype_composition.png", dpi=150)
    plt.close(fig)

    # 4 concentration by decile
    cc = conc[conc.decile != "all"].copy()
    cc["decile"] = cc.decile.astype(int)
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
    for ax, col, lab in zip(axs, ["invSimpson_GSE", "invSimpson_sample", "top_GSE_share"],
                            ["effective n GSE (inverse Simpson)", "effective n sample (inverse Simpson)",
                             "share of the largest GSE"]):
        for m in MODELS:
            d = cc[cc.Model == m].sort_values("decile")
            ax.plot(d.decile, d[col], color=COL_MODEL[m], lw=2, marker="o", ms=3.5, label=m)
            allv = conc[(conc.Model == m) & (conc.decile == "all")][col].iat[0]
            ax.axhline(allv, color=COL_MODEL[m], lw=.8, ls="--")
        ax.set_ylabel(lab)
        ax.set_xticks(dec)
        ax.set_xlabel("Model LISI decile")
        style(ax)
    axs[0].legend(frameon=False)
    fig.suptitle("Are the low-LISI deciles carried by a few GSEs / samples? (dashed = all cells of the Model)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(fig_dir / "4_decile_GSE_concentration.png", dpi=150)
    plt.close(fig)

    # 5 per-sample rho by AD_group, key subtypes
    groups = [g for g in GROUP_ORDER if g in set(sr.AD_group)]
    fig, axs = plt.subplots(1, len(KEY_SUBTYPES), figsize=(4.2 * len(KEY_SUBTYPES), 4.2), sharey=True)
    rng = np.random.default_rng(0)
    for ax, s in zip(axs, KEY_SUBTYPES):
        for i, g in enumerate(groups):
            x = sr.loc[sr.AD_group == g, f"rho_{s}"].dropna()
            col = COL_MODEL["WT"] if g == "WT" else COL_MODEL["AD"]
            ax.scatter(x, i + rng.uniform(-.25, .25, len(x)), s=6, color=col, alpha=.35, lw=0)
            ax.plot([x.median()] * 2, [i - .35, i + .35], color="#222222", lw=2)
            ax.text(1.02, i, f"n={len(x)} / {sr.loc[sr.AD_group == g, 'GSE'].nunique()} GSE",
                    transform=ax.get_yaxis_transform(), fontsize=7, va="center", color="#555555")
        ax.axvline(0, color=GRAY, lw=.8)
        ax.set_yticks(range(len(groups)), groups)
        ax.invert_yaxis()
        ax.set_title(f"{s}", fontsize=10)
        ax.set_xlabel("within-sample Spearman rho (LISI vs z)")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Per sample: does the score rise as the cell gets more separated (rho < 0)?", fontsize=10)
    fig.tight_layout()
    fig.savefig(fig_dir / "5_sample_rho_by_AD_group.png", dpi=150)
    plt.close(fig)

    # 6 AD_group decile curves (pooled AD deciles), key subtypes
    g6 = gc[(gc.level == "AD_group") & (gc.decile_kind == "pooled_AD_decile")]
    ad_groups = [g for g in GROUP_ORDER if g in set(g6.group)]
    wt = curves[curves.Model == "WT"]
    fig, axs = plt.subplots(1, len(KEY_SUBTYPES), figsize=(4.2 * len(KEY_SUBTYPES), 3.8), sharey=False)
    for ax, s in zip(axs, KEY_SUBTYPES):
        for i, g in enumerate(ad_groups):
            d = g6[(g6.group == g) & (g6.subtype == s)].sort_values("decile")
            lab = f"{g} ({d.n_sample.iat[0]} samples / {d.n_GSE.iat[0]} GSE)"
            ax.plot(d.decile, d.z_mean, color=SLOTS[(i + 1) % len(SLOTS)], lw=1.8, marker="o", ms=3, label=lab)
        d = wt[wt.subtype == s].sort_values("decile")
        ax.plot(d.decile, d.z_mean, color=GRAY, lw=1.5, ls="--", label="WT (WT deciles)")
        ax.axhline(0, color=LIGHT_GRAY, lw=.8)
        ax.set_xticks(dec)
        ax.set_title(s, fontsize=10)
        ax.set_xlabel("AD-cell Model LISI decile (pooled AD)")
        style(ax)
    axs[0].set_ylabel("mean z")
    axs[-1].legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=7.5)
    fig.tight_layout()
    fig.savefig(fig_dir / "6_AD_group_decile_curves.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # 7 Age_std / scsn composition by decile
    order = {"Age_std": s32.AGE_LABELS + ["Unknown"], "scsn": ["sc", "sn"]}
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.5), sharex=True)
    for r, cov in enumerate(order):
        cats = [x for x in order[cov] if x in set(strata[strata.covariate == cov].value)]
        colors = dict(zip(cats, SLOTS)) | {"Unknown": LIGHT_GRAY}
        for ax, m in zip(axs[r], MODELS):
            d = strata[(strata.covariate == cov) & (strata.Model == m)].pivot(
                index="decile", columns="value", values="frac").reindex(columns=cats, fill_value=0).fillna(0)
            bottom = np.zeros(len(d))
            for k in cats:
                ax.bar(d.index, d[k], bottom=bottom, color=colors[k], width=.8, edgecolor="white", lw=1, label=k)
                bottom += d[k].to_numpy()
            ax.set_title(f"{m} microglia: {cov}", fontsize=10)
            ax.set_xticks(dec)
            style(ax)
        axs[r, 1].legend(loc="center left", bbox_to_anchor=(1, .5), frameon=False, fontsize=8)
    for ax in axs[1]:
        ax.set_xlabel("Model LISI decile (1 = only own-Model neighbours)")
    fig.tight_layout()
    fig.savefig(fig_dir / "7_decile_age_scsn_composition.png", dpi=150)
    plt.close(fig)


# -------------------------------------------------------------------------------------------------- figure data
def export_umap_marker_expression(cells, um, audit, dest, chunk_size=2048):
    """Export all cells x (scVI UMAP, subtype-scoring UP markers) as gzipped CSV.

    expr_<gene> matches the subtype score input: log1p(raw UMI / all-gene library size * 1e4).
    Write in chunks so the entire cell-by-gene matrix does not need to fit in memory.
    """
    import anndata as ad
    import scipy.sparse as sp

    genes = sorted({g.strip() for v in audit["up_present"].dropna() for g in str(v).split(",") if g.strip()})
    if not genes:
        sys.exit("marker_audit.csv has no available UP marker genes")
    if not cells.index.equals(um.index):
        sys.exit("cell_scores.csv.gz and umap.csv cell order differ")

    adata = ad.read_h5ad(MG / "counts.h5ad", backed="r")
    try:
        if not adata.obs_names.equals(cells.index):
            sys.exit("counts.h5ad and cell_scores.csv.gz cell order differ")
        pos = adata.var_names.get_indexer(genes)
        if (pos < 0).any():
            sys.exit(f"UP markers missing from counts.h5ad: {[genes[i] for i in np.where(pos < 0)[0]]}")

        metadata_cols = ["sample", "GSE", "Model", "genotype", "AD_group", "scsn", "Mesoregion",
                         "Age", "Age_std", "lisi", "decile", "dominant"]
        # Write atomically to avoid leaving a truncated file if interrupted.
        tmp = dest.with_name(dest.name + ".tmp")
        try:
            with gzip.open(tmp, "wt", encoding="utf-8", newline="") as f:
                for start in range(0, len(cells), chunk_size):
                    stop = min(start + chunk_size, len(cells))
                    block = adata.X[start:stop]  # raw counts over ALL cached genes
                    library = np.asarray(block.sum(axis=1)).ravel().astype(np.float64)
                    marker_counts = block[:, pos]
                    if sp.issparse(marker_counts):
                        marker_counts = marker_counts.toarray()
                    marker_counts = np.asarray(marker_counts, dtype=np.float64)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        expr = np.log1p(marker_counts / library[:, None] * 1e4)
                    c = cells.iloc[start:stop]
                    u = um.iloc[start:stop]
                    t = c[metadata_cols].copy()
                    t.insert(0, "cell_id", c.index.to_numpy())
                    t.insert(2, "GSM", u["GSM"].to_numpy())
                    t["umap_scvi_1"] = pd.to_numeric(u["umap_scvi_1"]).to_numpy()
                    t["umap_scvi_2"] = pd.to_numeric(u["umap_scvi_2"]).to_numpy()
                    # Place UMAP coordinates before gene-expression columns.
                    t = t[[*t.columns[:3], "umap_scvi_1", "umap_scvi_2", *t.columns[3:-2]]]
                    values = pd.DataFrame(expr, index=c.index, columns=[f"expr_{g}" for g in genes])
                    pd.concat([t, values], axis=1).to_csv(f, index=False, header=(start == 0),
                                                          float_format="%.6g")
            tmp.replace(dest)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    finally:
        adata.file.close()
    print(f"marker expression: {len(cells)} cells x {len(genes)} UP genes -> {dest}", flush=True)


def figure_data(out, a):
    """Figure tables for subtypes with >= a.min_markers up genes present, from the outputs already in `out`."""
    audit = pd.read_csv(out / "marker_audit.csv")
    subs = audit.subtype[audit.n_up_present >= a.min_markers].tolist()
    files = {k: FIG_DIR / f"s2_3_4_{k}.csv" for k in ["umap_dominant", "sample_rho", "sample_rho_summary",
                                                       "decile_lines", "dominant_composition",
                                                       "dominant_composition_by_sample"]}
    files["umap_marker_expression"] = FIG_DIR / "s2_3_4_umap_marker_expression.csv.gz"
    kept = [f.name for f in files.values() if f.exists() and not a.overwrite]
    if len(kept) == len(files):
        print(f"kept existing figure data {kept} (use --overwrite)")
        return
    if kept:
        print(f"kept existing {kept} (use --overwrite); writing only the missing figure data")
    files = {k: f for k, f in files.items() if f.name not in kept}
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    cells = pd.read_csv(out / "cell_scores.csv.gz", index_col="cell_id", keep_default_na=False,
                        na_values=[""], dtype={"Age": str})

    # dominant subtype composition (fig 3): dominant over ALL subtypes (as B_dominant_composition.csv, not only the
    # >= a.min_markers ones); plot_category = top 7 by summed fraction, rest -> other, below --dominant-min -> none
    n = cells.groupby(["Model", "decile"]).size().rename("n_cells_decile")
    comp = cells.groupby(["Model", "decile"]).dominant.value_counts().rename("n_cells").reset_index()
    comp = comp.merge(n.reset_index(), on=["Model", "decile"], validate="m:1")
    comp["frac"] = comp.n_cells / comp.n_cells_decile
    tot = comp[comp.dominant != "none"].groupby("dominant").frac.sum().sort_values(ascending=False)
    keep = list(tot.index[:7])
    order = {k: i for i, k in enumerate(keep + ["other", "none"])}
    n_up = audit.set_index("subtype").n_up_present
    if "dominant_composition" in files:
        comp["plot_category"] = comp.dominant.where(comp.dominant.isin(keep + ["none"]), "other")
        comp["plot_order"] = comp.plot_category.map(order)
        comp["n_up_markers"] = comp.dominant.map(n_up).astype("Int64")
        comp["Model"] = pd.Categorical(comp.Model, MODELS)
        comp = comp.sort_values(["Model", "decile", "plot_order", "frac"], ascending=[True, True, True, False])
        comp[["Model", "decile", "dominant", "plot_category", "plot_order", "n_up_markers", "n_cells",
              "n_cells_decile", "frac"]].to_csv(files["dominant_composition"], index=False, float_format="%.4f")

    # same, per sample (GSM_k) x decile: raw proportions incl. zeros (every dominant label of the run for every
    # sample x decile that holds >= 1 cell); deciles stay the pooled within-Model ones, nothing is tested here
    if "dominant_composition_by_sample" in files:
        idc = ["sample", "GSE", "Model", "genotype", "AD_group", "scsn", "Mesoregion", "Age", "Age_std"]
        info = cells.groupby("sample")[idc[1:]].first()
        if (cells.groupby("sample")[idc[1:]].nunique() > 1).any().any():
            sys.exit("sample with more than one value of a metadata column")
        info["n_cells_sample"] = cells.groupby("sample").size()
        ct = pd.crosstab([cells["sample"], cells.decile], cells.dominant)
        labels = sorted(set(comp.dominant), key=lambda k: (order.get(k, len(keep)), k))
        ct = ct.reindex(columns=labels, fill_value=0)
        ct.columns.name = "dominant"
        long = ct.stack().rename("n_cells").reset_index()
        long["n_cells_sample_decile"] = long.groupby(["sample", "decile"]).n_cells.transform("sum")
        long["proportion"] = long.n_cells / long.n_cells_sample_decile
        long = long.merge(info.reset_index(), on="sample", validate="m:1")
        long["frac_sample_in_decile"] = long.n_cells_sample_decile / long.n_cells_sample
        long.insert(1, "GSM", long["sample"].str.split("_").str[0])
        long["plot_category"] = long.dominant.where(long.dominant.isin(keep + ["none"]), "other")
        long["plot_order"] = long.plot_category.map(order)
        long["n_up_markers"] = long.dominant.map(n_up).astype("Int64")
        long["Model"] = pd.Categorical(long.Model, MODELS)
        long["dominant"] = pd.Categorical(long.dominant, labels)
        long = long.sort_values(["Model", "decile", "dominant", "GSE", "sample"])
        long[["Model", "decile", "dominant", "plot_category", "plot_order", "n_up_markers", "sample", "GSM", "GSE",
              *idc[3:], "n_cells_sample", "n_cells_sample_decile", "frac_sample_in_decile", "n_cells",
              "proportion"]].to_csv(files["dominant_composition_by_sample"], index=False, float_format="%.4f")

    # UMAP + dominant subtype, WT / AD subsets
    um = pd.read_csv(MG / a.run / "umap.csv", index_col="cell_id", dtype=str, keep_default_na=False,
                     usecols=["cell_id", "GSM", "umap_scvi_1", "umap_scvi_2"])
    if not um.index.equals(cells.index):
        sys.exit("umap.csv and cell_scores.csv.gz cell order differ")
    if "umap_marker_expression" in files:
        export_umap_marker_expression(cells, um, audit, files["umap_marker_expression"])
    rng = np.random.default_rng([a.seed, 34])
    pick = np.concatenate([rng.choice(np.where(cells.Model == m)[0], min(a.umap_n, int((cells.Model == m).sum())),
                                      replace=False) for m in MODELS])
    pick.sort()
    c = cells.iloc[pick]
    z = c[[f"z_{s}" for s in subs]]
    zmax = z.max(1)
    dom = z.idxmax(1).str[2:]
    u = um.iloc[pick]
    fig_umap = pd.DataFrame({"cell_id": c.index, "sample": c["sample"], "GSM": u.GSM, "GSE": c.GSE, "Model": c.Model,
                             "genotype": c.genotype, "AD_group": c.AD_group, "scsn": c.scsn,
                             "Mesoregion": c.Mesoregion, "Age": c.Age, "Age_std": c.Age_std,
                             "umap_scvi_1": u.umap_scvi_1.astype(float), "umap_scvi_2": u.umap_scvi_2.astype(float),
                             "lisi": c.lisi, "decile": c.decile, "dominant": dom, "z_max": zmax}).join(z)
    if "umap_dominant" in files:
        fig_umap.to_csv(files["umap_dominant"], index=False, float_format="%.4f")

    # per-sample rho (fig 5), long format + GSE-unit summary
    from scipy.stats import wilcoxon
    sr = pd.read_csv(out / "D_sample_rho.csv", dtype={"Age": str})
    sr.insert(1, "GSM", sr["sample"].str.split("_").str[0])
    idc = ["sample", "GSM", "GSE", "Model", "genotype", "AD_group", "scsn", "Mesoregion", "Age", "Age_std", "n_cells",
           "lisi_median"]
    long = sr.melt(id_vars=idc, value_vars=[f"rho_{s}" for s in subs], var_name="subtype", value_name="rho")
    long["subtype"] = long.subtype.str[4:]
    zm = sr.melt(id_vars=["sample"], value_vars=[f"z_mean_{s}" for s in subs], var_name="subtype",
                 value_name="z_mean")
    zm["subtype"] = zm.subtype.str[7:]
    long = long.merge(zm, on=["sample", "subtype"], validate="1:1")
    if "sample_rho" in files:
        long.to_csv(files["sample_rho"], index=False, float_format="%.4f")
    summ = []
    for by in ["Model", "AD_group"]:
        for (m, g, s), d in long.groupby(["Model", by, "subtype"]):
            x = d.rho.dropna()
            gx = d.groupby("GSE").rho.median().dropna()
            p = wilcoxon(gx).pvalue if len(gx) >= 6 and (gx != 0).any() else np.nan
            summ.append({"level": by, "Model": m, "group": g, "subtype": s, "n_sample": len(x),
                         "n_GSM": d.loc[x.index, "GSM"].nunique(), "n_GSE": len(gx),
                         "rho_median_samples": x.median(), "frac_samples_rho_lt0": (x < 0).mean(),
                         "rho_median_GSE": gx.median(), "frac_GSE_rho_lt0": (gx < 0).mean(),
                         "wilcoxon_p_GSE_unit": p})
    if "sample_rho_summary" in files:
        pd.DataFrame(summ).to_csv(files["sample_rho_summary"], index=False, float_format="%.4g")

    # decile lines (fig 2)
    curves = pd.read_csv(out / "A_decile_curves.csv")
    if "decile_lines" in files:
        curves[curves.subtype.isin(subs)].to_csv(files["decile_lines"], index=False, float_format="%.4f")
    print(f"figure data ({len(subs)} subtypes with >= {a.min_markers} markers: {subs}) -> "
          f"{[str(f.relative_to(REPO)) for f in files.values()]}")


# ---------------------------------------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run", default="hvg1000_latent30_seed0", help="s2_3_3 mg run (lisi_per_cell.csv, umap.csv)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--min-wt-ref", type=int, default=50, help="WT cells a GSE needs to be its own centring reference")
    p.add_argument("--min-gse-cells", type=int, default=200, help="cells of a Model a GSE needs for within-GSE deciles")
    p.add_argument("--min-cells", type=int, default=50, help="cells a sample needs for the per-sample rho")
    p.add_argument("--dominant-min", type=float, default=1.0, help="max z below this -> dominant = none")
    p.add_argument("--min-markers", type=int, default=5, help="up genes in the cache a subtype needs (figure data)")
    p.add_argument("--umap-n", type=int, default=25000, help="cells per Model in s2_3_4_umap_dominant.csv")
    p.add_argument("--figure-data-only", action="store_true",
                   help="only (re)build data/figure/s2_3_4_* from an existing run output")
    p.add_argument("--marker-expression-only", action="store_true",
                   help="export only cell x scVI UMAP x UP-marker expression CSV from an existing run")
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    out = OUT_ROOT / a.run
    fig_dir = out / "fig"
    if a.marker_expression_only:
        if not (out / "manifest.json").exists():
            sys.exit(f"{out} has no finished run")
        dest = FIG_DIR / "s2_3_4_umap_marker_expression.csv.gz"
        if dest.exists() and not a.overwrite:
            print(f"kept existing {dest} (use --overwrite)")
            return
        FIG_DIR.mkdir(parents=True, exist_ok=True)
        cells = pd.read_csv(out / "cell_scores.csv.gz", index_col="cell_id", keep_default_na=False,
                            na_values=[""], dtype={"Age": str})
        um = pd.read_csv(MG / a.run / "umap.csv", index_col="cell_id", dtype=str, keep_default_na=False,
                         usecols=["cell_id", "GSM", "umap_scvi_1", "umap_scvi_2"])
        audit = pd.read_csv(out / "marker_audit.csv")
        export_umap_marker_expression(cells, um, audit, dest)
        return
    if a.figure_data_only:
        if not (out / "manifest.json").exists():
            sys.exit(f"{out} has no finished run")
        figure_data(out, a)
        return
    if (out / "manifest.json").exists() and not a.overwrite:
        sys.exit(f"{out} exists (use --overwrite)")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    obs, X, sets, audit = load(a)
    audit.to_csv(out / "marker_audit.csv", index=False)
    Z, raw, centring = score(obs, X, sets, a)
    obs = add_deciles(obs, a)
    print(f"scores + deciles ({time.time() - t0:.0f}s); cells at LISI == 1: "
          f"{obs.assign(t=obs.lisi <= 1.0001).groupby('Model').t.mean().round(3).to_dict()}", flush=True)

    curves, cinfo = decile_curves(obs, Z, a)
    curves.to_csv(out / "A_decile_curves.csv", index=False, float_format="%.4f")
    comp = composition(obs, Z, a)
    comp.to_csv(out / "B_dominant_composition.csv", index=False, float_format="%.4f")
    conc, gse = concentration(obs)
    conc.to_csv(out / "C_decile_concentration.csv", index=False, float_format="%.4f")
    gse.to_csv(out / "C_GSE_decile_share.csv", index=False, float_format="%.4f")
    strata = strata_composition(obs)
    strata.to_csv(out / "C_decile_strata_composition.csv", index=False, float_format="%.4f")
    sr, srs, srg = sample_rho(obs, Z, a)
    sr.to_csv(out / "D_sample_rho.csv", index=False, float_format="%.4f")
    srs.to_csv(out / "D_sample_rho_summary.csv", index=False, float_format="%.4g")
    srg.to_csv(out / "D_GSE_rho.csv", index=False, float_format="%.4f")
    gc = genotype_curves(obs, Z, a)
    gc.to_csv(out / "E_genotype_decile_curves.csv", index=False, float_format="%.4f")
    cells = obs[["sample", "GSE", "Model", "genotype", "AD_group", "scsn", "Mesoregion", "Age", "Age_std", "lisi", "decile",
                 "decile_withinGSE", "dominant"]].join(Z.add_prefix("z_")).join(raw.add_prefix("raw_"))
    cells.to_csv(out / "cell_scores.csv.gz", float_format="%.4f")
    plots(fig_dir, curves, comp, conc, sr, gc, list(Z.columns), strata)
    FIG_CSV.parent.mkdir(parents=True, exist_ok=True)
    if FIG_CSV.exists() and not a.overwrite:
        print(f"kept existing {FIG_CSV}")
    else:
        curves.to_csv(FIG_CSV, index=False, float_format="%.4f")

    key = srs[(srs.level != "genotype") & srs.subtype.isin(KEY_SUBTYPES)]
    print(curves[curves.subtype.isin(KEY_SUBTYPES)].pivot_table(index=["Model", "subtype"], columns="decile",
                                                                  values="z_mean").round(2).to_string())
    print(conc.round(3).to_string(index=False))
    print(key.round(3).to_string(index=False))
    (out / "manifest.json").write_text(json.dumps({
        "script": "script/s2_3_4_mg_subtype_by_lisi.py", "args": vars(a), "lisi_column": LISI_COL,
        "inputs": {str(x.relative_to(REPO)): s32.sha256(x) for x in
                   [MG / a.run / "lisi_per_cell.csv", MG / a.run / "umap.csv", GREEN, META]},
        "n_cells": int(len(obs)), "n_cells_by_Model": obs.Model.value_counts().to_dict(),
        "n_sample_by_Model": obs.groupby("Model")["sample"].nunique().to_dict(), "centring": centring,
        **cinfo, "AD_group_map": AD_GROUP, "unmapped_AD_genotypes": sorted(set(obs.genotype[obs.AD_group == "unmapped"])),
        "git_commit": s32.git_commit(), "versions": s32.versions(), "elapsed_s": round(time.time() - t0)},
        indent=1, default=str))
    figure_data(out, a)
    print(f"done ({time.time() - t0:.0f}s) -> {out}")


if __name__ == "__main__":
    main()
