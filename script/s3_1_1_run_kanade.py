"""s3_1_1: microglia Kanade (Age x Model x Tissue, CLAUDE.md) - cohort audit, sex covariate, input build, training.

Ported 2026-10-19 from test/kanade_GSM/mg_age_ad/code/{mg0_audit, mg1b_sex, mg1_build, mg2_train}.py.
Revised 2026-10-21: use 2,000 HVGs and a cell-fraction-weighted sc/sn reference for R2.
Older results under data/processed/s3_kanade/ may use 5,000 HVGs and different R2 semantics; compare run manifests.

Stages (python script/s3_1_1_run_kanade.py <stage> [stage args]; run in this order):
  audit   Phase 0 comparability audit                      env cell-io-venv
  sex     continuous sex covariate (Unknown = GMM P(male))  env cell-io-venv
  hvg     2,000 HVGs                                        env cell-io-venv (needs scikit-misc)
  build   input AnnData (--per-sample 500 --name cap500_hvg2000 --seed-class mg)  env cell-io-venv
  train   Kanade training + corrected layers                env tools/kanade-env
          (the 3-seed main run: script/s3_1_1_run_kanade.sh)

Output root: data/processed/s3_kanade/ (override with the env var S3_KANADE_DIR, e.g. for a test)
  audit/, sample_coverage.csv, study_overlap.csv, fig/figA_*.png, fig/sex_gmm.png    audit, sex
  input/genes.tsv, input/hvg2000.tsv, input/<name>.h5ad, input/<name>_manifest.json  hvg, build
  runs/<run>/{model.pth, loss_history.csv, result.h5ad, model_manifest.json}           train
Existing outputs are never overwritten without --overwrite (train / build).

---- audit (from mg0_audit.py) ----
  Phase 0 (read-only): comparability audit for the microglia Kanade Age x Model x Tissue analysis (CLAUDE.md §3).

  Cohort rules (user decisions 2026-10-19):
    - samples = status "ok" in data/processed/s2_ddqc_scrublet_CMA/1_1_gsm_summary.tsv (sample = GSM or GSM_k),
      DL_status Target, metadata joined by GSM
    - cells = cell_type == "microglial cell" in <sample>/cell_type.tsv.gz (perivascular macrophage is class other)
    - Model column as-is (AD / WT)
    - age (weeks, metadata Age) restricted to [min, max] of the AD samples with microglia; embryonic / Unknown out
    - Tissue: Cortex = 1, Hippocampus = 0, Cortex;Hippocampus ("Both") = 0.5; Both kept as its own stratum
    - Age bands = the user's Age_std cut (0, 4, 9, 44, 78 weeks; right-open)
  No individual (animal) ID exists: the sample (GSM_k) is the replicate unit; Sex "Mix" = pooled animals.

  Outputs: data/processed/s3_kanade/audit/*.csv, fig/figA_*.png
  Env: /data01/iharuto/miniconda3/envs/cell-io-venv

---- sex (from mg1b_sex.py) ----
  Phase 1: numeric sex per sample for the Kanade sex regressor (user decision 2026-10-19).

    sex_num = 1 Male / 0 Female / 0.5 Mix (pooled) from the metadata label (labels win; verified by the user);
    Unknown -> P(male) of a 2-component Gaussian mixture on x = log10(Y/X ratio + 1e-5), Y/X = Y_X_ratio_sum_norm_count
    of data/figure/s2_2_1_sex_summary.csv (per sample), separately for sc and sn, with the components anchored on the
    labelled samples: male / female component mean = mean x of the Male / Female samples, one shared (tied) variance =
    pooled within-label variance, weights = Male / Female proportions (equivalent to LDA). The tied variance makes
    P(male) monotone in x. (A free, unsupervised 2-component GMM was tried first, column p_male_gmm_free: with
    separate variances its P(male) fell back to 0 above the narrow sn male peak, and in sc it put the labelled
    females at x ~ -2.5 into the male component; kept for reference only.)
    Agreement of the call (P >= 0.5) with the known labels is reported as a check only.

  Output: data/processed/s3_kanade/audit/sex_numeric.csv, audit/sex_gmm.json, fig/sex_gmm.png
  Env: /data01/iharuto/miniconda3/envs/cell-io-venv

---- hvg / build (from mg1_build.py) ----
  Phase 1/2: build the microglia count AnnData for Kanade (raw counts, all kept genes) + the fixed HVG list.

    genes  symbols in features.tsv.gz of >= 99% of the eligible samples (audit/sample_table.csv, eligible == True);
           a gene absent from a sample = 0 counts
    hvg    (stage hvg, once; shared by every build) 2,000 HVGs, seurat_v3 per GSE on raw counts, median rank over
           GSEs (s2_3_1 hvg_seurat_v3_by_batch, GSEs < 50 cells skipped), computed on the s2_3_3 mg count cache
           (<= 500 microglia per sample) restricted to the eligible samples and to the kept genes; mt- / Rpl / Rps
           genes are not candidates. A larger per-sample cap than the pilot so that single-sample GSEs reach 50 cells.
    cells  (stage build) cell_type == "microglial cell" of every eligible sample, at most --per-sample per sample
           (0 = all), random; seed per sample = int(sha256(f"{seed}:{sample}")[:8], 16) & 0x7FFFFFFF (s2_3_1 rule);
           --seed-class mg uses f"{seed}:{sample}:mg" (s2_3_3_scVI_only class rule) -> the same cells as the s2_3_3 mg
           cache / scVI run for the same --per-sample
    split  per sample, a random --val-frac of its cells -> "val" (rounded, 0 if the sample has < 5 cells), rest "train";
           every sample is in training (batch = sample needs all levels); val only drives early stopping
    obs    sample, GSM, GSE, Model, scsn, Tissue, tissue_num (Cortex 1 / Both 0.5 / Hippocampus 0), age_weeks, Age_std,
           Sex, Genotype, Generalized_genotype_std, Treatment_std, n_counts, split; index = "<sample>:<barcode>"
    var    gene, mt, ribo, hvg, hvg_rank, n_samples_missing

  Output: data/processed/s3_kanade/input/hvg2000.tsv, input/<name>.h5ad, input/<name>_manifest.json
  Env: /data01/iharuto/miniconda3/envs/cell-io-venv
  Usage: python script/s3_1_1_run_kanade.py hvg && python script/s3_1_1_run_kanade.py build --per-sample 500 --seed-class mg --name cap500_hvg2000

---- train (from mg2_train.py) ----
  Phase 2/3: train Kanade on microglia (batch = --batch: sample / GSM_k (default) or GSE), project, and write R0 / R2 corrected expression.

  Model (user decisions 2026-10-19):
    batch_column  --batch: sample (GSM_k, default) or GSE
    supervised    Model (c, AD/WT), age_z (r, z-scored log2 weeks), tissue_z (r, z-scored tissue_num: Cortex 1,
                  Both 0.5, Hippocampus 0), sex_z (r, z-scored sex_num of audit/sex_numeric.csv: Male 1 / Female 0 /
                  Mix 0.5 from the label, Unknown = GMM P(male); mg1b_sex.py), scsn (c); no cell-type block
    unsupervised  --unsup-dim (> 0, microglia state heterogeneity)
    genes         the 2,000 HVGs (var.hvg)
    split         obs.split from build stage: per-sample cell split (train / val), every sample in training
  Patches / training loop: imported unchanged from src/kanade/k3_train_kanade.py (label mapping, logits for the
  classifier heads, log1p encoder input, CSR mini-batch loader, own loop with early stopping on val recon+KL+pred).

  Latent used = posterior mean (projection(..., return_mu_log_var=True)[1]), not a reparameterised sample.
  Conditions (remove_batch on the posterior mean):
    R0  nothing removed (reconstruction)
    R2  batch block -> 0, scsn block -> weighted mean of sc/sn latent centroids using the fractions of
        sc and sn cells in the selected input (train + val) (N_sn / (N_sc + N_sn)), sex block -> midpoint of the mean
        sex-block latent of the Male-labelled and Female-labelled cells (main analysis);
        Model / age / tissue / unsupervised kept
    Corrected expression (layers R0, R2) = log1p(CP10K) of the ZINB expectation without library size:
    E_g = (1 - pi_g) * mu_nb_g   (decoder outputs; mu_nb sums to 1 over the HVGs; scale enters only as a factor,
    pi and mu_nb do not depend on the scale latent, so the CP10K step removes it exactly)
    layer = log1p(1e4 * E_g / sum_g E_g)  over the 2,000 HVGs
  It is a model-based expected abundance, not counts. layers["raw_logcp10k_hvg"] = log1p(CP10K) of the observed
  counts over the same 2,000 HVGs (same denominator), for direct comparison.

  Output: data/processed/s3_kanade/runs/<run>/{model.pth, loss_history.csv, result.h5ad, model_manifest.json, ...}
  Env: tools/kanade-env
"""
import argparse
import gzip
import hashlib
import json
import os
import resource
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from sklearn.mixture import GaussianMixture
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("S3_KANADE_DIR", REPO / "data/processed/s3_kanade"))
INPUT_DIR = BASE / "input"
RUNS = BASE / "runs"
SEX_NUMERIC = BASE / "audit/sex_numeric.csv"
BFM = REPO / "data/original/bfm_ddqc_doublet"
MG = "microglial cell"
torch = k3 = km = None  # imported in stage_train (tools/kanade-env only)



# ================================================================ audit
S2 = REPO / "data/processed/s2_ddqc_scrublet_CMA"
SUMMARY = S2 / "1_1_gsm_summary.tsv"
META = REPO / "data/original/6_metadata_261003.csv"
MG_CACHE_MANIFEST = S2 / "s2_3_3_scVI_only/mg/cache_manifest.json"
AUDIT = BASE / "audit"
FIG = BASE / "fig"

TISSUE = {"Cortex": "Cortex", "Hippocampus": "Hippocampus", "Cortex;Hippocampus": "Both"}
TISSUE_NUM = {"Cortex": 1.0, "Hippocampus": 0.0, "Both": 0.5}
AGE_BREAKS = [-np.inf, 0, 4, 9, 44, 78, np.inf]
AGE_LABELS = ["Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged"]
SUPPORT_LOG2 = 0.5   # WT-support window for an AD sample: x0.71 .. x1.41 of its age, same tissue
LOW_MG = 20          # flag only (not excluded)
# provisional feasibility rule for a continuous age curve (Gate 1; for review, not final)
CURVE_MIN_AGES, CURVE_MIN_GSE = 4, 3

SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
MODEL_COLOR = {"WT": SLOTS[0], "AD": SLOTS[1]}
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e5e5e5"
BLUE_RAMP = ["#eef4fc", "#cfe0f7", "#a9c8f2", "#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281"]


def count_mg(sample):
    ct = pd.read_csv(BFM / sample / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False,
                     usecols=["cell_type", "class"])
    return sample, int((ct.cell_type == MG).sum()), int((ct["class"] == "mg").sum()), len(ct)


def age_band(a):
    return pd.cut(a, AGE_BREAKS, labels=AGE_LABELS, right=False)


def build_samples():
    s = pd.read_csv(SUMMARY, sep="\t", dtype=str, keep_default_na=False)
    s = s[s.status == "ok"][["GSM", "sample", "n_class_mg"]]
    m = pd.read_csv(META, dtype=str, keep_default_na=False)
    m["DL_status"] = m.DL_status.str.strip()
    cols = ["GSM", "GSE", "DL_status", "Mesoregion", "Region", "Sex", "Age", "scsn", "Platform", "Strain", "Genotype",
            "Generalized_genotype_std", "Treatment_std", "Condition", "Model"]
    d = s.merge(m[cols], on="GSM", how="left", validate="many_to_one")
    assert d.GSE.notna().all(), "samples without metadata"
    with ProcessPoolExecutor(32) as ex:
        res = list(ex.map(count_mg, d["sample"], chunksize=8))
    c = pd.DataFrame(res, columns=["sample", "n_mg", "n_class_mg_celltype_tsv", "n_cells_all"])
    d = d.merge(c, on="sample", validate="one_to_one")
    d["n_class_mg_summary"] = pd.to_numeric(d.pop("n_class_mg"))
    d["Tissue"] = d.Mesoregion.map(TISSUE)
    d["tissue_num"] = d.Tissue.map(TISSUE_NUM)
    d["age_weeks"] = pd.to_numeric(d.Age, errors="coerce")
    d["Age_std"] = age_band(d.age_weeks).astype(str).replace("nan", "Unknown")

    base = (d.DL_status == "Target") & (d.n_mg > 0) & d.Model.isin(["AD", "WT"]) & d.age_weeks.notna() & \
           (d.age_weeks >= 0) & d.Tissue.notna()
    ad = d[base & (d.Model == "AD")]
    lo, hi = ad.age_weeks.min(), ad.age_weeks.max()

    def reason(r):
        if r.DL_status != "Target":
            return "not_target"
        if r.Model not in ("AD", "WT"):
            return "model_other"
        if r.n_mg == 0:
            return "no_microglia"
        if pd.isna(r.Tissue):
            return "tissue_other"
        if pd.isna(r.age_weeks):
            return "age_unknown"
        if r.age_weeks < 0:
            return "age_embryonic"
        if r.age_weeks < lo - 1e-3:  # metadata ages are rounded differently (104.285714 vs 104.2857143)
            return "age_below_AD_min"
        if r.age_weeks > hi + 1e-3:
            return "age_above_AD_max"
        return ""

    d["exclusion_reason"] = d.apply(reason, axis=1)
    d["eligible"] = d.exclusion_reason == ""
    d["low_mg_flag"] = d.n_mg < LOW_MG
    return d, lo, hi


def wt_support(e):
    """For every eligible AD sample: WT samples / GSEs of the same tissue within +-SUPPORT_LOG2 of its log2 age, and
    whether its own GSE has such WT samples."""
    wt = e[e.Model == "WT"]
    rows = []
    for _, r in e[e.Model == "AD"].iterrows():
        w = wt[(wt.Tissue == r.Tissue) & (np.abs(np.log2(wt.age_weeks / r.age_weeks)) <= SUPPORT_LOG2)]
        rows.append({"sample": r["sample"], "wt_support_samples": len(w), "wt_support_gse": w.GSE.nunique(),
                     "wt_support_same_gse": int((w.GSE == r.GSE).sum()),
                     "wt_support_same_scsn": int((w.scsn == r.scsn).sum())})
    return pd.DataFrame(rows)


def cramers_v(a, b):
    t = pd.crosstab(a, b).to_numpy().astype(float)
    n = t.sum()
    exp = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / n
    chi2 = ((t - exp) ** 2 / exp).sum()
    k = min(t.shape) - 1
    return float(np.sqrt(chi2 / (n * k))) if k > 0 else np.nan


def eta2(y, g):
    y = pd.Series(np.asarray(y, float))
    g = pd.Series(np.asarray(g))
    ss_tot = ((y - y.mean()) ** 2).sum()
    ss_b = y.groupby(g).apply(lambda v: len(v) * (v.mean() - y.mean()) ** 2).sum()
    return float(ss_b / ss_tot)


def overlap_rows(e, strata):
    """study_overlap: AD vs WT per stratum (tissue [x scsn] x age band, plus 'all ages')."""
    rows = []
    for key, g in e.groupby(strata, observed=True):
        key = key if isinstance(key, tuple) else (key,)
        for band in ["all"] + [b for b in AGE_LABELS[1:] if b in set(g.Age_std)]:
            h = g if band == "all" else g[g.Age_std == band]
            ad, wt = h[h.Model == "AD"], h[h.Model == "WT"]
            both_gse = sorted(set(ad.GSE) & set(wt.GSE))
            lo = max(ad.age_weeks.min(), wt.age_weeks.min()) if len(ad) and len(wt) else np.nan
            hi = min(ad.age_weeks.max(), wt.age_weeks.max()) if len(ad) and len(wt) else np.nan
            in_ov = (lambda x: x[(x.age_weeks >= lo) & (x.age_weeks <= hi)]) if lo <= hi else (lambda x: x.iloc[:0])
            ad_o, wt_o = in_ov(ad), in_ov(wt)
            r = dict(zip(strata, key))
            r.update({
                "age_band": band,
                "AD_samples": len(ad), "AD_GSE": ad.GSE.nunique(), "AD_cells": int(ad.n_mg.sum()),
                "AD_n_ages": ad.age_weeks.round(2).nunique(),
                "AD_age_min": ad.age_weeks.min(), "AD_age_max": ad.age_weeks.max(),
                "WT_samples": len(wt), "WT_GSE": wt.GSE.nunique(), "WT_cells": int(wt.n_mg.sum()),
                "WT_n_ages": wt.age_weeks.round(2).nunique(),
                "WT_age_min": wt.age_weeks.min(), "WT_age_max": wt.age_weeks.max(),
                "overlap_lo": lo, "overlap_hi": hi,
                "AD_samples_in_overlap": len(ad_o), "AD_GSE_in_overlap": ad_o.GSE.nunique(),
                "AD_ages_in_overlap": ad_o.age_weeks.round(2).nunique(),
                "WT_samples_in_overlap": len(wt_o), "WT_GSE_in_overlap": wt_o.GSE.nunique(),
                "WT_ages_in_overlap": wt_o.age_weeks.round(2).nunique(),
                "GSE_with_AD_and_WT": len(both_gse), "GSE_with_AD_and_WT_list": ";".join(both_gse),
                "AD_samples_in_within_GSE": int(ad.GSE.isin(both_gse).sum()),
                "WT_only_GSE": len(set(wt.GSE) - set(ad.GSE)), "AD_only_GSE": len(set(ad.GSE) - set(wt.GSE)),
            })
            if not len(ad):
                f = "NA_no_AD"
            elif not len(wt):
                f = "NA_no_WT"
            elif not lo <= hi:
                f = "NA_no_age_overlap"
            elif band == "all" and min(r["AD_ages_in_overlap"], r["WT_ages_in_overlap"]) >= CURVE_MIN_AGES and \
                    min(r["AD_GSE_in_overlap"], r["WT_GSE_in_overlap"]) >= CURVE_MIN_GSE:
                f = "curve_candidate"
            else:
                f = "band_point_only"
            r["feasibility"] = f
            rows.append(r)
    return rows


def fig_coverage(e):
    tissues = ["Cortex", "Hippocampus", "Both"]
    bands = AGE_LABELS[1:]
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), sharey=True)
    vmax = e.groupby(["Tissue", "Model", "scsn", "Age_std"]).GSE.nunique().max()
    for ax, t in zip(axes, tissues):
        rows = [(m, s) for m in ["WT", "AD"] for s in ["sc", "sn"]]
        g = e[e.Tissue == t]
        n_gse = np.zeros((len(rows), len(bands)))
        for i, (m, s) in enumerate(rows):
            for j, b in enumerate(bands):
                h = g[(g.Model == m) & (g.scsn == s) & (g.Age_std == b)]
                n_gse[i, j] = h.GSE.nunique()
                txt = f"{len(h)} / {h.GSE.nunique()}" if len(h) else "NA"
                lvl = int(np.ceil(n_gse[i, j] / vmax * (len(BLUE_RAMP) - 1))) if len(h) else -1
                color = BLUE_RAMP[lvl] if lvl >= 0 else "white"
                ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=color, edgecolor="white", linewidth=2))
                ax.text(j + .5, i + .5, txt, ha="center", va="center", fontsize=8,
                        color=("white" if lvl >= 5 else (MUTED if lvl < 0 else INK)))
        ax.set_xlim(0, len(bands))
        ax.set_ylim(len(rows), 0)
        ax.set_xticks(np.arange(len(bands)) + .5, [f"{b}" for b in bands], fontsize=8, rotation=20)
        ax.set_yticks(np.arange(len(rows)) + .5, [f"{m} {s}" for m, s in rows], fontsize=9)
        ax.set_title(f"{t} (tissue = {TISSUE_NUM[t]:g})", fontsize=10, color=INK)
        for sp_ in ax.spines.values():
            sp_.set_visible(False)
        ax.tick_params(length=0)
    fig.suptitle("Microglia coverage: samples / GSEs per Model x sc/sn x age band (cell shade = number of GSEs; "
                 "NA = no data)", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(FIG / "figA_coverage_heatmap.png", dpi=150)
    plt.close(fig)


def fig_age_by_gse(e):
    tissues = ["Cortex", "Hippocampus", "Both"]
    order = e.groupby("GSE").agg(t=("tissue_num", "mean"), a=("age_weeks", "median")).sort_values(["t", "a"])
    gse_y = {g: i for i, g in enumerate(order.index)}
    fig, axes = plt.subplots(1, 3, figsize=(15, max(6, len(gse_y) * 0.13)), sharey=True)
    for ax, t in zip(axes, tissues):
        g = e[e.Tissue == t]
        for m in ["WT", "AD"]:
            for s, mk in [("sc", "o"), ("sn", "^")]:
                h = g[(g.Model == m) & (g.scsn == s)]
                jit = np.random.default_rng(0).uniform(-.25, .25, len(h))
                ax.scatter(np.log2(h.age_weeks), h.GSE.map(gse_y) + jit, s=14, marker=mk, color=MODEL_COLOR[m],
                           alpha=.75, linewidths=0.4, edgecolors="white", label=f"{m} {s}")
        ax.set_title(t, fontsize=10, color=INK)
        ticks = [2, 4, 9, 17, 26, 44, 78, 104]
        ax.set_xticks(np.log2(ticks), [str(x) for x in ticks], fontsize=8)
        ax.set_xlabel("Age (weeks, log2 axis)", fontsize=9, color=MUTED)
        ax.grid(axis="x", color=GRID, linewidth=.8)
        for sp_ in ["top", "right"]:
            ax.spines[sp_].set_visible(False)
    axes[0].set_yticks(range(len(gse_y)), list(gse_y), fontsize=5)
    axes[0].set_ylim(len(gse_y), -1)
    axes[-1].legend(loc="upper right", fontsize=8, frameon=False)
    fig.suptitle("Eligible microglia samples by GSE and age (colour = Model, marker = sc/sn)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG / "figA_samples_age_by_gse.png", dpi=150)
    plt.close(fig)


def stage_audit(argv):
    AUDIT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    d, lo, hi = build_samples()
    e = d[d.eligible].copy()
    sup = wt_support(e)
    d = d.merge(sup, on="sample", how="left")
    e = e.merge(sup, on="sample", how="left")
    d.to_csv(AUDIT / "sample_table.csv", index=False)

    ex = d.groupby(["exclusion_reason", "Model"], dropna=False).agg(samples=("sample", "size"),
                                                                     mg_cells=("n_mg", "sum")).reset_index()
    ex["exclusion_reason"] = ex.exclusion_reason.replace("", "eligible")
    ex.to_csv(AUDIT / "exclusion_summary.csv", index=False)

    e["age_point"] = e.age_weeks.round(2)
    cov = e.groupby(["Tissue", "Age_std", "age_point", "Model", "scsn", "GSE"], observed=True).agg(
        n_samples=("sample", "size"), n_GSM=("GSM", "nunique"), n_cells=("n_mg", "sum"),
        sex=("Sex", lambda x: ";".join(f"{k}:{v}" for k, v in x.value_counts().items()))).reset_index()
    cov.to_csv(BASE / "sample_coverage.csv", index=False)

    ov = pd.DataFrame(overlap_rows(e, ["Tissue"]) + overlap_rows(e, ["Tissue", "scsn"]))
    ov.insert(1, "scsn", ov.pop("scsn").fillna("all"))
    ov.to_csv(BASE / "study_overlap.csv", index=False)

    gd = []
    for gse, g in e.groupby("GSE"):
        ms = set(g.Model)
        gd.append({"GSE": gse, "samples": len(g), "mg_cells": int(g.n_mg.sum()),
                   "design": "AD+WT" if ms == {"AD", "WT"} else f"{ms.pop()}_only",
                   "tissues": ";".join(sorted(set(g.Tissue))), "scsn": ";".join(sorted(set(g.scsn))),
                   "n_ages": g.age_point.nunique(), "ages": ";".join(f"{a:g}" for a in sorted(set(g.age_point))),
                   "ages_AD": ";".join(f"{a:g}" for a in sorted(set(g.age_point[g.Model == "AD"]))),
                   "ages_WT": ";".join(f"{a:g}" for a in sorted(set(g.age_point[g.Model == "WT"]))),
                   "AD_genotypes": ";".join(sorted(set(g.Generalized_genotype_std[g.Model == "AD"]))),
                   "sex": ";".join(f"{k}:{v}" for k, v in g.Sex.value_counts().items()),
                   "low_mg_samples": int(g.low_mg_flag.sum())})
    gd = pd.DataFrame(gd)
    gd.to_csv(AUDIT / "gse_design.csv", index=False)

    geno = e[e.Model == "AD"].groupby(["Generalized_genotype_std", "Genotype", "Tissue"]).agg(
        samples=("sample", "size"), GSE=("GSE", "nunique"), cells=("n_mg", "sum"),
        age_min=("age_weeks", "min"), age_max=("age_weeks", "max")).reset_index()
    geno.to_csv(AUDIT / "ad_genotype_composition.csv", index=False)

    sex = e.groupby(["Model", "Tissue", "Age_std", "Sex"], observed=True).size().unstack("Sex", fill_value=0)
    sex.reset_index().to_csv(AUDIT / "sex_distribution.csv", index=False)

    conf = [{"variable": v, "vs": "GSE", "cramers_v": cramers_v(e.GSE, e[v])} for v in
            ["Model", "Tissue", "scsn", "Age_std", "Sex"]]
    conf.append({"variable": "log2_age", "vs": "GSE", "eta2": eta2(np.log2(e.age_weeks), e.GSE)})
    conf.append({"variable": "log2_age", "vs": "Model", "eta2": eta2(np.log2(e.age_weeks), e.Model)})
    conf.append({"variable": "Model", "vs": "scsn", "cramers_v": cramers_v(e.Model, e.scsn)})
    conf.append({"variable": "Model", "vs": "Tissue", "cramers_v": cramers_v(e.Model, e.Tissue)})
    pd.DataFrame(conf).to_csv(AUDIT / "confounding.csv", index=False)

    # memory estimate from the s2_3_3 mg cache (<= 500 mg cells per sample, 99%-gene rule)
    mc = json.loads(MG_CACHE_MANIFEST.read_text())
    st = mc["stages"]["cache"]
    mem = {"AD_age_range_weeks": [lo, hi], "eligible_samples": int(len(e)), "eligible_GSE": int(e.GSE.nunique()),
           "eligible_mg_cells": int(e.n_mg.sum()), "mg_cache_stats": {k: st[k] for k in st
                                                                    if k in ("n_cells", "n_genes", "nnz")}}
    if all(k in st for k in ("n_cells", "nnz", "n_genes")):
        nnz_cell = st["nnz"] / st["n_cells"]
        n = mem["eligible_mg_cells"]
        mem.update({"nnz_per_cell_all_genes": nnz_cell,
                    "all_cells_csr_all_genes_gb": n * nnz_cell * 8 / 1e9,
                    "all_cells_dense_2000hvg_float32_gb": n * 2000 * 4 / 1e9,
                    "all_cells_dense_all_genes_float32_gb": n * st["n_genes"] * 4 / 1e9,
                    "pilot50_cells": int(np.minimum(e.n_mg, 50).sum()),
                    "pilot50_dense_2000hvg_float32_gb": int(np.minimum(e.n_mg, 50).sum()) * 2000 * 4 / 1e9})
    (AUDIT / "memory_estimate.json").write_text(json.dumps(mem, indent=1, default=float))

    fig_coverage(e)
    fig_age_by_gse(e)
    print(json.dumps(mem, indent=1, default=float))
    print(ex.to_string(index=False))


# ================================================================ sex
SEX_SUMMARY = REPO / "data/figure/s2_2_1_sex_summary.csv"
LABEL_NUM = {"Male": 1.0, "Female": 0.0, "Mix": 0.5}
SEX_SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#8c8c8c"]


def stage_sex(argv):
    e = pd.read_csv(BASE / "audit/sample_table.csv")
    e = e[e.eligible][["sample", "GSE", "Model", "Tissue", "scsn", "Sex"]]
    s = pd.read_csv(SEX_SUMMARY)
    s = s[s.Chromosome == "Y"][["GSM", "Y_X_ratio_sum_norm_count"]].rename(columns={"GSM": "sample"})
    d = e.merge(s, on="sample", how="left", validate="one_to_one")
    assert d.Y_X_ratio_sum_norm_count.notna().all()
    d["log10_YX"] = np.log10(d.Y_X_ratio_sum_norm_count + 1e-5)
    d["p_male_gmm"] = np.nan
    d["p_male_gmm_free"] = np.nan
    info = {}
    for sc in ["sc", "sn"]:
        m = d.scsn == sc
        x = d.loc[m, "log10_YX"].to_numpy()
        xm, xf = d.log10_YX[m & (d.Sex == "Male")], d.log10_YX[m & (d.Sex == "Female")]
        mu_m, mu_f = xm.mean(), xf.mean()
        var = (((xm - mu_m) ** 2).sum() + ((xf - mu_f) ** 2).sum()) / (len(xm) + len(xf) - 2)
        w_m = len(xm) / (len(xm) + len(xf))
        lm = np.log(w_m) - (x - mu_m) ** 2 / (2 * var)
        lf = np.log(1 - w_m) - (x - mu_f) ** 2 / (2 * var)
        d.loc[m, "p_male_gmm"] = 1 / (1 + np.exp(lf - lm))
        fit = m & d.Sex.isin(["Male", "Female", "Unknown"])
        g = GaussianMixture(2, random_state=0, n_init=10).fit(d.loc[fit, ["log10_YX"]])
        d.loc[m, "p_male_gmm_free"] = g.predict_proba(d.loc[m, ["log10_YX"]])[:, int(np.argmax(g.means_.ravel()))]
        k = m & d.Sex.isin(["Male", "Female"])
        agree = ((d.p_male_gmm[k] >= 0.5) == (d.Sex[k] == "Male")).mean()
        agree_free = ((d.p_male_gmm_free[k] >= 0.5) == (d.Sex[k] == "Male")).mean()
        info[sc] = {"n_male": len(xm), "n_female": len(xf), "mean_male": mu_m, "mean_female": mu_f,
                    "sd_tied": float(np.sqrt(var)), "weight_male": w_m, "known_label_agreement": float(agree),
                    "free_gmm_known_label_agreement": float(agree_free),
                    "n_unknown": int((m & (d.Sex == "Unknown")).sum())}
    d["sex_num"] = d.Sex.map(LABEL_NUM)
    unk = d.Sex == "Unknown"
    d.loc[unk, "sex_num"] = d.loc[unk, "p_male_gmm"]
    d["sex_source"] = np.where(unk, "gmm_p_male", "label")
    assert d.sex_num.notna().all()
    d.to_csv(BASE / "audit/sex_numeric.csv", index=False)
    pu = d.loc[unk, "sex_num"]
    info["unknown_p_male_quantiles"] = pu.quantile([0, .05, .25, .5, .75, .95, 1]).round(3).to_dict()
    info["unknown_ambiguous_0.1_0.9"] = int(((pu > .1) & (pu < .9)).sum())
    (BASE / "audit/sex_gmm.json").write_text(json.dumps(info, indent=1, default=float))

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True)
    bins = np.arange(-5.1, -1.0, 0.1)
    for ax, sc in zip(axes, ["sc", "sn"]):
        m = d.scsn == sc
        bottom = np.zeros(len(bins) - 1)
        for lab, c in zip(["Male", "Female", "Mix", "Unknown"], SEX_SLOTS):
            h, _ = np.histogram(d.log10_YX[m & (d.Sex == lab)], bins)
            ax.bar(bins[:-1], h, width=0.1, bottom=bottom, align="edge", color=c, label=lab, edgecolor="white", lw=.5)
            bottom += h
        ax2 = ax.twinx()
        o = d[m].sort_values("log10_YX")
        ax2.plot(o.log10_YX, o.p_male_gmm, color="#1f1f1f", lw=1.5)
        ax2.set_ylim(0, 1.05)
        ax2.set_ylabel("GMM P(male)", fontsize=8)
        ax.set_title(f"{sc}: known-label agreement {info[sc]['known_label_agreement']:.1%}", fontsize=10)
        ax.set_xlabel("log10(Y/X ratio + 1e-5), per sample", fontsize=9)
        for s_ in ["top"]:
            ax.spines[s_].set_visible(False)
    axes[0].set_ylabel("samples", fontsize=9)
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(BASE / "fig/sex_gmm.png", dpi=140)
    print(json.dumps(info, indent=1, default=float))


# ================================================================ hvg / build
MG_CACHE = REPO / "data/processed/s2_ddqc_scrublet_CMA/s2_3_3_scVI_only/mg/counts.h5ad"
SAMPLES = BASE / "audit/sample_table.csv"
GENES = INPUT_DIR / "genes.tsv"
N_HVG = 2000
HVG = INPUT_DIR / f"hvg{N_HVG}.tsv"

GENE_MIN_SAMPLE_FRAC = 0.99
OBS_COLS = ["sample", "GSM", "GSE", "Model", "scsn", "Tissue", "tissue_num", "age_weeks", "Age_std", "Sex", "Genotype",
            "Generalized_genotype_std", "Treatment_std"]


def read_lines(path):
    with gzip.open(path, "rt") as f:
        return [l.rstrip("\n") for l in f]


def sample_seed(seed, sample, cls=None):
    key = f"{seed}:{sample}" if cls is None else f"{seed}:{sample}:{cls}"
    return int(hashlib.sha256(key.encode()).hexdigest()[:8], 16) & 0x7FFFFFFF


def eligible():
    s = pd.read_csv(SAMPLES, dtype={"Age": str}, keep_default_na=False, na_values=[""])
    return s[s.eligible].reset_index(drop=True)


def read_features(sample):
    return read_lines(BFM / sample / "features.tsv.gz")


def gene_table(samples, workers):
    with ProcessPoolExecutor(workers) as ex:
        feats = list(ex.map(read_features, samples, chunksize=16))
    freq = pd.Series([g for f in feats for g in set(f)]).value_counts()
    genes = sorted(freq.index[freq >= GENE_MIN_SAMPLE_FRAC * len(samples)])
    g = pd.DataFrame({"gene": genes, "n_samples_missing": [len(samples) - int(freq[x]) for x in genes]})
    g["mt"] = g.gene.str.startswith("mt-")
    g["ribo"] = g.gene.str.match(r"^Rp[sl]\d")
    return g


def stage_hvg(a):
    import anndata as ad
    from s2_3_1_scVI import hvg_seurat_v3_by_batch
    INPUT_DIR.mkdir(parents=True, exist_ok=True)
    if HVG.exists() and not a.overwrite:
        sys.exit(f"refusing to overwrite {HVG}")
    t0 = time.time()
    s = eligible()
    g = gene_table(s["sample"].tolist(), a.workers)
    g.to_csv(GENES, sep="\t", index=False)
    print(f"genes kept: {len(g)} ({time.time() - t0:.0f}s)", flush=True)
    c = ad.read_h5ad(MG_CACHE)
    c = c[c.obs["sample"].isin(set(s["sample"]))]
    cand = g.gene[~(g.mt | g.ribo)]
    cand = [x for x in cand if x in set(c.var_names)]
    c = c[:, cand].copy()
    print(f"HVG input: {c.n_obs} cells x {c.n_vars} candidate genes from the s2_3_3 mg cache", flush=True)
    h, skipped = hvg_seurat_v3_by_batch(c, "GSE", N_HVG)
    h.index.name = "gene"
    h.reset_index().to_csv(HVG, sep="\t", index=False)
    skipped.to_csv(INPUT_DIR / f"{HVG.stem}_skipped_gse.tsv", sep="\t", index=False)
    json.dump({"rule": "seurat_v3 per GSE on raw counts, median rank (s2_3_1 hvg_seurat_v3_by_batch)",
               "input": str(MG_CACHE.relative_to(REPO)), "n_cells": int(c.n_obs), "n_candidates": int(c.n_vars),
               "n_genes_kept_99pct": int(len(g)), "n_gse_used": int(h.n_batches_used.iloc[0]),
               "n_gse_skipped": int(len(skipped)), "n_hvg": int(h.highly_variable.sum()),
               "genes_not_in_cache": int((~g.gene.isin(c.var_names)).sum()), "elapsed_sec": time.time() - t0},
              open(INPUT_DIR / f"{HVG.stem}_manifest.json", "w"), indent=1)
    print(f"HVG done: {h.highly_variable.sum()} genes, {h.n_batches_used.iloc[0]} GSEs used, "
          f"{len(skipped)} skipped ({time.time() - t0:.0f}s)", flush=True)


def build_one(args):
    sample, genes, per_sample, seed, val_frac, seed_class = args
    d = BFM / sample
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False, usecols=["barcode", "cell_type"])
    if ct.barcode.tolist() != read_lines(d / "barcodes.tsv.gz"):
        raise ValueError(f"{sample}: cell_type.tsv.gz barcodes differ from barcodes.tsv.gz")
    rows = np.where(ct.cell_type.values == MG)[0]
    rng = np.random.default_rng(sample_seed(seed, sample, seed_class))
    if 0 < per_sample < len(rows):
        rows = np.sort(rng.choice(rows, per_sample, replace=False))
    n_val = int(round(val_frac * len(rows))) if len(rows) >= 5 else 0
    split = np.array(["train"] * len(rows), dtype=object)
    split[rng.choice(len(rows), n_val, replace=False)] = "val"
    feats = read_features(sample)
    m = sp.csc_matrix(scipy.io.mmread(d / "matrix.mtx.gz"))[:, rows].T.tocsr()
    gpos = pd.Series(np.arange(len(genes)), index=genes).reindex(feats).to_numpy()
    keep = ~np.isnan(gpos)
    m = m[:, np.where(keep)[0]].tocoo()
    x = sp.csr_matrix((m.data.astype(np.float32), (m.row, gpos[keep][m.col].astype(np.int64))),
                      shape=(len(rows), len(genes)), dtype=np.float32)
    return sample, x, ct.barcode.values[rows], split


def stage_build(a):
    import anndata as ad
    out = INPUT_DIR / f"{a.name}.h5ad"
    if out.exists() and not a.overwrite:
        sys.exit(f"refusing to overwrite {out}")
    t0 = time.time()
    s = eligible()
    g = pd.read_csv(GENES, sep="\t")
    h = pd.read_csv(HVG, sep="\t").set_index("gene")
    genes = g.gene.tolist()
    order = sorted(s["sample"], key=lambda x: -(BFM / x / "matrix.mtx.gz").stat().st_size)
    res = {}
    with ProcessPoolExecutor(a.workers) as ex:
        jobs = [(x, genes, a.per_sample, a.seed, a.val_frac, a.seed_class) for x in order]
        for i, r in enumerate(ex.map(build_one, jobs)):
            res[r[0]] = r
            if (i + 1) % 200 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} samples ({time.time() - t0:.0f}s)", flush=True)
    srow = s.set_index("sample")
    xs, obs = [], []
    for smp in s["sample"]:
        _, x, bc, split = res.pop(smp)
        o = pd.DataFrame({"barcode": bc, "split": split})
        for c in OBS_COLS:
            o[c] = smp if c == "sample" else srow.at[smp, c]
        xs.append(x)
        obs.append(o)
    X = sp.vstack(xs, format="csr")
    obs = pd.concat(obs, ignore_index=True)
    obs.index = (obs["sample"] + ":" + obs["barcode"]).values
    assert obs.index.is_unique
    obs["n_counts"] = np.asarray(X.sum(1)).ravel()
    for c in ["sample", "GSM", "GSE", "Model", "scsn", "Tissue", "Age_std", "Sex", "Genotype",
              "Generalized_genotype_std", "Treatment_std", "split"]:
        obs[c] = obs[c].astype(str).astype("category")
    var = g.set_index("gene")
    var["hvg"] = h.reindex(var.index).highly_variable.fillna(False).astype(bool)
    var["hvg_rank"] = h.reindex(var.index).highly_variable_rank
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.write_h5ad(out)
    info = {"name": a.name, "per_sample": a.per_sample, "seed": a.seed, "seed_class": a.seed_class, "val_frac": a.val_frac,
            "seed_rule": "int(sha256(f'{seed}:{sample}')[:8], 16) & 0x7FFFFFFF" if a.seed_class is None else f"int(sha256(f'{{seed}}:{{sample}}:{a.seed_class}')[:8], 16) & 0x7FFFFFFF (s2_3_3_scVI_only)",
            "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "n_hvg": int(var.hvg.sum()), "nnz": int(X.nnz),
            "n_samples": int(obs["sample"].nunique()), "n_gse": int(obs.GSE.nunique()),
            "cells_per_split": obs.split.value_counts().to_dict(), "cells_per_Model": obs.Model.value_counts().to_dict(),
            "elapsed_sec": time.time() - t0}
    (INPUT_DIR / f"{a.name}_manifest.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info, indent=1))


def stage_hvg_build(argv):
    p = argparse.ArgumentParser(prog="s3_1_1_run_kanade.py hvg|build")
    p.add_argument("stage", choices=["hvg", "build"])
    p.add_argument("--per-sample", type=int, default=500)
    p.add_argument("--name", default="cap500_hvg2000")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--seed-class", default=None, help="mg = s2_3_3_scVI_only class seed rule (same cells as scVI)")
    p.add_argument("--val-frac", type=float, default=0.1)
    p.add_argument("--workers", type=int, default=32)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args(argv)
    {"hvg": stage_hvg, "build": stage_build}[a.stage](a)


# ================================================================ train
SUP = ["Model", "age_z", "tissue_z", "sex_z", "scsn"]
PTYPE = ["c", "r", "r", "r", "c"]
CHUNK = 20000


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_commit():
    try:
        c = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True).stdout
        return c + ("-dirty" if dirty.strip() else "")
    except Exception:
        return None


def logcp10k(E):
    E = E / E.sum(1, keepdims=True)
    return np.log1p(1e4 * E).astype(np.float32)


def decode_expr(knd, Z, n_genes):
    out = np.empty((Z.shape[0], n_genes), dtype=np.float32)
    for i in range(0, Z.shape[0], CHUNK):
        mu_nb, _, pi, _ = knd.decode(torch.tensor(Z[i:i + CHUNK]), mini_batch_size=4096)
        out[i:i + CHUNK] = logcp10k(((1 - pi) * mu_nb).numpy().astype(np.float64))
    return out


def stage_train(argv):
    global torch, k3, km
    import torch
    sys.path.insert(0, str(REPO / "src/kanade"))
    import k3_train_kanade as k3  # (applies the label-mapping patch on import)
    import kanade.kanade_module as km
    ap = argparse.ArgumentParser(prog="s3_1_1_run_kanade.py train")
    ap.add_argument("--input", default="cap500_hvg2000")
    ap.add_argument("--run", required=True)
    ap.add_argument("--batch", default="sample", choices=["sample", "GSE"], help="batch_column (sample = GSM_k)")
    ap.add_argument("--unsup-dim", type=int, default=10)
    ap.add_argument("--sup-dim", default="4,4,2,2,2", help="dims for " + ",".join(SUP))
    ap.add_argument("--batch-dim", type=int, default=10)
    ap.add_argument("--epochs", type=int, default=80)
    ap.add_argument("--patience", type=int, default=8)
    ap.add_argument("--mini-batch", type=int, default=256)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--kl", type=float, default=5.0)
    ap.add_argument("--pred-w", type=float, default=30.0)
    ap.add_argument("--batch-w", type=float, default=30.0)
    ap.add_argument("--indep-w", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--float16", action="store_true",
                    help="store the decoded layers (R0/R2) as float16 (full run: ~4.3 GB per layer for 430k cells)")
    a = ap.parse_args(argv)
    assert a.unsup_dim > 0, "unsupervised_dim must be > 0 (CLAUDE.md §4)"

    km.Predictor.forward = k3.predictor_forward_logits
    km.Encoder.forward = k3.encoder_forward_log1p
    k3.KanadeGrouped.sparse_loader = True
    torch.set_num_threads(8)
    torch.manual_seed(a.seed)
    np.random.seed(a.seed)

    out = RUNS / a.run
    if (out / "result.h5ad").exists() and not a.overwrite:
        sys.exit(f"refusing to overwrite {out}")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    inp = INPUT_DIR / f"{a.input}.h5ad"
    full = ad.read_h5ad(inp)
    adata = full[:, full.var.hvg.values].copy()
    del full
    if adata.n_vars != N_HVG:
        raise ValueError(f"expected {N_HVG} HVGs, got {adata.n_vars}; rebuild --input with {HVG.name}")
    obs = adata.obs
    obs["split"] = obs["split"].astype(str)
    train = (obs["split"] == "train").values
    la = np.log2(obs["age_weeks"].astype(float))
    norm = {"age_log2_mean": float(la[train].mean()), "age_log2_sd": float(la[train].std()),
            "tissue_mean": float(obs.tissue_num[train].mean()), "tissue_sd": float(obs.tissue_num[train].std())}
    obs["age_z"] = ((la - norm["age_log2_mean"]) / norm["age_log2_sd"]).astype(np.float32)
    obs["tissue_z"] = ((obs.tissue_num - norm["tissue_mean"]) / norm["tissue_sd"]).astype(np.float32)
    sex = pd.read_csv(SEX_NUMERIC).set_index("sample").sex_num
    obs["sex_num"] = obs["sample"].astype(str).map(sex).astype(float)
    assert obs.sex_num.notna().all(), "samples without sex_num"
    norm.update({"sex_mean": float(obs.sex_num[train].mean()), "sex_sd": float(obs.sex_num[train].std())})
    obs["sex_z"] = ((obs.sex_num - norm["sex_mean"]) / norm["sex_sd"]).astype(np.float32)
    for c in ["Model", "scsn", "sample", a.batch]:
        obs[c] = obs[c].astype(str).astype("category")
    sdim = [int(x) for x in a.sup_dim.split(",")]
    ntarget = [len(obs[c].cat.categories) if t == "c" else 1 for c, t in zip(SUP, PTYPE)]
    num_batch = len(obs[a.batch].cat.categories)
    assert set(obs["sample"][train]) == set(obs["sample"]), "every sample must have training cells"

    loss_kw = {"recon_loss_weight": 1.0, "kl_divergence_weight": a.kl, "predictor_loss_weight": [a.pred_w] * len(SUP),
               "batch_loss_weight": a.batch_w, "independence_loss_weight": a.indep_w}
    torch.cuda.reset_peak_memory_stats()
    knd = k3.KanadeGrouped(adata=adata, supervised_columns=SUP, batch_column=a.batch, dim_supervised_target=ntarget,
                           num_batch=num_batch, supervised_dim=sdim, predictor_type=PTYPE,
                           unsupervised_dim=a.unsup_dim, batch_dim=a.batch_dim, learning_seed=a.seed,
                           mini_batch_size=a.mini_batch, kwargs_loss_fn=loss_kw)
    t1 = time.time()
    sampler = k3.GpuSampler()
    best_ep, n_run = k3.train_early_stop(knd, out, a.epochs, a.lr, a.patience)
    t_train = time.time() - t1
    gpu_stats = sampler.summary()
    knd.save()

    knd.model.eval()
    mus = []
    for i in range(0, adata.n_obs, CHUNK):
        _, mu, _ = knd.projection(adata.X[i:i + CHUNK], mini_batch_size=4096, return_mu_log_var=True)
        mus.append(mu.numpy())
    Z = np.concatenate(mus)
    Zt = torch.tensor(Z)
    Z2 = knd.remove_batch(Zt, additional_removal=["scsn"], replace_values=[0, 0]).numpy()
    ss = knd.dim_dict["sex_z"]
    sex_lab = obs.sex_num.values
    mid = (Z[sex_lab == 1, ss].mean(0) + Z[sex_lab == 0, ss].mean(0)) / 2
    Z2[:, ss] = mid
    head = knd.model.supervised_predictors[SUP.index("sex_z")]
    with torch.no_grad():
        pred = lambda z: head(torch.tensor(z[:, ss]).to(next(head.parameters()).device)).cpu().numpy().ravel() \
            * norm["sex_sd"] + norm["sex_mean"]
        p_all = pred(Z)
        sex_check = {"midpoint_latent": mid.tolist(), "pred_sex_at_midpoint": float(pred(Z2[:1])[0]),
                     "pred_sex_mean_male_cells": float(p_all[sex_lab == 1].mean()),
                     "pred_sex_mean_female_cells": float(p_all[sex_lab == 0].mean()),
                     "pred_sex_mean_mix_cells": float(p_all[sex_lab == 0.5].mean()) if (sex_lab == 0.5).any() else None}
    print("sex standardisation:", sex_check, flush=True)
    # sc/sn reference: mixture of group centroids, weighted by cell fractions in this input.
    # This is equivalent to Z[:, scsn_slice].mean(0) when all labels are sc/sn.
    sl = knd.dim_dict["scsn"]
    scsn_labels = obs["scsn"].astype(str).to_numpy()
    is_sc, is_sn = scsn_labels == "sc", scsn_labels == "sn"
    n_sc, n_sn = int(is_sc.sum()), int(is_sn.sum())
    if n_sc == 0 or n_sn == 0 or n_sc + n_sn != adata.n_obs:
        raise ValueError(f"expected both sc and sn labels only; got sc={n_sc}, sn={n_sn}, total={adata.n_obs}")
    p_sn = n_sn / (n_sc + n_sn)
    mean_sc = Z[is_sc, sl].mean(axis=0)
    mean_sn = Z[is_sn, sl].mean(axis=0)
    mean_mix = (1 - p_sn) * mean_sc + p_sn * mean_sn
    Z2[:, sl] = mean_mix
    scsn_reference = {"type": "input_cell_fraction_weighted_mean", "n_sc": n_sc, "n_sn": n_sn, "fraction_sn": p_sn, "mean_sc": mean_sc.tolist(), "mean_sn": mean_sn.tolist(), "mean_mix": mean_mix.tolist()}
    print("scsn standardisation:", scsn_reference, flush=True)
    dims = {k: [v.start, v.stop] for k, v in knd.dim_dict.items()}

    res = ad.AnnData(X=sp.csr_matrix(adata.X), obs=adata.obs.copy(), var=adata.var.copy())
    ldt = np.float16 if a.float16 else np.float32
    for L, z in [("R0", Z), ("R2", Z2)]:
        res.layers[L] = decode_expr(knd, z, adata.n_vars).astype(ldt)
    X = sp.csr_matrix(adata.X, dtype=np.float64)
    lib = np.asarray(X.sum(1)).ravel()
    lib[lib == 0] = 1
    res.layers["raw_logcp10k_hvg"] = sp.csr_matrix(sp.diags(1e4 / lib) @ X).log1p().astype(np.float32)
    res.obsm["Z_mu"] = Z
    res.obsm["Z_R2"] = Z2
    res.uns["kanade_dims"] = json.dumps(dims)
    res.uns["kanade_label_maps"] = json.dumps({k: {str(kk): int(vv) for kk, vv in v.items()}
                                               for k, v in knd.train_loader.y_map_dict.items()})
    res.write_h5ad(out / "result.h5ad")

    import kanade
    kanade_dir = Path(kanade.__file__).resolve().parents[1]
    kc = subprocess.run(["git", "-C", str(kanade_dir), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    hist = pd.read_csv(out / "loss_history.csv")
    manifest = {
        "run": a.run, "args": vars(a), "argv": sys.argv, "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "kanade": {"repo": str(kanade_dir.relative_to(REPO)), "commit": kc, "upstream_modified": False,
                   "runtime_patches": "src/kanade/k3_train_kanade.py: convert_category_fixed, "
                                      "predictor_forward_logits, encoder_forward_log1p, SparseLoader, KanadeGrouped "
                                      "(obs.split), train_early_stop",
                   "k3_sha256": sha256(k3.__file__)},
        "script_sha256": sha256(__file__), "git_commit": git_commit(),
        "versions": {"torch": torch.__version__, "anndata": ad.__version__, "numpy": np.__version__,
                     "cuda": torch.version.cuda, "gpu": k3.gpu_name()},
        "input": {"h5ad": str(inp.relative_to(REPO)), "manifest": json.loads((INPUT_DIR / f"{a.input}_manifest.json").read_text()),
                  "hvg": str(HVG.relative_to(REPO)) + " (var.hvg)"},
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "n_train": int(train.sum()),
        "n_val": int((~train).sum()), "num_batch": num_batch,
        "batch_column": "sample (GSM_k)" if a.batch == "sample" else a.batch, "supervised_columns": SUP, "predictor_type": PTYPE,
        "supervised_dim": sdim, "unsupervised_dim": a.unsup_dim, "batch_dim": a.batch_dim, "dims": dims,
        "target_normalisation": norm, "tissue_coding": {"Cortex": 1, "Both (Cortex;Hippocampus)": 0.5, "Hippocampus": 0},
        "loss_weights": loss_kw, "seed": a.seed, "epochs_run": n_run, "epoch_used": best_ep,
        "best_val_criterion": float(hist.val_criterion.min()),
        "latent": "posterior mean (projection return_mu_log_var=True)",
        "conditions": {"R0": "no removal",
                       "R2": "batch -> 0, scsn -> cell-fraction-weighted mean of sc/sn latent centroids, sex -> midpoint of Male / Female mean latent (main)"},
        "scsn_reference": scsn_reference,
        "sex_standardisation_check": sex_check, "sex_coding": "Male 1 / Female 0 / Mix 0.5 (label), Unknown = GMM P(male)",
        "layer_dtype": "float16" if a.float16 else "float32",
        "expression_definition": f"layers R0/R2 = log1p(1e4 * E / sum(E)), E = (1 - pi) * mu_nb over the {N_HVG:,} HVGs; "
                                 "scale latent cancels; model-based expected abundance, NOT counts. "
                                 "raw_logcp10k_hvg = log1p(CP10K) of observed counts over the same HVGs.",
        "train_sec": round(t_train, 1), "total_sec": round(time.time() - t0, 1),
        "peak_vram_gb": round(torch.cuda.max_memory_allocated() / 1e9, 2) if torch.cuda.is_available() else 0,
        "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2), "gpu_stats_training": gpu_stats,
    }
    (out / "model_manifest.json").write_text(json.dumps(manifest, indent=1, default=str))
    print(json.dumps({k: manifest[k] for k in ["run", "epochs_run", "epoch_used", "best_val_criterion", "train_sec",
                                              "peak_vram_gb", "peak_rss_gb"]}, indent=1))


def main():
    stages = {"audit": stage_audit, "sex": stage_sex, "hvg": stage_hvg_build, "build": stage_hvg_build,
              "train": stage_train}
    if len(sys.argv) < 2 or sys.argv[1] not in stages:
        sys.exit(__doc__.split("---- audit")[0] + f"\nusage: {sys.argv[0]} {{{','.join(stages)}}} [args]")
    st, rest = sys.argv[1], sys.argv[2:]
    stages[st]([st] + rest if st in ("hvg", "build") else rest)


if __name__ == "__main__":
    main()
