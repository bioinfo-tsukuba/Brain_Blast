"""s3_1_4: summary CSVs for the s3 figures (main 1 panel + supplementary), written to data/figure/s3_1_4_*.

Reads only (never rewrites) the s3_1_1-3 outputs under data/processed/s3_kanade/ (env var S3_KANADE_DIR overrides);
output dir data/figure/ (env var S3_FIGURE_DIR overrides, use /tmp for tests). An existing output is refused unless
--overwrite. Usage (tools/kanade-env):
  python script/s3_1_4_figure_csv.py tables [--overwrite]   # everything except the cell UMAP (~1 min)
  python script/s3_1_4_figure_csv.py upset  [--overwrite]   # UpSet input from data/processed/s3_kanade/analysis/lmm/lmm_coef.csv
  python script/s3_1_4_figure_csv.py umap   [--overwrite]   # cell UMAP raw vs R2, seed 0 (reads result.h5ad)

Panels -> files (all s3_1_4_<name>.csv; columns described in s3_1_4_manifest.json):
  Main      trajectory          S_WT / S_AD per Tissue x age band of MAIN_GENES (fixed before plotting, user
                                2026-10-19), layer R2_mean (main) and raw_pb (supple 4). GSE-balanced means as in
                                s3_1_3 bands; group interval = GSE bootstrap within the group (B = 1000, rng 0);
                                R2 seed min / max of S. Delta / interval / robust copied from trajectory_summary.
                                draw = line inside Gate 1 (17-65 w), point outside.
            trajectory_samples  sample x HVG pseudobulk (dots), wide: recon_<gene> (R2 seed 0), raw_<gene> (raw_pb)
  Supple 1  design_strata, design_samples, design_gse, design_ad_genotype, design_confounding
  Supple 2  (batch mixing: LISI version in s3_2_1_redo_mixing_score_by_LISI.py -> s3_2_1_batch_mixing.csv),
            batch_within_study (per within-study stratum: slope of the layer's effect vs raw and vs R0),
            batch_within_study_genes (per gene: GSE-mean within-study AD - WT, raw_pb / R0 / R2),
            batch_markers, batch_genewise (corrected vs raw per gene), batch_umap (umap stage)
  Supple 3  seed_agreement (by |Delta| bin: 3-seed sign agreement, seed range, raw / within-study agreement),
            delta_estimates (gene x stratum: R2 Delta, seed range, within-study, raw, R0)
  Supple 5  cluster_tree (linkage, read by s3_1_5), cluster_genes (s3_1_3 Ward tree of the Delta age pattern cut at
            K = 3 for the figures; K = 8 column dropped, user 2026-10-23 (recover it from cluster_tree);
            gene PCA on the same pattern matrix, replaces the gene UMAP, user 2026-10-19: corr_pc_*; the same PCA on
            the raw_pb Delta pattern of the same genes x strata: raw_pc_*, user 2026-10-22; Ward on that raw pattern
            cut at K = 3: cluster_k3_raw, user 2026-10-23),
            cluster_profiles, cluster_go,
            cluster_pca (loadings), cluster_pca_go (preranked GO along PC1 / PC2), cluster_pca_themes (significant
            terms of each PC end grouped into themes by SapBERT name similarity + gene overlap, to label the axes;
            SapBERT runs offline in a subprocess of SAPBERT_PY)
Env: tools/kanade-env
"""
import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("s313", REPO / "script/s3_1_3_tissue_age_analysis.py")
s313 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s313)

BASE = s313.BASE
ANA, PB, RUNS = s313.OUT, s313.PB, s313.RUNS
FIGDIR = Path(os.environ.get("S3_FIGURE_DIR", REPO / "data/figure"))
PREFIX = "s3_1_4_"
MANIFEST = FIGDIR / f"{PREFIX}manifest.json"
SEEDS, BANDS, BAND_EDGES, TISSUES = s313.SEEDS, s313.BANDS, s313.BAND_EDGES, s313.TISSUES
CURVE_WINDOW = s313.CURVE_WINDOW
N_BOOT = 1000
# fixed before plotting (user 2026-10-19): up in AD with age / lower in AD
MAIN_GENES = {"up": ["Cst7", "Lpl", "Spp1", "Cd74", "Ccl3", "Apoe"], "down": ["Maf", "Hlf", "Tmem119", "P2ry12"]}
MAIN_GENES = {"up": ["Ank3", "Maf", "Apoe", "Erbb4", "Mrc1", "Igf1"], "down": []}
# clusters whose GO terms are neural / synaptic (REPORT 5.3): ambient RNA suspected, not read as microglia programs
NEURAL_CLUSTERS = [3, 4, 6, 7]
K_FIG = 3  # figure cut of the same Ward tree (user 2026-10-19, chosen from the tree; K = 8 fixed in advance kept)
CF = f"cluster_k{K_FIG}"
DELTA_BINS = [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.5, np.inf]
# gene PCA of the Ward input + axis labels (user 2026-10-19)
N_PC = 3  # PCs written; PC1 + PC2 = 94% of the pattern variance
N_PC_GO = 2  # PCs with GO / themes
PC_GO_MIN = 5  # term genes among the clustered (GO-annotated) genes
SAPBERT_PY = Path("/data01/iharuto/miniconda3/envs/scibert_env/bin/python")
SAPBERT = "cambridgeltl/SapBERT-from-PubMedBERT-fulltext"
THEME_W_TEXT = 0.5  # theme distance = 1 - (w * SapBERT cosine + (1 - w) * gene Jaccard), average linkage
THEME_CUT = 0.5  # distance cut of that tree
UMAP_CELLS = 20000
UMAP_SEED_RUN = 0


def log(*a):
    print(*a, flush=True)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write(df, name, desc, outputs, overwrite, **kw):
    p = FIGDIR / f"{PREFIX}{name}.csv"
    if p.exists() and not overwrite:
        sys.exit(f"{p} exists (use --overwrite)")
    df.to_csv(p, index=False, float_format="%.5g", **kw)
    outputs[p.name] = {"rows": len(df), "description": desc, "columns": list(df.columns)}
    log(f"{p.relative_to(REPO) if p.is_relative_to(REPO) else p}: {len(df)} rows")


def update_manifest(stage, info):
    m = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    m["script"] = str(Path(__file__).relative_to(REPO))
    m["script_sha256"] = sha256(__file__)
    m.setdefault("stages", {})[stage] = info
    MANIFEST.write_text(json.dumps(m, indent=1))


def band_cols(df):
    lo_hi = df.band.str.split("-", expand=True).astype(float)
    df.insert(df.columns.get_loc("band") + 1, "band_lo", lo_hi[0])
    df.insert(df.columns.get_loc("band") + 2, "band_hi", lo_hi[1])
    df.insert(df.columns.get_loc("band") + 3, "band_mid", np.sqrt(lo_hi[0] * lo_hi[1]))
    df.insert(df.columns.get_loc("band") + 4, "in_gate1",
              (lo_hi[0] >= CURVE_WINDOW[0]) & (lo_hi[1] <= CURVE_WINDOW[1]))
    return df


def seeds_runs():
    return {s: RUNS / s313.RUN_FMT.format(s) for s in SEEDS}


# ------------------------------------------------------------------------------------------------ main panel
def group_mean_boot(X, st_g, rng):
    """GSE-balanced mean of one group (rows of X = samples of st_g) + GSE bootstrap 95% interval within the group."""
    g, G = s313.gse_means(X, st_g)
    G = np.asarray(G)
    m = G.mean(0)
    if len(g) < 2:
        return m, np.full_like(m, np.nan), np.full_like(m, np.nan), len(g)
    W = rng.multinomial(len(g), np.ones(len(g)) / len(g), size=N_BOOT).astype(np.float64)
    b = (W @ G) / len(g)
    lo, hi = np.percentile(b, [2.5, 97.5], axis=0)
    return m, lo, hi, len(g)


def tab_trajectory(T, outputs, ow):
    names = ["R2_mean", "raw_pb"] + [f"R2_seed{s}" for s in SEEDS]
    st, gnames, mats_all = s313.load_pb(names)
    st = s313.add_band(st)
    main = MAIN_GENES["up"] + MAIN_GENES["down"]
    genes = [g for g in main if g in set(gnames)]  # R2 exists only for the HVGs (model genes)
    if len(genes) < len(main):
        log("WARNING: main genes not in HVGs, left out of trajectory:", [g for g in main if g not in genes])
    gi = pd.Index(gnames).get_indexer(genes)
    mats = {k: v[:, gi].astype(np.float64) for k, v in mats_all.items()}
    rng = np.random.default_rng(0)
    S = pd.read_csv(ANA / "band_strata.csv").set_index(["Tissue", "band"])
    rows = []
    for t in TISSUES:
        for b in BANDS:
            h = st[(st.Tissue == t) & (st.band == b)]
            if not len(h):
                continue
            flag = S.flag.get((t, b), np.nan)
            for m in ["WT", "AD"]:
                hm = h[h.Model == m]
                if not len(hm):
                    continue
                ix = st.index.get_indexer(hm.index)
                seedS = np.stack([s313.gse_means(mats[f"R2_seed{s}"][ix], hm)[1].mean(0) for s in SEEDS])
                for layer in ["R2_mean", "raw_pb"]:
                    mu, lo, hi, ng = group_mean_boot(mats[layer][ix], hm, rng)
                    for k, g in enumerate(genes):
                        rows.append({"layer": layer, "gene": g, "direction": "up" if g in MAIN_GENES["up"] else "down",
                                     "Tissue": t, "band": b, "stratum_flag": flag, "Model": m, "S": mu[k],
                                     "S_lo": lo[k], "S_hi": hi[k],
                                     "S_seed_min": seedS[:, k].min() if layer == "R2_mean" else np.nan,
                                     "S_seed_max": seedS[:, k].max() if layer == "R2_mean" else np.nan,
                                     "n_samples": len(hm), "n_GSE": ng})
    D = band_cols(pd.DataFrame(rows))
    D["draw"] = np.where(D.in_gate1, "line", "point")
    # consistency with s3_1_3 bands (S_WT / S_AD of the strata with both Models)
    Tm = T[T.gene.isin(genes)].set_index(["gene", "Tissue", "band"])
    for layer, pre in [("R2_mean", ""), ("raw_pb", "raw_")]:
        for m in ["WT", "AD"]:
            x = D[(D.layer == layer) & (D.Model == m)].set_index(["gene", "Tissue", "band"]).S
            j = x.index.intersection(Tm.index)
            assert np.allclose(x.loc[j], Tm.loc[j, f"{pre}S_{m}"], atol=2e-3), f"S mismatch {layer} {m}"
    # AD - WT from trajectory_summary (bootstrap over all GSEs of the stratum, as in s3_1_3)
    keep = ["delta", "lo", "hi", "delta_seed_min", "delta_seed_max", "seeds_same_sign", "within", "within_lo",
            "within_hi", "delta_R0", "raw_delta", "raw_lo", "raw_hi", "raw_within", "robust", "within_same_sign"]
    dl = T[T.gene.isin(genes)][["gene", "Tissue", "band"] + keep]
    write(D, "trajectory", "Main (R2_mean) / Supple 4 (raw_pb): GSE-balanced band mean S per Model of the main "
          "genes; S_lo/S_hi = GSE bootstrap within the group; S_seed_min/max = R2 seeds; draw = line in Gate 1 "
          "(17-65 w) else point. stratum_flag NA_no_AD/NA_no_WT: one Model only (no Delta, no extrapolation).",
          outputs, ow)
    dl = band_cols(dl.copy())
    write(dl, "trajectory_delta", "Main / Supple 3: AD - WT of the main genes per stratum (copied from "
          "analysis/trajectory_summary.csv.gz): R2_mean Delta + GSE bootstrap interval + seed range, within-study "
          "Delta, R0 Delta, raw_pb Delta, robust call.", outputs, ow)
    # per-sample pseudobulk, all HVGs, wide (user 2026-10-22): recon_<gene> = R2 seed 0, raw_<gene> = raw_pb
    x = st[["GSE", "Model", "Tissue", "scsn", "age_weeks", "band", "Sex", "Generalized_genotype_std",
            "n_cells"]].copy()
    x.insert(0, "sample", st.index)
    x = pd.concat([x.reset_index(drop=True),
                   pd.DataFrame(mats_all[f"R2_seed{UMAP_SEED_RUN}"], columns=[f"recon_{g}" for g in gnames]),
                   pd.DataFrame(mats_all["raw_pb"], columns=[f"raw_{g}" for g in gnames])], axis=1)
    write(x, "trajectory_samples", f"Main / Supple 4 dots: per-sample pseudobulk (mean over the sample's cells) of "
          f"all {len(gnames)} HVGs, one row per sample; recon_<gene> = R2 layer of seed {UMAP_SEED_RUN}, raw_<gene> = "
          "raw_pb (log1p CP10K of summed counts over the HVGs); replicate unit = sample.", outputs, ow)


# ------------------------------------------------------------------------------------------------ supple 1
def tab_design(outputs, ow):
    st = s313.add_band(pd.read_csv(PB / "samples.csv", index_col=0))
    gd = pd.read_csv(BASE / "audit/gse_design.csv")
    S = band_cols(pd.read_csv(ANA / "band_strata.csv"))
    write(S, "design_strata", "Supple 1 (A1): per Tissue x age band: AD / WT samples, GSEs, cells, within-study "
          "GSEs, flag (ok >= 2 GSE per side, thin, NA_no_AD / NA_no_WT), sn fraction, sex.", outputs, ow)
    x = st.reset_index().rename(columns={"index": "sample"})
    x = x.merge(gd[["GSE", "design", "n_ages"]].rename(columns={"design": "GSE_design", "n_ages": "GSE_n_ages"}),
                on="GSE", how="left")
    assert x.GSE_design.notna().all()
    write(x, "design_samples", "Supple 1 (A2): one row per sample (1,365) with GSE, Model, Tissue, age, band, "
          "genotype, scsn; GSE_design (AD+WT / AD_only / WT_only), GSE_n_ages.", outputs, ow)
    g = gd[gd.GSE.isin(st.GSE)].copy()
    agg = st.groupby("GSE").agg(age_min=("age_weeks", "min"), age_max=("age_weeks", "max"),
                                tissue_set=("Tissue", lambda v: ";".join(sorted(set(v)))))
    g = g.merge(agg, left_on="GSE", right_index=True)
    write(g, "design_gse", "Supple 1 (A2): one row per GSE (261): design, n_ages, ages, Tissue, scsn, AD genotypes.",
          outputs, ow)
    a = st[st.Model == "AD"]
    c = (a.groupby(["Tissue", "band", "Generalized_genotype_std"])
         .agg(n_samples=("GSE", "size"), n_GSE=("GSE", "nunique")).reset_index())
    c["frac_samples"] = c.n_samples / c.groupby(["Tissue", "band"]).n_samples.transform("sum")
    c = band_cols(c)
    write(c, "design_ad_genotype", "Supple 1 (A3): AD samples per Tissue x age band x generalized genotype; "
          "frac_samples within Tissue x band.", outputs, ow)
    write(pd.read_csv(BASE / "audit/confounding.csv"), "design_confounding", "Supple 1: association of GSE with "
          "Tissue / scsn / age band / Model (Cramer's V, s3_1_1 audit).", outputs, ow)


# ------------------------------------------------------------------------------------------------ supple 2
def stack_eval(fname):
    out = []
    for s, d in seeds_runs().items():
        x = pd.read_csv(d / "eval" / fname)
        x.insert(0, "seed", s)
        out.append(x)
    return pd.concat(out, ignore_index=True)


def tab_batch(outputs, ow):
    a = stack_eval("within_study_ad.csv")
    a.insert(1, "effect", "AD_minus_WT")
    b = stack_eval("within_study_age.csv")
    b.insert(1, "effect", "age_slope_log2w")
    write(pd.concat([a, b], ignore_index=True), "batch_within_study",
          "Supple 2 (B3): per within-study stratum (AD_minus_WT: GSE x Tissue x age x scsn with AD and WT; "
          "age_slope: GSE x Tissue x scsn x Model with >= 3 ages) and layer: effect of the layer regressed on the "
          "raw effect (slope_vs_raw) and on the R0 reconstruction effect (slope_vs_R0, through the origin, over all "
          "HVGs / markers). slope_vs_R0 = fraction of the within-study effect kept after the correction. "
          "From runs/<run>/eval/within_study_*.csv.", outputs, ow)
    # gene-level within-study AD - WT (pseudobulk of s3_1_3), GSE mean over strata
    names = ["raw_pb", "R0_mean", "R2_mean"] + [f"R2_seed{s}" for s in SEEDS]
    st, genes, mats = s313.load_pb(names)
    effs = {n: [] for n in names}
    gse = []
    for (g, t, age, sc), h in st.groupby(["GSE", "Tissue", "age_weeks", "scsn"]):
        ia = st.index.get_indexer(h.index[h.Model == "AD"])
        iw = st.index.get_indexer(h.index[h.Model == "WT"])
        if len(ia) == 0 or len(iw) == 0:
            continue
        gse.append(g)
        for n in names:
            effs[n].append(mats[n][ia].mean(0) - mats[n][iw].mean(0))
    gse = pd.Series(gse)
    out = pd.DataFrame({"gene": genes})
    for n in names:
        E = pd.DataFrame(np.array(effs[n]))
        out[f"within_delta_{n}"] = E.groupby(gse.to_numpy()).mean().mean(0).to_numpy()
    out["n_strata"], out["n_GSE"] = len(gse), gse.nunique()
    x, y = out.within_delta_R0_mean.to_numpy(), out.within_delta_R2_mean.to_numpy()
    log("gene-level within-study slope R2_mean vs R0_mean (origin):", round(float((x * y).sum() / (x * x).sum()), 3))
    write(out, "batch_within_study_genes", "Supple 2 (B3 scatter): per gene, within-study AD - WT (strata GSE x "
          "Tissue x age x scsn with both Models; strata averaged within GSE, then over GSEs) for raw_pb, R0_mean, "
          "R2_mean, R2 seeds (per-sample pseudobulk of s3_1_3). Note: per stratum R2 keeps ~0.62 of the R0 "
          "effect (batch_within_study), but averaged over strata the slope R2 ~ R0 is ~1.1-1.2: the component "
          "shared across studies is kept, the study-specific part is removed.", outputs, ow)
    write(stack_eval("markers.csv"), "batch_markers", "Supple 2 (B5): a priori markers, across-sample Pearson r and "
          "SD / mean ratio of each layer vs raw_logcp10k_hvg (per-sample mean). From runs/<run>/eval/markers.csv.",
          outputs, ow)
    write(stack_eval("genewise.csv"), "batch_genewise", "Supple 2 (B5): all HVGs, across-sample Pearson r and SD "
          "ratio of R2 vs raw. From runs/<run>/eval/genewise.csv.", outputs, ow)


# ------------------------------------------------------------------------------------------------ supple 3
def tab_seed(T, outputs, ow):
    x = T[T.Tissue.isin(["Cortex", "Hippocampus"]) & (T.flag == "ok")].copy()
    x["abs_delta_bin"] = pd.cut(x.delta.abs(), DELTA_BINS, right=False).astype(str)
    x["seed_range"] = x.delta_seed_max - x.delta_seed_min
    x["raw_same_sign"] = np.sign(x.raw_delta) == np.sign(x.delta)
    hw = x.within.notna()
    x["within_same"] = np.where(hw, np.sign(x.within) == np.sign(x.delta), np.nan)
    rows = []
    for (t, bn), h in list(x.groupby(["Tissue", "abs_delta_bin"])) + [(("all", b), h) for b, h in
                                                                       x.groupby("abs_delta_bin")]:
        rows.append({"Tissue": t, "abs_delta_bin": bn, "bin_lo": float(bn.split(",")[0][1:]), "n": len(h),
                     "frac_seeds_same_sign": h.seeds_same_sign.mean(), "seed_range_median": h.seed_range.median(),
                     "seed_range_q25": h.seed_range.quantile(0.25), "seed_range_q75": h.seed_range.quantile(0.75),
                     "frac_raw_same_sign": h.raw_same_sign.mean(), "n_within": int(h.within.notna().sum()),
                     "frac_within_same_sign": pd.to_numeric(h.within_same, errors="coerce").mean()})
    r = pd.DataFrame(rows).sort_values(["Tissue", "bin_lo"])
    log(r[r.Tissue == "all"].to_string(index=False))
    write(r, "seed_agreement", "Supple 3 (B6): gene x stratum pairs of the ok Cortex / Hippocampus strata binned by "
          "|Delta R2_mean|: fraction with the same sign in all 3 seeds, seed range (max - min), fraction with the "
          "same sign as raw_pb Delta and as within-study Delta (strata with within-study GSEs).", outputs, ow)
    keep = ["gene", "Tissue", "band", "flag", "delta", "lo", "hi", "delta_seed_min", "delta_seed_max",
            "seeds_same_sign", "within", "within_lo", "within_hi", "delta_R0", "raw_delta", "raw_lo", "raw_hi",
            "raw_within", "robust"]
    write(band_cols(T[keep].copy()), "delta_estimates", "Supple 3 (C2): all HVGs x strata with AD and WT: "
          "R2_mean Delta (+ GSE bootstrap, seed range), within-study Delta, R0 Delta, raw_pb Delta (+ bootstrap).",
          outputs, ow)


# ------------------------------------------------------------------------------------------------ supple 5
SAPBERT_CODE = """
import json, sys
import numpy as np, torch
from transformers import AutoModel, AutoTokenizer
names = json.load(sys.stdin)
tok, mod = AutoTokenizer.from_pretrained(sys.argv[1]), AutoModel.from_pretrained(sys.argv[1]).eval()
out = []
with torch.no_grad():
    for i in range(0, len(names), 128):
        b = tok(names[i:i + 128], padding="max_length", max_length=25, truncation=True, return_tensors="pt")
        out.append(mod(**b).last_hidden_state[:, 0].numpy())
np.save(sys.argv[2], np.concatenate(out))
"""


def sapbert_embed(names):
    """L2-normalized SapBERT [CLS] embeddings (max_length 25 as in the SapBERT README), HF cache only."""
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "emb.npy"
        subprocess.run([str(SAPBERT_PY), "-I", "-c", SAPBERT_CODE, SAPBERT, str(f)], input=json.dumps(names),
                       text=True, check=True, cwd=d, env={**os.environ, "HF_HUB_OFFLINE": "1",
                                                          "TRANSFORMERS_VERBOSITY": "error"})
        E = np.load(f)
    assert len(E) == len(names)
    return E / np.linalg.norm(E, axis=1, keepdims=True)


def sapbert_revision():
    hub = Path(os.environ.get("HF_HOME", Path.home() / ".cache/huggingface")) / "hub"
    ref = hub / f"models--{SAPBERT.replace('/', '--')}" / "refs/main"
    return ref.read_text().strip() if ref.exists() else None


def gene_pca(P):
    """PCA (centred, unscaled) of the pattern matrix; sign of each PC set so that its loadings sum > 0."""
    X = P.to_numpy(float)
    X = X - X.mean(0)
    _, S, Vt = np.linalg.svd(X, full_matrices=False)
    Vt = Vt * np.sign(Vt.sum(1, keepdims=True))
    return X @ Vt.T, Vt, S ** 2 / (S ** 2).sum()


def pc_go(genes, scores, annot, sets, names):
    """Preranked GO along each PC: term genes vs the other GO-annotated clustered genes, two-sided Mann-Whitney,
    BH within PC. auc = P(term gene score > other score); side '+' if auc > 0.5."""
    from scipy.stats import mannwhitneyu
    keep = np.isin(genes, list(annot))
    genes, scores = genes[keep], scores[keep]
    rows = []
    for t, gs in sets.items():
        m = np.isin(genes, list(gs))
        n1 = int(m.sum())
        if n1 < PC_GO_MIN or len(genes) - n1 < PC_GO_MIN:
            continue
        for j in range(N_PC_GO):
            u, p = mannwhitneyu(scores[m, j], scores[~m, j], alternative="two-sided")
            rows.append({"pc": j + 1, "term": t, "name": names.get(t, ""), "n_genes": n1, "n_universe": len(genes),
                         "auc": u / (n1 * (len(genes) - n1)), "mean_score": scores[m, j].mean(), "p": p,
                         **{f"pc{i + 1}_mean": scores[m, i].mean() for i in range(N_PC_GO)},
                         "genes": ",".join(sorted(genes[m]))})
    R = pd.DataFrame(rows)
    R["q"] = R.groupby("pc").p.transform(lambda v: s313.bh(v.to_numpy()))
    R.insert(R.columns.get_loc("auc") + 1, "side", np.where(R.auc > 0.5, "+", "-"))
    return R


def pc_themes(R, G, scores):
    """Group the q < 0.05 terms of each PC x side: average linkage on 1 - (w cos_SapBERT + (1 - w) Jaccard),
    cut at THEME_CUT. Theme order and representative term = smallest p."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    S = R[R.q < 0.05].sort_values(["pc", "side", "p", "term"]).copy()
    uniq = S.drop_duplicates("term")
    E = dict(zip(uniq.term, sapbert_embed(uniq.name.tolist())))
    gi = {g: i for i, g in enumerate(G.gene)}
    neural = G.cluster.isin(NEURAL_CLUSTERS).to_numpy()
    S["theme"] = 0
    rows = []
    for (pc, side), h in S.groupby(["pc", "side"], sort=False):
        gsets = [set(x.split(",")) for x in h.genes]
        if len(h) == 1:
            lab = np.array([1])
        else:
            e = np.stack([E[t] for t in h.term])
            J = np.array([[len(a & b) / len(a | b) for b in gsets] for a in gsets])
            D = np.clip(1 - (THEME_W_TEXT * (e @ e.T) + (1 - THEME_W_TEXT) * J), 0, None)
            np.fill_diagonal(D, 0)
            lab = fcluster(linkage(squareform(D, checks=False), "average"), THEME_CUT, criterion="distance")
        order = {c: i + 1 for i, c in enumerate(pd.unique(lab))}  # h sorted by p -> theme 1 holds the best term
        lab = np.array([order[c] for c in lab])
        S.loc[h.index, "theme"] = lab
        for th in range(1, lab.max() + 1):
            hh = h[lab == th]
            idx = sorted({gi[g] for x in hh.genes for g in x.split(",")})
            rows.append({"pc": pc, "side": side, "theme": th, "rep_term": hh.term.iloc[0],
                         "rep_name": hh.name.iloc[0], "n_terms": len(hh), "min_p": hh.p.iloc[0],
                         "min_q": hh.q.iloc[0], "rep_auc": hh.auc.iloc[0], "top_terms": "; ".join(hh.name.head(5)),
                         "n_genes": len(idx), "neural_go_k8_frac": neural[idx].mean(),
                         **{f"pc{i + 1}_mean": scores[idx, i].mean() for i in range(N_PC_GO)}})
    return S, pd.DataFrame(rows)


def tab_clusters(T, outputs, ow):
    from scipy.cluster.hierarchy import fcluster, linkage
    G = pd.read_csv(ANA / "gene_clusters.csv")
    dcols = [c for c in G.columns if c.startswith("delta_")]
    P = G[dcols].div(G[dcols].abs().max(axis=1), axis=0)  # same pattern matrix as s3_1_3 clusters (Ward input)
    # coarser cut of the same Ward tree (user 2026-10-19: K = 3 for the figures, chosen from the tree; K = 8 kept)
    Z = linkage(P.to_numpy(), method="ward")
    assert (fcluster(Z, s313.K_CLUSTERS, criterion="maxclust") == G.cluster.to_numpy()).all(), "tree != s3_1_3"
    G.insert(2, CF, fcluster(Z, K_FIG, criterion="maxclust"))
    G.insert(3, "neural_go_cluster_k8", G.cluster.isin(NEURAL_CLUSTERS))
    nf = G.groupby(CF).neural_go_cluster_k8.mean()
    G.insert(4, f"k{K_FIG}_neural_frac", G[CF].map(nf))
    scores, Vt, ev = gene_pca(P)
    # same PCA on the raw_pb Delta of the same genes x strata (user 2026-10-22)
    t = T[T.gene.isin(G.gene) & T.Tissue.isin(TISSUES)]
    R = (t.assign(col="delta_" + t.Tissue.str[:4] + "_" + t.band)
         .pivot(index="gene", columns="col", values="raw_delta").reindex(index=G.gene, columns=dcols))
    assert R.notna().all().all(), "raw_delta missing for a clustered gene x stratum"
    P_raw = R.div(R.abs().max(axis=1), axis=0)
    scores_raw, Vt_raw, ev_raw = gene_pca(P_raw)
    # same Ward + K_FIG cut on the raw pattern (user 2026-10-23: overlap with cluster_k3 computed by the user)
    G.insert(3, f"{CF}_raw", fcluster(linkage(P_raw.to_numpy(), method="ward"), K_FIG, criterion="maxclust"))
    log(pd.crosstab(G[CF], G[f"{CF}_raw"]).to_string())
    for j in range(N_PC):
        G.insert(6 + j, f"corr_pc_{j + 1}", scores[:, j])
    for j in range(N_PC):
        G.insert(6 + N_PC + j, f"raw_pc_{j + 1}", scores_raw[:, j])
    main = {g: d for d, gl in MAIN_GENES.items() for g in gl}
    G.insert(6 + 2 * N_PC, "main_gene", G.gene.map(main).fillna(""))
    log("PCA var explained (corrected):", np.round(ev[:5], 3))
    log("PCA var explained (raw):", np.round(ev_raw[:5], 3))
    log(pd.crosstab(G.cluster, G[CF]).to_string())
    # the tree itself: one row per merge (scipy linkage), cut heights for K = 2..10
    tr = pd.DataFrame(Z, columns=["child_1", "child_2", "height", "n_leaves"])
    tr.insert(0, "node", np.arange(len(G), len(G) + len(tr)))
    tr[["child_1", "child_2", "n_leaves"]] = tr[["child_1", "child_2", "n_leaves"]].astype(int)
    tr["K_after_merge"] = len(G) - np.arange(1, len(tr) + 1)
    for c in ["child_1", "child_2"]:
        tr.insert(tr.columns.get_loc(c) + 1, f"{c}_gene", tr[c].map(G.gene).fillna(""))
    write(tr, "cluster_tree", "Supple 5 (dendrogram): scipy Ward linkage of the cluster_genes rows (leaf i = row i "
          "of s3_1_4_cluster_genes.csv, internal node = n_genes + merge index). child_*_gene = gene name when the "
          "child is a leaf (empty for internal nodes). height = Ward merge distance; "
          "K_after_merge = number of clusters after this merge (cut between the K-th and (K-1)-th last merges).",
          outputs, ow)
    write(G.drop(columns=["cluster", "neural_go_cluster_k8"]), "cluster_genes", "Supple 5: genes clustered by "
          "the age pattern of Delta (s3_1_3: robust in >= 1 ok stratum with |Delta| >= 0.25, pattern = Delta / "
          f"max|Delta|, Ward). {CF} = that Ward tree cut at K = {K_FIG} (figures, user 2026-10-19, chosen after "
          f"viewing the tree; the K = 8 cut of s3_1_3 is not written, recover it from cluster_tree). {CF}_raw = "
          f"Ward on the raw_pb Delta pattern (raw_delta / max|raw_delta|) of the same genes x strata cut at K = "
          f"{K_FIG} (labels not matched to {CF}). k{K_FIG}_neural_frac = fraction of the K{K_FIG} cluster's genes "
          "in K8 C3/C4/C6/C7 (neural / synaptic GO, ambient suspected, REPORT 5.3). corr_pc_1-"
          f"{N_PC} = gene PCA scores of the same pattern matrix (centred, unscaled; PC sign: loadings sum > 0; "
          f"loadings and variance explained in cluster_pca, data = corrected). raw_pc_1-{N_PC} = the same PCA of "
          "the raw_pb Delta pattern (data = raw in cluster_pca); not used for the clusters / GO. main_gene = up / "
          "down main-panel gene.", outputs, ow)
    L = pd.DataFrame([{"data": d, "pc": j + 1, "var_explained": e[j], "col": c, "loading": V[j, i]}
                      for d, e, V in [("corrected", ev, Vt), ("raw", ev_raw, Vt_raw)]
                      for j in range(N_PC) for i, c in enumerate(dcols)])
    L.insert(4, "Tissue", L.col.str[6:10].map({"Cort": "Cortex", "Hipp": "Hippocampus"}))
    L.insert(5, "band", L.col.str[11:])
    write(band_cols(L), "cluster_pca", f"Supple 5: gene PCA of the Ward input (Delta / max|Delta|, {len(G)} genes x "
          f"{len(dcols)} ok strata), PC1-{N_PC}: variance explained and loading per stratum column. data = corrected "
          "(R2_mean Delta, cluster_genes corr_pc_*) or raw (raw_pb Delta of the same genes x strata, raw_pc_*).",
          outputs, ow)
    rows = []
    for k, ccol in [(K_FIG, CF), (s313.K_CLUSTERS, "cluster")]:
        L = G.melt(id_vars=["gene", ccol], value_vars=dcols, var_name="col", value_name="delta")
        L["pattern"] = (P.assign(gene=G.gene, c=G[ccol]).melt(id_vars=["gene", "c"], value_vars=dcols)
                        .value.to_numpy())
        L["Tissue"] = L.col.str[6:10].map({"Cort": "Cortex", "Hipp": "Hippocampus"})
        L["band"] = L.col.str[11:]
        pr = (L.groupby([ccol, "Tissue", "band"])
              .agg(n_genes=("gene", "nunique"), delta_mean=("delta", "mean"), delta_sd=("delta", "std"),
                   delta_q25=("delta", lambda v: v.quantile(0.25)), delta_q75=("delta", lambda v: v.quantile(0.75)),
                   pattern_mean=("pattern", "mean")).reset_index().rename(columns={ccol: "cluster"}))
        pr.insert(0, "K", k)
        rows.append(pr)
    pr = band_cols(pd.concat(rows, ignore_index=True))
    pr[f"k{K_FIG}_neural_frac"] = np.where(pr.K == K_FIG, pr.cluster.map(nf), np.nan)
    pr["neural_go_cluster_k8"] = np.where(pr.K == s313.K_CLUSTERS, pr.cluster.isin(NEURAL_CLUSTERS), np.nan)
    write(pr.sort_values(["K", "cluster", "Tissue", "band_lo"]), "cluster_profiles", "Supple 5: per cluster x ok "
          f"stratum (K = {K_FIG} figures, K = 8 record): mean / SD / IQR of R2 Delta over the cluster's genes, "
          "mean normalized pattern.", outputs, ow)
    # GO: K = 8 from s3_1_3; K = K_FIG recomputed here with the same s3_1_3 functions and universe (2,000 HVGs)
    universe = pd.read_csv(PB / "genes.tsv", header=None)[0].to_numpy()
    sets, names = s313.go_sets(universe)
    annot = set().union(*sets.values())
    go5 = pd.concat([s313.enrich(g.gene, annot, sets, names, f"k{K_FIG}_cluster{c}") for c, g in G.groupby(CF)])
    GO8 = pd.read_csv(ANA / "go_enrichment.csv")
    chk = s313.enrich(G.gene[G.cluster == 1], annot, sets, names, "cluster1").set_index("term").p
    ref = GO8[GO8.set == "cluster1"].set_index("term").p
    assert np.allclose(chk.loc[ref.index], ref, rtol=1e-3), "GO recomputation differs from s3_1_3"
    GO8.insert(0, "K", s313.K_CLUSTERS)
    go5.insert(0, "K", K_FIG)
    GO = pd.concat([go5, GO8], ignore_index=True)
    GO = GO[GO.q < 0.05].sort_values(["K", "set", "p", "term"])
    GO["rank"] = GO.groupby(["K", "set"]).cumcount() + 1
    write(GO, "cluster_go", "Supple 5: GO BP over-representation (background = 2,000 HVGs, MGI GAF propagated, "
          "terms with 10-500 genes, hypergeometric, BH within set), q < 0.05, rank by p within set. "
          f"K = {K_FIG}: k{K_FIG}_cluster1-{K_FIG} (recomputed with the s3_1_3 functions); K = 8: cluster1-8, all_up, all_down (s3_1_3).",
          outputs, ow)
    # axis labels for the gene PCA: preranked GO along PC1 / PC2, then themes (SapBERT + gene overlap)
    R = pc_go(G.gene.to_numpy(), scores, annot, sets, names)
    S, TH = pc_themes(R, G, scores)
    log(TH.groupby(["pc", "side"]).head(3)[["pc", "side", "theme", "n_terms", "rep_name", "min_q",
                                           "neural_go_k8_frac"]].to_string(index=False))
    write(S, "cluster_pca_go", f"Supple 5: preranked GO BP along PC1-{N_PC_GO} of the gene PCA. Universe = the "
          f"GO-annotated clustered genes (n_universe); terms = s3_1_3 sets (10-500 genes in the 2,000 HVGs) with >= "
          f"{PC_GO_MIN} genes here; two-sided Mann-Whitney of term vs other scores, BH within PC; auc = P(term gene "
          "> other gene), side + = term genes at the + end. q < 0.05 only; theme = cluster_pca_themes id within "
          "pc x side. pcN_mean = mean PC scores of the term genes.", outputs, ow)
    write(TH, "cluster_pca_themes", f"Supple 5: q < 0.05 terms of each PC x side grouped by average linkage on "
          f"1 - ({THEME_W_TEXT} * SapBERT cosine of the term names + {1 - THEME_W_TEXT} * gene Jaccard), cut "
          f"{THEME_CUT} ({SAPBERT}, [CLS], offline). Theme 1 = the best term; rep = smallest p; top_terms = up to 5 "
          "by p. neural_go_k8_frac = fraction of the theme genes in K8 C3/C4/C6/C7 (ambient suspected); pcN_mean "
          "= mean PC scores of the theme genes. Names are GO term names, not model-written labels.", outputs, ow)


# ------------------------------------------------------------------------------------------------ cell UMAP
def stage_umap(a):
    import anndata as ad
    import h5py
    import scanpy as sc
    from anndata.io import read_elem, sparse_dataset
    from sklearn.decomposition import PCA
    outputs = {}
    h5 = seeds_runs()[UMAP_SEED_RUN] / "result.h5ad"
    t0 = time.time()
    with h5py.File(h5, "r") as f:
        obs = read_elem(f["obs"])
        rng = np.random.default_rng(0)
        pick = np.sort(rng.choice(len(obs), min(UMAP_CELLS, len(obs)), replace=False))
        raw = sparse_dataset(f["layers"]["raw_logcp10k_hvg"])[pick].toarray().astype(np.float32)
        r2 = f["layers"]["R2"][pick].astype(np.float32)
    log(f"read {len(pick)} cells in {time.time() - t0:.0f}s")
    out = obs.iloc[pick][["sample", "GSE", "Model", "scsn", "Tissue", "age_weeks", "Sex"]].copy()
    out.insert(0, "cell_id", obs.index[pick])
    for name, X in [("raw", raw), ("R2", r2)]:
        pcs = PCA(30, random_state=0).fit_transform(X)  # as s3_1_2 mixing (unscaled PCA 30), fit on the subset
        b = ad.AnnData(pcs)
        sc.pp.neighbors(b, n_neighbors=15, use_rep="X", random_state=0)
        sc.tl.umap(b, random_state=0)
        out[f"umap_{name}_1"], out[f"umap_{name}_2"] = b.obsm["X_umap"][:, 0], b.obsm["X_umap"][:, 1]
    write(out, "batch_umap", f"Supple 2 (B7): {len(pick)} random cells (default_rng(0), sorted) of seed "
          f"{UMAP_SEED_RUN}; UMAP (scanpy neighbors 15, umap random_state 0) of PCA 30 of raw_logcp10k_hvg (before) "
          "and of the R2 layer (after), PCA fit on these cells.", outputs, a.overwrite)
    update_manifest("umap", {"finished_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "argv": sys.argv,
                             "input": str(h5.relative_to(REPO) if h5.is_relative_to(REPO) else h5),
                             "n_cells": int(len(pick)), "outputs": outputs})


UPSET_TERMS = ["age", "AD", "age:AD", "Hipp", "age:Hipp", "Hipp:AD", "age:Hipp:AD", "sn"]
LMM_COEF = REPO / "data/processed/s3_kanade/analysis/lmm/lmm_coef.csv"  # made by script/s3_1_4_run_lmm.py


def stage_upset(a):
    """Data for script/s3_1_4_lmm_fig_upset.py (upset_raw.png / upset_R2.png): per gene x layer, significance
    (q < 0.05, Bonferroni, GSM random effect only) of each LMM term + the cluster used for the bar fill."""
    outputs = {}
    C = pd.read_csv(FIGDIR / f"{PREFIX}cluster_genes.csv")[["gene", "cluster_k3", "cluster_k3_raw"]].set_index("gene")
    R = pd.read_csv(LMM_COEF)
    parts = []
    for layer, name, cf in [("raw", "R0", "cluster_k3_raw"), ("R2", "R2", "cluster_k3")]:
        d = R[(R.layer == layer) & R.term.isin(UPSET_TERMS)]
        sig = d.assign(s=d.q < .05).pivot(index="gene", columns="term", values="s")[UPSET_TERMS].astype(int)
        sig.columns = [f"sig_{t}" for t in UPSET_TERMS]
        sig.insert(0, "layer", name)
        sig.insert(1, "cluster", C.loc[sig.index, cf].to_numpy())
        sig["n_sig_terms"] = sig.filter(like="sig_").sum(axis=1)
        parts.append(sig.reset_index())
    write(pd.concat(parts), "upset_R0_R2", "UpSet input (script/s3_1_4_lmm_fig_upset.py): one row per gene x layer "
          "(R0 = raw_pb layer 'raw' in lmm_coef, coloured by cluster_k3_raw; R2 coloured by cluster_k3); sig_<term> = 1 "
          "if LMM q < 0.05 (GSM random effect only). Intersection = the sig_* pattern.", outputs, a.overwrite)


def stage_tables(a):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    outputs = {}
    T = pd.read_csv(ANA / "trajectory_summary.csv.gz")
    tab_design(outputs, a.overwrite)
    tab_trajectory(T, outputs, a.overwrite)
    tab_batch(outputs, a.overwrite)
    tab_seed(T, outputs, a.overwrite)
    tab_clusters(T, outputs, a.overwrite)
    ins = [ANA / f for f in ["trajectory_summary.csv.gz", "band_strata.csv", "gene_clusters.csv",
                             "go_enrichment.csv"]] + [PB / "samples.csv", BASE / "audit/gse_design.csv",
                                                      BASE / "audit/confounding.csv"]
    rel = lambda p: str(p.relative_to(REPO) if p.is_relative_to(REPO) else p)  # noqa: E731
    update_manifest("tables", {"finished_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "argv": sys.argv,
                               "main_genes": MAIN_GENES, "neural_go_clusters_k8": NEURAL_CLUSTERS, "k_fig": K_FIG,
                               "sapbert": {"model": SAPBERT, "revision": sapbert_revision(),
                                           "python": str(SAPBERT_PY), "w_text": THEME_W_TEXT, "cut": THEME_CUT},
                               "n_boot_group_interval": N_BOOT, "runs": [rel(d) for d in seeds_runs().values()],
                               "inputs": {rel(p): sha256(p) for p in ins}, "outputs": outputs})


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["tables", "umap", "upset"])
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    FIGDIR.mkdir(parents=True, exist_ok=True)
    {"tables": stage_tables, "umap": stage_umap, "upset": stage_upset}[a.stage](a)


if __name__ == "__main__":
    main()
