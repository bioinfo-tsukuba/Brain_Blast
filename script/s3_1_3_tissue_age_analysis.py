"""s3_1_3: Tissue x age exploratory analysis of the 3-seed full Kanade runs (CLAUDE.md §5).

Ported 2026-10-19 from test/kanade_GSM/mg_age_ad/code/mg4_analysis.py (logic unchanged; paths only). Output root
data/processed/s3_kanade/ (env var S3_KANADE_DIR overrides); tables in analysis/, figures in fig/p3_*.
Usage (tools/kanade-env): python script/s3_1_3_tissue_age_analysis.py <step> for step in
  pb bands clusters states states_summary sample_summary figs  (+ states_res: Leiden resolution sweep;
  traj --genes A,B --name X: per-sample trajectory figure of any genes)

Runs (read-only): runs/cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed{0,1,2}_batchGSE/result.h5ad
Main layer = R2 (batch -> 0, scsn -> cell-fraction-weighted mean of the sc/sn latent centroids, sex -> Male/Female
midpoint; Model / age / tissue kept).
Replicate unit = sample (GSM_k; no individual IDs). Cells are never counted as replicates.

Steps (subcommands, run in this order; outputs in analysis/ and fig/p3_*):
  pb        per-sample pseudobulk over the 2,000 HVGs.
              R0_seed{s}, R2_seed{s}: mean over the sample's cells of the layer (log1p CP10K of the model-based
                expected abundance; model-dependent estimate, not counts). R2_mean / R0_mean = mean over seeds.
              raw_pb: log1p(1e4 * sum of the sample's raw counts / their total over the HVGs) from input/cap500_hvg2000.h5ad
                (observed counts, same HVG denominator as the layers).
            -> analysis/pb/<layer>.npy (samples x genes, float32), analysis/pb/samples.csv, analysis/pb/genes.tsv
  bands     AD - WT difference per Tissue (Cortex / Hippocampus / Both, never merged) x age band.
              Age bands (weeks, right-open) BAND_EDGES = the Phase 0 coverage bins; 17-65 w = Gate 1 window.
              S_g(band, tissue) = GSE-balanced mean: samples averaged within GSE, then GSEs averaged (one large
                study does not dominate). Delta = S_AD - S_WT (pooled across studies -> study-confounded).
              Within-study Delta = mean over GSEs (with AD and WT samples of the same scsn in the stratum) of
                (mean AD samples - mean WT samples) -> the less confounded estimate, reported next to the pooled one.
              95% interval: GSE cluster bootstrap (B = N_BOOT, GSEs resampled with replacement from the stratum,
                rng seed 0), percentile; computed for R2_mean and raw_pb.
              Seed spread: Delta per seed (R2_seed0..2), min / max.
              Robust call (per gene x stratum): R2_mean interval excludes 0, all 3 seeds same sign, raw_pb Delta
                same sign. Stratum flag: ok (>= 2 AD GSE and >= 2 WT GSE), thin (both present, fewer GSEs),
                NA_no_AD / NA_no_WT (left NA, never extrapolated).
            -> trajectory_summary.csv.gz (gene x stratum), analysis/band_strata.csv, analysis/band_gene_counts.csv
  clusters  genes grouped by their age pattern of Delta. Columns = 'ok' strata of Cortex and Hippocampus
            (Both left out: one study). Genes = robust in >= 1 such stratum with |Delta R2_mean| >= MIN_ABS_DELTA.
            Pattern = Delta / max|Delta| of the gene (sign kept); Ward clustering, K_CLUSTERS fixed in advance.
            GO BP over-representation per cluster (and per cluster x sign of its mean Delta): background = the 2,000
            HVGs, MGI GAF (NOT qualifiers dropped, IEA kept), annotations propagated over is_a / part_of, terms with
            10-500 background genes, hypergeometric test, BH over the tested terms of the cluster.
            -> analysis/gene_clusters.csv, analysis/go_enrichment.csv
  states    cell states: per seed, PCA (30) of the R2 layer (all cells) -> kNN (15) -> Leiden (resolution
            LEIDEN_RES, fixed). Seed 0 = reference; ARI with seeds 1 / 2. Annotation (not used in any test): top genes
            per cluster (R2 mean vs rest), raw marker means, cross-table with the s2_3_4 Green 2024 dominant
            subtype (scVI analysis, same cells). Per-sample state proportions -> AD - WT per Tissue x band
            (GSE-balanced + within-study, GSE bootstrap as above).
            -> analysis/states_cells.csv.gz, analysis/states_*.csv
  figs      fig/p3_*.png from the tables above.
Env: tools/kanade-env
"""
import argparse
import gzip
import json
import os
from collections import defaultdict
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("S3_KANADE_DIR", REPO / "data/processed/s3_kanade"))
RUNS = BASE / "runs"
OUT = BASE / "analysis"
PB = OUT / "pb"
FIG = BASE / "fig"
RUN_FMT = "cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed{}_batchGSE"
SEEDS = [0, 1, 2]
INPUT = BASE / "input/cap500_hvg2000.h5ad"  # training input of RUN_FMT (same cells / order)
GREEN_CELLS = REPO / "data/processed/s2_ddqc_scrublet_CMA/s2_3_4_mg_subtype_by_lisi/hvg2000_latent30_seed0/cell_scores.csv.gz"
GAF = BASE / "ref/go/mgi.gaf.gz"
OBO = BASE / "ref/go/go-basic.obo"

BAND_EDGES = [2, 4, 9, 13, 17, 26, 35, 44, 65, 78, 105]
BANDS = [f"{a}-{b}" for a, b in zip(BAND_EDGES[:-1], BAND_EDGES[1:])]
CURVE_WINDOW = (17, 65)
TISSUES = ["Cortex", "Hippocampus", "Both"]  # Both = Cortex;Hippocampus samples
N_BOOT = 1000
MIN_ABS_DELTA = 0.25
K_CLUSTERS = 8
GO_MIN, GO_MAX = 10, 500
LEIDEN_RES = 0.5
N_PCS = 30
K_NN = 15
# a priori list (same as mg3_eval.MARKERS), used only for display
MARKERS = {
    "homeostatic": ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Csf1r", "Hexb", "Fcrls", "Siglech", "Gpr34", "Selplg"],
    "activation": ["Apoe", "Cst7", "Lpl", "Itgax", "Clec7a", "Spp1", "Cd9", "Trem2", "Tyrobp", "Axl", "Ccl3", "Cd74"],
    "ifn": ["Ifit3", "Ifitm3", "Isg15", "Irf7"],
    "proliferation": ["Mki67", "Top2a"],
}


def log(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------- pseudobulk
def indicator(codes, n):
    return sp.csr_matrix((np.ones(len(codes), np.float32), (codes, np.arange(len(codes)))), shape=(n, len(codes)))


def layer_means(h5, layer, M, n_cells, chunk=50000):
    """per-sample mean of a dense layer, read in row chunks (float16 -> float32)."""
    import h5py
    with h5py.File(h5, "r") as f:
        d = f["layers"][layer]
        out = np.zeros((M.shape[0], d.shape[1]), np.float64)
        for i in range(0, d.shape[0], chunk):
            out += M[:, i:i + chunk] @ d[i:i + chunk].astype(np.float32)
    return (out / n_cells[:, None]).astype(np.float32)


def read_meta(h5):
    """obs / var only (backed='r' still loads the dense layers into memory)."""
    import h5py
    from anndata.io import read_elem
    with h5py.File(h5, "r") as f:
        return read_elem(f["obs"]), read_elem(f["var"])


def cmd_pb(a):
    PB.mkdir(parents=True, exist_ok=True)
    obs, var = read_meta(RUNS / RUN_FMT.format(0) / "result.h5ad")
    genes = var.index.to_numpy()
    for s in SEEDS[1:]:
        o, v = read_meta(RUNS / RUN_FMT.format(s) / "result.h5ad")
        assert (o.index == obs.index).all() and (v.index == var.index).all(), f"seed {s} order"
    samples = pd.Index(sorted(obs["sample"].unique()))
    codes = samples.get_indexer(obs["sample"])
    M = indicator(codes, len(samples))
    n_cells = np.bincount(codes, minlength=len(samples)).astype(np.float64)
    keep = ["sample", "GSM", "GSE", "Model", "scsn", "Tissue", "tissue_num", "age_weeks", "Age_std", "Sex",
            "sex_num", "Genotype", "Generalized_genotype_std", "Treatment_std"]
    st = obs[keep].drop_duplicates("sample").set_index("sample").loc[samples]
    assert len(obs[keep].drop_duplicates()) == len(samples), "sample metadata not constant within sample"
    st["n_cells"] = n_cells.astype(int)
    st.to_csv(PB / "samples.csv")
    pd.Series(genes).to_csv(PB / "genes.tsv", index=False, header=False)

    for layer in ["R0", "R2"]:
        acc = []
        for s in SEEDS:
            h5 = RUNS / RUN_FMT.format(s) / "result.h5ad"
            m = layer_means(h5, layer, M, n_cells)
            np.save(PB / f"{layer}_seed{s}.npy", m)
            acc.append(m)
            log(layer, "seed", s, "done")
        np.save(PB / f"{layer}_mean.npy", np.mean(acc, axis=0).astype(np.float32))

    # raw pseudobulk from observed counts over the same HVGs
    x = ad.read_h5ad(INPUT, backed="r")
    assert (x.obs_names == obs.index).all()
    gi = x.var_names.get_indexer(genes)
    assert (gi >= 0).all()
    sums = np.zeros((len(samples), len(genes)), np.float64)
    for i in range(0, x.n_obs, 50000):
        blk = x.X[i:i + 50000]
        blk = sp.csr_matrix(blk)[:, gi]
        sums += (M[:, i:i + 50000] @ blk).toarray()
    tot = sums.sum(1, keepdims=True)
    raw = np.log1p(1e4 * sums / np.where(tot > 0, tot, 1)).astype(np.float32)
    np.save(PB / "raw_pb.npy", raw)
    np.save(PB / "raw_sums.npy", sums.astype(np.float32))
    log("raw_pb done; samples", len(samples), "genes", len(genes))


def load_pb(names):
    st = pd.read_csv(PB / "samples.csv", index_col=0)
    genes = pd.read_csv(PB / "genes.tsv", header=None)[0].to_numpy()
    return st, genes, {n: np.load(PB / f"{n}.npy") for n in names}


def add_band(st):
    st = st.copy()
    st["band"] = pd.cut(st.age_weeks, BAND_EDGES, right=False, labels=BANDS).astype(str)
    assert (st.band != "nan").all(), "age outside band edges"
    return st


# ---------------------------------------------------------------- AD - WT per stratum
def gse_means(X, st_sub):
    """GSE-balanced: per-GSE mean of the samples' values. Returns (gse index, matrix)."""
    g = pd.Index(sorted(st_sub.GSE.unique()))
    c = g.get_indexer(st_sub.GSE)
    M = indicator(c, len(g))
    n = np.bincount(c, minlength=len(g)).astype(np.float64)
    return g, (M @ X) / n[:, None]


def stratum_delta(st_sub, mats, rng, boot_layers):
    """pooled GSE-balanced Delta (+ GSE bootstrap interval) and within-study Delta for each layer."""
    ad_m = (st_sub.Model == "AD").to_numpy()
    idx = st_sub["row"].to_numpy()
    gA, gW = st_sub.GSE[ad_m], st_sub.GSE[~ad_m]
    gse_all = pd.Index(sorted(st_sub.GSE.unique()))
    res = {}
    # within-study pairs: GSE x scsn with both Models
    pairs = st_sub.groupby(["GSE", "scsn"]).Model.agg(lambda m: set(m) >= {"AD", "WT"})
    pairs = pairs[pairs].index
    wgse = sorted({p[0] for p in pairs})
    # bootstrap weights over GSEs (same draws for every layer)
    W = None
    if len(gse_all) >= 2:
        W = rng.multinomial(len(gse_all), np.ones(len(gse_all)) / len(gse_all), size=N_BOOT).astype(np.float64)
    for name, X in mats.items():
        Xs = X[idx]
        ga, A = gse_means(Xs[ad_m], st_sub[ad_m])
        gw, Wm = gse_means(Xs[~ad_m], st_sub[~ad_m])
        sA, sW = A.mean(0), Wm.mean(0)
        d = {"S_AD": sA, "S_WT": sW, "delta": sA - sW}
        if name in boot_layers and W is not None:
            wa = W[:, gse_all.get_indexer(ga)]
            ww = W[:, gse_all.get_indexer(gw)]
            ok = (wa.sum(1) > 0) & (ww.sum(1) > 0)
            bd = (wa[ok] @ A) / wa[ok].sum(1, keepdims=True) - (ww[ok] @ Wm) / ww[ok].sum(1, keepdims=True)
            d["lo"], d["hi"] = np.percentile(bd, [2.5, 97.5], axis=0)
            d["n_boot_valid"] = int(ok.sum())
        if len(pairs):
            per_gse = defaultdict(list)
            for (gse, scsn) in pairs:
                m = ((st_sub.GSE == gse) & (st_sub.scsn == scsn)).to_numpy()
                dd = Xs[m & ad_m].mean(0) - Xs[m & ~ad_m].mean(0)
                per_gse[gse].append(dd)
            D = np.stack([np.mean(v, 0) for v in per_gse.values()])
            d["within"] = D.mean(0)
            if name in boot_layers and len(D) >= 2:
                Wb = rng.multinomial(len(D), np.ones(len(D)) / len(D), size=N_BOOT).astype(np.float64)
                bd = (Wb @ D) / len(D)
                d["within_lo"], d["within_hi"] = np.percentile(bd, [2.5, 97.5], axis=0)
        res[name] = d
    info = {"n_AD_samples": int(ad_m.sum()), "n_WT_samples": int((~ad_m).sum()),
            "n_AD_GSE": int(gA.nunique()), "n_WT_GSE": int(gW.nunique()), "n_GSE": len(gse_all),
            "n_within_GSE": len(wgse), "within_GSE": ";".join(wgse)}
    return res, info


def stratum_info(h, tissue, band):
    ad_m = h.Model == "AD"
    gt = h[ad_m].Generalized_genotype_std.value_counts()
    return {
        "Tissue": tissue, "band": band, "in_curve_window": bool(int(band.split("-")[0]) >= CURVE_WINDOW[0]
                                                                and int(band.split("-")[1]) <= CURVE_WINDOW[1]),
        "AD_age_min": h[ad_m].age_weeks.min(), "AD_age_max": h[ad_m].age_weeks.max(),
        "WT_age_min": h[~ad_m].age_weeks.min(), "WT_age_max": h[~ad_m].age_weeks.max(),
        "AD_frac_sn": (h[ad_m].scsn == "sn").mean() if ad_m.any() else np.nan,
        "WT_frac_sn": (h[~ad_m].scsn == "sn").mean() if (~ad_m).any() else np.nan,
        "AD_sex_mean": h[ad_m].sex_num.mean() if ad_m.any() else np.nan,
        "WT_sex_mean": h[~ad_m].sex_num.mean() if (~ad_m).any() else np.nan,
        "AD_frac_sex_unknown": (h[ad_m].Sex == "Unknown").mean() if ad_m.any() else np.nan,
        "WT_frac_sex_unknown": (h[~ad_m].Sex == "Unknown").mean() if (~ad_m).any() else np.nan,
        "AD_genotypes": ";".join(f"{k}:{v}" for k, v in gt.items()),
        "AD_cells": int(h[ad_m].n_cells.sum()), "WT_cells": int(h[~ad_m].n_cells.sum()),
    }


def flag(info):
    if info["n_AD_samples"] == 0:
        return "NA_no_AD"
    if info["n_WT_samples"] == 0:
        return "NA_no_WT"
    return "ok" if info["n_AD_GSE"] >= 2 and info["n_WT_GSE"] >= 2 else "thin"


def cmd_bands(a):
    names = [f"R2_seed{s}" for s in SEEDS] + ["R2_mean", "R0_mean", "raw_pb"]
    st, genes, mats = load_pb(names)
    st = add_band(st)
    st["row"] = np.arange(len(st))
    rng = np.random.default_rng(0)
    strata, rows = [], []
    for tissue in TISSUES:
        for band in BANDS:
            h = st[(st.Tissue == tissue) & (st.band == band)]
            if len(h) == 0:
                continue
            si = stratum_info(h, tissue, band)
            cnt = {"n_AD_samples": int((h.Model == "AD").sum()), "n_WT_samples": int((h.Model == "WT").sum()),
                   "n_AD_GSE": h[h.Model == "AD"].GSE.nunique(), "n_WT_GSE": h[h.Model == "WT"].GSE.nunique()}
            f = flag(cnt)
            if f.startswith("NA"):
                strata.append({**si, **cnt, "flag": f})
                continue
            res, info = stratum_delta(h, mats, rng, boot_layers={"R2_mean", "raw_pb"})
            strata.append({**si, **info, "flag": f})
            seeds = np.stack([res[f"R2_seed{s}"]["delta"] for s in SEEDS])
            m, rw = res["R2_mean"], res["raw_pb"]
            df = pd.DataFrame({
                "gene": genes, "Tissue": tissue, "band": band, "flag": f,
                "S_WT": m["S_WT"], "S_AD": m["S_AD"], "delta": m["delta"],
                "lo": m.get("lo", np.nan), "hi": m.get("hi", np.nan),
                "delta_seed_min": seeds.min(0), "delta_seed_max": seeds.max(0),
                "seeds_same_sign": (np.sign(seeds) == np.sign(m["delta"])).all(0),
                "within": m.get("within", np.nan), "within_lo": m.get("within_lo", np.nan),
                "within_hi": m.get("within_hi", np.nan),
                "delta_R0": res["R0_mean"]["delta"],
                "raw_S_WT": rw["S_WT"], "raw_S_AD": rw["S_AD"], "raw_delta": rw["delta"],
                "raw_lo": rw.get("lo", np.nan), "raw_hi": rw.get("hi", np.nan),
                "raw_within": rw.get("within", np.nan),
            })
            df["ci_excl0"] = (df.lo > 0) | (df.hi < 0)
            df["robust"] = df.ci_excl0 & df.seeds_same_sign & (np.sign(df.raw_delta) == np.sign(df.delta))
            df["within_same_sign"] = np.sign(df.within) == np.sign(df.delta)
            rows.append(df)
            log(tissue, band, f, info["n_AD_GSE"], info["n_WT_GSE"], "robust", int(df.robust.sum()))
    S = pd.DataFrame(strata)
    S.to_csv(OUT / "band_strata.csv", index=False, float_format="%.4g")
    T = pd.concat(rows, ignore_index=True)
    T.to_csv(OUT / "trajectory_summary.csv.gz", index=False, float_format="%.4g")
    big = T.robust & (T.delta.abs() >= MIN_ABS_DELTA)
    C = T.assign(up=T.robust & (T.delta > 0), down=T.robust & (T.delta < 0),
                 up_big=big & (T.delta > 0), down_big=big & (T.delta < 0),
                 within_agree=T.robust & T.within_same_sign).groupby(["Tissue", "band", "flag"], sort=False)[
        ["up", "down", "up_big", "down_big", "within_agree"]].sum().reset_index()
    C.to_csv(OUT / "band_gene_counts.csv", index=False)
    log(C.to_string())


# ---------------------------------------------------------------- gene clusters + GO
def read_obo(path):
    parents, names, ns, obsolete = defaultdict(set), {}, {}, set()
    cur = None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = {}
            elif line.startswith("[") and line.endswith("]"):
                cur = None
            elif cur is not None and ": " in line:
                k, v = line.split(": ", 1)
                if k == "id":
                    cur["id"] = v
                elif k == "name":
                    names[cur["id"]] = v
                elif k == "namespace":
                    ns[cur["id"]] = v
                elif k == "is_a":
                    parents[cur["id"]].add(v.split(" ")[0])
                elif k == "relationship" and v.startswith("part_of "):
                    parents[cur["id"]].add(v.split(" ")[1])
                elif k == "is_obsolete" and v == "true":
                    obsolete.add(cur["id"])
    return parents, names, ns, obsolete


def go_sets(universe):
    parents, names, ns, obsolete = read_obo(OBO)
    anc_cache = {}

    def ancestors(t):
        if t not in anc_cache:
            s = {t}
            for p in parents.get(t, ()):
                s |= ancestors(p)
            anc_cache[t] = s
        return anc_cache[t]

    uni = set(universe)
    term_genes = defaultdict(set)
    with gzip.open(GAF, "rt") as f:
        for line in f:
            if line.startswith("!"):
                continue
            c = line.split("\t")
            if c[2] not in uni or "NOT" in c[3] or c[8] != "P" or c[4] in obsolete:
                continue
            for t in ancestors(c[4]):
                if ns.get(t) == "biological_process" and t not in obsolete:
                    term_genes[t].add(c[2])
    return {t: g for t, g in term_genes.items() if GO_MIN <= len(g) <= GO_MAX}, names


def bh(p):
    p = np.asarray(p)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def enrich(hits, universe_annot, sets, names, label):
    from scipy.stats import hypergeom
    hits = set(hits) & universe_annot
    N, n = len(universe_annot), len(hits)
    rows = []
    for t, g in sets.items():
        k = len(g & hits)
        if k < 2:
            continue
        rows.append({"set": label, "term": t, "name": names.get(t, ""), "k": k, "n_set": n, "K_term": len(g),
                     "N": N, "fold": (k / n) / (len(g) / N), "p": hypergeom.sf(k - 1, N, len(g), n),
                     "genes": ",".join(sorted(g & hits))})
    df = pd.DataFrame(rows)
    if len(df):
        df["q"] = bh(df.p)
        df = df.sort_values("p")
    return df


def cmd_clusters(a):
    from scipy.cluster.hierarchy import fcluster, linkage
    T = pd.read_csv(OUT / "trajectory_summary.csv.gz")
    T = T[T.Tissue.isin(["Cortex", "Hippocampus"]) & (T.flag == "ok")]
    T["col"] = T.Tissue.str[:4] + "_" + T.band
    order = [f"{t[:4]}_{b}" for t in ["Cortex", "Hippocampus"] for b in BANDS]
    D = T.pivot(index="gene", columns="col", values="delta")
    R = T.pivot(index="gene", columns="col", values="robust").astype(bool)
    cols = [c for c in order if c in D.columns]
    D, R = D[cols], R[cols]
    sel = (R & (D.abs() >= MIN_ABS_DELTA)).any(axis=1)
    Ds = D[sel]
    P = Ds.div(Ds.abs().max(axis=1), axis=0)
    Z = linkage(P.to_numpy(), method="ward")
    cl = fcluster(Z, K_CLUSTERS, criterion="maxclust")
    # order clusters by mean pattern (first PC-like: overall mean)
    out = pd.DataFrame({"gene": Ds.index, "cluster": cl})
    out = out.join(Ds.reset_index(drop=True).add_prefix("delta_"))
    out["max_abs_delta"] = Ds.abs().max(axis=1).to_numpy()
    out["n_robust_strata"] = (R[sel] & (Ds.abs() >= MIN_ABS_DELTA)).sum(axis=1).to_numpy()
    out["mean_delta"] = Ds.mean(axis=1).to_numpy()
    # within-study agreement: fraction of the gene's robust strata where within-study Delta has the same sign
    W = T.pivot(index="gene", columns="col", values="within_same_sign")[cols].loc[Ds.index]
    rr = (R[sel] & (Ds.abs() >= MIN_ABS_DELTA))
    out["within_agree_frac"] = ((W == True) & rr).sum(axis=1).to_numpy() / rr.sum(axis=1).to_numpy()  # noqa: E712
    out.to_csv(OUT / "gene_clusters.csv", index=False, float_format="%.4g")
    log("columns", cols)
    log("selected genes", int(sel.sum()), "of", len(D))
    log(out.groupby("cluster").agg(n=("gene", "size"), mean_delta=("mean_delta", "mean")).to_string())

    universe = D.index.to_numpy()
    sets, names = go_sets(universe)
    annot = set().union(*sets.values())
    log("GO BP terms tested", len(sets), "annotated universe genes", len(annot))
    res = []
    for c, g in out.groupby("cluster"):
        res.append(enrich(g.gene, annot, sets, names, f"cluster{c}"))
    res.append(enrich(out.gene[out.mean_delta > 0], annot, sets, names, "all_up"))
    res.append(enrich(out.gene[out.mean_delta < 0], annot, sets, names, "all_down"))
    G = pd.concat(res, ignore_index=True)
    G.to_csv(OUT / "go_enrichment.csv", index=False, float_format="%.4g")
    for s, g in G[G.q < 0.05].groupby("set", sort=False):
        log(s, "|", "; ".join(g.name.head(6)))


# ---------------------------------------------------------------- cell states
def cmd_states(a):
    import h5py
    import scanpy as sc
    from sklearn.metrics import adjusted_rand_score
    OUT.mkdir(exist_ok=True)
    labs = {}
    for s in SEEDS:
        h5 = RUNS / RUN_FMT.format(s) / "result.h5ad"
        with h5py.File(h5, "r") as f:
            X = f["layers"]["R2"][:].astype(np.float32)
        obs_names = read_meta(h5)[0].index
        A = ad.AnnData(X)
        A.obs_names = obs_names
        sc.pp.pca(A, n_comps=N_PCS, random_state=0, zero_center=True)
        sc.pp.neighbors(A, n_neighbors=K_NN, use_rep="X_pca", random_state=0)
        sc.tl.leiden(A, resolution=LEIDEN_RES, flavor="igraph", n_iterations=2, directed=False, random_state=0)
        labs[s] = A.obs.leiden.astype(int).to_numpy()
        log("seed", s, "clusters", len(np.unique(labs[s])))
        if s == 0:
            sc.tl.umap(A, random_state=0)
            um = A.obsm["X_umap"]
            pcs = A.obsm["X_pca"][:, :10]
        del A, X
    obs = read_meta(RUNS / RUN_FMT.format(0) / "result.h5ad")[0]
    cells = pd.DataFrame({f"state_seed{s}": labs[s] for s in SEEDS}, index=obs.index)
    cells["umap1"], cells["umap2"] = um[:, 0], um[:, 1]
    for k in range(pcs.shape[1]):
        cells[f"pc{k + 1}"] = pcs[:, k]
    cells.insert(0, "sample", obs["sample"].to_numpy())
    cells.to_csv(OUT / "states_cells.csv.gz", float_format="%.4f")
    ari = {f"seed0_vs_seed{s}": adjusted_rand_score(labs[0], labs[s]) for s in SEEDS[1:]}
    json.dump(ari, open(OUT / "states_ari.json", "w"), indent=1)
    log("ARI", ari)


RES_GRID = [0.05, 0.1, 0.2, 0.3, 0.5, 0.8]


def cmd_states_res(a):
    """resolution sweep: per seed, the same PCA / kNN as `states`, Leiden at RES_GRID; ARI between seeds per
    resolution (pairs 0-1, 0-2, 1-2). -> analysis/states_res_labels.csv.gz, analysis/states_res_ari.csv"""
    import h5py
    import scanpy as sc
    from sklearn.metrics import adjusted_rand_score
    labs = {}
    for s in SEEDS:
        h5 = RUNS / RUN_FMT.format(s) / "result.h5ad"
        with h5py.File(h5, "r") as f:
            X = f["layers"]["R2"][:].astype(np.float32)
        A = ad.AnnData(X)
        A.obs_names = read_meta(h5)[0].index
        sc.pp.pca(A, n_comps=N_PCS, random_state=0, zero_center=True)
        sc.pp.neighbors(A, n_neighbors=K_NN, use_rep="X_pca", random_state=0)
        for r in RES_GRID:
            sc.tl.leiden(A, resolution=r, flavor="igraph", n_iterations=2, directed=False, random_state=0,
                         key_added="l")
            labs[(s, r)] = A.obs.l.astype(int).to_numpy()
            log("seed", s, "res", r, "clusters", len(np.unique(labs[(s, r)])))
        obs_names = A.obs_names
        del A, X
    pd.DataFrame({f"seed{s}_res{r}": v for (s, r), v in labs.items()}, index=obs_names).to_csv(
        OUT / "states_res_labels.csv.gz")
    rows = []
    for r in RES_GRID:
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            rows.append({"resolution": r, "pair": f"{i}-{j}", "n_clusters_i": len(np.unique(labs[(i, r)])),
                         "n_clusters_j": len(np.unique(labs[(j, r)])),
                         "ARI": adjusted_rand_score(labs[(i, r)], labs[(j, r)])})
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "states_res_ari.csv", index=False, float_format="%.4f")
    log(D.to_string())


def cmd_states_summary(a):
    """annotation + per-sample proportions + AD - WT per stratum (from states_cells.csv.gz)."""
    import h5py
    cells = pd.read_csv(OUT / "states_cells.csv.gz", index_col=0)
    obs, var = read_meta(RUNS / RUN_FMT.format(0) / "result.h5ad")
    assert (obs.index == cells.index).all()
    lab = cells.state_seed0.to_numpy()
    K = lab.max() + 1
    M = indicator(lab, K)
    n = np.bincount(lab, minlength=K).astype(np.float64)
    genes = var.index.to_numpy()
    with h5py.File(RUNS / RUN_FMT.format(0) / "result.h5ad", "r") as f:
        mR = np.zeros((K, len(genes)))
        mRaw = np.zeros((K, len(genes)))
        from anndata.io import sparse_dataset
        raw = sparse_dataset(f["layers"]["raw_logcp10k_hvg"])  # stored sparse
        for i in range(0, len(lab), 50000):
            mR += M[:, i:i + 50000] @ f["layers"]["R2"][i:i + 50000].astype(np.float32)
            mRaw += (M[:, i:i + 50000] @ raw[i:i + 50000]).toarray()
    mR /= n[:, None]
    mRaw /= n[:, None]
    tot = (mR * n[:, None]).sum(0)
    top = []
    for k in range(K):
        rest = (tot - mR[k] * n[k]) / (n.sum() - n[k])
        d = mR[k] - rest
        o = np.argsort(-d)[:15]
        top.append({"state": k, "n_cells": int(n[k]), "frac_cells": n[k] / n.sum(),
                    "top_genes_R2": ",".join(genes[o]),
                    "top_logfc": ",".join(f"{v:.2f}" for v in d[o])})
    ann = pd.DataFrame(top)
    mk = [g for v in MARKERS.values() for g in v if g in set(genes)]
    gi = pd.Index(genes).get_indexer(mk)
    for g, j in zip(mk, gi):
        ann[f"raw_{g}"] = mRaw[:, j]
    ann["frac_AD_cells"] = pd.Series(obs.Model.to_numpy() == "AD").groupby(lab).mean().to_numpy()
    ann["frac_sn_cells"] = pd.Series(obs.scsn.to_numpy() == "sn").groupby(lab).mean().to_numpy()
    ann["n_GSE"] = pd.Series(obs.GSE.to_numpy()).groupby(lab).nunique().to_numpy()
    ann["top_GSE_share"] = pd.Series(obs.GSE.to_numpy()).groupby(lab).agg(
        lambda x: x.value_counts(normalize=True).iloc[0]).to_numpy()
    # Green 2024 dominant subtype (s2_3_4, scVI analysis; same cells) - annotation only
    if GREEN_CELLS.exists():
        gr = pd.read_csv(GREEN_CELLS, usecols=["cell_id", "dominant"], index_col="cell_id")["dominant"]
        gr = gr.reindex(cells.index)
        log("Green labels matched", int(gr.notna().sum()), "of", len(gr))
        ct = pd.crosstab(lab, gr.fillna("missing"), normalize="index")
        ct.index.name = "state"
        ct.to_csv(OUT / "states_green_crosstab.csv", float_format="%.4f")
        ann["green_top"] = ct.idxmax(axis=1).to_numpy()
        ann["green_top_frac"] = ct.max(axis=1).to_numpy()
    ann.to_csv(OUT / "states_annotation.csv", index=False, float_format="%.4g")
    log(ann[["state", "n_cells", "frac_AD_cells", "frac_sn_cells", "n_GSE", "top_GSE_share"] +
            (["green_top", "green_top_frac"] if "green_top" in ann else []) + ["top_genes_R2"]].to_string())

    # per-sample proportions (all seeds), AD - WT per stratum
    st = add_band(pd.read_csv(PB / "samples.csv", index_col=0))
    st["row"] = np.arange(len(st))
    props = {}
    for s in SEEDS:
        l = cells[f"state_seed{s}"].to_numpy()
        tab = pd.crosstab(cells["sample"], l, normalize="index").reindex(st.index).fillna(0)
        props[s] = tab
    P0 = props[0]
    P0.to_csv(OUT / "states_sample_props_seed0.csv", float_format="%.4f")
    mats = {"prop": P0.to_numpy()}
    rng = np.random.default_rng(0)
    rows = []
    for tissue in TISSUES:
        for band in BANDS:
            h = st[(st.Tissue == tissue) & (st.band == band)]
            if (h.Model == "AD").sum() == 0 or (h.Model == "WT").sum() == 0:
                continue
            res, info = stratum_delta(h, mats, rng, boot_layers={"prop"})
            f = "ok" if info["n_AD_GSE"] >= 2 and info["n_WT_GSE"] >= 2 else "thin"
            d = res["prop"]
            for k, stt in enumerate(P0.columns):
                rows.append({"Tissue": tissue, "band": band, "flag": f, "state": stt, "S_WT": d["S_WT"][k],
                             "S_AD": d["S_AD"][k], "delta": d["delta"][k], "lo": d.get("lo", [np.nan] * K)[k],
                             "hi": d.get("hi", [np.nan] * K)[k], "within": d.get("within", [np.nan] * K)[k],
                             "n_AD_GSE": info["n_AD_GSE"], "n_WT_GSE": info["n_WT_GSE"],
                             "n_within_GSE": info["n_within_GSE"]})
    pd.DataFrame(rows).to_csv(OUT / "states_band_delta.csv", index=False, float_format="%.4g")



# ---------------------------------------------------------------- figures
WT_C, AD_C = "#2a78d6", "#eb6834"
TIS_C = {"Cortex": "#1baf7a", "Hippocampus": "#e87ba4", "Both": "#8a8a85"}
FIG_GENES = ["Apoe", "Cst7", "Lpl", "Itgax", "Spp1", "Cd74", "Ccl3", "Ifit3", "P2ry12", "Tmem119", "Cx3cr1", "Mki67"]


def band_x(band):
    a, b = map(float, band.split("-"))
    return np.sqrt(a * b)


def style(ax):
    for k in ["top", "right"]:
        ax.spines[k].set_visible(False)
    ax.tick_params(labelsize=7)
    ax.grid(axis="y", color="#e6e6e3", lw=0.6)
    ax.set_axisbelow(True)


def age_axis(ax):
    ax.set_xscale("log")
    ticks = [2, 4, 9, 17, 26, 44, 65, 104]
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.axvspan(*CURVE_WINDOW, color="#f0efec", zorder=0)
    ax.set_xlabel("age (weeks, log)", fontsize=7)


def plot_trajectories(genes, T, suffix):
    """per-sample means (dots) + GSE-balanced band means of AD and WT (lines), per Tissue; R2_mean and raw_pb."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    st, gnames, mats = load_pb(["R2_mean", "raw_pb"])
    st = add_band(st)
    gi = pd.Index(gnames)
    for layer in ["R2_mean", "raw_pb"]:
        fig, axs = plt.subplots(len(genes), 2, figsize=(8, 2.0 * len(genes)), sharex=True, squeeze=False)
        for i, g in enumerate(genes):
            j = gi.get_loc(g)
            for k, t in enumerate(["Cortex", "Hippocampus"]):
                ax = axs[i, k]
                h = st[st.Tissue == t]
                d = T[(T.gene == g) & (T.Tissue == t)]
                for m, col in [("WT", WT_C), ("AD", AD_C)]:
                    hh = h[h.Model == m]
                    ax.scatter(hh.age_weeks, mats[layer][st.index.get_indexer(hh.index), j], s=5, color=col,
                               alpha=0.35, lw=0, label=m)
                    key = ("S_" if layer == "R2_mean" else "raw_S_") + m
                    ax.plot(d.band.map(band_x), d[key], color=col, lw=2, marker="o", ms=3)
                age_axis(ax)
                style(ax)
                if i == 0:
                    ax.set_title(t, fontsize=9)
                if k == 0:
                    ax.set_ylabel(g, fontsize=8)
        axs[0, 0].legend(fontsize=6, frameon=False, markerscale=2)
        fig.suptitle(f"{layer}: per-sample mean (dots) and GSE-balanced band means (lines, bands with both AD and WT)",
                     fontsize=8, y=0.998)
        fig.tight_layout(rect=(0, 0, 1, 0.99))
        fig.savefig(FIG / f"p3_trajectory{suffix}_{layer}.png", dpi=150)
        plt.close(fig)


def cmd_figs(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    FIG.mkdir(exist_ok=True)
    T = pd.read_csv(OUT / "trajectory_summary.csv.gz")
    S = pd.read_csv(OUT / "band_strata.csv")
    C = pd.read_csv(OUT / "band_gene_counts.csv")

    # 1 robust gene counts per stratum
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.4), sharey=True)
    for ax, t in zip(axs, TISSUES):
        c = C[C.Tissue == t].set_index("band").reindex(BANDS)
        s = S[S.Tissue == t].set_index("band").reindex(BANDS)
        x = np.arange(len(BANDS))
        for v, col, sgn in [("up_big", AD_C, 1), ("down_big", WT_C, -1)]:
            y = c[v].fillna(0).to_numpy() * sgn
            alpha = np.where(c.flag.to_numpy() == "ok", 1.0, 0.35)
            for xi, yi, al in zip(x, y, alpha):
                ax.bar(xi, yi, width=0.7, color=col, alpha=al, edgecolor="white", lw=1)
        for xi, b in enumerate(BANDS):
            r = s.loc[b]
            if pd.isna(r.get("flag")):
                txt = ""
            elif str(r.flag).startswith("NA"):
                txt = "NA"
            else:
                txt = f"{int(r.n_AD_GSE)}/{int(r.n_WT_GSE)}\n({int(r.n_within_GSE)})"
            ax.annotate(txt, (xi, 1.0), xycoords=("data", "axes fraction"), ha="center", va="top", fontsize=5.5,
                        color="#555")
        ax.axhline(0, color="#999", lw=0.8)
        ax.set_xticks(x, BANDS, rotation=45, fontsize=7)
        ax.set_title("Both (Cortex;Hippocampus)" if t == "Both" else t, fontsize=9)
        style(ax)
    axs[0].set_ylabel(f"robust genes, |Delta| >= {MIN_ABS_DELTA}\n(up = higher in AD, down = lower)", fontsize=7)
    fig.suptitle("AD - WT (R2, GSE-balanced) per age band: labels = AD GSE / WT GSE (within-study GSE); "
                 "pale = thin stratum (< 2 GSE on a side)", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "p3_band_gene_counts.png", dpi=170)
    plt.close(fig)

    # 2 Delta vs age for representative genes (Fig C / D)
    genes = [g for g in FIG_GENES if g in set(T.gene)]
    fig, axs = plt.subplots(3, 4, figsize=(12, 8.2), sharex=True)
    for ax, g in zip(axs.flat, genes):
        for k, t in enumerate(["Cortex", "Hippocampus"]):
            d = T[(T.gene == g) & (T.Tissue == t)].copy()
            d["x"] = d.band.map(band_x) * (0.94 if k == 0 else 1.06)
            okm = d.flag == "ok"
            col = TIS_C[t]
            ax.vlines(d.x, d.lo, d.hi, color=col, lw=1.2, alpha=0.9)
            ax.vlines(d.x, d.delta_seed_min, d.delta_seed_max, color=col, lw=3.5, alpha=0.35)
            ax.scatter(d.x[okm], d.delta[okm], s=22, color=col, zorder=3, edgecolor="white", lw=0.6,
                       label=t if g == genes[0] else None)
            ax.scatter(d.x[~okm], d.delta[~okm], s=22, facecolor="white", edgecolor=col, zorder=3, lw=1)
            ax.scatter(d.x, d.raw_delta, s=12, marker="_", color="#333", zorder=4, lw=1,
                       label="raw pseudobulk" if (g == genes[0] and k == 0) else None)
            ax.scatter(d.x, d.within, s=14, marker="x", color=col, zorder=4, lw=0.9,
                       label="within-study" if (g == genes[0] and k == 0) else None)
        ax.axhline(0, color="#999", lw=0.8)
        ax.set_title(g, fontsize=9)
        age_axis(ax)
        style(ax)
    for ax in axs.flat[len(genes):]:
        ax.set_visible(False)
    for ax in axs[:, 0]:
        ax.set_ylabel("Delta = AD - WT\n(log CP10K)", fontsize=7)
    axs.flat[0].legend(fontsize=6, frameon=False, loc="upper left")
    fig.suptitle("AD - WT per age band (R2 seed mean, dot; thin bar = GSE-bootstrap 95% interval; thick pale bar = "
                 "seed min-max; open dot = thin stratum; - = raw pseudobulk Delta; x = within-study Delta; "
                 "grey band = Gate 1 window 17-65 w)", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(FIG / "p3_delta_markers.png", dpi=170)
    plt.close(fig)

    # 3 per-sample trajectories (Fig B) for the same genes
    plot_trajectories(genes, T, "")

    # 4 gene clusters heatmap + GO
    if (OUT / "gene_clusters.csv").exists():
        Gc = pd.read_csv(OUT / "gene_clusters.csv")
        GO = pd.read_csv(OUT / "go_enrichment.csv")
        dcols = [c for c in Gc.columns if c.startswith("delta_")]
        Gc = Gc.sort_values(["cluster", "mean_delta"])
        V = Gc[dcols].to_numpy()
        lim = np.nanpercentile(np.abs(V), 98)
        fig = plt.figure(figsize=(13, 9))
        ax = fig.add_axes([0.06, 0.12, 0.28, 0.8])
        im = ax.imshow(V, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest")
        ax.set_xticks(range(len(dcols)), [c[6:] for c in dcols], rotation=90, fontsize=6)
        bounds = np.flatnonzero(np.diff(Gc.cluster.to_numpy())) + 0.5
        for b in bounds:
            ax.axhline(b, color="black", lw=0.6)
        ncx = sum(c.startswith("delta_Cort") for c in dcols)
        ax.axvline(ncx - 0.5, color="black", lw=1)
        mids = Gc.groupby("cluster").apply(lambda x: np.mean(np.flatnonzero(Gc.cluster.to_numpy() == x.name)))
        ax.set_yticks(mids.to_numpy(), [f"C{c} (n={int((Gc.cluster == c).sum())})" for c in mids.index], fontsize=7)
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("Delta AD - WT (log CP10K)", fontsize=7)
        cb.ax.tick_params(labelsize=6)
        ax.set_title("genes x stratum (Cortex | Hippocampus)", fontsize=8)
        # cluster mean profiles + top GO terms
        K = Gc.cluster.nunique()
        for i, (c, g) in enumerate(Gc.groupby("cluster")):
            axp = fig.add_axes([0.42, 0.92 - (i + 1) * (0.8 / K) + 0.012, 0.18, 0.8 / K - 0.03])
            for t, lab in [("Cort", "Cortex"), ("Hipp", "Hippocampus")]:
                cc = [x for x in dcols if x.startswith(f"delta_{t}")]
                xs = [band_x(x.split("_", 2)[2]) for x in cc]
                axp.plot(xs, g[cc].mean(), color=TIS_C[lab], lw=2, marker="o", ms=3)
            axp.axhline(0, color="#999", lw=0.6)
            axp.set_xscale("log")
            axp.set_xticks([17, 26, 44, 65], ["17", "26", "44", "65"] if i == K - 1 else [])
            axp.minorticks_off()
            axp.tick_params(labelsize=5.5)
            for k in ["top", "right"]:
                axp.spines[k].set_visible(False)
            axp.set_ylabel(f"C{c}", fontsize=7, rotation=0, ha="right", va="center")
            go = GO[(GO.set == f"cluster{c}") & (GO.q < 0.05)].head(4)
            txt = "\n".join(f"{r['name'][:60]} (q={r.q:.1e}, {r.k})" for _, r in go.iterrows()) or "no GO BP term q < 0.05"
            fig.text(0.62, 0.92 - (i + 0.5) * (0.8 / K), txt, fontsize=6, va="center")
            ex = ", ".join(g.sort_values("max_abs_delta", ascending=False).gene.head(8))
            fig.text(0.62, 0.92 - (i + 0.5) * (0.8 / K) - 0.8 / K * 0.42, ex, fontsize=5.5, va="center",
                     color="#777", style="italic")
        fig.text(0.40, 0.95, "cluster mean Delta vs age\n(green Cortex, pink Hippocampus)", fontsize=8)
        fig.text(0.62, 0.95, "top GO BP (background 2,000 HVGs; q, n genes)\ngrey = genes with the largest |Delta|", fontsize=8)
        fig.savefig(FIG / "p3_gene_clusters.png", dpi=170)
        plt.close(fig)

    # 5 cell states
    if (OUT / "states_band_delta.csv").exists():
        cells = pd.read_csv(OUT / "states_cells.csv.gz", index_col=0)
        ann = pd.read_csv(OUT / "states_annotation.csv")
        SD = pd.read_csv(OUT / "states_band_delta.csv")
        st = add_band(pd.read_csv(PB / "samples.csv", index_col=0))
        rng = np.random.default_rng(0)
        sub = cells.iloc[rng.choice(len(cells), min(60000, len(cells)), replace=False)]
        meta = st.loc[sub["sample"]]
        fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
        cmap = plt.get_cmap("tab20")
        for k in sorted(sub.state_seed0.unique()):
            m = sub.state_seed0 == k
            axs[0].scatter(sub.umap1[m], sub.umap2[m], s=0.6, color=cmap(k % 20), lw=0, rasterized=True)
            axs[0].text(sub.umap1[m].median(), sub.umap2[m].median(), str(k), fontsize=8, weight="bold")
        axs[0].set_title("R2 states (seed 0, Leiden)", fontsize=9)
        for ax, (col, cmap_, title) in zip(axs[1:], [(meta.Model.eq("AD").to_numpy(), None, "Model (orange = AD)"),
                                                      (meta.scsn.eq("sn").to_numpy(), None, "sc / sn (orange = sn)")]):
            o = rng.permutation(len(sub))
            ax.scatter(sub.umap1.to_numpy()[o], sub.umap2.to_numpy()[o], s=0.6, lw=0, rasterized=True,
                       color=np.where(col[o], AD_C, WT_C))
            ax.set_title(title, fontsize=9)
        for ax in axs:
            ax.set_xticks([])
            ax.set_yticks([])
        fig.tight_layout()
        fig.savefig(FIG / "p3_states_umap.png", dpi=170)
        plt.close(fig)

        SDok = SD[SD.Tissue.isin(["Cortex", "Hippocampus"])].copy()
        SDok["col"] = SDok.Tissue.str[:4] + "_" + SDok.band
        order = [f"{t[:4]}_{b}" for t in ["Cortex", "Hippocampus"] for b in BANDS]
        Pm = SDok.pivot(index="state", columns="col", values="delta")
        Pm = Pm[[c for c in order if c in Pm.columns]]
        F = SDok.drop_duplicates("col").set_index("col").flag.reindex(Pm.columns)
        sig = SDok.assign(s=(SDok.lo > 0) | (SDok.hi < 0)).pivot(index="state", columns="col", values="s")[Pm.columns]
        fig, ax = plt.subplots(figsize=(10, 0.35 * len(Pm) + 2))
        lim = np.nanmax(np.abs(Pm.to_numpy()))
        im = ax.imshow(Pm.to_numpy(), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
        for i in range(Pm.shape[0]):
            for j in range(Pm.shape[1]):
                if sig.iloc[i, j] == True:  # noqa: E712
                    ax.text(j, i, "*", ha="center", va="center", fontsize=8)
        lab = [f"{c}{' (thin)' if F[c] != 'ok' else ''}" for c in Pm.columns]
        ax.set_xticks(range(Pm.shape[1]), lab, rotation=90, fontsize=6.5)
        ann_i = ann.set_index("state")
        ax.set_yticks(range(Pm.shape[0]),
                      [f"{k}: {ann_i.loc[k, 'green_top'] if 'green_top' in ann_i else ''} | "
                       f"{','.join(ann_i.loc[k, 'top_genes_R2'].split(',')[:4])}" for k in Pm.index], fontsize=6.5)
        cb = fig.colorbar(im, ax=ax, fraction=0.03)
        cb.set_label("AD - WT state proportion", fontsize=7)
        ax.set_title("state proportion difference AD - WT (GSE-balanced; * = GSE-bootstrap 95% interval excludes 0)",
                     fontsize=8)
        fig.tight_layout()
        fig.savefig(FIG / "p3_states_delta.png", dpi=170)
        plt.close(fig)
    log("figures written")


# ---------------------------------------------------------------- sample summary (CLAUDE.md §7)
def cmd_sample_summary(a):
    st, genes, mats = load_pb(["R2_mean", "R0_mean", "raw_pb"] + [f"R2_seed{s}" for s in SEEDS])
    st = add_band(st)
    mk = [g for v in MARKERS.values() for g in v if g in set(genes)]
    gi = pd.Index(genes).get_indexer(mk)
    out = st.copy()
    for name in ["R2_mean", "raw_pb", "R0_mean"]:
        for g, j in zip(mk, gi):
            out[f"{name}:{g}"] = mats[name][:, j]
    out.to_csv(OUT / "sample_summary.csv", float_format="%.4g")
    log("sample_summary.csv", out.shape)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--genes", default="", help="traj: comma-separated genes")
    p.add_argument("--name", default="", help="traj: figure suffix (fig/p3_trajectory_<name>_<layer>.png)")
    p.add_argument("cmd", choices=["pb", "bands", "clusters", "states", "states_summary", "sample_summary", "figs", "states_res", "traj"])
    a = p.parse_args()
    OUT.mkdir(exist_ok=True)
    {"pb": cmd_pb, "bands": cmd_bands, "clusters": cmd_clusters, "states": cmd_states,
     "states_summary": cmd_states_summary, "sample_summary": cmd_sample_summary, "figs": cmd_figs, "states_res": cmd_states_res,
     "traj": lambda a: plot_trajectories(a.genes.split(","), pd.read_csv(OUT / "trajectory_summary.csv.gz"), f"_{a.name}")}[a.cmd](a)


if __name__ == "__main__":
    main()
