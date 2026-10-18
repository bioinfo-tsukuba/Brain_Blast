"""scVI of the microglia class only (CMA class "mg" = microglial cell; perivascular
macrophage was moved to "other" in 7_cma_celltype_class.csv on 2026-10-18), 1,000 HVGs, to see
whether the AD / WT separation of mg seen in data/figure/s2_3_2_lisi_summary.csv (lowest Model mixing score of the 7
classes after the all-class s2_3_1 scVI, not driven by one GSE) remains when the model only has to describe mg cells.
Same scVI / HVG / PCA-baseline / LISI rules as s2_3_1 and s2_3_2 (functions imported from those scripts); only the
cells and the number of HVGs differ.

Stages (run in order; `all` runs cache, train, umap and lisi; an existing output is never overwritten without
--overwrite):

  cache  cells: every class-"mg" cell of the samples with status "ok" in 1_1_gsm_summary.tsv (as s2_3_1), at most
             --per-sample per sample (0 = all), random; seed per sample = int(sha256(f"{seed}:{sample}")[:8], 16)
             & 0x7FFFFFFF. Samples without mg cells drop out (listed in the manifest)
         genes: symbols in features.tsv.gz of >= 99% of the samples with mg cells; absent = 0 counts
         labels / metadata / cross-check against 1_1_cluster_summary.tsv: as s2_3_1
  train  HVG: s2_3_1 rule (seurat_v3 per GSE, median rank) with --n-hvg (default 1000); GSEs with < 50 mg cells are
             skipped and logged. scVI (batch_key = sample) and the PCA baseline: as s2_3_1
  umap   scanpy neighbors (15) + umap on pca and scvi, same seed
  lisi   s2_3_2 LISI (perplexity 30, permutation null, Unknown left out) of sample, GSE, scsn, Mesoregion, Sex, Model,
         Age_std, two strata:
           "mg_all"     every cached mg cell; embeddings pca_mg, scvi_mg (this script)
           "mg_overlap" the mg cells also in the s2_3_1 cache (3_1_latent.tsv.gz); embeddings pca_all, scvi_all
                        (s2_3_1 latent) and pca_mg, scvi_mg on the same cells with the same neighbour search, so the
                        all-class and mg-only models are compared on identical cells (LISI depends on cell number)
  plot   (optional, --fig-dir) UMAP pca vs scvi coloured by Model, scsn, Mesoregion, Sex, cell_type, Age; median
         mixing score (IQR) per covariate and embedding for both strata

Output (data/processed/s2_ddqc_scrublet_CMA/ unless noted; with --tag T every file except 3_3_mg_counts.h5ad is
named 3_3_mg<T>_* / s2_3_3_mg<T>_*, so other settings (e.g. --n-latent 10 --tag _hvg1000_latent10_seed0) do not touch
the default run; the cache stage of a tagged run still writes its manifest entry to the tagged manifest):
3_3_mg_counts.h5ad          - raw integer counts (float32 CSR), mg cells x genes, obs as 3_1_counts.h5ad
3_3_mg_hvg.tsv / 3_3_mg_hvg_skipped_gse.tsv - as 3_1
3_3_mg_scvi_model/, 3_3_mg_scvi_history.tsv - scvi-tools model (best epoch), history
3_3_mg_latent.tsv.gz        - cell_id, scvi_1..n (posterior mean), pca_1..n
3_3_mg_run_manifest.json    - arguments, seeds, versions, sizes, timing, peak RAM/VRAM per stage
data/figure/s2_3_3_mg_umap.csv         - one row per cell: s2_3_1 umap columns + Age_std
data/figure/s2_3_3_mg_lisi_per_cell.csv - cell_id, stratum membership, lisi_<embedding>_<covariate>
data/figure/s2_3_3_mg_lisi_summary.csv  - s2_3_2 summary format, embedding in pca_mg / scvi_mg / pca_all / scvi_all

Environment: /data01/iharuto/miniconda3/envs/cell-io-venv (scvi-tools 1.5.1).
Usage: python script/s2_3_3_scVI_only_MG.py all --per-sample 500 && \
       python script/s2_3_3_scVI_only_MG.py plot --fig-dir data/figure/s2_3_3_mg
"""

import os

os.environ.setdefault("CUDA_DEVICE_ORDER", "PCI_BUS_ID")

import argparse
import importlib.util
import json
import sys
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent


def _load(name, file):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod  # worker processes pickle its functions by module name
    spec.loader.exec_module(mod)
    return mod


s31 = _load("s2_3_1_scVI", "s2_3_1_scVI.py")
s32 = _load("s2_3_2_lisi", "s2_3_2_lisi.py")

REPO, BFM, OUT, FIG = s31.REPO, s31.BFM, s31.OUT, s31.FIG
COUNTS = OUT / "3_3_mg_counts.h5ad"


def set_tag(tag):
    """Outputs of train / umap / lisi / plot for one model setting; the count cache is shared by every tag."""
    global HVG, HVG_SKIPPED, MODEL, HISTORY, LATENT, MANIFEST, UMAP, LISI_CELL, LISI_SUMMARY
    r = f"3_3_mg{tag}"
    HVG, HVG_SKIPPED = OUT / f"{r}_hvg.tsv", OUT / f"{r}_hvg_skipped_gse.tsv"
    MODEL, HISTORY, LATENT = OUT / f"{r}_scvi_model", OUT / f"{r}_scvi_history.tsv", OUT / f"{r}_latent.tsv.gz"
    MANIFEST = OUT / f"{r}_run_manifest.json"
    UMAP = FIG / f"s2_{r}_umap.csv"
    LISI_CELL, LISI_SUMMARY = FIG / f"s2_{r}_lisi_per_cell.csv", FIG / f"s2_{r}_lisi_summary.csv"
    s31.MANIFEST = MANIFEST


CLASS = "mg"
# s2_3_1 outputs, kept before train / umap point s31.LATENT / s31.UMAP at this script's files
S31_LATENT, S31_UMAP = s31.LATENT, s31.UMAP
EMBEDDINGS = ["pca_mg", "scvi_mg", "pca_all", "scvi_all"]

# s2_3_1 writes its manifest through these globals; point them at this script's outputs
s31.OUT = OUT
set_tag("")
_s31_update_manifest = s31.update_manifest


def update_manifest(stage, info):
    _s31_update_manifest(stage, info)
    m = json.loads(MANIFEST.read_text())
    m["script"], m["script_sha256"] = "script/s2_3_3_scVI_only_MG.py", s31.sha256(__file__)
    m["imports"] = {f: s31.sha256(HERE / f) for f in ["s2_3_1_scVI.py", "s2_3_2_lisi.py"]}
    MANIFEST.write_text(json.dumps(m, indent=2, default=str) + "\n")


# ------------------------------------------------------------------------------------------------------- cache
def cache_one(args):
    sample, genes, per_sample, seed, cl_map = args
    d = BFM / sample
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    if ct.barcode.tolist() != s31.read_lines(d / "barcodes.tsv.gz"):
        raise ValueError(f"{sample}: cell_type.tsv.gz barcodes differ from barcodes.tsv.gz")
    key = ct.cluster.map(cl_map.get)
    have = key.notna()
    mism = int(((key[have].str[0] != ct.cell_type[have]) | (key[have].str[1] != ct["class"][have])).sum())
    if mism:
        raise ValueError(f"{sample}: {mism} cells disagree with 1_1_cluster_summary.tsv")
    rows = np.where(ct["class"].to_numpy() == CLASS)[0]
    rng = np.random.default_rng(s31.sample_seed(seed, sample))
    if 0 < per_sample < len(rows):
        rows = np.sort(rng.choice(rows, per_sample, replace=False))
    feats = s31.read_features(sample)
    m = sp.csc_matrix(scipy.io.mmread(d / "matrix.mtx.gz"))[:, rows].T.tocsr()
    gpos = pd.Series(np.arange(len(genes)), index=genes).reindex(feats).to_numpy()
    keep = ~np.isnan(gpos)
    m = m[:, np.where(keep)[0]].tocoo()
    x = sp.csr_matrix((m.data.astype(np.float32), (m.row, gpos[keep][m.col].astype(np.int64))),
                      shape=(len(rows), len(genes)), dtype=np.float32)
    obs = ct.iloc[rows][["barcode", "cluster", "cell_type", "CL_ID", "class"]].reset_index(drop=True)
    return sample, x, obs, len(set(genes) - set(feats)), int((ct["class"] == CLASS).sum())


def stage_cache(a):
    import anndata as ad
    s31.guard([COUNTS], a.overwrite)
    t0 = time.time()
    samples = s31.load_samples()
    cs = pd.read_csv(s31.CLUSTERS, sep="\t", dtype=str, keep_default_na=False,
                     usecols=["sample", "cluster", "n_cells", "assigned_cell_type", "assigned_class"])
    n_mg = cs[cs.assigned_class == CLASS].assign(n=lambda d: d.n_cells.astype(int)).groupby("sample").n.sum()
    no_mg = samples["sample"][~samples["sample"].isin(n_mg.index)].tolist()
    samples = samples[samples["sample"].isin(n_mg.index)].reset_index(drop=True)
    print(f"{len(samples)} samples with mg cells ({len(no_mg)} without), {samples.GSE.nunique()} GSEs", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        feats = list(ex.map(s31.read_features, samples["sample"], chunksize=16))
    freq = pd.Series([g for f in feats for g in set(f)]).value_counts()
    genes = sorted(freq.index[freq >= s31.GENE_MIN_SAMPLE_FRAC * len(samples)])
    print(f"genes: {len(genes)}", flush=True)
    cl_maps = {smp: dict(zip(g.cluster, zip(g.assigned_cell_type, g.assigned_class))) for smp, g in cs.groupby("sample")}
    order = sorted(samples["sample"], key=lambda s: -(BFM / s / "matrix.mtx.gz").stat().st_size)
    res = {}
    with ProcessPoolExecutor(a.workers) as ex:
        jobs = [(s, genes, a.per_sample, a.seed, cl_maps.get(s, {})) for s in order]
        for i, r in enumerate(ex.map(cache_one, jobs)):
            res[r[0]] = r
            if (i + 1) % 200 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} samples read ({time.time() - t0:.0f}s)", flush=True)
    srow = samples.set_index("sample")
    xs, obs_l, n_missing, n_avail = [], [], {}, {}
    for smp in samples["sample"]:
        _, x, o, n_missing[smp], n_avail[smp] = res.pop(smp)
        if n_avail[smp] != n_mg[smp]:
            sys.exit(f"{smp}: {n_avail[smp]} mg cells in cell_type.tsv.gz, {n_mg[smp]} in 1_1_cluster_summary.tsv")
        o.insert(0, "sample", smp)
        for c in s31.META_COLS:
            o[c] = srow.at[smp, c]
        xs.append(x)
        obs_l.append(o)
    X = sp.vstack(xs, format="csr")
    del xs
    obs = pd.concat(obs_l, ignore_index=True)
    obs.index = obs["sample"] + ":" + obs["barcode"]
    if not obs.index.is_unique:
        sys.exit("cell_id not unique")
    obs = obs.astype({c: "category" for c in obs.columns})
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    adata.write_h5ad(COUNTS)
    nm = pd.Series(n_missing)
    update_manifest("cache", {
        "seed": a.seed, "per_sample": a.per_sample, "class": CLASS,
        "seed_rule": "int(sha256(f'{seed}:{sample}')[:8], 16) & 0x7FFFFFFF",
        "gene_rule": f"present in >= {s31.GENE_MIN_SAMPLE_FRAC:.0%} of {len(samples)} samples with mg cells",
        "n_samples": len(samples), "samples_without_mg": no_mg, "n_gsm": int(samples.GSM.nunique()),
        "n_gse": int(samples.GSE.nunique()), "n_mg_cells_available": int(n_mg.sum()),
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "nnz": int(X.nnz),
        "cells_per_cell_type": obs["cell_type"].value_counts().to_dict(),
        "cells_per_Model": obs["Model"].value_counts().to_dict(),
        "samples_per_Model": samples.Model.value_counts().to_dict(),
        "samples_with_missing_genes": int((nm > 0).sum()), "max_missing_genes_per_sample": int(nm.max()),
        "elapsed_sec": time.time() - t0})
    print(f"cache: {adata.n_obs} cells x {adata.n_vars} genes ({time.time() - t0:.0f}s)", flush=True)


# ------------------------------------------------------------------------------------------- train / umap
def stage_train(a):
    # s2_3_1's train stage with this script's paths
    for k, v in {"COUNTS": COUNTS, "HVG": HVG, "HVG_SKIPPED": HVG_SKIPPED, "MODEL": MODEL, "HISTORY": HISTORY,
                 "LATENT": LATENT}.items():
        setattr(s31, k, v)
    s31.update_manifest = update_manifest
    s31.stage_train(a)


def stage_umap(a):
    s31.COUNTS, s31.LATENT, s31.UMAP = COUNTS, LATENT, UMAP
    s31.update_manifest = update_manifest
    s31.stage_umap(a)
    d = pd.read_csv(UMAP, dtype=str, keep_default_na=False)
    d.insert(d.columns.get_loc("Age") + 1, "Age_std", s32.age_bin(d["Age"]).to_numpy())
    d.to_csv(UMAP, index=False)


# -------------------------------------------------------------------------------------------------------- lisi
def stage_lisi(a):
    s31.guard([LISI_CELL, LISI_SUMMARY], a.overwrite)
    t0 = time.time()
    meta = pd.read_csv(UMAP, dtype=str, keep_default_na=False, index_col="cell_id")
    lat = pd.read_csv(LATENT, sep="\t", index_col="cell_id")
    if not lat.index.equals(meta.index):
        sys.exit("latent and s2_3_3_mg_umap.csv cell order differ")
    lat_all = pd.read_csv(S31_LATENT, sep="\t", index_col="cell_id")
    ov = meta.index.intersection(lat_all.index)
    lat_all = lat_all.loc[ov]
    z = {"pca_mg": lat.filter(regex="^pca_").to_numpy(np.float32),
         "scvi_mg": lat.filter(regex="^scvi_").to_numpy(np.float32)}
    pos = meta.index.get_indexer(ov)
    z_all = {"pca_all": lat_all.filter(regex="^pca_").to_numpy(np.float32),
             "scvi_all": lat_all.filter(regex="^scvi_").to_numpy(np.float32)}
    n31 = int((pd.read_csv(S31_UMAP, usecols=["class"], dtype=str)["class"] == CLASS).sum())
    print(f"{len(meta)} cells; {len(ov)} of the {n31} s2_3_1 mg cells are in this cache", flush=True)
    k = int(3 * a.perplexity)
    per_cell = pd.DataFrame({"in_mg_overlap": meta.index.isin(ov)}, index=meta.index)
    summ = []
    strata = [("mg_all", np.arange(len(meta)), z, None), ("mg_overlap", pos, z, None),
              ("mg_overlap", np.arange(len(ov)), z_all, meta.iloc[pos])]
    for si, (stratum, rows, zz, m) in enumerate(strata):
        mm = meta if m is None else m
        for emb, x in zz.items():
            rng = np.random.default_rng([a.seed, EMBEDDINGS.index(emb), si])
            res, s = s32.stratum_lisi(x, mm, rows, k, a.perplexity, a.gpu, rng)
            summ += [{"embedding": emb, "stratum": stratum, "covariate": r["covariate"],
                      "neighbour_search": f"{stratum} cells"} | r for r in s]
            for cov, r in res.items():
                col = f"lisi_{stratum}_{emb}_{cov}"
                per_cell[col] = np.nan
                per_cell.iloc[rows if m is None else pos, per_cell.columns.get_loc(col)] = r
            print(f"{stratum} {emb}: {len(rows)} cells ({time.time() - t0:.0f}s)", flush=True)
    per_cell.to_csv(LISI_CELL, float_format="%.4f")
    summary = pd.DataFrame(summ)
    summary.to_csv(LISI_SUMMARY, index=False, float_format="%.4f")
    update_manifest("lisi", {
        "perplexity": a.perplexity, "k": k, "seed": a.seed, "covariates": s32.COVARIATES,
        "rule": "s2_3_2 stratum_lisi; rng = default_rng([seed, embedding index, stratum index])",
        "n_cells": len(meta), "n_overlap_with_s2_3_1": len(ov), "n_s2_3_1_mg_cells": n31,
        "inputs": {str(p.relative_to(REPO)): s31.sha256(p) for p in [LATENT, UMAP, S31_LATENT]},
        "elapsed_sec": time.time() - t0})
    print(summary[summary.covariate.isin(["sample", "GSE", "Model"])]
          [["stratum", "embedding", "covariate", "n_cells", "lisi_median", "expected_lisi", "mixing_score_median"]]
          .to_string(index=False))


# -------------------------------------------------------------------------------------------------------- plot
def stage_plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D
    figdir = Path(a.fig_dir)
    figdir.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(UMAP, dtype=str, keep_default_na=False)
    u = {e: d[[f"umap_{e}_1", f"umap_{e}_2"]].astype(float).to_numpy() for e in ["pca", "scvi"]}
    order = np.random.default_rng(a.seed).permutation(len(d))
    ps = max(0.2, min(4.0, 6e4 / len(d)))

    def panel(ax, title):
        ax.set_title(title, fontsize=11, color="#222222")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color("#bbbbbb")

    cts = d["cell_type"].value_counts().index
    colors = {k: v for k, v in s31.COLORS.items() if k != "class"} | {
        "cell_type": {c: s31.SLOTS[i] for i, c in enumerate(cts[:len(s31.SLOTS)])}}
    for col, cmap in colors.items():
        counts = d[col].value_counts()
        shown = [v for v in cmap if v in counts.index] + [v for v in counts.index if v not in cmap]
        c = d[col].map(lambda v: cmap.get(v, s31.LIGHT_GRAY)).to_numpy()
        fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.4), constrained_layout=True)
        for ax, (emb, xy) in zip(axes, u.items()):
            ax.scatter(xy[order, 0], xy[order, 1], c=c[order], s=ps, linewidths=0, rasterized=True)
            panel(ax, f"mg only, {emb.upper()} UMAP — {col}")
        fig.legend([Line2D([], [], marker="o", ls="", markersize=7, color=cmap.get(v, s31.LIGHT_GRAY)) for v in shown],
                   [f"{v} (n={counts[v]:,})" for v in shown], loc="outside lower center",
                   ncol=min(4, len(shown)), frameon=False, fontsize=9)
        fig.savefig(figdir / f"umap_{col}.png", dpi=150)
        plt.close(fig)

    age = pd.to_numeric(d["Age"], errors="coerce").to_numpy()
    known = ~np.isnan(age)
    o_unk, o_known = order[~known[order]], order[known[order]]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.4), constrained_layout=True)
    for ax, (emb, xy) in zip(axes, u.items()):
        ax.scatter(xy[o_unk, 0], xy[o_unk, 1], c=s31.LIGHT_GRAY, s=ps, linewidths=0, rasterized=True)
        sca = ax.scatter(xy[o_known, 0], xy[o_known, 1], c=age[o_known],
                         cmap=LinearSegmentedColormap.from_list("age", s31.AGE_RAMP), s=ps, linewidths=0,
                         rasterized=True)
        panel(ax, f"mg only, {emb.upper()} UMAP — Age")
    fig.colorbar(sca, ax=axes, location="bottom", shrink=0.4, aspect=40,
                 label=f"Age (weeks; Unknown in gray, n={(~known).sum():,})")
    fig.savefig(figdir / "umap_Age.png", dpi=150)
    plt.close(fig)

    s = pd.read_csv(LISI_SUMMARY)
    emb_col = {"pca_all": s31.LIGHT_GRAY, "pca_mg": s31.GRAY, "scvi_all": "#86b6ef", "scvi_mg": s31.SLOTS[0]}
    covs = s32.COVARIATES
    x = np.arange(len(covs))
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8), constrained_layout=True, sharey=True)
    for ax, stratum in zip(axes, ["mg_overlap", "mg_all"]):
        embs = [e for e in emb_col if ((s.stratum == stratum) & (s.embedding == e)).any()]
        w = 0.8 / len(embs)
        for i, e in enumerate(embs):
            r = s[(s.stratum == stratum) & (s.embedding == e)].set_index("covariate").reindex(covs)
            xx = x - 0.4 + w * (i + 0.5)
            ax.bar(xx, r.mixing_score_median, w * 0.9, color=emb_col[e], label=e)
            ax.vlines(xx, r.mixing_score_q25, r.mixing_score_q75, color="#444444", lw=0.8)
        n = int(s[s.stratum == stratum].n_cells.max())
        ax.set_title(f"{stratum} ({n:,} cells)", fontsize=11, color="#222222")
        ax.set_xticks(x, covs, fontsize=9)
        ax.axhline(1, color="#bbbbbb", lw=0.8, ls="--")
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp_ in ["top", "right"]:
            ax.spines[sp_].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("median mixing score (IQR)\n0 = own value only, 1 = random")
    fig.savefig(figdir / "lisi_mixing_score.png", dpi=150)
    plt.close(fig)
    print(f"figures in {figdir}")


# -------------------------------------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["cache", "train", "umap", "lisi", "plot", "all"])
    p.add_argument("--per-sample", type=int, default=500, help="max mg cells per sample, 0 = all")
    p.add_argument("--workers", type=int, default=24)
    p.add_argument("--n-hvg", type=int, default=1000)
    p.add_argument("--n-latent", type=int, default=30)
    p.add_argument("--n-layers", type=int, default=2)
    p.add_argument("--likelihood", default="zinb", choices=["zinb", "nb", "poisson"])
    p.add_argument("--batch-size", type=int, default=1024)
    p.add_argument("--target-steps", type=int, default=40000)
    p.add_argument("--patience", type=int, default=10)
    p.add_argument("--kl-warmup-frac", type=float, default=0.25)
    p.add_argument("--perplexity", type=float, default=30)
    p.add_argument("--gpu", type=int, default=0, help="nvidia-smi index (0 = A100)")
    p.add_argument("--fig-dir", help="plot: directory for the PNGs")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--tag", default="", help="suffix of the train / umap / lisi / plot outputs, e.g. "
                   "_hvg1000_latent10_seed0 (default: none = 3_3_mg_*); the count cache is shared")
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    set_tag(a.tag)
    warnings.filterwarnings("ignore", category=FutureWarning)
    if a.stage == "plot" and not a.fig_dir:
        p.error("plot needs --fig-dir")
    stages = {"cache": stage_cache, "train": stage_train, "umap": stage_umap, "lisi": stage_lisi, "plot": stage_plot}
    for s in (["cache", "train", "umap", "lisi"] if a.stage == "all" else [a.stage]):
        stages[s](a)


if __name__ == "__main__":
    main()
