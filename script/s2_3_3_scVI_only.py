"""scVI of one cell class at a time (each of the 7 CMA classes exc, inh, ast, mg, odc, opc, vascular separately),
1,000 HVGs, to see whether the class-wise AD / WT (and other covariate) mixing of the all-class s2_3_1 scVI
(data/figure/s2_3_2_lisi_summary.csv) changes when the model only has to describe the cells of one class. Same scVI /
HVG / PCA-baseline / LISI rules as s2_3_1 and s2_3_2 (functions imported from those scripts); only the cells and the
number of HVGs differ. Generalizes the earlier s2_3_3_scVI_only_MG.py (mg only; removed after commit c8b008b).

Class of a cell = class of its CMA cell_type in data/original/7_cma_celltype_class.csv (Unknown -> Unknown), read
from the table, not from the class column of cell_type.tsv.gz, so a class-table change (2026-10-18: perivascular
macrophage mg -> other) applies even before the s2_1_1 outputs are relabelled; the number of cells whose
cell_type.tsv.gz class differs from the table is reported in the cache manifest.

Stages (run in order; `all` runs cache, train, umap, lisi and plot for every --classes; an existing output is never
overwritten without --overwrite; `all` without --overwrite builds only the missing count caches and reuses the
others, `all --overwrite` rebuilds the count cache of every --classes too):

  cache    one pass over every sample with status "ok" in 1_1_gsm_summary.tsv (as s2_3_1); per class: at most
           --per-sample cells of the class per sample (0 = all), random; seed per sample and class =
           int(sha256(f"{seed}:{sample}:{class}")[:8], 16) & 0x7FFFFFFF. Samples without cells of the class drop out
           of that class (listed in its manifest)
           genes per class: symbols in features.tsv.gz of >= 99% of the samples with cells of the class; absent = 0
           labels / metadata: as s2_3_1; cell_type checked against assigned_cell_type of 1_1_cluster_summary.tsv by
           (sample, cluster) and the per-sample class totals against the cluster summary; a mismatch stops the run
  train    HVG: s2_3_1 rule (seurat_v3 per GSE, median rank) with --n-hvg (default 1000); GSEs with < 50 cells of
           the class are skipped and logged. scVI (batch_key = sample) and the PCA baseline: as s2_3_1
  umap     scanpy neighbors (15) + umap on pca and scvi, same seed
  lisi     s2_3_2 LISI (perplexity 30, permutation null, Unknown left out) of sample, GSE, scsn, Mesoregion, Sex,
           Model, Age_std, two strata:
             "class_all"     every cached cell of the class; embeddings pca_class, scvi_class (this script)
             "class_overlap" the cells also in the s2_3_1 cache (3_1_latent.tsv.gz); embeddings pca_all, scvi_all
                             (s2_3_1 latent) and pca_class, scvi_class on the same cells with the same neighbour
                             search, so the all-class and one-class models are compared on identical cells
  plot     per class: UMAP pca vs scvi coloured by Model, scsn, Mesoregion, Sex, cell_type, Age; median mixing score
           (IQR) per covariate and embedding for both strata
  summary  every class with a lisi_summary.csv for the run: lisi_summary_<run>.csv (all classes stacked) and
           lisi_mixing_score_<run>.png (classes x covariates, all-class vs one-class model on the overlap cells);
           also data/figure/s2_3_3_lisi_summary.csv (= lisi_summary_<run>.csv) and data/figure/s2_3_3_umap.csv
           (umap.csv of every class, at most --umap-cells random cells per class, rng = default_rng([seed, class
           index in CLASSES]), original cell order kept), kept if present unless --overwrite

Output (under data/processed/s2_ddqc_scrublet_CMA/s2_3_3_scVI_only/ unless noted; <run> = --run-name, default
hvg<n_hvg>_latent<n_latent>_seed<seed>; the count cache of a class is shared by its runs):
<class>/counts.h5ad              - raw integer counts (float32 CSR), cells x genes, obs as 3_1_counts.h5ad
<class>/cache_manifest.json      - cache arguments, seeds, sizes, timing
<class>/<run>/hvg.tsv, hvg_skipped_gse.tsv           - as 3_1
<class>/<run>/scvi_model/, scvi_history.tsv          - scvi-tools model (best epoch), history
<class>/<run>/latent.tsv.gz                          - cell_id, scvi_1..n (posterior mean), pca_1..n
<class>/<run>/umap.csv                               - one row per cell: s2_3_1 umap columns + Age_std
<class>/<run>/lisi_per_cell.csv, lisi_summary.csv    - s2_3_2 formats; summary has stratum and embedding columns
<class>/<run>/run_manifest.json                      - arguments, seeds, versions, sizes, timing, peak RAM/VRAM
<class>/<run>/fig/*.png                              - plot stage
lisi_summary_<run>.csv, lisi_mixing_score_<run>.png  - summary stage
data/figure/s2_3_3_lisi_summary.csv, s2_3_3_umap.csv - summary stage, one run (recorded in s2_3_3_manifest.json)

Environment: /data01/iharuto/miniconda3/envs/cell-io-venv (scvi-tools 1.5.1).
Usage: python script/s2_3_3_scVI_only.py cache --per-sample 500 && \
       python script/s2_3_3_scVI_only.py all --classes exc inh ast mg --gpu 0   (and the rest on --gpu 1) && \
       python script/s2_3_3_scVI_only.py summary
"""

import os

os.environ.setdefault("CUDA_DEVICE_ORDER", "PCI_BUS_ID")

import argparse
import hashlib
import importlib.util
import json
import sys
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

REPO, BFM, FIG = s31.REPO, s31.BFM, s31.FIG
ROOT = s31.OUT / "s2_3_3_scVI_only"
CLASS_TABLE = REPO / "data/original/7_cma_celltype_class.csv"
CLASSES = s31.MAIN_CLASSES  # exc, inh, ast, mg, odc, opc, vascular
UNKNOWN = "Unknown"
EMBEDDINGS = ["pca_class", "scvi_class", "pca_all", "scvi_all"]
# s2_3_1 outputs, kept before train / umap point s31.LATENT / s31.UMAP at this script's files
S31_LATENT, S31_UMAP = s31.LATENT, s31.UMAP
_s31_update_manifest = s31.update_manifest


def class_map():
    t = pd.read_csv(CLASS_TABLE, dtype=str, keep_default_na=False)
    if t["CL_celltype"].duplicated().any():
        sys.exit(f"{CLASS_TABLE}: duplicated CL_celltype")
    return dict(zip(t["CL_celltype"], t["class"])) | {UNKNOWN: UNKNOWN}


def counts_path(cls):
    return ROOT / cls / "counts.h5ad"


def run_dir(cls, a):
    return ROOT / cls / a.run_name


def set_paths(cls, a):
    """Point the s2_3_1 globals used by its train / umap stages at this class and run."""
    d = run_dir(cls, a)
    d.mkdir(parents=True, exist_ok=True)
    for k, v in {"OUT": d, "COUNTS": counts_path(cls), "HVG": d / "hvg.tsv", "HVG_SKIPPED": d / "hvg_skipped_gse.tsv",
                 "MODEL": d / "scvi_model", "HISTORY": d / "scvi_history.tsv", "LATENT": d / "latent.tsv.gz",
                 "UMAP": d / "umap.csv", "MANIFEST": d / "run_manifest.json"}.items():
        setattr(s31, k, v)
    s31.update_manifest = lambda stage, info: update_manifest(s31.MANIFEST, stage, {"class": cls, **info})
    return d


def update_manifest(path, stage, info):
    s31.MANIFEST = path
    _s31_update_manifest(stage, info)
    m = json.loads(path.read_text())
    m["script"], m["script_sha256"] = "script/s2_3_3_scVI_only.py", s31.sha256(__file__)
    m["imports"] = {f: s31.sha256(HERE / f) for f in ["s2_3_1_scVI.py", "s2_3_2_lisi.py"]}
    m["class_table_sha256"] = s31.sha256(CLASS_TABLE)
    path.write_text(json.dumps(m, indent=2, default=str) + "\n")


def class_seed(seed, sample, cls):
    return int(hashlib.sha256(f"{seed}:{sample}:{cls}".encode()).hexdigest()[:8], 16) & 0x7FFFFFFF


# ------------------------------------------------------------------------------------------------------- cache
def cache_one(args):
    sample, genes, per_sample, seed, cl_map, cmap = args
    d = BFM / sample
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    if ct.barcode.tolist() != s31.read_lines(d / "barcodes.tsv.gz"):
        raise ValueError(f"{sample}: cell_type.tsv.gz barcodes differ from barcodes.tsv.gz")
    key = ct.cluster.map(cl_map.get)
    have = key.notna()
    mism = int((key[have] != ct.cell_type[have]).sum())
    if mism or not have.all():
        raise ValueError(f"{sample}: {mism} cells disagree with 1_1_cluster_summary.tsv, {(~have).sum()} not in it")
    cls_all = ct["cell_type"].map(cmap)
    if cls_all.isna().any():
        raise ValueError(f"{sample}: cell types without a class: {sorted(set(ct.cell_type[cls_all.isna()]))}")
    n_stale = int((cls_all != ct["class"]).sum())
    feats = s31.read_features(sample)
    m = sp.csc_matrix(scipy.io.mmread(d / "matrix.mtx.gz"))
    out = {}
    for cls, g in genes.items():
        rows = np.where(cls_all.to_numpy() == cls)[0]
        n_avail = len(rows)
        if not n_avail:
            continue
        rng = np.random.default_rng(class_seed(seed, sample, cls))
        if 0 < per_sample < len(rows):
            rows = np.sort(rng.choice(rows, per_sample, replace=False))
        gpos = pd.Series(np.arange(len(g)), index=g).reindex(feats).to_numpy()
        keep = ~np.isnan(gpos)
        sub = m[:, rows].T.tocsr()[:, np.where(keep)[0]].tocoo()
        x = sp.csr_matrix((sub.data.astype(np.float32), (sub.row, gpos[keep][sub.col].astype(np.int64))),
                          shape=(len(rows), len(g)), dtype=np.float32)
        obs = ct.iloc[rows][["barcode", "cluster", "cell_type", "CL_ID"]].reset_index(drop=True)
        obs["class"] = cls
        out[cls] = (x, obs, len(set(g) - set(feats)), n_avail)
    return sample, out, n_stale


def stage_cache(a):
    import anndata as ad
    s31.guard([counts_path(c) for c in a.classes], a.overwrite)
    t0 = time.time()
    cmap = class_map()
    samples = s31.load_samples()
    cs = pd.read_csv(s31.CLUSTERS, sep="\t", dtype=str, keep_default_na=False,
                     usecols=["sample", "cluster", "n_cells", "assigned_cell_type"])
    cs["cls"] = cs.assigned_cell_type.map(cmap)
    if cs.cls.isna().any():
        sys.exit(f"cell types without a class: {sorted(set(cs.assigned_cell_type[cs.cls.isna()]))}")
    n_cls = cs.assign(n=cs.n_cells.astype(int)).groupby(["cls", "sample"]).n.sum()
    with ProcessPoolExecutor(a.workers) as ex:
        feats = dict(zip(samples["sample"], ex.map(s31.read_features, samples["sample"], chunksize=16)))
    genes, members = {}, {}
    for cls in a.classes:
        members[cls] = [s for s in samples["sample"] if (cls, s) in n_cls.index]
        freq = pd.Series([g for s in members[cls] for g in set(feats[s])]).value_counts()
        genes[cls] = sorted(freq.index[freq >= s31.GENE_MIN_SAMPLE_FRAC * len(members[cls])])
        print(f"{cls}: {len(members[cls])} samples, {len(genes[cls])} genes", flush=True)
    cl_maps = {smp: dict(zip(g.cluster, g.assigned_cell_type)) for smp, g in cs.groupby("sample")}
    order = sorted(samples["sample"], key=lambda s: -(BFM / s / "matrix.mtx.gz").stat().st_size)
    res, n_stale = {}, 0
    with ProcessPoolExecutor(a.workers) as ex:
        jobs = [(s, genes, a.per_sample, a.seed, cl_maps.get(s, {}), cmap) for s in order]
        for i, (smp, out, st) in enumerate(ex.map(cache_one, jobs)):
            res[smp] = out
            n_stale += st
            if (i + 1) % 200 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} samples read ({time.time() - t0:.0f}s)", flush=True)
    srow = samples.set_index("sample")
    for cls in a.classes:
        xs, obs_l, n_missing, n_avail = [], [], {}, {}
        for smp in members[cls]:
            x, o, n_missing[smp], n_avail[smp] = res[smp].pop(cls)
            if n_avail[smp] != n_cls[(cls, smp)]:
                sys.exit(f"{smp}: {n_avail[smp]} {cls} cells in cell_type.tsv.gz, {n_cls[(cls, smp)]} in "
                         "1_1_cluster_summary.tsv")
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
        adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes[cls], name="gene")))
        counts_path(cls).parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(counts_path(cls))
        nm = pd.Series(n_missing)
        sm = samples[samples["sample"].isin(members[cls])]
        update_manifest(ROOT / cls / "cache_manifest.json", "cache", {
            "class": cls, "seed": a.seed, "per_sample": a.per_sample,
            "seed_rule": "int(sha256(f'{seed}:{sample}:{class}')[:8], 16) & 0x7FFFFFFF",
            "class_rule": f"class of cell_type in {CLASS_TABLE.relative_to(REPO)} (not the cell_type.tsv.gz column)",
            "n_cells_cell_type_tsv_class_differs_all_samples_all_classes": n_stale,
            "gene_rule": f"present in >= {s31.GENE_MIN_SAMPLE_FRAC:.0%} of {len(sm)} samples with {cls} cells",
            "n_samples": len(sm), "samples_without_class": sorted(set(samples["sample"]) - set(members[cls])),
            "n_gsm": int(sm.GSM.nunique()), "n_gse": int(sm.GSE.nunique()),
            "n_class_cells_available": int(sum(n_avail.values())),
            "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "nnz": int(X.nnz),
            "cells_per_cell_type": obs["cell_type"].value_counts().to_dict(),
            "cells_per_Model": obs["Model"].value_counts().to_dict(),
            "samples_per_Model": sm.Model.value_counts().to_dict(),
            "samples_with_missing_genes": int((nm > 0).sum()), "max_missing_genes_per_sample": int(nm.max()),
            "elapsed_sec": time.time() - t0})
        print(f"cache {cls}: {adata.n_obs} cells x {adata.n_vars} genes ({time.time() - t0:.0f}s)", flush=True)
        del adata, X, obs
    if n_stale:
        print(f"note: {n_stale} cells have a cell_type.tsv.gz class that differs from {CLASS_TABLE.name} "
              "(s2_1_1 outputs not relabelled yet); the table was used", flush=True)


# ------------------------------------------------------------------------------------------- train / umap
def stage_train(cls, a):
    set_paths(cls, a)
    s31.stage_train(a)


def stage_umap(cls, a):
    set_paths(cls, a)
    s31.stage_umap(a)
    d = pd.read_csv(s31.UMAP, dtype=str, keep_default_na=False)
    d.insert(d.columns.get_loc("Age") + 1, "Age_std", s32.age_bin(d["Age"]).to_numpy())
    d.to_csv(s31.UMAP, index=False)


# -------------------------------------------------------------------------------------------------------- lisi
def stage_lisi(cls, a):
    d = set_paths(cls, a)
    lisi_cell, lisi_summary = d / "lisi_per_cell.csv", d / "lisi_summary.csv"
    s31.guard([lisi_cell, lisi_summary], a.overwrite)
    t0 = time.time()
    meta = pd.read_csv(s31.UMAP, dtype=str, keep_default_na=False, index_col="cell_id")
    lat = pd.read_csv(s31.LATENT, sep="\t", index_col="cell_id")
    if not lat.index.equals(meta.index):
        sys.exit("latent and umap.csv cell order differ")
    lat_all = pd.read_csv(S31_LATENT, sep="\t", index_col="cell_id")
    ov = meta.index.intersection(lat_all.index)
    lat_all = lat_all.loc[ov]
    z = {"pca_class": lat.filter(regex="^pca_").to_numpy(np.float32),
         "scvi_class": lat.filter(regex="^scvi_").to_numpy(np.float32)}
    pos = meta.index.get_indexer(ov)
    z_all = {"pca_all": lat_all.filter(regex="^pca_").to_numpy(np.float32),
             "scvi_all": lat_all.filter(regex="^scvi_").to_numpy(np.float32)}
    ct31 = pd.read_csv(S31_UMAP, usecols=["cell_type"], dtype=str, keep_default_na=False)["cell_type"]
    n31 = int((ct31.map(class_map()) == cls).sum())
    print(f"{cls}: {len(meta)} cells; {len(ov)} of the {n31} s2_3_1 {cls} cells are in this cache", flush=True)
    k = int(3 * a.perplexity)
    per_cell = pd.DataFrame({"in_class_overlap": meta.index.isin(ov)}, index=meta.index)
    summ = []
    strata = [("class_all", np.arange(len(meta)), z, None), ("class_overlap", pos, z, None),
              ("class_overlap", np.arange(len(ov)), z_all, meta.iloc[pos])]
    for si, (stratum, rows, zz, m) in enumerate(strata):
        mm = meta if m is None else m
        for emb, x in zz.items():
            rng = np.random.default_rng([a.seed, EMBEDDINGS.index(emb), si])
            res, s = s32.stratum_lisi(x, mm, rows, k, a.perplexity, a.gpu, rng)
            summ += [{"class": cls, "embedding": emb, "stratum": stratum, "covariate": r["covariate"],
                      "neighbour_search": f"{stratum} cells"} | r for r in s]
            for cov, r in res.items():
                col = f"lisi_{stratum}_{emb}_{cov}"
                per_cell[col] = np.nan
                per_cell.iloc[rows if m is None else pos, per_cell.columns.get_loc(col)] = r
            print(f"{cls} {stratum} {emb}: {len(rows)} cells ({time.time() - t0:.0f}s)", flush=True)
    per_cell.to_csv(lisi_cell, float_format="%.4f")
    summary = pd.DataFrame(summ)
    summary.to_csv(lisi_summary, index=False, float_format="%.4f")
    s31.update_manifest("lisi", {
        "perplexity": a.perplexity, "k": k, "seed": a.seed, "covariates": s32.COVARIATES,
        "rule": "s2_3_2 stratum_lisi; rng = default_rng([seed, embedding index, stratum index])",
        "n_cells": len(meta), "n_overlap_with_s2_3_1": len(ov), "n_s2_3_1_class_cells": n31,
        "inputs": {str(p.relative_to(REPO)): s31.sha256(p) for p in [s31.LATENT, s31.UMAP, S31_LATENT]},
        "elapsed_sec": time.time() - t0})
    print(summary[summary.covariate.isin(["sample", "GSE", "Model"])]
          [["stratum", "embedding", "covariate", "n_cells", "lisi_median", "expected_lisi", "mixing_score_median"]]
          .to_string(index=False))


# -------------------------------------------------------------------------------------------------------- plot
EMB_COL = {"pca_all": s31.LIGHT_GRAY, "pca_class": s31.GRAY, "scvi_all": "#86b6ef", "scvi_class": s31.SLOTS[0]}


def style(ax):
    ax.axhline(1, color="#bbbbbb", lw=0.8, ls="--")
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    for sp_ in ["top", "right"]:
        ax.spines[sp_].set_visible(False)


def stage_plot(cls, a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D
    d0 = set_paths(cls, a)
    figdir = d0 / "fig"
    figdir.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(s31.UMAP, dtype=str, keep_default_na=False)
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
            panel(ax, f"{cls} only, {emb.upper()} UMAP — {col}")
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
        panel(ax, f"{cls} only, {emb.upper()} UMAP — Age")
    fig.colorbar(sca, ax=axes, location="bottom", shrink=0.4, aspect=40,
                 label=f"Age (weeks; Unknown in gray, n={(~known).sum():,})")
    fig.savefig(figdir / "umap_Age.png", dpi=150)
    plt.close(fig)

    s = pd.read_csv(d0 / "lisi_summary.csv")
    covs = s32.COVARIATES
    x = np.arange(len(covs))
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8), constrained_layout=True, sharey=True)
    for ax, stratum in zip(axes, ["class_overlap", "class_all"]):
        embs = [e for e in EMB_COL if ((s.stratum == stratum) & (s.embedding == e)).any()]
        w = 0.8 / len(embs)
        for i, e in enumerate(embs):
            r = s[(s.stratum == stratum) & (s.embedding == e)].set_index("covariate").reindex(covs)
            xx = x - 0.4 + w * (i + 0.5)
            ax.bar(xx, r.mixing_score_median, w * 0.9, color=EMB_COL[e], label=e)
            ax.vlines(xx, r.mixing_score_q25, r.mixing_score_q75, color="#444444", lw=0.8)
        n = int(s[s.stratum == stratum].n_cells.max())
        ax.set_title(f"{cls}: {stratum} ({n:,} cells)", fontsize=11, color="#222222")
        ax.set_xticks(x, covs, fontsize=9)
        style(ax)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("median mixing score (IQR)\n0 = own value only, 1 = random")
    fig.savefig(figdir / "lisi_mixing_score.png", dpi=150)
    plt.close(fig)
    print(f"figures in {figdir}")


def stage_summary(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    files = {c: ROOT / c / a.run_name / "lisi_summary.csv" for c in CLASSES}
    have = [c for c, f in files.items() if f.exists()]
    if not have:
        sys.exit(f"no lisi_summary.csv for run {a.run_name}")
    s = pd.concat([pd.read_csv(files[c]) for c in have], ignore_index=True)
    s.to_csv(ROOT / f"lisi_summary_{a.run_name}.csv", index=False, float_format="%.4f")
    covs = s32.COVARIATES
    embs = ["pca_all", "scvi_all", "pca_class", "scvi_class"]
    fig, axes = plt.subplots(1, len(covs), figsize=(3.1 * len(covs), 4.6), constrained_layout=True, sharey=True)
    x = np.arange(len(have))
    w = 0.8 / len(embs)
    for ax, cov in zip(axes, covs):
        for i, e in enumerate(embs):
            r = (s[(s.stratum == "class_overlap") & (s.embedding == e) & (s.covariate == cov)]
                 .set_index("class").reindex(have))
            xx = x - 0.4 + w * (i + 0.5)
            ax.bar(xx, r.mixing_score_median, w * 0.9, color=EMB_COL[e], label=e)
            ax.vlines(xx, r.mixing_score_q25, r.mixing_score_q75, color="#444444", lw=0.6)
        ax.set_title(cov, fontsize=11, color="#222222")
        ax.set_xticks(x, have, fontsize=9, rotation=45)
        style(ax)
    axes[0].set_ylabel("median mixing score (IQR), class_overlap cells\n0 = own value only, 1 = random")
    axes[-1].legend(frameon=False, fontsize=8)
    fig.suptitle(f"all-class (s2_3_1) vs one-class scVI, {a.run_name}", fontsize=12)
    fig.savefig(ROOT / f"lisi_mixing_score_{a.run_name}.png", dpi=150)
    plt.close(fig)
    print(s[(s.stratum == "class_overlap") & (s.covariate == "Model")]
          .pivot(index="class", columns="embedding", values="mixing_score_median").reindex(have).to_string())
    stage_figure_csv(a, s, have)


def stage_figure_csv(a, s, have):
    """data/figure/s2_3_3_lisi_summary.csv and s2_3_3_umap.csv (per-class random subset) of one run."""
    out_lisi, out_umap, man = FIG / "s2_3_3_lisi_summary.csv", FIG / "s2_3_3_umap.csv", FIG / "s2_3_3_manifest.json"
    existing = [p.name for p in [out_lisi, out_umap] if p.exists()]
    if existing and not a.overwrite:
        print(f"kept existing {existing} (use --overwrite to replace them with run {a.run_name})")
        return
    t0 = time.time()
    s.to_csv(out_lisi, index=False, float_format="%.4f")
    parts, n = [], {}
    for cls in have:
        d = pd.read_csv(ROOT / cls / a.run_name / "umap.csv", dtype=str, keep_default_na=False)
        n_run = len(d)
        rng = np.random.default_rng([a.seed, CLASSES.index(cls)])
        if n_run > a.umap_cells:
            d = d.iloc[np.sort(rng.choice(n_run, a.umap_cells, replace=False))]
        n[cls] = {"n_cells_run": n_run, "n_cells_written": len(d)}
        parts.append(d)
    u = pd.concat(parts, ignore_index=True)
    if not u.cell_id.is_unique:
        sys.exit("cell_id not unique across classes")
    u.to_csv(out_umap, index=False)
    update_manifest(man, "figure_csv", {
        "run_name": a.run_name, "seed": a.seed, "umap_cells_per_class": a.umap_cells,
        "rule": "default_rng([seed, CLASSES.index(class)]).choice(n, umap_cells, replace=False), sorted",
        "classes": n, "n_cells": len(u),
        "outputs": {str(p.relative_to(REPO)): s31.sha256(p) for p in [out_lisi, out_umap]},
        "elapsed_sec": time.time() - t0})
    print(f"{out_lisi.relative_to(REPO)}: {len(s)} rows; {out_umap.relative_to(REPO)}: {len(u)} cells", flush=True)


# -------------------------------------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["cache", "train", "umap", "lisi", "plot", "summary", "all"])
    p.add_argument("--classes", nargs="+", default=CLASSES, choices=CLASSES)
    p.add_argument("--per-sample", type=int, default=500, help="max cells of the class per sample, 0 = all")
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
    p.add_argument("--umap-cells", type=int, default=10000, help="summary: max cells per class in s2_3_3_umap.csv")
    p.add_argument("--gpu", type=int, default=0, help="nvidia-smi index (0 = A100)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--run-name", help="train / umap / lisi / plot / summary output name "
                   "(default hvg<n_hvg>_latent<n_latent>_seed<seed>); the count cache is shared")
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    a.run_name = a.run_name or f"hvg{a.n_hvg}_latent{a.n_latent}_seed{a.seed}"
    warnings.filterwarnings("ignore", category=FutureWarning)
    if a.stage == "cache":
        return stage_cache(a)
    if a.stage == "summary":
        return stage_summary(a)
    per_class = {"train": stage_train, "umap": stage_umap, "lisi": stage_lisi, "plot": stage_plot}
    missing = [c for c in a.classes if not counts_path(c).exists()]
    if a.stage == "all" and (a.overwrite or missing):
        print(f"=== cache {' '.join(a.classes if a.overwrite else missing)} ===", flush=True)
        stage_cache(argparse.Namespace(**{**vars(a), "classes": a.classes if a.overwrite else missing}))
        missing = []
    if missing:
        sys.exit(f"no count cache for {missing}: run the cache stage first")
    for cls in a.classes:
        for s in (["train", "umap", "lisi", "plot"] if a.stage == "all" else [a.stage]):
            print(f"=== {cls} {s} ===", flush=True)
            per_class[s](cls, a)


if __name__ == "__main__":
    main()
