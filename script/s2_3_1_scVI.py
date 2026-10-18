"""scVI integration of the s2_1_1 output (batch = sample, i.e. GSM or GSM_k for split merged libraries) for an
overview: after integration, do the annotated metadata (sc/sn, Mesoregion, Sex, Model, Age) and the CMA cell type
annotation of 1_1_cluster_summary.tsv look consistent? Visual check only (UMAP), no metrics, no clustering.
Unintegrated baseline: PCA of log1p-normalized counts on the same cells and genes.

Stages (run in order; `all` runs cache, train and umap; an existing output is never overwritten without --overwrite):

  cache  cells: every sample with status "ok" in data/processed/s2_ddqc_scrublet_CMA/1_1_gsm_summary.tsv (all have
             DL_status Target); per sample up to --per-sample cells (0 = all cells) spread evenly over the cell
             classes present (exc, inh, ast, mg, odc, opc, vascular, other, Unknown; shortfall of a class goes to
             the others), random within class; seed per sample = int(sha256(f"{seed}:{sample}")[:8], 16) & 0x7FFFFFFF
             (as s2_1_1)
         genes: symbols in features.tsv.gz of >= GENE_MIN_SAMPLE_FRAC of the samples; a gene absent from a sample
             = 0 counts
         labels: cluster / cell_type / CL_ID / class of <sample>/cell_type.tsv.gz (same order as barcodes.tsv.gz,
             checked), cross-checked against assigned_cell_type / assigned_class of 1_1_cluster_summary.tsv by
             (sample, cluster); a mismatch stops the run
         metadata: data/original/6_metadata_261003.csv joined by GSM
  train  HVG: scanpy highly_variable_genes flavor seurat_v3 (raw counts) run per GSE, n_top_genes --n-hvg, combined
             as scanpy's batch_key does (median rank over the GSEs where ranked, ties by number of such GSEs); a GSE
             with < HVG_MIN_BATCH_CELLS cells or a singular loess fit is skipped and logged (scanpy's own batch_key
             loop stops at the first singular fit)
         scVI: SCVI.setup_anndata(batch_key="sample") on raw counts; n_latent, n_layers, gene_likelihood, batch_size
             from the arguments; max_epochs = clip(ceil(--target-steps / steps per epoch), 20, 1000); KL warmup over
             --kl-warmup-frac of max_epochs (scvi-tools' default of 400 epochs would never finish); early stopping on
             elbo_validation after the warmup (patience --patience); the best epoch by elbo_validation is kept
             (SaveCheckpoint, load_best_on_end); the 10% validation cells are a random cell split used only for
             early stopping
         baseline: normalize_total 1e4, log1p, PCA (n_latent components, covariance_eigh; no scaling)
  umap   per embedding (pca, scvi): scanpy neighbors (15) + umap, same seed; metadata columns missing from the
         cache obs (Age in a cache written before Age was added) are joined from the metadata by GSM
  plot   (optional, --fig-dir) PNGs from data/figure/s2_3_1_umap.csv: UMAP coloured by class, scsn, Mesoregion,
         Sex, Model, Age (weeks, continuous; Unknown in gray, drawn first), and cell_type within each class; PCA
         left, scVI right, same cells and drawing order

Output:
data/processed/s2_ddqc_scrublet_CMA/3_1_counts.h5ad          - cache: raw integer counts (float32 CSR), cells x
    genes, obs = cell metadata, index = cell_id "<sample>:<barcode>"
data/processed/s2_ddqc_scrublet_CMA/3_1_hvg.tsv              - every cached gene: gene, highly_variable_rank (median
    over GSEs), highly_variable_nbatches, highly_variable, n_batches_used
data/processed/s2_ddqc_scrublet_CMA/3_1_hvg_skipped_gse.tsv  - GSEs left out of the HVG selection: batch, n_cells,
    reason
data/processed/s2_ddqc_scrublet_CMA/3_1_scvi_model/          - scvi-tools model (best epoch)
data/processed/s2_ddqc_scrublet_CMA/3_1_scvi_history.tsv     - training history per epoch
data/processed/s2_ddqc_scrublet_CMA/3_1_latent.tsv.gz        - cell_id, scvi_1..n (posterior mean), pca_1..n
data/processed/s2_ddqc_scrublet_CMA/3_1_run_manifest.json    - arguments, seeds, versions, sizes, timing, peak
    RAM/VRAM per stage
data/figure/s2_3_1_umap.csv                                  - one row per cell: cell_id, sample, GSM, GSE, cluster,
    cell_type, CL_ID, class, scsn, Mesoregion, Sex, Model, Age (metadata string, weeks or "Unknown"), umap_pca_1,
    umap_pca_2, umap_scvi_1, umap_scvi_2

Environment: /data01/iharuto/miniconda3/envs/cell-io-venv (scvi-tools 1.5.1). GPU index = nvidia-smi index
(CUDA_DEVICE_ORDER=PCI_BUS_ID is set here).
Usage: python script/s2_3_1_scVI.py all --per-sample 100
"""

import os

os.environ.setdefault("CUDA_DEVICE_ORDER", "PCI_BUS_ID")

import argparse
import gzip
import hashlib
import json
import resource
import shutil
import subprocess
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

REPO = Path(__file__).resolve().parents[1]
BFM = REPO / "data/original/bfm_ddqc_doublet"
OUT = REPO / "data/processed/s2_ddqc_scrublet_CMA"
SUMMARY = OUT / "1_1_gsm_summary.tsv"
CLUSTERS = OUT / "1_1_cluster_summary.tsv"
META = REPO / "data/original/6_metadata_261003.csv"
FIG = REPO / "data/figure"

COUNTS = OUT / "3_1_counts.h5ad"
HVG = OUT / "3_1_hvg.tsv"
HVG_SKIPPED = OUT / "3_1_hvg_skipped_gse.tsv"
MODEL = OUT / "3_1_scvi_model"
HISTORY = OUT / "3_1_scvi_history.tsv"
LATENT = OUT / "3_1_latent.tsv.gz"
MANIFEST = OUT / "3_1_run_manifest.json"
UMAP = FIG / "s2_3_1_umap.csv"

CLASSES = ["exc", "inh", "ast", "mg", "odc", "opc", "vascular", "other", "Unknown"]
MAIN_CLASSES = CLASSES[:7]
META_COLS = ["GSE", "GSM", "scsn", "Mesoregion", "Sex", "Model", "Age"]
GENE_MIN_SAMPLE_FRAC = 0.99
HVG_MIN_BATCH_CELLS = 50
UMAP_COLS = ["sample", "GSM", "GSE", "cluster", "cell_type", "CL_ID", "class", "scsn", "Mesoregion", "Sex", "Model",
             "Age"]

# dataviz reference palette (light), categorical slots in fixed order; grays for other / unknown
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
GRAY, LIGHT_GRAY = "#8c8c8c", "#cfcfcf"
# dataviz sequential blue, steps 250 -> 700 (the lighter steps vanish on a white background)
AGE_RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]
COLORS = {
    "class": dict(zip(MAIN_CLASSES, SLOTS)) | {"other": GRAY, "Unknown": LIGHT_GRAY},
    "scsn": {"sc": SLOTS[0], "sn": SLOTS[1]},
    "Mesoregion": {"Cortex": SLOTS[0], "Hippocampus": SLOTS[1], "Cortex;Hippocampus": SLOTS[2]},
    "Sex": {"Male": SLOTS[0], "Female": SLOTS[1], "Mix": SLOTS[2], "Unknown": LIGHT_GRAY},
    "Model": {"WT": SLOTS[0], "AD": SLOTS[1]},
}


# ----------------------------------------------------------------------------------------------------- helpers
def sample_seed(seed, sample):
    return int(hashlib.sha256(f"{seed}:{sample}".encode()).hexdigest()[:8], 16) & 0x7FFFFFFF


def peak_rss_gb():
    return {"self_peak_rss_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
            "largest_child_peak_rss_gb": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6}


def git_commit():
    try:
        c = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True).stdout
        return c + ("-dirty" if dirty.strip() else "")
    except Exception:
        return None


def versions():
    out = {"python": sys.version.split()[0]}
    for m in ["scvi", "torch", "lightning", "anndata", "scanpy", "numpy", "scipy", "pandas", "skmisc", "umap",
              "pynndescent", "matplotlib"]:
        try:
            out[m] = __import__(m).__version__
        except Exception:
            out[m] = None
    try:
        import torch
        out["cuda"] = torch.version.cuda
        out["gpus"] = [torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())]
    except Exception:
        pass
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def update_manifest(stage, info):
    m = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    m["script"] = "script/s2_3_1_scVI.py"
    m["script_sha256"] = sha256(__file__)
    m["git_commit"] = git_commit()
    m["versions"] = versions()
    m.setdefault("stages", {})[stage] = {"finished_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "argv": sys.argv,
                                         **info, **peak_rss_gb()}
    MANIFEST.write_text(json.dumps(m, indent=2, default=str) + "\n")


def guard(paths, overwrite):
    existing = [str(p) for p in paths if Path(p).exists()]
    if existing and not overwrite:
        sys.exit(f"refusing to overwrite (use --overwrite): {existing}")


def read_lines(path):
    with gzip.open(path, "rt") as f:
        return [l.rstrip("\n") for l in f]


def allocate(counts, total, rng):
    """Evenly split `total` cells over the classes with cells; a class's shortfall goes to the others."""
    alloc = {c: 0 for c in counts}
    avail = {c: n for c, n in counts.items() if n > 0}
    remaining = total
    while remaining > 0 and avail:
        share = max(remaining // len(avail), 1)
        for c in rng.permutation(sorted(avail)):
            take = min(share, avail[c], remaining)
            alloc[c] += take
            avail[c] -= take
            remaining -= take
            if avail[c] == 0:
                del avail[c]
            if remaining == 0:
                break
    return alloc


# ------------------------------------------------------------------------------------------------------- cache
def load_samples():
    s = pd.read_csv(SUMMARY, sep="\t", dtype=str, keep_default_na=False, usecols=["GSM", "sample", "status"])
    s = s[s.status == "ok"].drop(columns="status")
    m = pd.read_csv(META, dtype=str, keep_default_na=False)
    if not m.GSM.is_unique:
        sys.exit("metadata GSM not unique")
    bad = ~s.GSM.isin(m.GSM)
    if bad.any():
        sys.exit(f"samples without metadata: {s['sample'][bad].tolist()[:10]}")
    not_target = s.GSM.isin(m.GSM[m.DL_status.str.strip() != "Target"])
    if not_target.any():
        sys.exit(f"non-Target samples in the s2_1_1 output: {s['sample'][not_target].tolist()[:10]}")
    return s.merge(m[META_COLS], on="GSM", how="left").reset_index(drop=True)


def read_features(sample):
    return read_lines(BFM / sample / "features.tsv.gz")


def cache_one(args):
    sample, genes, per_sample, seed, cl_map = args
    d = BFM / sample
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    if ct.barcode.tolist() != read_lines(d / "barcodes.tsv.gz"):
        raise ValueError(f"{sample}: cell_type.tsv.gz barcodes differ from barcodes.tsv.gz")
    key = ct.cluster.map(cl_map.get)
    have = key.notna()
    mism = int(((key[have].str[0] != ct.cell_type[have]) | (key[have].str[1] != ct["class"][have])).sum())
    if mism:
        raise ValueError(f"{sample}: {mism} cells disagree with 1_1_cluster_summary.tsv")
    rng = np.random.default_rng(sample_seed(seed, sample))
    rows = np.arange(len(ct))
    if 0 < per_sample < len(ct):
        alloc = allocate(ct["class"].value_counts().to_dict(), per_sample, rng)
        rows = np.sort(np.concatenate([rng.choice(rows[ct["class"].values == c], n, replace=False)
                                       for c, n in alloc.items() if n]))
    feats = read_features(sample)
    m = sp.csc_matrix(scipy.io.mmread(d / "matrix.mtx.gz"))[:, rows].T.tocsr()  # cells x sample features
    gpos = pd.Series(np.arange(len(genes)), index=genes).reindex(feats).to_numpy()
    keep = ~np.isnan(gpos)
    m = m[:, np.where(keep)[0]].tocoo()
    x = sp.csr_matrix((m.data.astype(np.float32), (m.row, gpos[keep][m.col].astype(np.int64))),
                      shape=(len(rows), len(genes)), dtype=np.float32)
    obs = ct.iloc[rows][["barcode", "cluster", "cell_type", "CL_ID", "class"]].reset_index(drop=True)
    return sample, x, obs, len(set(genes) - set(feats)), int(have.sum())


def stage_cache(a):
    import anndata as ad
    guard([COUNTS], a.overwrite)
    t0 = time.time()
    samples = load_samples()
    print(f"{len(samples)} samples, {samples.GSM.nunique()} GSMs, {samples.GSE.nunique()} GSEs", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        feats = list(ex.map(read_features, samples["sample"], chunksize=16))
    freq = pd.Series([g for f in feats for g in set(f)]).value_counts()
    genes = sorted(freq.index[freq >= GENE_MIN_SAMPLE_FRAC * len(samples)])
    print(f"genes: {len(genes)} (present in >= {GENE_MIN_SAMPLE_FRAC:.0%} of the samples)", flush=True)

    cs = pd.read_csv(CLUSTERS, sep="\t", dtype=str, keep_default_na=False,
                     usecols=["sample", "cluster", "assigned_cell_type", "assigned_class"])
    cl_maps = {smp: dict(zip(g.cluster, zip(g.assigned_cell_type, g.assigned_class))) for smp, g in cs.groupby("sample")}
    # large samples first so the pool does not end on one big file
    order = sorted(samples["sample"], key=lambda s: -(BFM / s / "matrix.mtx.gz").stat().st_size)
    res = {}
    with ProcessPoolExecutor(a.workers) as ex:
        jobs = [(s, genes, a.per_sample, a.seed, cl_maps.get(s, {})) for s in order]
        for i, r in enumerate(ex.map(cache_one, jobs)):
            res[r[0]] = r
            if (i + 1) % 200 == 0 or i + 1 == len(jobs):
                print(f"  {i + 1}/{len(jobs)} samples read ({time.time() - t0:.0f}s)", flush=True)

    srow = samples.set_index("sample")
    xs, obs_l, n_missing, checked = [], [], {}, 0
    for smp in samples["sample"]:
        _, x, o, n_missing[smp], n_checked = res.pop(smp)
        checked += n_checked
        o.insert(0, "sample", smp)
        for c in META_COLS:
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
        "seed": a.seed, "per_sample": a.per_sample,
        "seed_rule": "int(sha256(f'{seed}:{sample}')[:8], 16) & 0x7FFFFFFF",
        "gene_rule": f"present in >= {GENE_MIN_SAMPLE_FRAC:.0%} of {len(samples)} samples, absent = 0 counts",
        "n_samples": len(samples), "n_gsm": int(samples.GSM.nunique()), "n_gse": int(samples.GSE.nunique()),
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "nnz": int(X.nnz),
        "cells_per_class": obs["class"].value_counts().to_dict(),
        "samples_with_missing_genes": int((nm > 0).sum()), "max_missing_genes_per_sample": int(nm.max()),
        "cells_crosschecked_with_cluster_summary": checked, "elapsed_sec": time.time() - t0})
    print(f"cache: {adata.n_obs} cells x {adata.n_vars} genes, nnz {X.nnz} ({time.time() - t0:.0f}s)", flush=True)


# ------------------------------------------------------------------------------------------------------- train
def hvg_seurat_v3_by_batch(adata, batch_key, n_top):
    import scanpy as sc
    ranks, skipped = {}, []
    for b, idx in adata.obs.groupby(batch_key, observed=True).indices.items():
        if len(idx) < HVG_MIN_BATCH_CELLS:
            skipped.append({"batch": b, "n_cells": len(idx), "reason": f"< {HVG_MIN_BATCH_CELLS} cells"})
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = sc.pp.highly_variable_genes(adata[idx], flavor="seurat_v3", n_top_genes=n_top, inplace=False)
            ranks[b] = pd.Series(r["highly_variable_rank"].to_numpy(), index=adata.var_names)
        except Exception as e:  # singular loess fit
            skipped.append({"batch": b, "n_cells": len(idx), "reason": f"{type(e).__name__}: {e}"})
    R = pd.DataFrame(ranks)
    h = pd.DataFrame({"highly_variable_rank": R.median(1, skipna=True), "highly_variable_nbatches": R.notna().sum(1)},
                     index=adata.var_names)
    order = h.sort_values(["highly_variable_rank", "highly_variable_nbatches"], ascending=[True, False],
                          na_position="last").index
    h["highly_variable"] = h.index.isin(order[:n_top])
    h["n_batches_used"] = R.shape[1]
    return h, pd.DataFrame(skipped, columns=["batch", "n_cells", "reason"])


def stage_train(a):
    import anndata as ad
    import scanpy as sc
    import scvi
    import torch
    from scvi.train import SaveCheckpoint

    guard([HVG, MODEL, HISTORY, LATENT], a.overwrite)
    t0 = time.time()
    adata = ad.read_h5ad(COUNTS)
    h, skipped = hvg_seurat_v3_by_batch(adata, "GSE", a.n_hvg)
    h.index.name = "gene"
    h.to_csv(HVG, sep="\t")
    skipped.to_csv(HVG_SKIPPED, sep="\t", index=False)
    hvg = h.index[h.highly_variable].tolist()
    print(f"HVG: {len(hvg)}, {len(skipped)} GSEs skipped ({time.time() - t0:.0f}s)", flush=True)
    adata = adata[:, hvg].copy()

    scvi.settings.seed = a.seed
    torch.set_float32_matmul_precision("high")
    sc_ad = adata.copy()
    scvi.model.SCVI.setup_anndata(sc_ad, batch_key="sample")
    model = scvi.model.SCVI(sc_ad, n_latent=a.n_latent, n_layers=a.n_layers, gene_likelihood=a.likelihood)
    steps_per_epoch = int(np.ceil(0.9 * sc_ad.n_obs / a.batch_size))
    max_epochs = int(np.clip(np.ceil(a.target_steps / steps_per_epoch), 20, 1000))
    kl_warmup = max(1, int(np.ceil(a.kl_warmup_frac * max_epochs)))
    print(f"scVI: {sc_ad.n_obs} cells, {sc_ad.obs['sample'].nunique()} batches, {steps_per_epoch} steps/epoch, "
          f"max_epochs {max_epochs}, KL warmup {kl_warmup}", flush=True)
    torch.cuda.reset_peak_memory_stats()
    t1 = time.time()
    with tempfile.TemporaryDirectory(dir=OUT, prefix="3_1_tmp_ckpt_") as ckpt:
        model.train(max_epochs=max_epochs, accelerator="gpu", devices=[a.gpu], batch_size=a.batch_size,
                    train_size=0.9, early_stopping=True, early_stopping_monitor="elbo_validation",
                    early_stopping_patience=a.patience, early_stopping_warmup_epochs=kl_warmup,
                    plan_kwargs={"n_epochs_kl_warmup": kl_warmup}, check_val_every_n_epoch=1,
                    enable_progress_bar=False,
                    callbacks=[SaveCheckpoint(dirpath=ckpt, monitor="elbo_validation", mode="min",
                                              load_best_on_end=True)])
    train_sec = time.time() - t1
    vram = torch.cuda.max_memory_allocated() / 1e9
    hist = pd.concat([v.rename(columns=lambda c: k) for k, v in model.history.items()], axis=1)
    hist.index.name = "epoch"
    hist.to_csv(HISTORY, sep="\t")
    best = int(hist["elbo_validation"].idxmin())
    if MODEL.exists():
        shutil.rmtree(MODEL)  # only reached with --overwrite (guard)
    model.save(str(MODEL))
    z = model.get_latent_representation(batch_size=8192)
    print(f"scVI: {len(hist)} epochs ({train_sec:.0f}s), best epoch {best}, peak VRAM {vram:.2f} GB", flush=True)

    b = adata.copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    sc.pp.pca(b, n_comps=a.n_latent, svd_solver="covariance_eigh", random_state=a.seed)
    lat = pd.concat([pd.DataFrame(z, index=adata.obs_names, columns=[f"scvi_{i + 1}" for i in range(z.shape[1])]),
                     pd.DataFrame(b.obsm["X_pca"], index=adata.obs_names,
                                  columns=[f"pca_{i + 1}" for i in range(a.n_latent)])], axis=1)
    lat.index.name = "cell_id"
    lat.to_csv(LATENT, sep="\t", float_format="%.6g")
    hv = pd.Series(hvg)
    update_manifest("train", {
        "seed": a.seed,
        "hvg": {"rule": "seurat_v3 per GSE, combined by median rank then n GSEs (scanpy batch_key order)",
                "n_top_genes": a.n_hvg, "min_batch_cells": HVG_MIN_BATCH_CELLS, "n_gse_skipped": len(skipped),
                "n_hvg_mt": int(hv.str.startswith("mt-").sum()), "n_hvg_ribo": int(hv.str.match(r"^Rp[sl]\d").sum())},
        "n_cells": int(adata.n_obs), "n_batches_sample": int(adata.obs["sample"].nunique()),
        "nnz_hvg_per_cell": adata.X.nnz / adata.n_obs,
        "scvi": {"batch_key": "sample", "n_latent": a.n_latent, "n_layers": a.n_layers, "n_hidden": 128,
                 "gene_likelihood": a.likelihood, "batch_size": a.batch_size, "train_size": 0.9,
                 "max_epochs": max_epochs, "target_steps": a.target_steps, "steps_per_epoch": steps_per_epoch,
                 "kl_warmup_epochs": kl_warmup, "early_stopping_monitor": "elbo_validation",
                 "early_stopping_patience": a.patience, "checkpoint": "best elbo_validation, load_best_on_end",
                 "epochs_run": len(hist), "best_epoch": best,
                 "best_elbo_validation": float(hist["elbo_validation"].min()),
                 "train_sec": train_sec, "steps_per_sec": len(hist) * steps_per_epoch / train_sec,
                 "peak_vram_gb": vram, "gpu": a.gpu, "latent": "posterior mean", "latent_nan": int(np.isnan(z).sum())},
        "pca_baseline": {"normalize_total": 1e4, "log1p": True, "scale": False, "n_comps": a.n_latent,
                         "svd_solver": "covariance_eigh"},
        "elapsed_sec": time.time() - t0})


# -------------------------------------------------------------------------------------------------------- umap
def stage_umap(a):
    import anndata as ad
    import scanpy as sc
    guard([UMAP], a.overwrite)
    t0 = time.time()
    obs = ad.read_h5ad(COUNTS, backed="r").obs
    missing = [c for c in UMAP_COLS if c not in obs.columns]
    obs = obs[[c for c in UMAP_COLS if c in obs.columns]].copy()
    if missing:  # cache written before these metadata columns were added
        m = pd.read_csv(META, dtype=str, keep_default_na=False).set_index("GSM")
        for c in missing:
            obs[c] = obs["GSM"].astype(str).map(m[c]).to_numpy()
        if obs[missing].isna().any().any():
            sys.exit(f"metadata join by GSM left NaN in {missing}")
        obs = obs[UMAP_COLS]
    lat = pd.read_csv(LATENT, sep="\t", index_col="cell_id")
    if not lat.index.equals(obs.index):
        sys.exit("latent and cache cell order differ")
    out = obs.astype(str)
    for emb in ["pca", "scvi"]:
        b = ad.AnnData(obs=pd.DataFrame(index=obs.index))
        b.obsm["X_emb"] = lat.filter(regex=f"^{emb}_").to_numpy(np.float32)
        sc.pp.neighbors(b, use_rep="X_emb", n_neighbors=15, random_state=a.seed)
        sc.tl.umap(b, random_state=a.seed)
        out[f"umap_{emb}_1"], out[f"umap_{emb}_2"] = b.obsm["X_umap"][:, 0], b.obsm["X_umap"][:, 1]
        print(f"umap {emb} ({time.time() - t0:.0f}s)", flush=True)
    out.index.name = "cell_id"
    out.to_csv(UMAP, float_format="%.4f")
    update_manifest("umap", {"seed": a.seed, "n_neighbors": 15, "n_cells": len(out),
                             "columns_joined_from_metadata": missing, "elapsed_sec": time.time() - t0})


# -------------------------------------------------------------------------------------------------------- plot
def stage_plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    figdir = Path(a.fig_dir)
    figdir.mkdir(parents=True, exist_ok=True)
    d = pd.read_csv(UMAP, dtype=str, keep_default_na=False)
    u = {e: d[[f"umap_{e}_1", f"umap_{e}_2"]].astype(float).to_numpy() for e in ["pca", "scvi"]}
    rng = np.random.default_rng(a.seed)
    order = rng.permutation(len(d))  # same drawing order in every panel
    ps = max(0.3, min(4.0, 6e4 / len(d)))

    def panel(ax, title):
        ax.set_title(title, fontsize=11, color="#222222")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color("#bbbbbb")

    for col, cmap in COLORS.items():
        counts = d[col].value_counts()
        shown = [v for v in cmap if v in counts.index] + [v for v in counts.index if v not in cmap]
        c = d[col].map(lambda v: cmap.get(v, LIGHT_GRAY)).to_numpy()
        fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.4), constrained_layout=True)
        for ax, (emb, xy) in zip(axes, u.items()):
            ax.scatter(xy[order, 0], xy[order, 1], c=c[order], s=ps, linewidths=0, rasterized=True)
            panel(ax, f"{emb.upper()} UMAP — {col}")
        fig.legend([Line2D([], [], marker="o", ls="", markersize=7, color=cmap.get(v, LIGHT_GRAY)) for v in shown],
                   [f"{v} (n={counts[v]:,})" for v in shown], loc="outside lower center",
                   ncol=min(4, len(shown)), frameon=False, fontsize=9)
        fig.savefig(figdir / f"umap_{col}.png", dpi=150)
        plt.close(fig)

    from matplotlib.colors import LinearSegmentedColormap
    age = pd.to_numeric(d["Age"], errors="coerce").to_numpy()  # "Unknown" -> NaN
    known = ~np.isnan(age)
    cmap_age = LinearSegmentedColormap.from_list("age", AGE_RAMP)
    o_unk, o_known = order[~known[order]], order[known[order]]
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.4), constrained_layout=True)
    for ax, (emb, xy) in zip(axes, u.items()):
        ax.scatter(xy[o_unk, 0], xy[o_unk, 1], c=LIGHT_GRAY, s=ps, linewidths=0, rasterized=True)
        sca = ax.scatter(xy[o_known, 0], xy[o_known, 1], c=age[o_known], cmap=cmap_age, vmin=np.nanmin(age),
                         vmax=np.nanmax(age), s=ps, linewidths=0, rasterized=True)
        panel(ax, f"{emb.upper()} UMAP — Age")
    fig.colorbar(sca, ax=axes, location="bottom", shrink=0.4, aspect=40,
                 label=f"Age (weeks; n={known.sum():,} cells; Unknown in gray, n={(~known).sum():,})")
    fig.savefig(figdir / "umap_Age.png", dpi=150)
    plt.close(fig)

    for emb, xy in u.items():
        fig, axes = plt.subplots(2, 4, figsize=(22, 11.5), constrained_layout=True)
        for ax, cls in zip(axes.ravel(), MAIN_CLASSES + ["other"]):
            ax.scatter(xy[:, 0], xy[:, 1], c="#e6e6e6", s=ps, linewidths=0, rasterized=True)
            sub = np.where(d["class"].to_numpy() == cls)[0]
            sub = sub[rng.permutation(len(sub))]
            cts = d["cell_type"].iloc[sub].value_counts()
            cm = {v: SLOTS[i] if i < len(SLOTS) - 1 else GRAY for i, v in enumerate(cts.index)}
            ax.scatter(xy[sub, 0], xy[sub, 1], c=[cm[v] for v in d["cell_type"].iloc[sub]], s=ps * 1.5,
                       linewidths=0, rasterized=True)
            panel(ax, cls)
            ax.legend([Line2D([], [], marker="o", ls="", markersize=6, color=cm[v]) for v in cts.index],
                      [f"{v} ({cts[v]:,})" for v in cts.index], fontsize=7, loc="lower left", frameon=False)
        fig.suptitle(f"{emb.upper()} UMAP — CMA cell_type within each class", fontsize=13)
        fig.savefig(figdir / f"umap_cell_type_by_class_{emb}.png", dpi=150)
        plt.close(fig)
    print(f"figures in {figdir}")


# -------------------------------------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["cache", "train", "umap", "plot", "all"])
    p.add_argument("--per-sample", type=int, default=100, help="cells per sample, 0 = all cells")
    p.add_argument("--workers", type=int, default=24)
    p.add_argument("--n-hvg", type=int, default=5000)
    p.add_argument("--n-latent", type=int, default=30)
    p.add_argument("--n-layers", type=int, default=2)
    p.add_argument("--likelihood", default="zinb", choices=["zinb", "nb", "poisson"])
    p.add_argument("--batch-size", type=int, default=1024)
    p.add_argument("--target-steps", type=int, default=40000)
    p.add_argument("--patience", type=int, default=10)
    p.add_argument("--kl-warmup-frac", type=float, default=0.25, help="KL warmup epochs = frac x max_epochs")
    p.add_argument("--gpu", type=int, default=0, help="nvidia-smi index (0 = A100)")
    p.add_argument("--fig-dir", help="plot: directory for the PNGs")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    warnings.filterwarnings("ignore", category=FutureWarning)
    if a.stage == "plot" and not a.fig_dir:
        p.error("plot needs --fig-dir")
    stages = {"cache": stage_cache, "train": stage_train, "umap": stage_umap, "plot": stage_plot}
    for s in (["cache", "train", "umap"] if a.stage == "all" else [a.stage]):
        stages[s](a)


if __name__ == "__main__":
    main()
