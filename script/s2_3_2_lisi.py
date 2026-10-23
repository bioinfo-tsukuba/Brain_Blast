"""s2_3_2: Mixing of each metadata covariate within each cell class after the s2_3_1 integration, measured with LISI (local
inverse Simpson index; Korsunsky et al. 2019, Harmony) on the scVI latent and on the unintegrated PCA baseline, and
whether cells keep neighbours of their own CMA cell type (CL_ID) and class.

LISI of a cell = 1 / sum_c p_c^2, where p_c = Gaussian-kernel weight of the cell's neighbours with covariate value c
(k = 3 x perplexity exact Euclidean neighbours, self excluded, kernel width calibrated per cell to the perplexity, as
in Harmony's compute_lisi). LISI = 1: all neighbours share one value; LISI = number of values: evenly mixed.

Stages (`all` runs lisi and plot; an existing output is never overwritten without --overwrite):

  lisi   inputs: data/processed/s2_ddqc_scrublet_CMA/3_1_latent.tsv.gz (scvi_*, pca_*) and data/figure/s2_3_1_umap.csv
             (cell metadata, same cell order, checked)
         strata: each of the 7 main classes (exc, inh, ast, mg, odc, opc, vascular) separately; neighbours are
             searched among the cells of that class only, so a covariate cannot look separated just because the
             cell-type composition differs between its values. "ALL" = every cell (all 9 classes), the usual
             whole-dataset iLISI
         covariates: sample, GSE, scsn, Mesoregion, Sex, Model, Age_std. Cells whose value is "Unknown" (Sex, Age)
             are left out of that covariate (the neighbour search is repeated on the known cells), not treated as a
             category. Sex keeps "Mix" (pooled-sex libraries) as its own value.
         Age_std: metadata Age (weeks) cut as cut(Age, c(-Inf, 0, 4, 9, 44, 78, Inf), right = FALSE) into
             Embryonic / Postnatal / Adolescent / Adult / Middle aged / Aged (left-closed: 0 w = Postnatal, 4 w =
             Adolescent, 9 w = Adult, 44 w = Middle aged, 78 w = Aged). Basis: JAX (2017) "When are mice considered
             old?" (mature adult 3-6 mo, middle-aged 10-14 mo, old 18-24 mo); AFAR Guidelines for Aging Rodent
             Research; eLife 2021 mPFC maturation (juvenile / adolescent / young adult); Jackson et al. 2017 "Does
             age matter?" (adult = 6-20 w across studies). Diagnostic bins only; LISI needs categories
         expected (random mixing): the covariate values are permuted over the cells of the stratum (seed --seed)
             and LISI is recomputed with the same neighbours and kernel weights; expected = median of that null.
             The composition-based inverse Simpson index is also reported (composition_inv_simpson), but LISI can
             not exceed ~perplexity, so for sample / GSE (hundreds of values) only the permutation null is a usable
             reference
         mixing score = (LISI - 1) / (expected - 1) per cell: 0 = neighbours share the cell's value only, ~1 = mixed
             as at random; NaN when the stratum has one value. Even a perfect integration does not reach 1 where a
             value is confined to a few GSEs that differ biologically
         cell identity (also in the lisi stage, covariate = CL_ID and class in the same summary): per embedding,
             one exact kNN graph over every cell with a CMA label (class Unknown / CL_ID NA left out; generic
             "neuron", T cell, neural stem cell of class other stay in), same k and kernel. Neighbours are NOT
             restricted to the class here (ast, odc and opc have one CL_ID each, so a within-class search would be
             trivially pure; column neighbour_search says which search a row used). Rows are grouped by the cell's
             class. LISI of the label (cLISI) and mixing score as above, but LOW = identity kept; expected = median
             cLISI of the stratum's cells after permuting the label over all labelled cells. Also same_frac =
             kernel-weighted fraction of the neighbours with the cell's own label
  plot   (optional, --fig-dir) PNGs from the figure data: median mixing score (IQR as bars) per class and covariate,
         PCA vs scVI; raw LISI with the expected value; same-CL_ID / same-class fraction and CL_ID cLISI per class;
         same-CL_ID fraction per CL_ID

Interpretation: high mixing of sample / GSE / scsn inside a class is the integration goal; Model, Age_std, Sex and
Mesoregion are biology and should NOT be pushed to full mixing, and they are partly confounded with GSE (a GSE
often has one Model / age / region), so their LISI also moves with batch removal. Read them as descriptive.

Output:
data/figure/s2_3_2_lisi_per_cell.csv  - one row per cell: cell_id, class, Age_std, lisi_<embedding>_<covariate>
    (embedding = pca, scvi), computed in the cell's class stratum (NaN if the cell's value is Unknown or the class is
    other / Unknown)
data/figure/s2_3_2_lisi_all_cells.csv - same columns for the ALL stratum (every cell)
data/figure/s2_3_2_lisi_summary.csv   - one row per embedding x stratum x covariate (metadata covariates and CL_ID /
    class): neighbour_search, n_cells, n_values, lisi median / q25 / q75 / mean, expected_lisi (permutation null
    median), composition_inv_simpson, mixing score median / q25 / q75; CL_ID / class rows also same_frac_mean,
    null_same_frac_mean
data/figure/s2_3_2_celltype_per_cell.csv - one row per cell: cell_id, class, CL_ID, cell_type,
    <embedding>_<label>_same_frac, <embedding>_<label>_clisi (label = CL_ID, class; NaN for class Unknown)
data/figure/s2_3_2_celltype_summary.csv  - one row per embedding x label x group (group_level = class: the 7 main
    classes, other, ALL; group_level = CL_ID: each CL_ID with its cell_type): n_cells, n_labels, same_frac mean /
    median / q25 / q75, null_same_frac_mean, clisi median / q25 / q75, null_clisi_median
data/processed/s2_ddqc_scrublet_CMA/3_2_run_manifest.json - arguments, input checksums, versions, timing

Environment: /data01/iharuto/miniconda3/envs/cell-io-venv. GPU index = nvidia-smi index (CUDA_DEVICE_ORDER=PCI_BUS_ID
is set here).
Usage: python script/s2_3_2_lisi.py all --fig-dir data/figure
"""

import os

os.environ.setdefault("CUDA_DEVICE_ORDER", "PCI_BUS_ID")

import argparse
import hashlib
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data/processed/s2_ddqc_scrublet_CMA"
FIG = REPO / "data/figure"
LATENT = OUT / "3_1_latent.tsv.gz"
UMAP = FIG / "s2_3_1_umap.csv"
MANIFEST = OUT / "3_2_run_manifest.json"
PER_CELL = FIG / "s2_3_2_lisi_per_cell.csv"
ALL_CELLS = FIG / "s2_3_2_lisi_all_cells.csv"
SUMMARY = FIG / "s2_3_2_lisi_summary.csv"
CT_PER_CELL = FIG / "s2_3_2_celltype_per_cell.csv"
CT_SUMMARY = FIG / "s2_3_2_celltype_summary.csv"

MAIN_CLASSES = ["exc", "inh", "ast", "mg", "odc", "opc", "vascular"]
COVARIATES = ["sample", "GSE", "scsn", "Mesoregion", "Sex", "Model", "Age_std"]
IDENTITY_LABELS = ["CL_ID", "class"]
EMBEDDINGS = ["pca", "scvi"]
UNKNOWN = "Unknown"
# weeks; left-closed bins [a, b) as R cut(..., right = FALSE): JAX 2017, AFAR, eLife 2021 (see docstring)
AGE_BREAKS = [-np.inf, 0, 4, 9, 44, 78, np.inf]
AGE_LABELS = ["Embryonic", "Postnatal", "Adolescent", "Adult", "Middle aged", "Aged"]

# dataviz reference palette (light): categorical slots 1-2 for the two embeddings
EMB_COLORS = {"pca": "#8c8c8c", "scvi": "#2a78d6"}


# ----------------------------------------------------------------------------------------------------- helpers
def peak_rss_gb():
    return {"self_peak_rss_gb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6}


def git_commit():
    try:
        c = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain"], capture_output=True, text=True).stdout
        return c + ("-dirty" if dirty.strip() else "")
    except Exception:
        return None


def versions():
    out = {"python": sys.version.split()[0]}
    for m in ["numpy", "pandas", "torch", "matplotlib"]:
        try:
            out[m] = __import__(m).__version__
        except Exception:
            out[m] = None
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def update_manifest(stage, info):
    m = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    m["script"] = "script/s2_3_2_lisi.py"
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


def age_bin(age):
    a = pd.to_numeric(age, errors="coerce")  # "Unknown" -> NaN
    b = pd.cut(a, AGE_BREAKS, labels=AGE_LABELS, right=False).astype(str)
    return b.where(a.notna(), UNKNOWN)


def inverse_simpson(codes):
    p = np.bincount(codes) / len(codes)
    return 1.0 / (p ** 2).sum()


# -------------------------------------------------------------------------------------------------------- lisi
def knn_gpu(z, k, gpu, chunk=4096):
    """Exact Euclidean kNN (self excluded): indices and distances, nearest first."""
    import torch
    dev = torch.device(f"cuda:{gpu}")
    zt = torch.as_tensor(np.ascontiguousarray(z, dtype=np.float32), device=dev)
    sq = (zt * zt).sum(1)
    idx = np.empty((len(z), k), dtype=np.int64)
    dist = np.empty((len(z), k), dtype=np.float32)
    for s in range(0, len(z), chunk):
        q = zt[s:s + chunk]
        d = sq[s:s + chunk, None] - 2 * q @ zt.T + sq[None, :]
        d[torch.arange(len(q), device=dev), torch.arange(s, s + len(q), device=dev)] = float("inf")
        v, i = torch.topk(d, k, dim=1, largest=False)
        idx[s:s + chunk] = i.cpu().numpy()
        dist[s:s + chunk] = v.clamp_min(0).sqrt().cpu().numpy()
    return idx, dist


def kernel_weights(dist, perplexity, tol=1e-5, n_iter=50):
    """Harmony's compute_simpson_index kernel, vectorised over cells: P = exp(-dist * beta), beta found by bisection
    so that the entropy of P equals log(perplexity); rows sum to 1."""
    d = dist.astype(np.float64)
    n = len(d)
    beta = np.ones(n)
    bmin, bmax = np.full(n, -np.inf), np.full(n, np.inf)
    log_u = np.log(perplexity)
    done = np.zeros(n, bool)
    for _ in range(n_iter):
        P = np.exp(-d * beta[:, None])
        sP = P.sum(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            H = np.where(sP > 0, np.log(sP) + beta * (d * P).sum(1) / sP, 0.0)
        diff = H - log_u
        done |= np.abs(diff) < tol
        up = (diff > 0) & ~done
        dn = (diff <= 0) & ~done
        bmin[up] = beta[up]
        beta[up] = np.where(np.isinf(bmax[up]), beta[up] * 2, (beta[up] + bmax[up]) / 2)
        bmax[dn] = beta[dn]
        beta[dn] = np.where(np.isinf(bmin[dn]), beta[dn] / 2, (beta[dn] + bmin[dn]) / 2)
        if done.all():
            break
    P = np.exp(-d * beta[:, None])
    sP = P.sum(1, keepdims=True)
    return np.divide(P, sP, out=np.zeros_like(P), where=sP > 0)


def simpson_lisi(idx, P, codes, same=False):
    """LISI = 1 / sum_c (sum of P over neighbours with value c)^2; with same=True also the weight of the cell's own
    value (kernel-weighted fraction of neighbours sharing it)."""
    n = len(idx)
    lab = codes[idx]
    n_cat = int(codes.max()) + 1
    w = np.zeros((n, n_cat))
    np.add.at(w, (np.repeat(np.arange(n), idx.shape[1]), lab.ravel()), P.ravel())
    simpson = (w ** 2).sum(1)
    lisi = np.where(simpson > 0, 1.0 / simpson, np.nan)
    return (lisi, w[np.arange(n), codes]) if same else lisi


def stratum_lisi(z, meta, rows, k, perplexity, gpu, rng):
    """LISI of every covariate for the cells `rows` (neighbours searched among `rows` and, per covariate, among the
    cells with a known value). Returns {covariate: per-cell array over rows (NaN where unknown)} and summary rows."""
    out, summ = {}, []
    cache = {}
    for cov in COVARIATES:
        v = meta[cov].to_numpy()[rows]
        known = v != UNKNOWN
        res = np.full(len(rows), np.nan)
        sub = np.where(known)[0]
        if len(sub) > k:
            key = hashlib.sha1(known.tobytes()).hexdigest()
            if key not in cache:
                idx, dist = knn_gpu(z[rows[sub]], k, gpu)
                cache[key] = idx, kernel_weights(dist, perplexity)
            idx, P = cache[key]
            codes = pd.factorize(v[sub])[0]
            res[sub] = simpson_lisi(idx, P, codes)
            exp = float(np.median(simpson_lisi(idx, P, rng.permutation(codes))))
            comp = inverse_simpson(codes)
            n_values = int(codes.max()) + 1
        else:
            exp, comp, n_values = np.nan, np.nan, int(len(set(v[sub])))
        out[cov] = res
        r = res[sub]
        score = (r - 1) / (exp - 1) if n_values > 1 and exp > 1 else np.full(len(r), np.nan)
        q = (lambda x, p: float(np.nanquantile(x, p)) if len(x) and not np.isnan(x).all() else np.nan)
        summ.append({"covariate": cov, "n_cells": len(sub), "n_cells_unknown": int((~known).sum()),
                     "n_values": n_values, "lisi_median": q(r, 0.5), "lisi_q25": q(r, 0.25), "lisi_q75": q(r, 0.75),
                     "lisi_mean": float(np.nanmean(r)) if len(r) else np.nan, "expected_lisi": exp, "composition_inv_simpson": comp,
                     "mixing_score_median": q(score, 0.5), "mixing_score_q25": q(score, 0.25),
                     "mixing_score_q75": q(score, 0.75)})
    return out, summ


def stage_lisi(a):
    guard([PER_CELL, ALL_CELLS, SUMMARY, CT_PER_CELL, CT_SUMMARY], a.overwrite)
    t0 = time.time()
    meta = pd.read_csv(UMAP, dtype=str, keep_default_na=False, index_col="cell_id")
    lat = pd.read_csv(LATENT, sep="\t", index_col="cell_id")
    if not lat.index.equals(meta.index):
        sys.exit("latent and s2_3_1_umap.csv cell order differ")
    meta["Age_std"] = age_bin(meta["Age"])
    k = int(3 * a.perplexity)
    cls = meta["class"].to_numpy()
    per_cell = pd.DataFrame({"class": meta["class"], "Age_std": meta["Age_std"]}, index=meta.index)
    all_cells = per_cell.copy()
    summ = []
    for emb in EMBEDDINGS:
        z = lat.filter(regex=f"^{emb}_").to_numpy(np.float32)
        for stratum in MAIN_CLASSES + ["ALL"]:
            rows = np.arange(len(meta)) if stratum == "ALL" else np.where(cls == stratum)[0]
            rng = np.random.default_rng([a.seed, EMBEDDINGS.index(emb), (MAIN_CLASSES + ["ALL"]).index(stratum)])
            res, s = stratum_lisi(z, meta, rows, k, a.perplexity, a.gpu, rng)
            target = all_cells if stratum == "ALL" else per_cell
            for cov, r in res.items():
                col = f"lisi_{emb}_{cov}"
                if col not in target:
                    target[col] = np.nan
                target.iloc[rows, target.columns.get_loc(col)] = r
            search = "all cells" if stratum == "ALL" else "within class"
            summ += [{"embedding": emb, "stratum": stratum, "covariate": x["covariate"], "neighbour_search": search}
                     | x for x in s]
            print(f"{emb} {stratum}: {len(rows)} cells ({time.time() - t0:.0f}s)", flush=True)
    id_rows, ct_cell, ct_summ, n_id = identity_lisi(meta, lat, k, a)
    print(f"identity (CL_ID, class): {n_id} labelled cells ({time.time() - t0:.0f}s)", flush=True)
    per_cell.to_csv(PER_CELL, float_format="%.4f")
    all_cells.to_csv(ALL_CELLS, float_format="%.4f")
    ct_cell.to_csv(CT_PER_CELL, float_format="%.4f")
    ct_summ.to_csv(CT_SUMMARY, index=False, float_format="%.4f")
    summary = pd.DataFrame(summ + id_rows)
    summary.to_csv(SUMMARY, index=False, float_format="%.4f")
    update_manifest("lisi", {
        "perplexity": a.perplexity, "k": k, "seed": a.seed,
        "expected_rule": "median LISI after permuting the covariate within the stratum (same kNN and kernel); "
                         "rng = default_rng([seed, embedding index, stratum index])", "knn": "exact Euclidean, self excluded, GPU", "gpu": a.gpu,
        "covariates": COVARIATES, "strata": MAIN_CLASSES + ["ALL"], "unknown_rule": f"'{UNKNOWN}' cells left out",
        "identity_labels": IDENTITY_LABELS,
        "identity_rule": "one kNN graph over every cell with class != Unknown and CL_ID != NA (not per class); "
                         "stratum = the cell's class; expected = median cLISI of the stratum's cells after permuting "
                         "the label over all labelled cells; rng = default_rng([seed, embedding index, 100 + label "
                         "index])", "n_cells_identity": n_id,
        "age_breaks_weeks": [str(b) for b in AGE_BREAKS], "age_labels": AGE_LABELS,
        "age_rule": "cut(Age, breaks, right = FALSE)", "age_bin_counts_cells": meta["Age_std"].value_counts().to_dict(),
        "inputs": {str(p.relative_to(REPO)): sha256(p) for p in [LATENT, UMAP]},
        "n_cells": len(meta), "elapsed_sec": time.time() - t0})


# ---------------------------------------------------------------------------------------------------- identity
def identity_lisi(meta, lat, k, a):
    """CL_ID / class neighbourhoods over one kNN graph of all labelled cells (not per class). Returns rows in the
    lisi-summary format (stratum = the cell's class), the per-cell table and the per-class / per-CL_ID summary."""
    rows = np.where((meta["class"] != UNKNOWN).to_numpy() & (meta["CL_ID"] != "NA").to_numpy())[0]
    m = meta.iloc[rows]
    cls = m["class"].to_numpy()
    per_cell = meta[["class", "CL_ID", "cell_type"]].copy()
    groups = [("class", g, None, np.where(cls == g)[0]) for g in MAIN_CLASSES + ["other"]]
    groups.append(("class", "ALL", None, np.arange(len(m))))
    ct_of = m.groupby("CL_ID")["cell_type"].first()
    groups += [("CL_ID", c, ct_of[c], np.where(m["CL_ID"].to_numpy() == c)[0]) for c in sorted(ct_of.index)]
    lisi_rows, ct_rows = [], []
    q = (lambda x, p: float(np.nanquantile(x, p)))
    for ei, emb in enumerate(EMBEDDINGS):
        z = lat.filter(regex=f"^{emb}_").to_numpy(np.float32)[rows]
        idx, dist = knn_gpu(z, k, a.gpu)
        P = kernel_weights(dist, a.perplexity)
        for li, lab in enumerate(IDENTITY_LABELS):
            codes = pd.factorize(m[lab].to_numpy())[0]
            clisi, same = simpson_lisi(idx, P, codes, same=True)
            rng = np.random.default_rng([a.seed, ei, 100 + li])
            n_clisi, n_same = simpson_lisi(idx, P, rng.permutation(codes), same=True)
            for name, v in [("same_frac", same), ("clisi", clisi)]:
                col = f"{emb}_{lab}_{name}"
                per_cell[col] = np.nan
                per_cell.iloc[rows, per_cell.columns.get_loc(col)] = v
            comp = inverse_simpson(codes)
            for level, g, ct, ii in groups:
                ct_rows.append({"embedding": emb, "label": lab, "group_level": level, "group": g, "cell_type": ct,
                                "n_cells": len(ii), "n_labels": len(set(codes[ii])),
                                "same_frac_mean": same[ii].mean(), "same_frac_median": np.median(same[ii]),
                                "same_frac_q25": np.quantile(same[ii], 0.25),
                                "same_frac_q75": np.quantile(same[ii], 0.75),
                                "null_same_frac_mean": n_same[ii].mean(),
                                "clisi_median": np.median(clisi[ii]), "clisi_q25": np.quantile(clisi[ii], 0.25),
                                "clisi_q75": np.quantile(clisi[ii], 0.75),
                                "null_clisi_median": np.median(n_clisi[ii])})
                if level != "class" or g == "other":
                    continue
                r = clisi[ii]
                exp = float(np.median(n_clisi[ii]))
                score = (r - 1) / (exp - 1)
                lisi_rows.append({"embedding": emb, "stratum": g, "covariate": lab,
                                  "neighbour_search": "all labelled cells", "n_cells": len(ii),
                                  "n_cells_unknown": int(((meta["class"] == UNKNOWN) | (meta["CL_ID"] == "NA")).sum())
                                  if g == "ALL" else 0,
                                  "n_values": len(set(codes[ii])), "lisi_median": q(r, 0.5), "lisi_q25": q(r, 0.25),
                                  "lisi_q75": q(r, 0.75), "lisi_mean": float(r.mean()), "expected_lisi": exp,
                                  "composition_inv_simpson": comp, "mixing_score_median": q(score, 0.5),
                                  "mixing_score_q25": q(score, 0.25), "mixing_score_q75": q(score, 0.75),
                                  "same_frac_mean": float(same[ii].mean()),
                                  "null_same_frac_mean": float(n_same[ii].mean())})
    return lisi_rows, per_cell, pd.DataFrame(ct_rows), len(rows)


# -------------------------------------------------------------------------------------------------------- plot
def stage_plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    figdir = Path(a.fig_dir)
    figdir.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(SUMMARY)
    perplexity = json.loads(MANIFEST.read_text())["stages"]["lisi"]["perplexity"]
    strata = MAIN_CLASSES + ["ALL"]
    x = np.arange(len(strata))
    off = {"pca": -0.15, "scvi": 0.15}

    def frame(ax, title):
        ax.set_title(title, fontsize=11, color="#222222")
        ax.set_xticks(x, strata, fontsize=9)
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp_ in ["top", "right"]:
            ax.spines[sp_].set_visible(False)
        for sp_ in ["left", "bottom"]:
            ax.spines[sp_].set_color("#bbbbbb")

    for kind, ylab in [("mixing_score", "mixing score  (LISI − 1) / (expected − 1)"), ("lisi", "LISI")]:
        fig, axes = plt.subplots(2, 5, figsize=(25, 9), constrained_layout=True)
        for ax, cov in zip(axes.ravel(), COVARIATES + IDENTITY_LABELS):
            for emb in EMBEDDINGS:
                g = s[(s.embedding == emb) & (s.covariate == cov)].set_index("stratum").reindex(strata)
                m, lo, hi = g[f"{kind}_median"], g[f"{kind}_q25"], g[f"{kind}_q75"]
                ax.errorbar(x + off[emb], m, yerr=[m - lo, hi - m], fmt="o", ms=8, lw=2, capsize=0,
                            color=EMB_COLORS[emb], mec="white", mew=2)
                if kind == "lisi" and emb == "scvi":
                    ax.hlines(g["expected_lisi"], x - 0.35, x + 0.35, color="#222222", lw=1.2, ls=(0, (3, 2)))
            frame(ax, cov if cov not in IDENTITY_LABELS else
                  f"{cov} (cell identity; neighbours over all cells)\nlow = cell type kept")
            if kind == "mixing_score":
                ax.axhline(1, color="#222222", lw=1, ls=(0, (3, 2)))
                ax.set_ylim(bottom=0)
            ax.set_ylabel(ylab, fontsize=9)
        ax = axes.ravel()[-1]
        ax.axis("off")
        h = [Line2D([], [], marker="o", ls="", ms=8, color=EMB_COLORS[e], mec="white", mew=2) for e in EMBEDDINGS]
        lab = ["PCA (unintegrated)", "scVI"]
        h.append(Line2D([], [], color="#222222", lw=1.2, ls=(0, (3, 2))))
        lab.append("random mixing (permutation null)" if kind == "lisi" else "mixing score 1 = random mixing")
        ax.legend(h, lab, loc="center", frameon=False, fontsize=11,
                  title="median, bars = IQR over cells\nmetadata: neighbours searched within\nthe class "
                        "(ALL = every cell)\nCL_ID / class: neighbours over all\nlabelled cells, grouped by the "
                        "cell's class\nUnknown values left out", title_fontsize=10)
        fig.suptitle(f"Covariate mixing per cell class — {'mixing score' if kind == 'mixing_score' else 'LISI'} "
                     f"(perplexity {perplexity:g})", fontsize=13)
        fig.savefig(figdir / f"s2_3_2_lisi_{kind}.png", dpi=150)
        plt.close(fig)

    # cell type identity
    c = pd.read_csv(CT_SUMMARY)
    strata_ct = MAIN_CLASSES + ["other", "ALL"]
    xc = np.arange(len(strata_ct))
    panels = [("CL_ID", "same_frac", "same-CL_ID fraction of neighbours"),
              ("class", "same_frac", "same-class fraction of neighbours"),
              ("CL_ID", "clisi", "cLISI of CL_ID (1 = pure)")]
    h = [Line2D([], [], marker="o", ls="", ms=8, color=EMB_COLORS[e], mec="white", mew=2) for e in EMBEDDINGS]
    h.append(Line2D([], [], color="#222222", lw=1.2, ls=(0, (3, 2))))
    lab_h = ["PCA (unintegrated)", "scVI", "random (label permuted)"]
    fig, axes = plt.subplots(1, 3, figsize=(19, 5.8), constrained_layout=True)
    for ax, (lab, met, title) in zip(axes, panels):
        for emb in EMBEDDINGS:
            g = c[(c.embedding == emb) & (c.label == lab) & (c.group_level == "class")].set_index("group")
            g = g.reindex(strata_ct)
            if met == "same_frac":  # skewed towards 1: mean as the point, no bars
                ax.plot(xc + off[emb], g["same_frac_mean"], "o", ms=8, color=EMB_COLORS[emb], mec="white", mew=2)
                null = g["null_same_frac_mean"]
            else:
                mm, lo, hi = g["clisi_median"], g["clisi_q25"], g["clisi_q75"]
                ax.errorbar(xc + off[emb], mm, yerr=[mm - lo, hi - mm], fmt="o", ms=8, lw=2, capsize=0,
                            color=EMB_COLORS[emb], mec="white", mew=2)
                null = g["null_clisi_median"]
        ax.hlines(null, xc - 0.35, xc + 0.35, color="#222222", lw=1.2, ls=(0, (3, 2)))
        ax.set_title(title, fontsize=11, color="#222222")
        ax.set_xticks(xc, strata_ct, fontsize=9)
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp_ in ["top", "right"]:
            ax.spines[sp_].set_visible(False)
        if met == "same_frac":
            ax.set_ylim(0, 1.02)
    fig.legend(h, lab_h, loc="outside lower center", ncol=3, frameon=False, fontsize=10)
    fig.suptitle("CMA cell type identity: neighbours over all cells, summarised by the cell's class "
                 "(fraction: mean; cLISI: median, bars = IQR)", fontsize=12)
    fig.savefig(figdir / "s2_3_2_celltype_by_class.png", dpi=150)
    plt.close(fig)

    g = {e: c[(c.embedding == e) & (c.label == "CL_ID") & (c.group_level == "CL_ID")].set_index("group")
         for e in EMBEDDINGS}
    cl_class = pd.read_csv(CT_PER_CELL, usecols=["class", "CL_ID"], dtype=str, keep_default_na=False)
    cl_class = cl_class.drop_duplicates("CL_ID").set_index("CL_ID")["class"]
    order = sorted(g["scvi"].index, key=lambda i: ((MAIN_CLASSES + ["other"]).index(cl_class[i]),
                                                   -g["scvi"].at[i, "same_frac_mean"]))
    y = np.arange(len(order))[::-1]
    fig, ax = plt.subplots(figsize=(10, 0.36 * len(order) + 1.6), constrained_layout=True)
    for emb in EMBEDDINGS:
        ax.plot(g[emb].loc[order, "same_frac_mean"], y, "o", ms=8, color=EMB_COLORS[emb], mec="white", mew=2)
    ax.vlines(g["scvi"].loc[order, "null_same_frac_mean"], y - 0.35, y + 0.35, color="#222222", lw=1.2,
              ls=(0, (3, 2)))
    ax.set_yticks(y, [f"{cl_class[i]} | {g['scvi'].at[i, 'cell_type']} (n={g['scvi'].at[i, 'n_cells']:,})"
                      for i in order], fontsize=8)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("same-CL_ID fraction of neighbours (mean)", fontsize=9)
    ax.grid(axis="x", color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    for sp_ in ["top", "right"]:
        ax.spines[sp_].set_visible(False)
    fig.legend(h, lab_h, loc="outside lower center", ncol=3, frameon=False, fontsize=9)
    ax.set_title("Same-CL_ID neighbours per CMA cell type", fontsize=11, color="#222222")
    fig.savefig(figdir / "s2_3_2_celltype_by_CL_ID.png", dpi=150)
    plt.close(fig)
    print(f"figures in {figdir}")


# -------------------------------------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=["lisi", "plot", "all"])
    p.add_argument("--perplexity", type=float, default=30, help="LISI perplexity; k = 3 x perplexity neighbours")
    p.add_argument("--seed", type=int, default=0, help="permutation null")
    p.add_argument("--gpu", type=int, default=0, help="nvidia-smi index (0 = A100)")
    p.add_argument("--fig-dir", help="plot: directory for the PNGs")
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    if a.stage in ("plot", "all") and not a.fig_dir:
        p.error("plot needs --fig-dir")
    for s in (["lisi", "plot"] if a.stage == "all" else [a.stage]):
        {"lisi": stage_lisi, "plot": stage_plot}[s](a)


if __name__ == "__main__":
    main()
