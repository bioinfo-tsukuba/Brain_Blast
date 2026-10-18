"""GSM-wise cell calling (raw matrices) -> DDQC -> Scrublet -> clustering + CellMarkerAccordion (CMA),
DL_status == "Target" only.

Per GSM (one sparse matrix in memory at a time; GSM-level parallelism with --workers, capped by --max-mem-gb on
the summed per-GSM peak-memory estimate from the matrix nnz):
  0. features -> mouse gene symbols exactly as in s1_7_1 (resolve_features: non Gene Expression / spike-in / unnamed
     features dropped, Ensembl-only IDs converted with the BioMart cache); a symbol without an exact match in the
     reference gene set (DDQC mito/ribo list + CMA mouse markers of the Mesoregion tissues) is matched
     case-insensitively as in s1_7_2;
     features sharing a symbol are summed (as CDP_fun.extract_gene_symbols)
  0a. replicate split: a barcode's library tag is the barcode with its cell-barcode sequence (first run of 14-16
     A/C/G/T) removed, e.g. "-L8TX_180221_01_F12", "10X83_2_|-", "|-2"; a GSM with several tags (merged 10x
     libraries) becomes one sample GSM_k per tag (k = natural-sort rank of the tag), every later step runs per sample
  0b. cell calling (per sample), only for raw (not cell-called) matrices = > RAW_MIN_LOW_UMI barcodes with nUMI < 100:
     STAR soloCellFiltering EmptyDrops_CR (CellRanger 3 defaults) on the symbol-collapsed counts of the barcodes with
     nUMI > 0; already cell-called matrices keep their barcodes with nUMI > 0. No EmptyDrops test possible (fewer
     barcodes than the ambient window) or no single library tag -> sample failed. No nUMI threshold afterwards
     (the former nUMI >= 100 initial filter was removed)
  2. DDQC as in ../cell-io-CountDataProcessor/script/s1_srx_to_h5ad.py: normalize_total(1e4) -> log1p -> HVG(2000)
     -> scale(max 10) -> PCA(arpack) -> neighbors(10) -> leiden, then ddqc_scanpy(method="mad", threshold=2.0, all four
     metrics n_counts / n_genes / percent_mito / percent_ribo; no percent_mito cap, reference 10%); mito / ribo genes from
     tools/ddqc/qc_gene_list_id1.csv (TaxID 10090)
  3. Scrublet (sc.pp.scrublet, n_prin_comps=30, retried with a smaller n_prin_comps on the PCA-size error as in the
     reference) on the raw counts of DDQC-passed cells; no automatic threshold or any other error -> GSM failed
     (the reference fallback "all cells singlet" is NOT used)
  4. singlets re-clustered with the same recipe (<= MAX_CELLS_NO_PCA singlets: PCA with 50 components impossible, no
     clustering / CMA, every barcode cluster "unclustered", cell type "Unknown"); cell types by a port of the R
     cellmarkeraccordion::accordion() cluster annotation with its default parameters
     (tools/cellmarkeraccordion/R/accordion.R; database = original_mouse_healthy.csv, tissue = the Uberon tissue(s)
     of the Mesoregion, include_descendants = FALSE):
       - markers of the tissue(s) whose symbol is a feature of the sample (rownames(data)); several tissues are
         pooled (R overwrites their Uberon columns with one joint value)
       - ECs = number of resources per (cell type, marker, marker_type); ECs_reg = log10(ECs) + 1
       - SPs = number of cell types per (marker, marker_type); SPs_reg = rescale(SPs, (L, 1) -> (1, L)), rescaled to
         [min ECs, max ECs], then log10(.) + 1 (L = number of cell types); combined_score = SPs_reg * ECs_reg
       - min_n_marker = 5 markers per cell type, max_n_marker = 30 (highest combined_score)
       - NormalizeData (log1p(count / nUMI * 1e4)) and ScaleData of the marker genes over the singlets (centre, sd
         with ddof 1, values > 10 set to 10; zero-variance genes 0)
       - cell score = sum(scaled * combined_score) / sqrt(sum(ECs_reg * SPs_reg)) (positive markers; the selected
         tissues have no negative markers)
       - per cluster x cell type: 75th percentile of the cell scores (q75); each cell's best type (q75 <= 0 ->
         unknown); cluster label = the best type with the highest q75; < 10 % of the cluster's cells -> Unknown
     each CL cell type is mapped to a class (exc / inh / ast / mg / odc / opc / vascular / other) by
     data/original/7_cma_celltype_class.csv
  class table changed only (e.g. perivascular macrophage mg -> other, 2026-10-18): --relabel-class OLD_TABLE rewrites
     the class column of cell_type.tsv.gz and the record / summary classes of every GSM valid under OLD_TABLE (a
     copy of the previous table) without recomputing anything (cell types, clusters and CMA scores do not depend on
     the classes); the record keeps the change in "class_relabel"

Outputs (paths relative to the repository; <sample> = GSM, or GSM_k for a split GSM):
  data/original/bfm_ddqc_doublet/<sample>/{barcodes,features,matrix}.*.gz - raw integer counts, symbols x final
      barcodes; features.tsv.gz has one column (gene symbol); barcodes in the original order
  data/original/bfm_ddqc_doublet/<sample>/cell_type.tsv.gz - barcode, cluster, cell_type, CL_ID, class (barcodes
      order)
  data/processed/s2_ddqc_scrublet_CMA/1_1_per_gsm/GSM.json.gz - per-GSM audit record with one entry per sample in
      "units" (also the resume checkpoint)
  data/processed/s2_ddqc_scrublet_CMA/1_1_{gsm_summary,cluster_summary,failed_gsm}.tsv, 1_1_cma_scores.tsv.gz,
      1_1_run_manifest.json - rebuilt from the per-GSM records of all Target GSMs at the end of every run
"""

import argparse
import os
import sys


def _limit_threads():
    """BLAS / OpenMP / numba threads per process; must run before numpy is imported."""
    n = "2"
    for i, a in enumerate(sys.argv):
        if a == "--threads" and i + 1 < len(sys.argv):
            n = sys.argv[i + 1]
        elif a.startswith("--threads="):
            n = a.split("=", 1)[1]
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
              "NUMBA_NUM_THREADS"):
        os.environ[v] = n


_limit_threads()

import contextlib  # noqa: E402
import datetime  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import multiprocessing  # noqa: E402
import platform  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402
import tempfile  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait  # noqa: E402
from concurrent.futures.process import BrokenProcessPool  # noqa: E402
from importlib.metadata import version  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.io  # noqa: E402
import scipy.sparse  # noqa: E402

from s1_7_1_total_counts_per_cell import BFM, BIOMART_CACHE, META, REPO, load_biomart, resolve_features  # noqa: E402

CDP = REPO.parent / "cell-io-CountDataProcessor"
sys.path.append(str(CDP / "tools/ddqc/Python"))
QC_GENES = CDP / "tools/ddqc/qc_gene_list_id1.csv"
CMA_VERSION = "1.0.0"
CMA_DB = CDP / f"tools/cellmarkeraccordion/v{CMA_VERSION}/original_mouse_healthy.csv"
CLASS_TABLE = REPO / "data/original/7_cma_celltype_class.csv"
OUT_BFM = REPO / "data/original/bfm_ddqc_doublet"
STAR_BIN = Path("/data01/iharuto/miniconda3/envs/star2711b/bin/STAR")
RAW_MIN_LOW_UMI = 1000  # observed: cell-called GSMs have <= 1,000 barcodes with nUMI < 100, raw ones > 100,000
MAX_CELLS_NO_PCA = 50   # arpack PCA needs n_comps (50) < n_cells
UNCLUSTERED = "unclustered"
CELL_BC_RE = r"[ACGT]{14,16}"  # cell-barcode sequence inside a barcode; the rest of the barcode is its library tag
OUT_DIAG = REPO / "data/processed/s2_ddqc_scrublet_CMA"
PER_GSM = OUT_DIAG / "1_1_per_gsm"
TAXID = 10090
MESOREGION_TO_UBERON = {"Cortex": ["UBERON:0000956"],        # cerebral cortex
                        "Hippocampus": ["UBERON:0002421"]}   # hippocampal formation
UNKNOWN = "Unknown"
N_TOP_MARKERS = 5
STAGES = ["input", "after_cell_calling", "ddqc_pass", "ddqc_fail", "singlet", "doublet", "final"]
CLASSES = ["exc", "inh", "ast", "mg", "odc", "opc", "vascular", "other", UNKNOWN]
OUT_FILES = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz", "cell_type.tsv.gz"]

PARAMS = {
    "replicate_split": {"library_tag": "barcode with its first run of 14-16 A/C/G/T (the cell barcode) replaced by '|'",
                        "rule": "more than one distinct tag in a GSM -> one sample per tag named GSM_k, k = 1-based "
                                "rank of the tag in natural sort order; otherwise one sample named GSM",
                        "no_cell_barcode": "a barcode without such a run -> no split (warning)",
                        "per_sample": "cell calling, DDQC, Scrublet, clustering and CMA run "
                                      "independently per sample; seed from the sample name"},
    "cell_calling": {"applies_to": f"raw matrices: > {RAW_MIN_LOW_UMI} barcodes with nUMI < 100",
                     "method": "STAR --runMode soloCellFiltering --soloCellFilter EmptyDrops_CR",
                     "emptydrops_cr_params": "STAR hardcoded: nExpectedCells 3000, maxPercentile 0.99, maxMinRatio 10, "
                                             "indMin 45000, indMax 90000, umiMin 500, umiMinFracMedian 0.01, "
                                             "candMaxN 20000, FDR 0.01, simN 10000",
                     "input": "symbol-collapsed raw counts of the barcodes with nUMI > 0",
                     "rng_seed": "per-GSM seed (--runRNGseed)",
                     "no_emptydrops_test": "GSM failed (STAR falls back to the OrdMag cutoff only)",
                     "multiple_barcode_suffixes": "GSM failed (per-library cell calling not implemented)",
                     "not_raw": "barcodes with nUMI > 0 kept (no cell calling, no nUMI threshold)"},
    "clustering": {"normalize_total_target_sum": 1e4, "log1p": True, "hvg_n_top_genes": 2000, "hvg_flavor": "seurat",
                   "scale_max_value": 10, "pca_n_comps": "min(50, n_genes, n_cells)", "pca_svd_solver": "arpack",
                   "neighbors_n_neighbors": 10, "neighbors_n_pcs": "min(30, n_genes, n_cells)",
                   "leiden": "scanpy default (flavor leidenalg, resolution 1)"},
    "ddqc": {"function": "ddqc_scanpy", "method": "mad", "threshold": 2.0, "threshold_counts": 0,
             "threshold_genes": 0, "threshold_mito": 0, "threshold_ribo": 0, "n_genes_lower_bound": 0,
             "percent_mito_upper_bound": None, "qc_gene_list": "qc_gene_list_id1.csv", "taxid": TAXID},
    "scrublet": {"function": "scanpy.pp.scrublet", "n_prin_comps": 30, "expected_doublet_rate": 0.05,
                 "sim_doublet_ratio": 2.0, "threshold": "automatic (skimage threshold_minimum)",
                 "retry": "n_prin_comps = min(n_samples, n_features) - 1 on the PCA-size ValueError",
                 "no_threshold": "all cells singlet (scanpy default predicted_doublet=False); score_threshold NA, "
                                 "warning, scrublet_threshold_found False"},
    "cma": {"implementation": "port of R cellmarkeraccordion::accordion() (annotation_resolution = cluster, "
                              "default parameters)",
            "database": f"v{CMA_VERSION}/original_mouse_healthy.csv", "species": "Mouse",
            "mesoregion_to_uberon": MESOREGION_TO_UBERON, "include_descendants": False,
            "marker_present": "symbol among the sample's features (rownames(data))",
            "ECs": "number of resources per (CL_celltype, marker, marker_type) over the selected tissue(s)",
            "ECs_reg": "log10(ECs) + 1",
            "SPs_reg": "log10(rescale(rescale(SPs, (L, 1) -> (1, L)), -> [min ECs, max ECs])) + 1",
            "combined_score": "SPs_reg * ECs_reg", "min_n_marker": 5, "max_n_marker": 30,
            "max_n_marker_tie_break": "marker, CL_celltype (data.table key order)",
            "expression": "log1p(count / nUMI * 1e4) of the singlets, scaled per gene (ddof 1, > 10 -> 10, "
                          "zero variance -> 0)",
            "cell_score": "sum(scaled * combined_score) / sqrt(sum(ECs_reg * SPs_reg)) over the cell type's markers",
            "negative_markers": "none in the selected tissues (asserted)",
            "cluster_score_quantile_threshold": 0.75, "min_percentage": 10,
            "cluster_rule": "each cell's best type by cell score (ties: CL_celltype order), unknown if that type's "
                            "cluster q75 <= 0; cluster label = the best type with the highest q75; Unknown if "
                            "that label is unknown or < 10 % of the cluster's cells carry it",
            "top_contributing_markers": "5 largest combined_score * cluster-mean scaled expression / sqrt(sum)",
            "class_table": str(CLASS_TABLE.relative_to(REPO)),
            "few_cells": f"<= {MAX_CELLS_NO_PCA} singlets: no clustering / CMA, cluster '{UNCLUSTERED}', Unknown"},
    "histogram": {"scrublet_score_edges": "linspace(0, 1, 41), clipped", "log10_1p_edges": "linspace(0, 6, 49)",
                  "pct_mt_edges": "linspace(0, 100, 51)", "pct_ribo_edges": "linspace(0, 100, 51)"},
}
# the fingerprint keeps the original scrublet.no_threshold rule ("GSM failed"): the all-singlet fallback only changes
# samples that failed under it, so ok records stay valid; rerun the failed ones with --retry-failed
FP_PINNED = {("scrublet", "no_threshold"): "GSM failed"}
PKGS = ["scanpy", "anndata", "numpy", "scipy", "pandas", "scikit-learn", "leidenalg", "igraph", "scikit-image",
        "numba"]
SEED_RULE = "int(sha256(f'{seed}:{GSM}')[:8], 16) & 0x7FFFFFFF"
# scheduling only (not in the parameter fingerprint): estimated peak RSS of one GSM = base + bytes/nnz * nnz, nnz from
# the matrix.mtx.gz header; calibrated on GSM8702685 (77.5M nnz, 3.69M raw barcodes -> ~46 GB peak)
MEM_BASE_GB = 1.5
MEM_BYTES_PER_NNZ = 650
SCORE_EDGES = np.linspace(0, 1, 41)
LOG_EDGES = np.linspace(0, 6, 49)
PCT_EDGES = np.linspace(0, 100, 51)


# ---------------------------------------------------------------- helpers

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_json(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


def gsm_seed(base, gsm):
    """Seed derived from (base seed, GSM) only, independent of execution order (no built-in hash())."""
    return int(hashlib.sha256(f"{base}:{gsm}".encode()).hexdigest()[:8], 16) & 0x7FFFFFFF  # int32 for leidenalg


def dist(v):
    v = np.asarray(v, dtype=float)
    v = v[~np.isnan(v)]
    if not len(v):
        return {"mean": None, "median": None, "p10": None, "p90": None}
    return {"mean": float(v.mean()), "median": float(np.median(v)), "p10": float(np.percentile(v, 10)),
            "p90": float(np.percentile(v, 90))}


def hist(v, edges, transform=None):
    v = np.asarray(v, dtype=float)
    v = v[~np.isnan(v)]
    if transform is not None:
        v = transform(v)
    return np.histogram(np.clip(v, edges[0], edges[-1]), bins=edges)[0].tolist()


def rate(num, den):
    return None if not den else 100.0 * num / den


def read_json_gz(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def write_atomic(path, write):
    """write(tmp_path) then rename onto path."""
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    write(tmp)
    os.replace(tmp, path)


def file_stats(d):
    return {f: {"size": (d / f).stat().st_size, "mtime_ns": (d / f).stat().st_mtime_ns} for f in OUT_FILES}


def input_fingerprint(gsm, meta_row, global_fp):
    d = BFM / gsm
    files = {f: [(d / f).stat().st_size, (d / f).stat().st_mtime_ns] if (d / f).exists() else None
             for f in ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]}
    return sha256_json({"files": files, "meta": meta_row, "global": global_fp})


def symbol_case_map(symbols, reference):
    """Symbol -> reference symbol (exact, else unique case-insensitive match), as s1_7_2.to_reference_symbols."""
    lower = {}
    for g in reference:
        lower.setdefault(g.lower(), set()).add(g)
    lower = {k: next(iter(v)) for k, v in lower.items() if len(v) == 1}
    out, n_mapped = [], 0
    for s in symbols:
        if s is None or s in reference or s.lower() not in lower:
            out.append(s)
        else:
            out.append(lower[s.lower()])
            n_mapped += 1
    return np.array(out, dtype=object), n_mapped


# ---------------------------------------------------------------- worker

_W = {}


def init_worker(threads):
    import matplotlib
    matplotlib.use("Agg")
    import scanpy as sc
    from threadpoolctl import threadpool_limits
    import ddqc_post
    threadpool_limits(threads)
    sc.settings.verbosity = 0
    warnings.filterwarnings("ignore", category=FutureWarning)
    mito, ribo = ddqc_post.load_genes(TAXID, str(QC_GENES))
    db = load_cma_db()
    _W.update(sc=sc, ens2sym=load_biomart(), mito=mito, ribo=ribo, db=db, classes=load_class_table(db),
              reference=set(mito) | set(ribo) | set(db["marker"]))


def load_cma_db():
    db = pd.read_csv(CMA_DB, dtype=str, keep_default_na=False, encoding="utf-8-sig",
                     usecols=["species", "Uberon_tissue", "Uberon_ID", "CL_celltype", "CL_ID", "marker", "marker_type",
                              "resource"])
    uberons = {u for us in MESOREGION_TO_UBERON.values() for u in us}
    return db[(db["species"] == "Mouse") & db["Uberon_ID"].isin(uberons) & (db["marker"] != "")].reset_index(drop=True)


def load_class_table(db):
    """CL_celltype -> class; every cell type of the selected tissues must have one."""
    t = pd.read_csv(CLASS_TABLE, dtype=str, keep_default_na=False)
    bad = sorted(set(t["class"]) - set(CLASSES))
    if bad or t["CL_celltype"].duplicated().any():
        raise SystemExit(f"{CLASS_TABLE}: unknown classes {bad} or duplicated CL_celltype")
    missing = sorted(set(db["CL_celltype"]) - set(t["CL_celltype"]))
    if missing:
        raise SystemExit(f"{CLASS_TABLE} lacks a class for {missing}")
    return dict(zip(t["CL_celltype"], t["class"]))


def tissue_markers(uberons):
    """R accordion() tissue filter: one row per (cell type, marker, marker_type, resource) over the tissue(s)."""
    db = _W["db"]
    m = db[db["Uberon_ID"].isin(uberons)]
    n_rows = len(m)
    return m.drop_duplicates(["CL_celltype", "CL_ID", "marker", "marker_type", "resource"]).reset_index(drop=True), n_rows


def rescale(x, to, frm=None):
    """scales::rescale (a zero input range maps to mean(to))."""
    frm = (x.min(), x.max()) if frm is None else frm
    if frm[1] == frm[0]:
        return np.full(len(x), np.mean(to))
    return (x - frm[0]) / (frm[1] - frm[0]) * (to[1] - to[0]) + to[0]


def accordion_table(tm, genes):
    """R accordion() marker table for one sample: markers among genes, ECs / SPs weights, min / max_n_marker."""
    p = PARAMS["cma"]
    m = tm[tm["marker"].isin(genes)]
    m = m.groupby(["CL_celltype", "CL_ID", "marker", "marker_type"], sort=False).size().rename("ECs").reset_index()
    if (m["marker_type"] != "positive").any():
        raise NotImplementedError("negative markers (and the discordant-marker penalty) are not ported")
    m = m[m["ECs"] > 0].copy()
    if m.empty:
        return m.assign(ECs_reg=[], SPs=[], SPs_reg=[], combined_score=[])
    m["ECs_reg"] = np.log10(m["ECs"]) + 1
    m["SPs"] = m.groupby(["marker", "marker_type"])["CL_celltype"].transform("size")
    n_ct = m["CL_celltype"].nunique()
    sp = rescale(m["SPs"].to_numpy(float), (1, n_ct), (n_ct, 1))
    sp = rescale(sp, (m["ECs"].min(), m["ECs"].max()))
    m["SPs_reg"] = np.log10(sp) + 1
    m["combined_score"] = m["SPs_reg"] * m["ECs_reg"]
    m = m.sort_values(["marker", "CL_celltype"], kind="stable")  # setkey(marker, CL_celltype)
    m = m[m.groupby("CL_celltype")["marker"].transform("size") >= p["min_n_marker"]]
    m = m.sort_values("combined_score", ascending=False, kind="stable").groupby("CL_celltype", sort=False).head(
        p["max_n_marker"])
    return m.sort_values(["CL_celltype", "combined_score"], ascending=[True, False], kind="stable").reset_index(drop=True)


def scale_markers(Xm, n_umi):
    """Seurat NormalizeData + ScaleData(scale.max = 10) of the marker columns Xm (cells x markers, raw counts)."""
    e = np.log1p(np.asarray(Xm.toarray() if scipy.sparse.issparse(Xm) else Xm, dtype=np.float64)
                 / n_umi[:, None] * 1e4)
    sd = e.std(axis=0, ddof=1) if len(e) > 1 else np.zeros(e.shape[1])
    z = np.zeros_like(e)
    ok = sd > 0
    z[:, ok] = (e[:, ok] - e[:, ok].mean(axis=0)) / sd[ok]
    return np.minimum(z, 10)


def cluster_cells(X, var_names, seed):
    """Reference recipe on raw counts X (cells x genes). Returns leiden labels and the number of HVGs."""
    sc = _W["sc"]
    import anndata as ad
    a = ad.AnnData(X.astype(np.float32), var=pd.DataFrame(index=var_names))
    n_obs, n_vars = a.shape
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000)
    hv = a[:, a.var["highly_variable"].to_numpy()].copy()
    sc.pp.scale(hv, max_value=10)
    sc.tl.pca(hv, n_comps=min(50, n_vars, n_obs), svd_solver="arpack", random_state=seed)
    sc.pp.neighbors(hv, n_neighbors=10, n_pcs=min(30, n_vars, n_obs), random_state=seed)
    sc.tl.leiden(hv, key_added="leiden", random_state=seed)
    labels = hv.obs["leiden"].astype(str).to_numpy()
    return labels, int(hv.n_vars)


def cluster_order(labels):
    return sorted(set(labels), key=lambda c: (int(c) if c.isdigit() else 10 ** 9, c))


def accordion_scores(labels, Z, mt, classes):
    """R accordion() per-cluster annotation. Z: cells x markers (scaled, columns = unique mt markers in order).
    Returns the cluster summary rows and the cluster x candidate rows."""
    p = PARAMS["cma"]
    mk = list(dict.fromkeys(mt["marker"]))
    col = {g: i for i, g in enumerate(mk)}
    cts = sorted(mt["CL_celltype"].unique())  # data.table key order of CL_celltype
    W = np.zeros((len(mk), len(cts)))
    info = {}
    for j, ct in enumerate(cts):
        r = mt[mt["CL_celltype"] == ct]
        den = np.sqrt((r["ECs_reg"] * r["SPs_reg"]).sum())
        W[[col[g] for g in r["marker"]], j] = r["combined_score"] / den
        info[ct] = (r["CL_ID"].iat[0], len(r), r["marker"].to_numpy(), r["combined_score"].to_numpy() / den)
    S = Z @ W  # cells x candidate cell types
    rows, csum = [], []
    for cl in cluster_order(labels):
        sel = labels == cl
        Sc, zc = S[sel], Z[sel].mean(axis=0)
        q = np.quantile(Sc, p["cluster_score_quantile_threshold"], axis=0)  # R quantile type 7
        best = Sc.argmax(axis=1)  # first maximum = CL_celltype order (R: stable order(-diff_score))
        cell_lab = np.where(q[best] > 0, best, -1)  # -1 = unknown
        frac_best = np.bincount(best, minlength=len(cts)) / sel.sum()
        top = int(np.argmax(q[best]))  # cell with the highest q75 of its best type (first on ties)
        lab = int(cell_lab[top])
        perc = 100 * float(np.mean(cell_lab == lab))
        assigned = UNKNOWN if lab < 0 or perc < p["min_percentage"] else cts[lab]
        order = sorted(range(len(cts)), key=lambda j: (-q[j], j))
        rank = {j: k for k, j in enumerate(order, 1)}
        for j, ct in enumerate(cts):
            cid, n, genes, w = info[ct]
            contrib = w * zc[[col[g] for g in genes]]
            topm = np.argsort(-contrib, kind="stable")[:N_TOP_MARKERS]
            rows.append({"cluster": cl, "candidate_cell_type": ct, "CL_ID": cid, "class": classes[ct],
                         "q75_score": float(q[j]), "mean_score": float(Sc[:, j].mean()),
                         "fraction_cells_best": float(frac_best[j]), "rank": rank[j], "n_markers_used": n,
                         "top_markers": ",".join(f"{genes[i]}:{contrib[i]:.3g}" for i in topm)})
        t1, t2 = order[0], order[1] if len(order) > 1 else None
        a = cts.index(assigned) if assigned != UNKNOWN else None
        csum.append({"cluster": cl, "n_cells": int(sel.sum()), "assigned_cell_type": assigned,
                     "assigned_CL_ID": info[assigned][0] if a is not None else "NA",
                     "assigned_class": classes[assigned] if a is not None else UNKNOWN,
                     "assigned_q75_score": float(q[a]) if a is not None else None,
                     "label_percentage": perc, "label_candidate": cts[lab] if lab >= 0 else UNKNOWN,
                     "top1_cell_type": cts[t1], "top1_q75_score": float(q[t1]),
                     "top2_cell_type": cts[t2] if t2 is not None else None,
                     "top2_q75_score": float(q[t2]) if t2 is not None else None,
                     "score_margin": float(q[t1] - q[t2]) if t2 is not None else None,
                     "n_markers_used": info[cts[a if a is not None else t1]][1],
                     "top_contributing_markers": rows[-len(cts) + (a if a is not None else t1)]["top_markers"]})
    return csum, rows


@contextlib.contextmanager
def gz_open(path):
    """Deterministic gzip (no file name / mtime in the header) so identical results give identical files.
    Level 6 (gzip's own default): same size as 9 here but ~4x faster to write."""
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as f:
        yield f


def write_outputs(tmp, counts, symbols, barcodes, labels, cell_types, cl_ids, classes):
    tmp.mkdir(parents=True)
    ct = pd.DataFrame({"barcode": barcodes, "cluster": labels, "cell_type": cell_types, "CL_ID": cl_ids,
                       "class": classes})
    texts = {"barcodes.tsv.gz": "".join(f"{b}\n" for b in barcodes),
             "features.tsv.gz": "".join(f"{s}\n" for s in symbols),
             "cell_type.tsv.gz": ct.to_csv(sep="\t", index=False, lineterminator="\n")}
    for name, text in texts.items():
        with gz_open(tmp / name) as f:
            f.write(text.encode("utf-8"))
    with gz_open(tmp / "matrix.mtx.gz") as f:
        scipy.io.mmwrite(f, counts.tocoo(), field="integer")


def verify_outputs(d, counts, barcodes):
    rd = lambda f: pd.read_csv(d / f, sep="\t", header=None, dtype=str, keep_default_na=False, quoting=3)  # noqa: E731
    bc = rd("barcodes.tsv.gz")[0].to_numpy()
    feat = rd("features.tsv.gz")
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    m = scipy.io.mmread(d / "matrix.mtx.gz")
    checks = {
        "matrix_shape": m.shape == (len(feat), len(bc)),
        "features_one_column": feat.shape[1] == 1,
        "features_unique": feat[0].is_unique,
        "barcodes_unique": len(set(bc)) == len(bc),
        "barcodes_expected": list(bc) == list(barcodes),
        "cell_type_columns": list(ct.columns) == ["barcode", "cluster", "cell_type", "CL_ID", "class"],
        "cell_type_order": list(ct["barcode"]) == list(bc),
        "cell_type_nonempty": bool((ct["cell_type"] != "").all()),
        "integer_counts": np.issubdtype(m.dtype, np.integer),
        "matrix_equal": m.shape == counts.shape and (m.tocsr() != counts).nnz == 0,
    }
    bad = [k for k, v in checks.items() if not v]
    if bad:
        raise RuntimeError(f"output verification failed: {bad}")
    return checks


def call_cells(counts, barcodes, n_umi, seed, tmp_root):
    """STAR EmptyDrops_CR on genes x barcodes raw counts. Returns the called barcode indices and an audit dict."""
    nz = np.flatnonzero(n_umi > 0)
    d = Path(tempfile.mkdtemp(prefix="cellcall_", dir=tmp_root))
    try:
        (d / "raw").mkdir()
        (d / "raw/barcodes.tsv").write_text("".join(f"{b}\n" for b in barcodes[nz]))
        n_genes = counts.shape[0]
        (d / "raw/features.tsv").write_text("".join(f"g{i}\tg{i}\tGene Expression\n" for i in range(n_genes)))
        scipy.io.mmwrite(d / "raw/matrix.mtx", counts[:, nz].tocoo(), field="integer")
        cmd = [str(STAR_BIN), "--runMode", "soloCellFiltering", "raw/", "out_", "--soloCellFilter", "EmptyDrops_CR",
               "--runRNGseed", str(seed), "--runThreadN", "1"]
        r = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
        log = (d / "Log.out").read_text() if (d / "Log.out").exists() else ""
        if r.returncode != 0:
            raise RuntimeError(f"STAR soloCellFiltering exit {r.returncode}: {(r.stderr or r.stdout)[-500:]}")
        if "smaller than emptyCellMinIndex" in log:
            raise RuntimeError("cell calling: too few barcodes for the EmptyDrops ambient window (STAR would use the "
                               "OrdMag cutoff only)")
        m_simple = re.search(r"nUMImax=(\d+); nUMImin=(\d+); nCellsSimple=(\d+)", log)
        m_cand = re.search(r"candidate cells: minUMI=(\d+); number of candidate cells=(\d+)", log)
        m_add = re.search(r"number of additional non-ambient cells=(\d+)", log)
        no_cand = m_cand is not None and int(m_cand.group(2)) == 0  # STAR prints no "additional" line then
        if not (m_simple and (m_add or no_cand)):
            raise RuntimeError("cell calling: STAR Log.out lacks the OrdMag / EmptyDrops summary lines")
        called = pd.read_csv(d / "out_barcodes.tsv", header=None, dtype=str, keep_default_na=False,
                             quoting=3)[0].to_numpy()
    finally:
        shutil.rmtree(d, ignore_errors=True)
    pos = {b: i for i, b in zip(nz, barcodes[nz])}
    if len(set(called)) != len(called) or any(b not in pos for b in called):
        raise RuntimeError("cell calling: STAR returned unknown or duplicate barcodes")
    idx = np.sort(np.array([pos[b] for b in called], dtype=np.int64))
    info = {"n_barcodes_given": len(nz), "ordmag_nUMI_max": int(m_simple.group(1)),
            "ordmag_nUMI_min": int(m_simple.group(2)), "n_cells_ordmag": int(m_simple.group(3)),
            "emptydrops_candidate_min_UMI": int(m_cand.group(1)) if m_cand else None,
            "n_emptydrops_candidates": int(m_cand.group(2)) if m_cand else None,
            "n_cells_emptydrops": int(m_add.group(1)) if m_add else 0, "n_cells_called": len(idx),
            "called_nUMI_min": float(n_umi[idx].min()) if len(idx) else None}
    if info["n_cells_ordmag"] + info["n_cells_emptydrops"] != len(idx):
        raise RuntimeError(f"cell calling: STAR log counts {info} disagree with {len(idx)} called barcodes")
    return idx, info


def library_tags(barcodes):
    """Each barcode with its cell-barcode sequence (first run of 14-16 A/C/G/T) replaced by '|', e.g.
    'AAAC...-L8TX_180221_01_F12' -> '|-L8TX_180221_01_F12'; None if any barcode has no such run."""
    s = pd.Series(barcodes, dtype=object)
    if not s.str.contains(CELL_BC_RE).all():
        return None
    return s.str.replace(CELL_BC_RE, "|", n=1, regex=True).to_numpy(dtype=object)


def natural_key(s):
    return [(0, int(t), "") if t.isdigit() else (1, 0, t) for t in re.split(r"(\d+)", s)]


def split_replicates(gsm, barcodes):
    """[(sample, replicate number or None, tag, barcode indices)] and an audit dict: one sample GSM_k per library tag
    when the barcodes carry several tags, else the whole GSM as one sample named GSM."""
    tags = library_tags(barcodes)
    if tags is None:
        return [(gsm, None, None, np.arange(len(barcodes)))], {
            "split": False, "n_tags": None, "reason": "a barcode has no 14-16 nt A/C/G/T cell-barcode sequence"}
    uniq = sorted(set(tags), key=natural_key)
    if len(uniq) == 1:
        return [(gsm, None, uniq[0], np.arange(len(barcodes)))], {"split": False, "n_tags": 1}
    units = [(f"{gsm}_{k}", k, t, np.flatnonzero(tags == t)) for k, t in enumerate(uniq, 1)]
    return units, {"split": True, "n_tags": len(uniq)}


def gsm_output_dirs(gsm):
    """Output dirs of a GSM: GSM/ (not split) and GSM_k/ (replicates)."""
    pat = re.compile(rf"{re.escape(gsm)}(_\d+)?")
    return [d for d in OUT_BFM.glob(f"{gsm}*") if d.is_dir() and pat.fullmatch(d.name)]


def tissue(meso):
    """Mesoregion -> (regions, Uberon IDs, tissue marker rows (one per resource), database rows before dedup)."""
    if meso is None or not str(meso).strip():
        raise ValueError("Mesoregion missing")
    regions = [r.strip() for r in str(meso).split(";") if r.strip()]
    unmapped = [r for r in regions if r not in MESOREGION_TO_UBERON]
    if unmapped:
        raise ValueError(f"no CMA tissue defined for Mesoregion {unmapped}")
    uberons = sorted({u for r in regions for u in MESOREGION_TO_UBERON[r]})
    markers, n_marker_rows = tissue_markers(uberons)
    if markers.empty:
        raise ValueError(f"no CMA markers for {uberons}")
    return regions, uberons, markers, n_marker_rows


def process(gsm, meso, ctx):
    t_start = time.time()
    rec = {"GSM": gsm, "Mesoregion": meso, "status": "running", "stage": "input",
           "param_fingerprint": ctx["param_fp"], "input_fingerprint": ctx["input_fp"][gsm],
           "stage_order": ["replicate_split(library tag in the barcodes)",
                           "cell_calling(EmptyDrops_CR, raw matrices only; otherwise nUMI > 0)", "ddqc",
                           "scrublet", "clustering+cma(R accordion port)"],
           "warnings": [], "timing_sec": {}, "units": []}
    done = []
    try:
        with warnings.catch_warnings(record=True) as wlist, contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("always")
            warnings.filterwarnings("ignore", category=FutureWarning)
            warnings.filterwarnings("ignore", category=DeprecationWarning)
            D = read_input(gsm, meso, rec)
        rec["warnings"] += sorted({f"{w.category.__name__}: {w.message}" for w in wlist})[:50]
        rec["timing_sec"]["read"] = round(time.time() - t_start, 2)
        rec["stage"] = "replicate_split"
        units, info = split_replicates(gsm, D["barcodes"])
        rec["replicate_split"] = {**info, "replicates": [
            {"sample": s, "replicate": k, "tag": t, "n_barcodes": len(idx)} for s, k, t, idx in units]}
        if info["n_tags"] is None:
            rec["warnings"].append(f"replicate split not possible: {info['reason']}")
        for sample, k, t, idx in units:
            done.append(process_unit(sample, k, t, idx, D, ctx))
        del D
        rec["stage"] = "commit"
        commit(gsm, done)
        n_ok = sum(u["status"] == "ok" for u, _ in done)
        rec["units"] = [u for u, _ in done]
        rec["status"] = "ok" if n_ok == len(done) else "failed" if n_ok == 0 else "partial"
        rec["stage"] = "done"
    except Exception as e:
        for _, tmp in done:
            if tmp is not None:
                shutil.rmtree(tmp, ignore_errors=True)
        for d in gsm_output_dirs(gsm):  # never leave an output that disagrees with the record
            shutil.rmtree(d, ignore_errors=True)
        rec["units"] = []
        rec["status"] = "failed"
        rec["error_type"] = type(e).__name__
        rec["message"] = str(e)[:2000]
        rec["traceback"] = traceback.format_exc()[-4000:]
    rec["timing_sec"]["total"] = round(time.time() - t_start, 2)
    rec["finished_at"] = datetime.datetime.now().isoformat(timespec="seconds")
    PER_GSM.mkdir(parents=True, exist_ok=True)

    def w(p):
        with gzip.open(p, "wt", encoding="utf-8") as f:
            json.dump(rec, f, separators=(",", ":"), default=str)
    write_atomic(PER_GSM / f"{gsm}.json.gz", w)
    bad = [u for u in rec["units"] if u["status"] != "ok"]
    msg = rec.get("message") or "; ".join(f"{u['sample']}: {u.get('message')}" for u in bad[:3]) or None
    return gsm, rec["status"], msg


def commit(gsm, done):
    """Move the verified sample outputs into place, then drop this GSM's other output dirs (e.g. the GSM/ of an
    unsplit earlier run, or a replicate that failed this time)."""
    keep = set()
    for u, tmp in done:
        if tmp is None:
            continue
        final = OUT_BFM / u["sample"]
        old = OUT_BFM / f".old_{u['sample']}_{os.getpid()}"
        if final.exists():
            os.rename(final, old)
        os.rename(tmp, final)
        shutil.rmtree(old, ignore_errors=True)
        u["outputs"] = {"dir": str(final.relative_to(REPO)), "files": file_stats(final),
                        "sha256": {f: sha256_file(final / f) for f in OUT_FILES}}
        u["stage"] = "done"
        keep.add(u["sample"])
    for d in gsm_output_dirs(gsm):
        if d.name not in keep:
            shutil.rmtree(d)


def process_unit(sample, rep, tag, idx, D, ctx):
    """One sample (a whole GSM or one replicate). Returns (record, verified tmp output dir or None if failed)."""
    t_start = time.time()
    seed = gsm_seed(ctx["seed"], sample)
    u = {"sample": sample, "replicate": rep, "replicate_tag": tag, "status": "running", "stage": "cell_calling",
         "seed": seed, "warnings": [], "timing_sec": {}, "counts": {}, "metrics": {}, "histograms": {}}
    tmp = OUT_BFM / f".tmp_{sample}_{os.getpid()}"
    shutil.rmtree(tmp, ignore_errors=True)
    t = time.time()

    def lap(name):
        nonlocal t
        u["timing_sec"][name] = round(time.time() - t, 2)
        t = time.time()

    try:
        with warnings.catch_warnings(record=True) as wlist, contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("always")
            warnings.filterwarnings("ignore", category=FutureWarning)
            warnings.filterwarnings("ignore", category=DeprecationWarning)
            run_unit(D, idx, seed, u, tmp, lap, ctx["tmp_root"])
        u["warnings"] += sorted({f"{w.category.__name__}: {w.message}" for w in wlist})[:50]
        u["status"] = "ok"
        u["stage"] = "commit"
    except Exception as e:
        shutil.rmtree(tmp, ignore_errors=True)
        tmp = None
        u["status"] = "failed"
        u["error_type"] = type(e).__name__
        u["message"] = str(e)[:2000]
        u["traceback"] = traceback.format_exc()[-4000:]
    u["timing_sec"]["total"] = round(time.time() - t_start, 2)
    return u, tmp


def read_input(gsm, meso, rec):
    """Tissue markers and the symbol-collapsed raw counts of the whole GSM."""
    regions, uberons, markers, n_marker_rows = tissue(meso)
    d = BFM / gsm
    for f in ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]:
        if not (d / f).exists():
            raise FileNotFoundError(f"missing input {d / f}")
    barcodes = pd.read_csv(d / "barcodes.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False,
                           quoting=3)[0].to_numpy()
    if len(set(barcodes)) != len(barcodes):
        raise ValueError("duplicate barcodes in input")
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False, quoting=3)
    symbols, fstats = resolve_features(feat, _W["ens2sym"])
    symbols, n_case = symbol_case_map(symbols, _W["reference"])
    mat = scipy.io.mmread(d / "matrix.mtx.gz").tocoo()
    n_bc = len(barcodes)
    if mat.shape == (n_bc, len(feat)) and mat.shape != (len(feat), n_bc):
        mat = mat.T
    if mat.shape != (len(feat), n_bc):
        raise ValueError(f"shape {mat.shape} != features {len(feat)} x barcodes {n_bc}")
    if len(mat.data) and (np.any(mat.data < 0) or np.any(mat.data != np.round(mat.data))):
        raise ValueError("matrix holds non-integer or negative values (not raw counts)")
    keep = symbols != None  # noqa: E711
    uniq, inv = np.unique(symbols[keep].astype(str), return_inverse=True)
    f2g = np.full(len(feat), -1)
    f2g[np.flatnonzero(keep)] = inv
    sel = f2g[mat.row] >= 0
    # genes x barcodes, duplicate symbols summed
    counts = scipy.sparse.csr_matrix((mat.data[sel].astype(np.int64), (f2g[mat.row[sel]], mat.col[sel])),
                                     shape=(len(uniq), n_bc))
    counts.sum_duplicates()
    counts.eliminate_zeros()
    del mat
    mt_idx = np.flatnonzero(np.isin(uniq, list(_W["mito"])))
    ribo_idx = np.flatnonzero(np.isin(uniq, list(_W["ribo"])))
    rec["features"] = {**{k: int(v) for k, v in fstats.items()}, "n_case_insensitive_mapped": n_case,
                       "n_symbols": len(uniq), "n_mito_genes": len(mt_idx), "n_ribo_genes": len(ribo_idx)}
    if not len(mt_idx):
        rec["warnings"].append("no mitochondrial gene in features: pct_mt = NA, DDQC mito metric inactive")
    if not len(ribo_idx):
        rec["warnings"].append("no ribosomal gene in features: pct_ribo = NA, DDQC ribo metric inactive")
    return {"barcodes": barcodes, "counts": counts, "X": counts.T.tocsr(), "uniq": uniq, "mt_idx": mt_idx,
            "ribo_idx": ribo_idx, "regions": regions, "uberons": uberons, "markers": markers,
            "n_marker_rows": n_marker_rows}


def run_unit(D, idx, seed, rec, tmp, lap, tmp_root):
    # ---- input: the sample's barcodes (all of the GSM unless it was split into replicates)
    uniq, markers, uberons, regions = D["uniq"], D["markers"], D["uberons"], D["regions"]
    n_marker_rows = D["n_marker_rows"]
    mt_idx, ribo_idx = D["mt_idx"], D["ribo_idx"]
    if len(idx) == len(D["barcodes"]):
        barcodes, counts, X = D["barcodes"], D["counts"], D["X"]
    else:
        barcodes = D["barcodes"][idx]
        X = D["X"][idx]  # barcodes x genes
        counts = X.T.tocsr()  # genes x barcodes
    n_bc = len(barcodes)
    n_umi = np.asarray(X.sum(axis=1)).ravel().astype(float)
    n_genes = X.getnnz(axis=1).astype(float)

    def pct(idx):
        with np.errstate(divide="ignore", invalid="ignore"):
            return (100 * np.asarray(X[:, idx].sum(axis=1)).ravel() / n_umi if len(idx)
                    else np.full(n_bc, np.nan))
    pct_mt, pct_ribo = pct(mt_idx), pct(ribo_idx)
    lap("read")

    metrics = {}

    def stage(name, idx):
        metrics[name] = {"nGenes": dist(n_genes[idx]), "nUMI": dist(n_umi[idx]), "pct_mt": dist(pct_mt[idx]),
                         "pct_ribo": dist(pct_ribo[idx])}

    def hists(name, idx):
        rec["histograms"][name] = {"log10_1p_nGenes": hist(n_genes[idx], LOG_EDGES, lambda v: np.log10(1 + v)),
                                   "log10_1p_nUMI": hist(n_umi[idx], LOG_EDGES, lambda v: np.log10(1 + v)),
                                   "pct_mt": hist(pct_mt[idx], PCT_EDGES),
                                   "pct_ribo": hist(pct_ribo[idx], PCT_EDGES)}

    # ---- 0b. cell calling (raw matrices only)
    rec["stage"] = "cell_calling"
    all_idx = np.arange(n_bc)
    stage("input", all_idx)
    c = rec["counts"]
    n_low = int((n_umi < 100).sum())
    is_raw = n_low > RAW_MIN_LOW_UMI
    c.update(n_input=n_bc, n_nonzero_barcodes=int((n_umi > 0).sum()), n_low_umi_barcodes=n_low)
    rec["cell_calling"] = {"raw_matrix": bool(is_raw), "applied": bool(is_raw)}
    if is_raw:
        tags = library_tags(barcodes)
        if tags is None or len(set(tags)) > 1:
            raise ValueError("raw matrix whose barcodes have no single library tag; per-library cell calling "
                             "impossible")
        idx_cc, info = call_cells(counts, barcodes, n_umi, seed, tmp_root)
        rec["cell_calling"].update(info)
        lap("cell_calling")
    else:
        idx_cc = all_idx[n_umi > 0]
    c["n_after_cell_calling"] = len(idx_cc)
    stage("after_cell_calling", idx_cc)
    hists("after_cell_calling", idx_cc)
    if len(idx_cc) < 3:
        raise ValueError(f"only {len(idx_cc)} barcodes after cell calling")
    idx_qc = idx_cc  # DDQC input (no nUMI threshold)
    Xqc = X[idx_qc]
    gene_nz = np.flatnonzero(Xqc.getnnz(axis=0) > 0)
    proc_genes = uniq[gene_nz]

    # ---- 2. DDQC
    rec["stage"] = "ddqc_clustering"
    import anndata as ad
    from ddqc_scanpy import ddqc_scanpy
    sc = _W["sc"]
    labels_qc, _ = cluster_cells(Xqc[:, gene_nz], proc_genes, seed)
    rec["stage"] = "ddqc"
    a = ad.AnnData(Xqc[:, gene_nz].astype(np.float32), obs=pd.DataFrame(index=barcodes[idx_qc]),
                   var=pd.DataFrame(index=proc_genes))
    a.var["mt"] = a.var_names.isin(_W["mito"])
    a.var["ribo"] = a.var_names.isin(_W["ribo"])
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo"], percent_top=None, log1p=False, inplace=True)
    a.obs["leiden"] = pd.Categorical(labels_qc)
    p = PARAMS["ddqc"]
    a, df_qc = ddqc_scanpy(a, cluster_key="leiden", method=p["method"], threshold=p["threshold"],
                           threshold_counts=p["threshold_counts"], threshold_genes=p["threshold_genes"],
                           threshold_mito=p["threshold_mito"], threshold_ribo=p["threshold_ribo"],
                           n_genes_lower_bound=p["n_genes_lower_bound"],
                           percent_mito_upper_bound=np.inf if p["percent_mito_upper_bound"] is None
                           else p["percent_mito_upper_bound"],
                           display_plots=False, return_df_qc=True)
    passed = a.obs["passed_qc"].to_numpy(bool)
    del a
    qc_metrics = ["n_counts", "n_genes", "percent_mito", "percent_ribo"]
    cut_cols = [f"{m}_{s}" for m in qc_metrics for s in ("lower_co", "upper_co") if f"{m}_{s}" in df_qc]
    cuts = df_qc.groupby("cluster_labels", observed=True)[cut_cols].first()
    sizes = df_qc.groupby("cluster_labels", observed=True).size()
    rec["ddqc"] = {
        "n_clusters": int(len(sizes)),
        "fail_reason_counts": {m: int((~df_qc[f"{m}_passed_qc"].astype(bool)).sum())
                               for m in qc_metrics if f"{m}_passed_qc" in df_qc},
        "per_cluster": [{"cluster": str(k), "n_cells": int(sizes[k]),
                         "n_pass": int(df_qc.loc[df_qc["cluster_labels"] == k, "passed_qc"].sum()),
                         **{col: (None if pd.isna(v) else float(v)) for col, v in cuts.loc[k].items()}}
                        for k in sizes.index],
    }
    idx_dd, idx_ddf = idx_qc[passed], idx_qc[~passed]
    stage("ddqc_pass", idx_dd)
    stage("ddqc_fail", idx_ddf)
    hists("ddqc_pass", idx_dd)
    c["n_after_ddqc"] = len(idx_dd)
    lap("ddqc")
    if len(idx_dd) < 3:
        raise ValueError(f"only {len(idx_dd)} cells pass DDQC")

    # ---- 3. Scrublet
    rec["stage"] = "scrublet"
    s = ad.AnnData(X[idx_dd][:, gene_nz].astype(np.float32), var=pd.DataFrame(index=proc_genes))
    n_pc = PARAMS["scrublet"]["n_prin_comps"]
    sp = PARAMS["scrublet"]
    try:
        sc.pp.scrublet(s, n_prin_comps=n_pc, expected_doublet_rate=sp["expected_doublet_rate"],
                       sim_doublet_ratio=sp["sim_doublet_ratio"], random_state=seed)
    except ValueError as e:
        mm = re.search(r"min\(n_samples, n_features\)=([0-9]+)", str(e))
        if not mm:
            raise
        n_pc = int(mm.group(1)) - 1
        rec["warnings"].append(f"Scrublet retried with n_prin_comps={n_pc}: {e}")
        sc.pp.scrublet(s, n_prin_comps=n_pc, expected_doublet_rate=sp["expected_doublet_rate"],
                       sim_doublet_ratio=sp["sim_doublet_ratio"], random_state=seed)
    uns = s.uns["scrublet"]
    thr_found = "threshold" in uns
    if not thr_found:  # scanpy then sets predicted_doublet = False for every cell
        rec["warnings"].append("Scrublet could not determine an automatic doublet-score threshold: all cells kept "
                               "as singlets (scanpy default)")
    score = s.obs["doublet_score"].to_numpy(float)
    is_dbl = s.obs["predicted_doublet"].to_numpy(bool)
    sim = np.asarray(uns["doublet_scores_sim"], dtype=float)
    del s
    idx_s, idx_d = idx_dd[~is_dbl], idx_dd[is_dbl]
    stage("singlet", idx_s)
    stage("doublet", idx_d)
    c.update(n_scrublet_input=len(idx_dd), n_singlet=len(idx_s), n_doublet=len(idx_d))
    rec["scrublet"] = {
        "n_prin_comps_used": n_pc, "threshold_found": thr_found,
        "score_threshold": float(uns["threshold"]) if thr_found else None,
        "expected_doublet_rate": uns["parameters"]["expected_doublet_rate"],
        "sim_doublet_ratio": uns["parameters"]["sim_doublet_ratio"], "n_neighbors": uns["parameters"]["n_neighbors"],
        "observed_doublet_rate": len(idx_d) / len(idx_dd),
        "score_all": dist(score), "score_singlet": dist(score[~is_dbl]), "score_doublet": dist(score[is_dbl]),
        "score_sim": dist(sim),
    }
    rec["histograms"]["scrublet_score_edges"] = SCORE_EDGES.tolist()
    rec["histograms"]["scrublet_score"] = {"all": hist(score, SCORE_EDGES), "singlet": hist(score[~is_dbl], SCORE_EDGES),
                                           "doublet": hist(score[is_dbl], SCORE_EDGES),
                                           "simulated": hist(sim, SCORE_EDGES)}
    lap("scrublet")
    if not len(idx_s):
        raise ValueError("no singlets")

    # ---- 4. clustering + CMA (R accordion port)
    rec["stage"] = "cma_clustering"
    classes = _W["classes"]
    mt = accordion_table(markers, set(uniq))
    skipped = len(idx_s) <= MAX_CELLS_NO_PCA
    no_cand = mt.empty
    empty_row = {"assigned_cell_type": UNKNOWN, "assigned_CL_ID": "NA", "assigned_class": UNKNOWN,
                 "assigned_q75_score": None, "label_percentage": None, "label_candidate": None,
                 "top1_cell_type": None, "top1_q75_score": None, "top2_cell_type": None, "top2_q75_score": None,
                 "score_margin": None, "n_markers_used": None, "top_contributing_markers": ""}
    if skipped:
        rec["warnings"].append(f"{len(idx_s)} singlets <= {MAX_CELLS_NO_PCA}: no clustering / CMA, all Unknown")
        labels, n_hvg = np.full(len(idx_s), UNCLUSTERED, dtype=object), None
        csum = [{"cluster": UNCLUSTERED, "n_cells": len(idx_s), **empty_row}]
        scores = []
    else:
        labels, n_hvg = cluster_cells(X[idx_s][:, gene_nz], proc_genes, seed)
        rec["stage"] = "cma"
        if no_cand:
            rec["warnings"].append(f"no cell type with >= {PARAMS['cma']['min_n_marker']} markers among the "
                                   "features: all clusters Unknown")
            csum = [{"cluster": cl, "n_cells": int((labels == cl).sum()), **empty_row} for cl in cluster_order(labels)]
            scores = []
        else:
            gidx = {g: i for i, g in enumerate(uniq)}
            mk = list(dict.fromkeys(mt["marker"]))
            Z = scale_markers(X[idx_s][:, [gidx[g] for g in mk]], n_umi[idx_s])
            csum, scores = accordion_scores(labels, Z, mt, classes)
            del Z
    ct_map = {r["cluster"]: (r["assigned_cell_type"], r["assigned_CL_ID"], r["assigned_class"]) for r in csum}
    cell_types = np.array([ct_map[l][0] for l in labels], dtype=object)
    cl_ids = np.array([ct_map[l][1] for l in labels], dtype=object)
    cell_classes = np.array([ct_map[l][2] for l in labels], dtype=object)
    for r in csum:
        r["fraction_of_final_cells"] = r["n_cells"] / len(idx_s)
    stage("final", idx_s)
    hists("final", idx_s)
    c["n_final"] = len(idx_s)
    rec["metrics"] = metrics
    n_unknown = int((cell_types == UNKNOWN).sum())
    rec["cma"] = {"uberon_ids": uberons, "regions": regions, "database": PARAMS["cma"]["database"],
                  "n_marker_rows_db": n_marker_rows, "n_marker_rows_tissue": len(markers),
                  "n_cell_types_tissue": int(markers["CL_celltype"].nunique()),
                  "n_candidate_cell_types": int(mt["CL_celltype"].nunique()),
                  "candidate_cell_types": sorted(mt["CL_celltype"].unique()),
                  "n_marker_genes_tissue": int(markers["marker"].nunique()),
                  "n_marker_genes_used": int(mt["marker"].nunique()),
                  "n_hvg": n_hvg, "n_clusters": 0 if skipped else len(csum), "clustering_skipped": skipped,
                  "n_celltypes": len({r["assigned_cell_type"] for r in csum} - {UNKNOWN}),
                  "n_unknown_cells": n_unknown, "unknown_fraction": n_unknown / len(idx_s),
                  "class_counts": {k: int((cell_classes == k).sum()) for k in CLASSES}}
    rec["clusters"] = csum
    rec["cma_scores"] = scores
    lap("cma")

    # ---- outputs
    rec["stage"] = "write"
    out_counts = counts[:, idx_s].tocsr()
    write_outputs(tmp, out_counts, uniq, barcodes[idx_s], labels, cell_types, cl_ids, cell_classes)
    rec["output_checks"] = verify_outputs(tmp, out_counts, barcodes[idx_s])
    assert c["n_input"] >= c["n_nonzero_barcodes"] >= c["n_after_cell_calling"] >= c["n_after_ddqc"] >= c["n_final"]
    assert c["n_singlet"] + c["n_doublet"] == c["n_scrublet_input"]
    assert sum(r["n_cells"] for r in csum) == c["n_final"]
    lap("write")


def safe(args):
    gsm, meso, ctx = args
    try:
        return process(gsm, meso, ctx)
    except Exception as e:  # e.g. the record itself could not be written
        return gsm, "failed", f"{type(e).__name__}: {e}"
    finally:  # hand freed heap back to the OS so a reused worker does not keep the previous GSM's peak
        import ctypes
        import gc
        gc.collect()
        with contextlib.suppress(OSError, AttributeError):
            ctypes.CDLL("libc.so.6").malloc_trim(0)


def mem_estimate_gb(gsm):
    """Estimated peak RSS (GB) of one GSM from the nnz in its matrix.mtx.gz header; used for scheduling only."""
    try:
        with gzip.open(BFM / gsm / "matrix.mtx.gz", "rt") as f:
            for line in f:
                if not line.startswith("%"):
                    return MEM_BASE_GB + int(line.split()[2]) * MEM_BYTES_PER_NNZ / 1e9
    except (OSError, ValueError, IndexError):
        pass
    return MEM_BASE_GB  # unreadable input: the worker fails fast and records why


# ---------------------------------------------------------------- parent

def load_targets():
    meta = pd.read_csv(META, dtype=str, keep_default_na=False)
    missing = {"GSM", "DL_status", "Mesoregion"} - set(meta.columns)
    if missing:
        raise SystemExit(f"metadata lacks columns {missing}")
    target_gsms = set(meta.loc[meta["DL_status"] == "Target", "GSM"])
    rows = meta[meta["GSM"].isin(target_gsms)]
    issues = {}
    for gsm, g in rows.groupby("GSM"):
        if len(g.drop_duplicates()) > 1:
            issues[gsm] = f"{len(g)} metadata rows disagree (columns: " + ", ".join(
                col for col in g.columns if g[col].nunique() > 1) + ")"
        elif gsm == "":
            issues[gsm] = "empty GSM id"
    rows = rows[~rows["GSM"].isin(issues)].drop_duplicates("GSM").set_index("GSM")
    clash = sorted(g for g in rows.index if re.fullmatch(r".+_\d+", g))
    if clash:
        raise SystemExit(f"GSM ids look like replicate sample names (GSM_k): {clash[:5]}")
    return rows, issues


def record_valid(rec, param_fp, input_fp):
    if rec.get("param_fingerprint") != param_fp or rec.get("input_fingerprint") != input_fp or "units" not in rec:
        return False
    for u in rec["units"]:
        if u["status"] == "ok":
            d = OUT_BFM / u["sample"]
            if not all((d / f).exists() for f in OUT_FILES) or file_stats(d) != u["outputs"]["files"]:
                return False
    return rec.get("status") in ("ok", "partial", "failed")


def flat_summary(rec, u=None):
    """One gsm_summary row for sample u of GSM record rec (u None: the GSM failed before the replicate split)."""
    src = u or rec
    c, cma, scr = src.get("counts", {}), src.get("cma", {}), src.get("scrublet", {})
    row = {"GSM": rec["GSM"], "sample": src.get("sample", rec["GSM"]), "replicate": src.get("replicate"),
           "replicate_tag": src.get("replicate_tag"), "n_replicates": rec.get("replicate_split", {}).get("n_tags"),
           "Mesoregion": rec["Mesoregion"], "status": src["status"],
           "failed_stage": src["stage"] if src["status"] != "ok" else ""}
    cc = src.get("cell_calling", {})
    row["raw_matrix"] = cc.get("raw_matrix")
    # the four stage counts first: original (>= 1 count) -> cell calling -> DDQC -> Scrublet
    row["n_original_barcodes_ge1_count"] = c.get("n_nonzero_barcodes")
    row["n_after_cell_calling"] = c.get("n_after_cell_calling")
    row["n_after_ddqc"] = c.get("n_after_ddqc")
    row["n_after_scrublet"] = c.get("n_singlet")
    cls = cma.get("class_counts", {})
    for k in CLASSES:
        row[f"n_class_{k}"] = cls.get(k)
    for k in ["n_input", "n_low_umi_barcodes", "n_doublet", "n_final"]:
        row[k] = c.get(k)
    for k in ["n_cells_ordmag", "n_cells_emptydrops", "ordmag_nUMI_min", "called_nUMI_min"]:
        row[f"cell_calling_{k}"] = cc.get(k)
    row["pct_removed_cell_calling_of_original"] = rate(
        c["n_nonzero_barcodes"] - c["n_after_cell_calling"],
        c["n_nonzero_barcodes"]) if "n_after_cell_calling" in c else None
    row["pct_removed_ddqc_of_after_cell_calling"] = rate(c["n_after_cell_calling"] - c["n_after_ddqc"],
                                                         c["n_after_cell_calling"]) if "n_after_ddqc" in c else None
    row["pct_doublet_of_after_ddqc"] = rate(c["n_doublet"], c["n_after_ddqc"]) if "n_doublet" in c else None
    for st in STAGES:
        for m in ["nGenes", "nUMI", "pct_mt", "pct_ribo"]:
            for s, v in src.get("metrics", {}).get(st, {}).get(m, {}).items():
                row[f"{st}_{m}_{s}"] = v
    row["scrublet_threshold_found"] = scr.get("threshold_found", True if "score_threshold" in scr else None)
    row["scrublet_score_threshold"] = scr.get("score_threshold")
    for g in ["singlet", "doublet"]:
        row[f"scrublet_score_mean_{g}"] = scr.get(f"score_{g}", {}).get("mean")
        row[f"scrublet_score_median_{g}"] = scr.get(f"score_{g}", {}).get("median")
    row["scrublet_observed_doublet_rate"] = scr.get("observed_doublet_rate")
    row["scrublet_expected_doublet_rate"] = scr.get("expected_doublet_rate")
    row["scrublet_n_prin_comps_used"] = scr.get("n_prin_comps_used")
    for k in ["uberon_ids", "clustering_skipped", "n_clusters", "n_celltypes", "n_candidate_cell_types", "n_unknown_cells",
              "unknown_fraction", "n_marker_genes_tissue", "n_marker_genes_used", "candidate_cell_types"]:
        v = cma.get(k)
        row[f"cma_{k}"] = ";".join(v) if isinstance(v, list) else v
    f = rec.get("features", {})
    row["n_symbols"] = f.get("n_symbols")
    row["n_mito_genes"] = f.get("n_mito_genes")
    row["n_ribo_genes"] = f.get("n_ribo_genes")
    warn = rec.get("warnings", []) + (u.get("warnings", []) if u else [])
    row["n_warnings"] = len(warn)
    row["warnings"] = " | ".join(warn)[:1000]
    row["error_type"] = src.get("error_type", "")
    row["message"] = src.get("message", "")
    row["seed"] = src.get("seed")
    row["elapsed_sec"] = src.get("timing_sec", {}).get("total")
    return row


def git_commit():
    try:
        out = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10)
        dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--", "script/"],
                               capture_output=True, text=True, timeout=10).stdout.strip()
        return out.stdout.strip() + ("-dirty" if dirty else "")
    except Exception:
        return None


def aggregate(targets, issues, param_fp, input_fps, run_info):
    recs = []
    stale = []
    for gsm in targets.index:
        p = PER_GSM / f"{gsm}.json.gz"
        if not p.exists():
            continue
        rec = read_json_gz(p)
        if record_valid(rec, param_fp, input_fps[gsm]):
            recs.append(rec)
        else:
            stale.append(gsm)
    gsm_rows, cl_rows, sc_rows, failed = [], [], [], []
    for r in recs:
        for u in r["units"] or [None]:
            gsm_rows.append(flat_summary(r, u))
            src = u or r
            if src["status"] != "ok":
                failed.append({"GSM": r["GSM"], "sample": src.get("sample", r["GSM"]), "stage": src["stage"],
                               "error_type": src.get("error_type", ""), "message": src.get("message", "")})
                continue
            for x in u["clusters"]:
                cl_rows.append({"GSM": r["GSM"], "sample": u["sample"], **x})
            for x in u["cma_scores"]:
                sc_rows.append({"GSM": r["GSM"], "sample": u["sample"], **x})
    failed += [{"GSM": g, "sample": g, "stage": "metadata", "error_type": "MetadataConflict", "message": m}
               for g, m in issues.items()]
    cl_cols = ["GSM", "sample", "cluster", "n_cells", "fraction_of_final_cells", "assigned_cell_type", "assigned_CL_ID",
               "assigned_class", "assigned_q75_score", "label_candidate", "label_percentage", "top1_cell_type",
               "top1_q75_score", "top2_cell_type", "top2_q75_score", "score_margin", "n_markers_used",
               "top_contributing_markers"]
    sc_cols = ["GSM", "sample", "cluster", "candidate_cell_type", "CL_ID", "class", "q75_score", "mean_score",
               "fraction_cells_best", "rank", "n_markers_used", "top_markers"]
    tables = {
        "1_1_gsm_summary.tsv": pd.DataFrame(gsm_rows),
        "1_1_cluster_summary.tsv": pd.DataFrame(cl_rows, columns=cl_cols),
        "1_1_cma_scores.tsv.gz": pd.DataFrame(sc_rows, columns=sc_cols),
        "1_1_failed_gsm.tsv": pd.DataFrame(failed, columns=["GSM", "sample", "stage", "error_type", "message"]),
    }
    for name, df in tables.items():
        if "rank" in df:
            df["rank"] = df["rank"].astype("Int64")
        write_atomic(OUT_DIAG / name, lambda p, df=df, name=name: df.to_csv(
            p, sep="\t", index=False, compression="gzip" if name.endswith(".gz") else None))
    n_ok = sum(r["status"] == "ok" for r in recs)
    n_samples_ok = sum(x["status"] == "ok" for x in gsm_rows)
    manifest = {
        **run_info,
        "aggregated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "n_target_gsm": len(targets) + len(issues), "n_ok": n_ok,
        "n_partial": sum(r["status"] == "partial" for r in recs),
        "n_failed": sum(r["status"] == "failed" for r in recs) + len(issues),
        "n_samples": len(gsm_rows), "n_samples_ok": n_samples_ok, "n_samples_failed": len(failed) - len(issues),
        "n_split_gsm": sum(bool(r.get("replicate_split", {}).get("split")) for r in recs),
        "n_not_processed_or_stale": len(targets) - len(recs), "stale_records_ignored": stale[:100],
        "definitions": {
            "sample": "output unit: GSM, or GSM_k for replicate k of a GSM whose barcodes carry several library tags "
                      "(data/original/bfm_ddqc_doublet/<sample>/; one gsm_summary row per sample)",
            "replicate_split": PARAMS["replicate_split"],
            "gsm_status": "ok: every sample ok; partial: some samples failed; failed: all samples or the GSM input",
            "n_input": "all barcodes of the sample in the raw BFM (data/original/bfm/GSM/barcodes.tsv.gz; for a "
                       "replicate only the barcodes with its library tag)",
            "nUMI": "total raw count over features resolved to a gene symbol (s1_7_1 resolve_features)",
            "nGenes": "number of gene symbols (duplicates summed) with raw count > 0",
            "pct_mt": "100 * counts of DDQC mitochondrial genes / nUMI; NA if the GSM has no such gene",
            "pct_ribo": "100 * counts of DDQC ribosomal genes / nUMI; NA if the GSM has no such gene",
            "n_original_barcodes_ge1_count": "barcodes of the sample with nUMI >= 1 (n_input also counts the "
                                             "all-zero barcodes of the raw BFM)",
            "n_after_cell_calling": "raw matrices: EmptyDrops_CR called cells; otherwise = "
                                    "n_original_barcodes_ge1_count",
            "n_after_ddqc": "cells passing DDQC (= Scrublet input)",
            "n_after_scrublet": "Scrublet singlets (= n_final, the cells written to bfm_ddqc_doublet)",
            "n_class_<class>": "final cells per class of their cluster's cell type (class table "
                               f"{CLASS_TABLE.relative_to(REPO)}; Unknown = no label)",
            "raw_matrix": f"more than {RAW_MIN_LOW_UMI} barcodes with nUMI < 100 (n_low_umi_barcodes); only these "
                          "get cell calling",
            "cell_calling": PARAMS["cell_calling"]["method"] + "; called = OrdMag cells + EmptyDrops cells "
                            "(cell_calling_n_cells_ordmag + cell_calling_n_cells_emptydrops)",
            "initial_filter": "none (the former nUMI >= 100 filter was removed)",
            "stage_order": ["replicate_split", "cell_calling (raw matrices only)", "ddqc", "scrublet",
                            "clustering+cma"],
            "rate_denominators": {"pct_removed_cell_calling_of_original": "n_original_barcodes_ge1_count",
                                  "pct_removed_ddqc_of_after_cell_calling": "n_after_cell_calling",
                                  "pct_doublet_of_after_ddqc": "n_after_ddqc (= Scrublet input)"},
            "singlet_doublet_metrics": "computed on the raw counts of the cells given to Scrublet",
            "n_final": "n_singlet (no later filter)",
            "cma_score": PARAMS["cma"]["cell_score"] + "; q75_score = cluster 75th percentile of the cell scores; "
                         "not a calibrated probability; score_margin = top1 - top2 q75_score",
            "cma_scores_file": "all candidate cell types (>= min_n_marker markers) of every cluster",
            "label_candidate": "best type of the cell with the highest q75 (before the 10 % rule); label_percentage = "
                               "% of the cluster's cells whose best type is it",
            "tissue_union": "Mesoregion split on ';', stripped, each mapped by mesoregion_to_uberon; the tissues' "
                            "rows are pooled and ECs counts distinct resources over them (as R accordion())",
            "cluster": f"leiden cluster of the singlets (post-Scrublet clustering); '{UNCLUSTERED}' when the GSM has "
                       f"<= {MAX_CELLS_NO_PCA} singlets (no clustering / CMA, cell type Unknown)",
            "deviations_from_reference": [
                "CMA: R accordion() port without negative markers / the discordant-marker penalty (none in the "
                "selected tissues, asserted); a cluster q75 of exactly 0 counts as unknown (R: NA)",
                "no automatic Scrublet threshold -> all cells singlet (scanpy default; per user decision), "
                "scrublet_threshold_found False",
                "only HVG columns are scaled for clustering (per-gene operation, values identical)",
                "EmptyDrops_CR cell calling of raw matrices before DDQC (not in reference)",
                f"<= {MAX_CELLS_NO_PCA} singlets: Unknown without clustering (reference would fail at PCA)",
                "DDQC percent_mito_upper_bound removed (None = no cap; reference 10.0), per user decision"],
            "features_output": "one column: gene symbol after resolving and summing duplicates",
        },
        "resume": "a GSM is skipped when its per-GSM record has the same param and input fingerprints and, for each "
                  "ok sample, the four output files have the recorded size and mtime; failed / partial records with "
                  "the same fingerprints are skipped unless --retry-failed; --force recomputes the whole GSM "
                  "(all its samples); output dirs of the GSM not produced by the run are removed at commit",
    }
    write_atomic(OUT_DIAG / "1_1_run_manifest.json",
                 lambda p: p.write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8"))
    return n_ok, len(recs) - n_ok, len(targets) - len(recs)


def relabel_one(args):
    """Rewrite the class column of a GSM's cell_type.tsv.gz files and its record for a changed class table (cell
    types, clusters and CMA scores unchanged). Returns (GSM, {class change: n cells})."""
    gsm, classes, new_input_fp, info = args
    p = PER_GSM / f"{gsm}.json.gz"
    rec = read_json_gz(p)
    cls = lambda ct: UNKNOWN if ct == UNKNOWN else classes[ct]  # noqa: E731
    changed = {}
    for u in rec["units"]:
        if u["status"] != "ok":
            continue
        d = OUT_BFM / u["sample"]
        ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        new = ct["cell_type"].map(cls)
        for (a, b), n in pd.crosstab(ct["class"], new).stack().items():
            if a != b and n:
                changed[f"{a}->{b}"] = changed.get(f"{a}->{b}", 0) + int(n)
        ct["class"] = new
        tmp = d / ".cell_type.tsv.gz.relabel"
        with gz_open(tmp) as f:
            f.write(ct.to_csv(sep="\t", index=False, lineterminator="\n").encode("utf-8"))
        os.replace(tmp, d / "cell_type.tsv.gz")
        for r in u["clusters"]:
            r["assigned_class"] = cls(r["assigned_cell_type"])
        for r in u["cma_scores"]:
            r["class"] = classes[r["candidate_cell_type"]]
        u["cma"]["class_counts"] = {k: int((new == k).sum()) for k in CLASSES}
        u["outputs"]["files"] = file_stats(d)
        u["outputs"]["sha256"]["cell_type.tsv.gz"] = sha256_file(d / "cell_type.tsv.gz")
    rec["input_fingerprint"] = new_input_fp
    rec.setdefault("class_relabel", []).append({**info, "n_cells_changed": changed})

    def w(path):
        with gzip.open(path, "wt", encoding="utf-8") as f:
            json.dump(rec, f, separators=(",", ":"), default=str)
    write_atomic(p, w)
    return gsm, changed


def relabel_classes(old_table, targets, meta_rows, global_fp, param_fp, input_fps, workers):
    """--relabel-class: records valid under the previous class table get the current table's classes; records valid
    under neither table are left alone (they need a normal run)."""
    old_fp = {**global_fp, "class_table": sha256_file(old_table)}
    classes = load_class_table(load_cma_db())
    info = {"at": datetime.datetime.now().isoformat(timespec="seconds"), "old_class_table_sha256": old_fp["class_table"],
            "new_class_table_sha256": global_fp["class_table"]}
    todo, current, stale = [], 0, []
    for g in targets.index:
        p = PER_GSM / f"{g}.json.gz"
        if not p.exists():
            continue
        rec = read_json_gz(p)
        if record_valid(rec, param_fp, input_fps[g]):
            current += 1
        elif record_valid(rec, param_fp, input_fingerprint(g, meta_rows[g], old_fp)):
            todo.append(g)
        else:
            stale.append(g)
    print(f"class relabel: {len(todo)} GSMs to relabel, {current} already current, {len(stale)} valid under neither "
          f"table (left alone){': ' + ', '.join(stale[:10]) if stale else ''}", flush=True)
    total = {}
    with ProcessPoolExecutor(workers) as ex:
        for g, ch in ex.map(relabel_one, [(g, classes, input_fps[g], info) for g in todo], chunksize=8):
            for k, n in ch.items():
                total[k] = total.get(k, 0) + n
    print(f"cells whose class changed: {total or 'none'}", flush=True)
    return {**info, "n_gsm_relabelled": len(todo), "n_cells_changed": total}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=4, help="max GSMs processed in parallel (default 4)")
    ap.add_argument("--max-mem-gb", type=float,
                    default=round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1e9 * 0.5),
                    help="budget for the summed estimated peak RSS of running GSMs; a GSM above the budget runs "
                         "alone (default 50%% of physical RAM)")
    ap.add_argument("--threads", type=int, default=2, help="BLAS/OpenMP/numba threads per worker (default 2)")
    ap.add_argument("--gsm", nargs="+", help="process only these GSMs (must be DL_status == Target)")
    ap.add_argument("--force", action="store_true", help="recompute even if a valid result exists")
    ap.add_argument("--retry-failed", action="store_true", help="recompute GSMs recorded as failed")
    ap.add_argument("--dry-run", action="store_true", help="show what would run; write nothing")
    ap.add_argument("--tmp-dir", default=tempfile.gettempdir(),
                    help="scratch for the uncompressed STAR cell-calling input (default system temp)")
    ap.add_argument("--seed", type=int, default=0, help="base seed; per-GSM seed = sha256(seed:GSM)")
    ap.add_argument("--relabel-class", metavar="OLD_TABLE", type=Path,
                    help="the class table changed: rewrite only the class labels of the GSMs whose record is valid "
                         "under OLD_TABLE (a copy of the previous class table), then rebuild the summaries; no GSM is "
                         "recomputed")
    args = ap.parse_args()

    assert BFM.resolve() not in [OUT_BFM.resolve(), *OUT_BFM.resolve().parents], "output inside input BFM"
    targets, issues = load_targets()
    if args.gsm:
        unknown = [g for g in args.gsm if g not in targets.index and g not in issues]
        if unknown:
            raise SystemExit(f"not DL_status == Target in metadata: {unknown}")
    versions = {p: version(p) for p in PKGS}
    if not STAR_BIN.exists():
        raise SystemExit(f"STAR not found: {STAR_BIN}")
    versions["STAR"] = subprocess.run([str(STAR_BIN), "--version"], capture_output=True, text=True).stdout.strip()
    global_fp = {"cma_db": sha256_file(CMA_DB), "class_table": sha256_file(CLASS_TABLE), "qc_genes": sha256_file(QC_GENES),
                 "biomart": sha256_file(BIOMART_CACHE)}
    fp_params = json.loads(json.dumps(PARAMS, default=str))
    for (sec, key), v in FP_PINNED.items():
        fp_params[sec][key] = v
    param_fp = sha256_json({"params": fp_params, "versions": versions, "seed": args.seed, "seed_rule": SEED_RULE,
                           "threads": args.threads})
    meta_rows = {g: targets.loc[g].to_dict() for g in targets.index}
    input_fps = {g: input_fingerprint(g, meta_rows[g], global_fp) for g in targets.index}

    if args.relabel_class:
        if args.dry_run or args.gsm or args.force or args.retry_failed:
            raise SystemExit("--relabel-class runs alone (no --gsm / --force / --retry-failed / --dry-run)")
        relabel = relabel_classes(args.relabel_class, targets, meta_rows, global_fp, param_fp, input_fps,
                                  args.workers)
        run_info = {"relabelled_at": relabel["at"], "script": str(Path(__file__).resolve().relative_to(REPO)),
                    "script_sha256": sha256_file(__file__), "git_commit": git_commit(), "argv": sys.argv[1:],
                    "class_relabel": relabel, "parameters": PARAMS, "param_fingerprint": param_fp,
                    "inputs": {"metadata": str(META.relative_to(REPO)), "metadata_sha256": sha256_file(META),
                               "class_table": str(CLASS_TABLE.relative_to(REPO)), **global_fp}}
        old_manifest = OUT_DIAG / "1_1_run_manifest.json"
        if old_manifest.exists():  # keep the provenance of the run that computed the GSMs
            run_info["computed_by"] = json.loads(old_manifest.read_text(encoding="utf-8"))
            run_info["computed_by"].pop("computed_by", None)
        n_ok, n_failed, n_missing = aggregate(targets, issues, param_fp, input_fps, run_info)
        print(f"aggregated over all Target GSMs: ok {n_ok}, failed / partial {n_failed}, not processed {n_missing}")
        return

    selected = [g for g in (args.gsm or targets.index) if g in targets.index]
    todo, skipped = [], 0
    for g in selected:
        p = PER_GSM / f"{g}.json.gz"
        if not args.force and p.exists():
            rec = read_json_gz(p)
            if record_valid(rec, param_fp, input_fps[g]) and not (args.retry_failed and rec["status"] != "ok"):
                skipped += 1
                continue
        todo.append(g)
    est = {g: mem_estimate_gb(g) for g in todo}
    print(f"Target GSMs: {len(targets) + len(issues)} (metadata conflicts: {len(issues)}); selected {len(selected)}; "
          f"to run {len(todo)}; skip {skipped}; workers <= {args.workers} x threads {args.threads}; "
          f"memory budget {args.max_mem_gb:g} GB (estimated peak per GSM: max {max(est.values(), default=0):.1f}, "
          f"{sum(v > args.max_mem_gb for v in est.values())} above budget run alone)", flush=True)
    if args.dry_run:
        for g in todo[:20]:
            print(f"  would run {g} Mesoregion={targets.loc[g, 'Mesoregion']} est_mem={est[g]:.1f} GB")
        if len(todo) > 20:
            print(f"  ... and {len(todo) - 20} more")
        return

    OUT_BFM.mkdir(parents=True, exist_ok=True)
    PER_GSM.mkdir(parents=True, exist_ok=True)
    for stale in OUT_BFM.glob(".tmp_*"):
        shutil.rmtree(stale, ignore_errors=True)
    ctx = {"seed": args.seed, "param_fp": param_fp, "input_fp": input_fps, "tmp_root": args.tmp_dir}
    run_info = {"started_at": datetime.datetime.now().isoformat(timespec="seconds"),
                "script": str(Path(__file__).resolve().relative_to(REPO)), "script_sha256": sha256_file(__file__),
                "git_commit": git_commit(), "python": platform.python_version(), "package_versions": versions,
                "argv": sys.argv[1:], "base_seed": args.seed, "seed_rule": SEED_RULE,
                "workers": args.workers, "threads_per_worker": args.threads,
                "scheduling": {"max_mem_gb": args.max_mem_gb, "mem_estimate": f"{MEM_BASE_GB} GB + "
                               f"{MEM_BYTES_PER_NNZ} B x nnz(matrix.mtx.gz header)", "order": "smallest estimate first; "
                               "start a GSM while the summed estimates fit the budget (one GSM always runs); "
                               "does not affect results"},
                "parameters": PARAMS,
                "param_fingerprint": param_fp,
                "param_fingerprint_pinned": {f"{a}.{b}": v for (a, b), v in FP_PINNED.items()},
                "star_bin": str(STAR_BIN), "raw_min_low_umi": RAW_MIN_LOW_UMI,
                "max_cells_no_pca": MAX_CELLS_NO_PCA,
                "inputs": {"metadata": str(META.relative_to(REPO)), "metadata_sha256": sha256_file(META),
                           "metadata_filter": "DL_status == Target", "bfm": str(BFM.relative_to(REPO)),
                           "cma_db": str(CMA_DB), "cma_version": CMA_VERSION,
                           "class_table": str(CLASS_TABLE.relative_to(REPO)), **global_fp}}

    from tqdm import tqdm
    n = {"ok": 0, "failed": 0}
    queue = sorted(todo, key=lambda g: (est[g], g))  # smallest first, so most GSMs finish early
    running, used, broken = {}, 0.0, None
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn"),
                             initializer=init_worker, initargs=(args.threads,)) as ex:
        bar = tqdm(total=len(todo), unit="GSM", dynamic_ncols=True)
        bar.set_postfix(ok=0, failed=0, skipped=skipped)
        while (queue or running) and broken is None:
            i = 0
            while i < len(queue) and len(running) < args.workers:
                g = queue[i]
                if running and used + est[g] > args.max_mem_gb:
                    i += 1
                    continue
                running[ex.submit(safe, (g, targets.loc[g, "Mesoregion"], ctx))] = g
                used += est[g]
                queue.pop(i)
            done, _ = wait(running, return_when=FIRST_COMPLETED)
            for fut in done:
                g = running.pop(fut)
                used -= est[g]
                try:
                    gsm, status, msg = fut.result()
                except BrokenProcessPool as e:
                    broken = e
                    continue
                n["ok" if status == "ok" else "failed"] += 1
                if status != "ok":
                    bar.write(f"{status.upper()} {gsm}: {msg}")
                bar.update()
                bar.set_postfix(ok=n["ok"], failed=n["failed"], skipped=skipped, mem_gb=round(used))
        bar.close()
        if broken is not None:
            for fut in running:
                fut.cancel()
    n_ok, n_failed, n_missing = aggregate(targets, issues, param_fp, input_fps, run_info)
    print(f"this run: ok {n['ok']}, failed {n['failed']}, skipped {skipped}; "
          f"aggregated over all Target GSMs: ok {n_ok}, failed / partial {n_failed}, not processed {n_missing}")
    if broken is not None:
        raise SystemExit(f"a worker process died ({broken}); most likely out of memory. Finished GSMs are kept; "
                         f"rerun with a lower --max-mem-gb / --workers to resume")


if __name__ == "__main__":
    main()
