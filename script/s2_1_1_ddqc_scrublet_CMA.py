"""GSM-wise cell calling (raw matrices) -> initial filter -> DDQC -> Scrublet -> clustering + CellMarkerAccordion (CMA),
DL_status == "Target" only.

Per GSM (one sparse matrix in memory at a time; GSM-level parallelism with --workers, capped by --max-mem-gb on
the summed per-GSM peak-memory estimate from the matrix nnz):
  0. features -> mouse gene symbols exactly as in s1_7_1 (resolve_features: non Gene Expression / spike-in / unnamed
     features dropped, Ensembl-only IDs converted with the BioMart cache); a symbol without an exact match in the
     reference gene set (DDQC mito/ribo list + CMA mouse markers) is matched case-insensitively as in s1_7_2;
     features sharing a symbol are summed (as CDP_fun.extract_gene_symbols)
  0b. cell calling, only for raw (not cell-called) matrices = more than RAW_MIN_LOW_UMI barcodes with nUMI < 100:
     STAR soloCellFiltering EmptyDrops_CR (CellRanger 3 defaults) on the symbol-collapsed counts of the barcodes with
     nUMI > 0; already cell-called matrices are left untouched. No EmptyDrops test possible (fewer barcodes than the
     ambient window) or several barcode suffixes (merged libraries) -> GSM failed
  1. initial filter as in s1_7_2: keep barcodes with nUMI (total count over the kept features) >= 100
  2. DDQC as in ../cell-io-CountDataProcessor/script/s1_srx_to_h5ad.py: normalize_total(1e4) -> log1p -> HVG(2000)
     -> scale(max 10) -> PCA(arpack) -> neighbors(10) -> leiden, then ddqc_scanpy(method="mad", threshold=2.0, all four
     metrics n_counts / n_genes / percent_mito / percent_ribo; no percent_mito cap, reference 10%); mito / ribo genes from
     tools/ddqc/qc_gene_list_id1.csv (TaxID 10090)
  3. Scrublet (sc.pp.scrublet, n_prin_comps=30, retried with a smaller n_prin_comps on the PCA-size error as in the
     reference) on the raw counts of DDQC-passed cells; no automatic threshold or any other error -> GSM failed
     (the reference fallback "all cells singlet" is NOT used)
  4. singlets re-clustered with the same recipe (<= MAX_CELLS_NO_PCA singlets: PCA with 50 components impossible, no
     clustering / CMA, every barcode cluster "unclustered", cell type "Unknown"); CMA cluster scores with the reference formula of
     cma_post.perform_cellmarkeraccordion_annotation: per cluster and candidate cell type, mean over cells of the scaled
     expression of each positive marker, averaged with weight ECs_global * SPs_global
Only the HVG / marker-gene columns are scaled (scaling is per gene, so values equal the reference's full-matrix scale).

Deliberate differences from the reference (also written to the run manifest):
  - markers are taken from the Uberon tissue(s) of the GSM's Mesoregion (MESOREGION_TO_UBERON, ";" = union) and
    deduplicated by (CL_celltype, marker); the reference loop counts a marker once per database row
  - a candidate with no marker gene in the GSM gets score NA (reference: 0.0, still eligible to win)
  - a cluster whose best score is NA or <= 0 is labelled "Unknown" (reference: always the arg-max)

Outputs (paths relative to the repository):
  data/original/bfm_ddqc_doublet/GSM/{barcodes,features,matrix}.*.gz - raw integer counts, symbols x final barcodes;
      features.tsv.gz has one column (gene symbol); barcodes in the original order
  data/original/bfm_ddqc_doublet/GSM/cell_type.tsv.gz - barcode, cluster, cell_type, CL_ID (barcodes.tsv.gz order)
  data/processed/s2_ddqc_scrublet_CMA/1_1_per_gsm/GSM.json.gz - per-GSM audit record (also the resume checkpoint)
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
CMA_DB = CDP / f"tools/cellmarkeraccordion/v{CMA_VERSION}/light_mouse_healthy.csv"
OUT_BFM = REPO / "data/original/bfm_ddqc_doublet"
STAR_BIN = Path("/data01/iharuto/miniconda3/envs/star2711b/bin/STAR")
RAW_MIN_LOW_UMI = 1000  # observed: cell-called GSMs have <= 1,000 barcodes with nUMI < 100, raw ones > 100,000
MAX_CELLS_NO_PCA = 50   # arpack PCA needs n_comps (50) < n_cells
UNCLUSTERED = "unclustered"
OUT_DIAG = REPO / "data/processed/s2_ddqc_scrublet_CMA"
PER_GSM = OUT_DIAG / "1_1_per_gsm"
TAXID = 10090
MESOREGION_TO_UBERON = {"Cortex": ["UBERON:0000956"],        # cerebral cortex
                        "Hippocampus": ["UBERON:0002421"]}   # hippocampal formation
UNKNOWN = "Unknown"
STAGES = ["input", "after_cell_calling", "after_gene_filter", "ddqc_pass", "ddqc_fail", "singlet", "doublet", "final"]
OUT_FILES = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz", "cell_type.tsv.gz"]

PARAMS = {
    "cell_calling": {"applies_to": f"raw matrices: > {RAW_MIN_LOW_UMI} barcodes with nUMI < 100",
                     "method": "STAR --runMode soloCellFiltering --soloCellFilter EmptyDrops_CR",
                     "emptydrops_cr_params": "STAR hardcoded: nExpectedCells 3000, maxPercentile 0.99, maxMinRatio 10, "
                                             "indMin 45000, indMax 90000, umiMin 500, umiMinFracMedian 0.01, "
                                             "candMaxN 20000, FDR 0.01, simN 10000",
                     "input": "symbol-collapsed raw counts of the barcodes with nUMI > 0",
                     "rng_seed": "per-GSM seed (--runRNGseed)",
                     "no_emptydrops_test": "GSM failed (STAR falls back to the OrdMag cutoff only)",
                     "multiple_barcode_suffixes": "GSM failed (per-library cell calling not implemented)"},
    "initial_filter": {"metric": "nUMI", "keep": "nUMI >= 100", "min_total_counts": 100},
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
                 "no_threshold": "GSM failed"},
    "cma": {"database": f"v{CMA_VERSION}/light_mouse_healthy.csv", "marker_type": "positive",
            "mesoregion_to_uberon": MESOREGION_TO_UBERON, "dedup_key": ["CL_celltype", "marker"],
            "weight": "ECs_global * SPs_global (first row per CL_celltype x marker)",
            "expression": "cluster mean of scaled (max 10) log-normalized expression of singlets",
            "score": "sum(weight * expression) / sum(weight) over markers present in the GSM",
            "marker_present": "symbol with count > 0 in a barcode passing the initial filter",
            "no_marker_present": "score NA, not eligible", "zero_total_weight": "score 0.0 (reference)",
            "tie_break": "database order of CL_celltype",
            "unknown_rule": "top1 score NA or <= 0 -> Unknown", "top_contributing_markers": 5,
            "few_cells": f"<= {MAX_CELLS_NO_PCA} singlets: no clustering / CMA, cluster '{UNCLUSTERED}', Unknown"},
    "histogram": {"scrublet_score_edges": "linspace(0, 1, 41), clipped", "log10_1p_edges": "linspace(0, 6, 49)",
                  "pct_mt_edges": "linspace(0, 100, 51)", "pct_ribo_edges": "linspace(0, 100, 51)"},
}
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
    db = pd.read_csv(CMA_DB, dtype={"CL_celltype": str, "marker": str})
    _W.update(sc=sc, ens2sym=load_biomart(), mito=mito, ribo=ribo, db=db,
              reference=set(mito) | set(ribo) | set(db["marker"].dropna()))


def marker_table(uberons):
    db = _W["db"]
    m = db[db["Uberon_ID"].isin(uberons) & (db["marker_type"] == "positive")]
    n_rows = len(m)
    m = m.drop_duplicates(["CL_celltype", "marker"]).copy()
    m["weight"] = m["ECs_global"] * m["SPs_global"]
    return m[["CL_celltype", "CL_ID", "marker", "ECs_global", "SPs_global", "weight"]].reset_index(drop=True), n_rows


def cluster_cells(X, var_names, seed, marker_genes=()):
    """Reference recipe on raw counts X (cells x genes). Returns leiden labels and scaled marker expression."""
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
    scaled = None
    if len(marker_genes):
        mk = a[:, list(marker_genes)].copy()
        sc.pp.scale(mk, max_value=10)
        scaled = np.asarray(mk.X.toarray() if scipy.sparse.issparse(mk.X) else mk.X, dtype=np.float64)
    return labels, int(hv.n_vars), scaled


def cma_scores(labels, scaled, present_genes, markers):
    """Reference CMA score per cluster x candidate; also marker counts and top contributions."""
    gidx = {g: i for i, g in enumerate(present_genes)}
    clusters = sorted(set(labels), key=lambda c: (int(c) if c.isdigit() else 10 ** 9, c))
    ct_order = list(dict.fromkeys(markers["CL_celltype"]))
    rows, csum = [], []
    for cl in clusters:
        mean = scaled[labels == cl].mean(axis=0) if scaled is not None and scaled.shape[1] else np.array([])
        cand = []
        for order, ct in enumerate(ct_order):
            m = markers[markers["CL_celltype"] == ct]
            present = m[m["marker"].isin(gidx)]
            r = {"cluster": cl, "candidate_cell_type": ct, "CL_ID": m["CL_ID"].iat[0], "order": order,
                 "n_markers_available": len(m), "n_markers_matched": len(present), "score": None,
                 "top_markers": ""}
            if len(present):
                w = present["weight"].to_numpy(float)
                e = mean[[gidx[g] for g in present["marker"]]]
                tw = w.sum()
                if tw > 0:
                    contrib = w * e / tw
                    r["score"] = float(contrib.sum())
                    top = np.argsort(-contrib, kind="stable")[:5]
                    r["top_markers"] = ",".join(f"{present['marker'].iat[i]}:{contrib[i]:.3g}" for i in top)
                else:
                    r["score"] = 0.0
            cand.append(r)
        scored = sorted([r for r in cand if r["score"] is not None], key=lambda r: (-r["score"], r["order"]))
        for k, r in enumerate(scored, 1):
            r["rank"] = k
        for r in cand:
            r.setdefault("rank", None)
            r.pop("order")
        rows.extend(cand)
        t1 = scored[0] if scored else None
        t2 = scored[1] if len(scored) > 1 else None
        assigned = t1["candidate_cell_type"] if t1 and t1["score"] > 0 else UNKNOWN
        csum.append({"cluster": cl, "n_cells": int((labels == cl).sum()), "assigned_cell_type": assigned,
                     "assigned_CL_ID": t1["CL_ID"] if assigned != UNKNOWN else "NA",
                     "top1_cell_type": t1["candidate_cell_type"] if t1 else None,
                     "top1_score": t1["score"] if t1 else None,
                     "top2_cell_type": t2["candidate_cell_type"] if t2 else None,
                     "top2_score": t2["score"] if t2 else None,
                     "score_margin": t1["score"] - t2["score"] if t2 else None,
                     "n_markers_available": t1["n_markers_available"] if t1 else None,
                     "n_markers_matched": t1["n_markers_matched"] if t1 else None,
                     "top_contributing_markers": t1["top_markers"] if t1 else ""})
    return csum, rows


@contextlib.contextmanager
def gz_open(path):
    """Deterministic gzip (no file name / mtime in the header) so identical results give identical files.
    Level 6 (gzip's own default): same size as 9 here but ~4x faster to write."""
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as f:
        yield f


def write_outputs(tmp, counts, symbols, barcodes, labels, cell_types, cl_ids):
    tmp.mkdir(parents=True)
    ct = pd.DataFrame({"barcode": barcodes, "cluster": labels, "cell_type": cell_types, "CL_ID": cl_ids})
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
        "cell_type_columns": list(ct.columns[:3]) == ["barcode", "cluster", "cell_type"],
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
        if not (m_simple and m_add):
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
            "n_cells_emptydrops": int(m_add.group(1)), "n_cells_called": len(idx),
            "called_nUMI_min": float(n_umi[idx].min()) if len(idx) else None}
    if info["n_cells_ordmag"] + info["n_cells_emptydrops"] != len(idx):
        raise RuntimeError(f"cell calling: STAR log counts {info} disagree with {len(idx)} called barcodes")
    return idx, info


def process(gsm, meso, ctx):
    t_start = time.time()
    seed = gsm_seed(ctx["seed"], gsm)
    rec = {"GSM": gsm, "Mesoregion": meso, "status": "running", "stage": "input", "seed": seed,
           "param_fingerprint": ctx["param_fp"], "input_fingerprint": ctx["input_fp"][gsm],
           "stage_order": ["cell_calling(EmptyDrops_CR, raw matrices only)", "initial_filter(nUMI>=100)", "ddqc",
                           "scrublet", "clustering+cma"],
           "warnings": [], "timing_sec": {}, "counts": {}, "metrics": {}, "histograms": {}}
    final_dir, tmp = OUT_BFM / gsm, OUT_BFM / f".tmp_{gsm}_{os.getpid()}"
    shutil.rmtree(tmp, ignore_errors=True)
    t = time.time()

    def lap(name):
        nonlocal t
        rec["timing_sec"][name] = round(time.time() - t, 2)
        t = time.time()

    try:
        with warnings.catch_warnings(record=True) as wlist, contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("always")
            warnings.filterwarnings("ignore", category=FutureWarning)
            warnings.filterwarnings("ignore", category=DeprecationWarning)
            run(gsm, meso, seed, rec, tmp, lap, ctx["tmp_root"])
        rec["warnings"] += sorted({f"{w.category.__name__}: {w.message}" for w in wlist})[:50]
        rec["stage"] = "commit"
        old = OUT_BFM / f".old_{gsm}_{os.getpid()}"
        if final_dir.exists():
            os.rename(final_dir, old)
        os.rename(tmp, final_dir)
        shutil.rmtree(old, ignore_errors=True)
        rec["outputs"] = {"dir": str(final_dir.relative_to(REPO)), "files": file_stats(final_dir),
                          "sha256": {f: sha256_file(final_dir / f) for f in OUT_FILES}}
        rec["status"] = "ok"
        rec["stage"] = "done"
    except Exception as e:
        shutil.rmtree(tmp, ignore_errors=True)
        shutil.rmtree(final_dir, ignore_errors=True)  # never leave an output that disagrees with the record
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
    return gsm, rec["status"], rec.get("message")


def run(gsm, meso, seed, rec, tmp, lap, tmp_root):
    # ---- input
    if meso is None or not str(meso).strip():
        raise ValueError("Mesoregion missing")
    regions = [r.strip() for r in str(meso).split(";") if r.strip()]
    unmapped = [r for r in regions if r not in MESOREGION_TO_UBERON]
    if unmapped:
        raise ValueError(f"no CMA tissue defined for Mesoregion {unmapped}")
    uberons = sorted({u for r in regions for u in MESOREGION_TO_UBERON[r]})
    markers, n_marker_rows = marker_table(uberons)
    if markers.empty:
        raise ValueError(f"no positive CMA markers for {uberons}")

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
    X = counts.T.tocsr()  # barcodes x genes
    rec["features"] = {**{k: int(v) for k, v in fstats.items()}, "n_case_insensitive_mapped": n_case,
                       "n_symbols": len(uniq)}

    mt_idx = np.flatnonzero(np.isin(uniq, list(_W["mito"])))
    ribo_idx = np.flatnonzero(np.isin(uniq, list(_W["ribo"])))
    n_umi = np.asarray(X.sum(axis=1)).ravel().astype(float)
    n_genes = X.getnnz(axis=1).astype(float)
    def pct(idx):
        with np.errstate(divide="ignore", invalid="ignore"):
            return (100 * np.asarray(X[:, idx].sum(axis=1)).ravel() / n_umi if len(idx)
                    else np.full(n_bc, np.nan))
    pct_mt, pct_ribo = pct(mt_idx), pct(ribo_idx)
    if not len(mt_idx):
        rec["warnings"].append("no mitochondrial gene in features: pct_mt = NA, DDQC mito metric inactive")
    if not len(ribo_idx):
        rec["warnings"].append("no ribosomal gene in features: pct_ribo = NA, DDQC ribo metric inactive")
    rec["features"].update(n_mito_genes=len(mt_idx), n_ribo_genes=len(ribo_idx))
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
    c.update(n_input=n_bc, n_low_umi_barcodes=n_low)
    rec["cell_calling"] = {"raw_matrix": bool(is_raw), "applied": bool(is_raw)}
    if is_raw:
        suffixes = {re.sub(r"^[ACGTN]+", "", b) for b in barcodes}
        if len(suffixes) > 1:
            raise ValueError(f"raw matrix with {len(suffixes)} barcode suffixes (merged libraries); per-library cell "
                             "calling not implemented")
        idx_cc, info = call_cells(counts, barcodes, n_umi, seed, tmp_root)
        rec["cell_calling"].update(info)
        lap("cell_calling")
    else:
        idx_cc = all_idx
    c["n_after_cell_calling"] = len(idx_cc)
    stage("after_cell_calling", idx_cc)
    hists("after_cell_calling", idx_cc)

    # ---- 1. initial filter
    rec["stage"] = "initial_filter"
    idx_gf = idx_cc[n_umi[idx_cc] >= PARAMS["initial_filter"]["min_total_counts"]]
    stage("after_gene_filter", idx_gf)
    hists("after_gene_filter", idx_gf)
    c["n_after_gene_filter"] = len(idx_gf)
    if len(idx_gf) < 3:
        raise ValueError(f"only {len(idx_gf)} barcodes pass the initial filter")
    Xgf = X[idx_gf]
    gene_nz = np.flatnonzero(Xgf.getnnz(axis=0) > 0)
    proc_genes = uniq[gene_nz]

    # ---- 2. DDQC
    rec["stage"] = "ddqc_clustering"
    import anndata as ad
    from ddqc_scanpy import ddqc_scanpy
    sc = _W["sc"]
    labels_qc, _, _ = cluster_cells(Xgf[:, gene_nz], proc_genes, seed)
    rec["stage"] = "ddqc"
    a = ad.AnnData(Xgf[:, gene_nz].astype(np.float32), obs=pd.DataFrame(index=barcodes[idx_gf]),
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
    idx_dd, idx_ddf = idx_gf[passed], idx_gf[~passed]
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
    if "threshold" not in uns:
        raise RuntimeError("Scrublet could not determine an automatic doublet-score threshold")
    score = s.obs["doublet_score"].to_numpy(float)
    is_dbl = s.obs["predicted_doublet"].to_numpy(bool)
    sim = np.asarray(uns["doublet_scores_sim"], dtype=float)
    del s
    idx_s, idx_d = idx_dd[~is_dbl], idx_dd[is_dbl]
    stage("singlet", idx_s)
    stage("doublet", idx_d)
    c.update(n_scrublet_input=len(idx_dd), n_singlet=len(idx_s), n_doublet=len(idx_d))
    rec["scrublet"] = {
        "n_prin_comps_used": n_pc, "score_threshold": float(uns["threshold"]),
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

    # ---- 4. clustering + CMA
    rec["stage"] = "cma_clustering"
    proc_set = set(proc_genes)
    present = [g for g in dict.fromkeys(markers["marker"]) if g in proc_set]
    skipped = len(idx_s) <= MAX_CELLS_NO_PCA
    if skipped:
        rec["warnings"].append(f"{len(idx_s)} singlets <= {MAX_CELLS_NO_PCA}: no clustering / CMA, all Unknown")
        labels, n_hvg = np.full(len(idx_s), UNCLUSTERED, dtype=object), None
        csum = [{"cluster": UNCLUSTERED, "n_cells": len(idx_s), "assigned_cell_type": UNKNOWN, "assigned_CL_ID": "NA",
                 "top1_cell_type": None, "top1_score": None, "top2_cell_type": None, "top2_score": None,
                 "score_margin": None, "n_markers_available": None, "n_markers_matched": None,
                 "top_contributing_markers": ""}]
        scores = []
    else:
        labels, n_hvg, scaled = cluster_cells(X[idx_s][:, gene_nz], proc_genes, seed, present)
        rec["stage"] = "cma"
        csum, scores = cma_scores(labels, scaled, present, markers)
        del scaled
    ct_map = {r["cluster"]: (r["assigned_cell_type"], r["assigned_CL_ID"]) for r in csum}
    cell_types = np.array([ct_map[l][0] for l in labels], dtype=object)
    cl_ids = np.array([ct_map[l][1] for l in labels], dtype=object)
    for r in csum:
        r["fraction_of_final_cells"] = r["n_cells"] / len(idx_s)
    stage("final", idx_s)
    hists("final", idx_s)
    c["n_final"] = len(idx_s)
    rec["metrics"] = metrics
    n_unknown = int((cell_types == UNKNOWN).sum())
    rec["cma"] = {"uberon_ids": uberons, "regions": regions, "database": PARAMS["cma"]["database"],
                  "n_marker_rows_before_dedup": n_marker_rows, "n_marker_rows": len(markers),
                  "n_candidate_cell_types": int(markers["CL_celltype"].nunique()),
                  "n_marker_genes_db": int(markers["marker"].nunique()), "n_marker_genes_matched": len(present),
                  "marker_gene_coverage": len(present) / markers["marker"].nunique(),
                  "n_hvg": n_hvg, "n_clusters": 0 if skipped else len(csum), "clustering_skipped": skipped,
                  "n_celltypes": len({r["assigned_cell_type"] for r in csum} - {UNKNOWN}),
                  "n_unknown_cells": n_unknown, "unknown_fraction": n_unknown / len(idx_s)}
    rec["clusters"] = csum
    rec["cma_scores"] = scores
    lap("cma")

    # ---- outputs
    rec["stage"] = "write"
    out_counts = counts[:, idx_s].tocsr()
    write_outputs(tmp, out_counts, uniq, barcodes[idx_s], labels, cell_types, cl_ids)
    rec["output_checks"] = verify_outputs(tmp, out_counts, barcodes[idx_s])
    assert c["n_input"] >= c["n_after_cell_calling"] >= c["n_after_gene_filter"] >= c["n_after_ddqc"] >= c["n_final"]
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
    return rows, issues


def record_valid(rec, param_fp, input_fp):
    if rec.get("param_fingerprint") != param_fp or rec.get("input_fingerprint") != input_fp:
        return False
    if rec.get("status") == "ok":
        d = OUT_BFM / rec["GSM"]
        if not all((d / f).exists() for f in OUT_FILES):
            return False
        return file_stats(d) == rec["outputs"]["files"]
    return rec.get("status") == "failed"


def flat_summary(rec):
    c, cma, scr = rec.get("counts", {}), rec.get("cma", {}), rec.get("scrublet", {})
    row = {"GSM": rec["GSM"], "Mesoregion": rec["Mesoregion"], "status": rec["status"],
           "failed_stage": rec["stage"] if rec["status"] != "ok" else ""}
    cc = rec.get("cell_calling", {})
    row["raw_matrix"] = cc.get("raw_matrix")
    for k in ["n_input", "n_low_umi_barcodes", "n_after_cell_calling", "n_after_gene_filter", "n_after_ddqc",
              "n_singlet", "n_doublet", "n_final"]:
        row[k] = c.get(k)
    for k in ["n_cells_ordmag", "n_cells_emptydrops", "ordmag_nUMI_min", "called_nUMI_min"]:
        row[f"cell_calling_{k}"] = cc.get(k)
    row["pct_removed_cell_calling_of_input"] = rate(c["n_input"] - c["n_after_cell_calling"],
                                                    c["n_input"]) if "n_after_cell_calling" in c else None
    row["pct_removed_gene_filter_of_after_cell_calling"] = rate(
        c["n_after_cell_calling"] - c["n_after_gene_filter"],
        c["n_after_cell_calling"]) if "n_after_gene_filter" in c else None
    row["pct_removed_ddqc_of_after_gene_filter"] = rate(c["n_after_gene_filter"] - c["n_after_ddqc"],
                                                        c["n_after_gene_filter"]) if "n_after_ddqc" in c else None
    row["pct_doublet_of_after_ddqc"] = rate(c["n_doublet"], c["n_after_ddqc"]) if "n_doublet" in c else None
    for st in STAGES:
        for m in ["nGenes", "nUMI", "pct_mt", "pct_ribo"]:
            for s, v in rec.get("metrics", {}).get(st, {}).get(m, {}).items():
                row[f"{st}_{m}_{s}"] = v
    row["scrublet_score_threshold"] = scr.get("score_threshold")
    for g in ["singlet", "doublet"]:
        row[f"scrublet_score_mean_{g}"] = scr.get(f"score_{g}", {}).get("mean")
        row[f"scrublet_score_median_{g}"] = scr.get(f"score_{g}", {}).get("median")
    row["scrublet_observed_doublet_rate"] = scr.get("observed_doublet_rate")
    row["scrublet_expected_doublet_rate"] = scr.get("expected_doublet_rate")
    row["scrublet_n_prin_comps_used"] = scr.get("n_prin_comps_used")
    for k in ["uberon_ids", "clustering_skipped", "n_clusters", "n_celltypes", "n_candidate_cell_types", "n_unknown_cells",
              "unknown_fraction", "n_marker_genes_db", "n_marker_genes_matched", "marker_gene_coverage"]:
        v = cma.get(k)
        row[f"cma_{k}"] = ";".join(v) if isinstance(v, list) else v
    f = rec.get("features", {})
    row["n_symbols"] = f.get("n_symbols")
    row["n_mito_genes"] = f.get("n_mito_genes")
    row["n_ribo_genes"] = f.get("n_ribo_genes")
    row["n_warnings"] = len(rec.get("warnings", []))
    row["warnings"] = " | ".join(rec.get("warnings", []))[:1000]
    row["error_type"] = rec.get("error_type", "")
    row["message"] = rec.get("message", "")
    row["seed"] = rec.get("seed")
    row["elapsed_sec"] = rec.get("timing_sec", {}).get("total")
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
    gsm_rows = [flat_summary(r) for r in recs]
    cl_rows, sc_rows = [], []
    for r in recs:
        if r["status"] != "ok":
            continue
        for x in r["clusters"]:
            cl_rows.append({"GSM": r["GSM"], **x})
        for x in r["cma_scores"]:
            sc_rows.append({"GSM": r["GSM"], **x})
    failed = [{"GSM": r["GSM"], "stage": r["stage"], "error_type": r.get("error_type", ""),
               "message": r.get("message", "")} for r in recs if r["status"] != "ok"]
    failed += [{"GSM": g, "stage": "metadata", "error_type": "MetadataConflict", "message": m}
               for g, m in issues.items()]
    cl_cols = ["GSM", "cluster", "n_cells", "fraction_of_final_cells", "assigned_cell_type", "assigned_CL_ID",
               "top1_cell_type", "top1_score", "top2_cell_type", "top2_score", "score_margin",
               "n_markers_available", "n_markers_matched", "top_contributing_markers"]
    sc_cols = ["GSM", "cluster", "candidate_cell_type", "CL_ID", "score", "rank", "n_markers_available",
               "n_markers_matched", "top_markers"]
    tables = {
        "1_1_gsm_summary.tsv": pd.DataFrame(gsm_rows),
        "1_1_cluster_summary.tsv": pd.DataFrame(cl_rows, columns=cl_cols),
        "1_1_cma_scores.tsv.gz": pd.DataFrame(sc_rows, columns=sc_cols),
        "1_1_failed_gsm.tsv": pd.DataFrame(failed, columns=["GSM", "stage", "error_type", "message"]),
    }
    for name, df in tables.items():
        if "rank" in df:
            df["rank"] = df["rank"].astype("Int64")
        write_atomic(OUT_DIAG / name, lambda p, df=df, name=name: df.to_csv(
            p, sep="\t", index=False, compression="gzip" if name.endswith(".gz") else None))
    n_ok = sum(r["status"] == "ok" for r in recs)
    manifest = {
        **run_info,
        "aggregated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "n_target_gsm": len(targets) + len(issues), "n_ok": n_ok, "n_failed": len(failed),
        "n_not_processed_or_stale": len(targets) - len(recs), "stale_records_ignored": stale[:100],
        "definitions": {
            "n_input": "all barcodes of the raw BFM (data/original/bfm/GSM/barcodes.tsv.gz)",
            "nUMI": "total raw count over features resolved to a gene symbol (s1_7_1 resolve_features)",
            "nGenes": "number of gene symbols (duplicates summed) with raw count > 0",
            "pct_mt": "100 * counts of DDQC mitochondrial genes / nUMI; NA if the GSM has no such gene",
            "pct_ribo": "100 * counts of DDQC ribosomal genes / nUMI; NA if the GSM has no such gene",
            "raw_matrix": f"more than {RAW_MIN_LOW_UMI} barcodes with nUMI < 100 (n_low_umi_barcodes); only these "
                          "get cell calling, n_after_cell_calling = n_input otherwise",
            "cell_calling": PARAMS["cell_calling"]["method"] + "; called = OrdMag cells + EmptyDrops cells "
                            "(cell_calling_n_cells_ordmag + cell_calling_n_cells_emptydrops)",
            "initial_filter": "keep nUMI >= 100 (s1_7_2 definition, per user decision; not nGenes), applied to the "
                              "called cells",
            "stage_order": ["cell_calling (raw matrices only)", "initial_filter", "ddqc", "scrublet",
                            "clustering+cma"],
            "rate_denominators": {"pct_removed_cell_calling_of_input": "n_input",
                                  "pct_removed_gene_filter_of_after_cell_calling": "n_after_cell_calling",
                                  "pct_removed_ddqc_of_after_gene_filter": "n_after_gene_filter",
                                  "pct_doublet_of_after_ddqc": "n_after_ddqc (= Scrublet input)"},
            "singlet_doublet_metrics": "computed on the raw counts of the cells given to Scrublet",
            "n_final": "n_singlet (no later filter)",
            "cma_score": PARAMS["cma"]["score"] + "; " + PARAMS["cma"]["expression"]
                         + "; not a calibrated probability; score_margin = top1 - top2 score",
            "cma_scores_file": "all candidates of every cluster (no top_k truncation)",
            "tissue_union": "Mesoregion split on ';', stripped, each mapped by mesoregion_to_uberon, union of Uberon "
                            "IDs; markers deduplicated by (CL_celltype, marker) so a marker counts once",
            "cluster": f"leiden cluster of the singlets (post-Scrublet clustering); '{UNCLUSTERED}' when the GSM has "
                       f"<= {MAX_CELLS_NO_PCA} singlets (no clustering / CMA, cell type Unknown)",
            "deviations_from_reference": [
                "markers deduplicated by (CL_celltype, marker); reference counts duplicate database rows separately",
                "candidates without matched markers get score NA instead of 0.0 and cannot win",
                "clusters with top1 score NA or <= 0 are Unknown instead of the arg-max",
                "no 'all singlet' fallback when Scrublet fails; the GSM is failed",
                "only HVG / marker columns are scaled (per-gene operation, values identical)",
                "initial nUMI >= 100 filter before DDQC (not in reference)",
                "EmptyDrops_CR cell calling of raw matrices before the initial filter (not in reference)",
                f"<= {MAX_CELLS_NO_PCA} singlets: Unknown without clustering (reference would fail at PCA)",
                "DDQC percent_mito_upper_bound removed (None = no cap; reference 10.0), per user decision"],
            "features_output": "one column: gene symbol after resolving and summing duplicates",
        },
        "resume": "a GSM is skipped when its per-GSM record has the same param and input fingerprints and, for ok "
                  "records, the four output files have the recorded size and mtime; failed records with the same "
                  "fingerprints are skipped unless --retry-failed; --force recomputes",
    }
    write_atomic(OUT_DIAG / "1_1_run_manifest.json",
                 lambda p: p.write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8"))
    return n_ok, len(failed), len(targets) - len(recs)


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
    global_fp = {"cma_db": sha256_file(CMA_DB), "qc_genes": sha256_file(QC_GENES),
                 "biomart": sha256_file(BIOMART_CACHE)}
    param_fp = sha256_json({"params": PARAMS, "versions": versions, "seed": args.seed, "seed_rule": SEED_RULE,
                           "threads": args.threads})
    meta_rows = {g: targets.loc[g].to_dict() for g in targets.index}
    input_fps = {g: input_fingerprint(g, meta_rows[g], global_fp) for g in targets.index}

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
                "star_bin": str(STAR_BIN), "raw_min_low_umi": RAW_MIN_LOW_UMI,
                "max_cells_no_pca": MAX_CELLS_NO_PCA,
                "inputs": {"metadata": str(META.relative_to(REPO)), "metadata_sha256": sha256_file(META),
                           "metadata_filter": "DL_status == Target", "bfm": str(BFM.relative_to(REPO)),
                           "cma_db": str(CMA_DB), "cma_version": CMA_VERSION, **global_fp}}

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
                    bar.write(f"FAILED {gsm}: {msg}")
                bar.update()
                bar.set_postfix(ok=n["ok"], failed=n["failed"], skipped=skipped, mem_gb=round(used))
        bar.close()
        if broken is not None:
            for fut in running:
                fut.cancel()
    n_ok, n_failed, n_missing = aggregate(targets, issues, param_fp, input_fps, run_info)
    print(f"this run: ok {n['ok']}, failed {n['failed']}, skipped {skipped}; "
          f"aggregated over all Target GSMs: ok {n_ok}, failed {n_failed}, not processed {n_missing}")
    if broken is not None:
        raise SystemExit(f"a worker process died ({broken}); most likely out of memory. Finished GSMs are kept; "
                         f"rerun with a lower --max-mem-gb / --workers to resume")


if __name__ == "__main__":
    main()
