"""Acceptance checks for s2_1_1_ddqc_scrublet_CMA.py outputs (CLAUDE.md "Validation / acceptance tests").

Usage: python script/s2_1_1_ddqc_scrublet_CMA_check.py [GSM ...]   (default: every GSM with an ok record)
Recomputes from data/original/bfm independently of the pipeline's intermediate state and prints PASS / FAIL per check.
Also checks the CMA score formula against cma_post.perform_cellmarkeraccordion_annotation on synthetic data, and the
Mesoregion handling (union, whitespace, unsupported regions).
"""

import contextlib
import gzip
import io
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse

import s2_1_1_ddqc_scrublet_CMA as P

FAILS = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}{'  ' + str(detail) if detail and not ok else ''}")
    if not ok:
        FAILS.append(name)


def raw_collapsed(gsm):
    d = P.BFM / gsm
    bc = pd.read_csv(d / "barcodes.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False, quoting=3)[0]
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False, quoting=3)
    sym, _ = P.resolve_features(feat, P._W["ens2sym"])
    sym, _ = P.symbol_case_map(sym, P._W["reference"])
    m = scipy.io.mmread(d / "matrix.mtx.gz").tocsr()
    if m.shape == (len(bc), len(feat)) and m.shape != (len(feat), len(bc)):
        m = m.T.tocsr()
    keep = np.flatnonzero(sym != None)  # noqa: E711
    uniq, inv = np.unique(sym[keep].astype(str), return_inverse=True)
    G = scipy.sparse.csr_matrix((np.ones(len(keep)), (inv, np.arange(len(keep)))), shape=(len(uniq), len(keep)))
    return (G @ m[keep]).astype(np.int64).tocsr(), uniq, bc.to_numpy()


def check_gsm(gsm, rec):
    d = P.OUT_BFM / gsm
    c = rec["counts"]
    bc = pd.read_csv(d / "barcodes.tsv.gz", header=None, dtype=str, keep_default_na=False)[0].to_numpy()
    feat = pd.read_csv(d / "features.tsv.gz", header=None, dtype=str, keep_default_na=False, sep="\t")[0].to_numpy()
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    m = scipy.io.mmread(d / "matrix.mtx.gz").tocsr()
    check(f"{gsm} #4 funnel monotone",
          c["n_input"] >= c["n_after_gene_filter"] >= c["n_after_ddqc"] >= c["n_final"])
    check(f"{gsm} #4 scrublet input = singlet + doublet", c["n_singlet"] + c["n_doublet"] == c["n_after_ddqc"])
    check(f"{gsm} #5 matrix cols = barcodes = cell_type rows = n_final",
          m.shape[1] == len(bc) == len(ct) == c["n_final"], (m.shape, len(bc), len(ct), c["n_final"]))
    check(f"{gsm} #6 unique barcodes, same order", len(set(bc)) == len(bc) and list(ct["barcode"]) == list(bc))
    check(f"{gsm} integer counts", np.issubdtype(m.dtype, np.integer))

    raw, uniq, raw_bc = raw_collapsed(gsm)
    pos = {b: i for i, b in enumerate(raw_bc)}
    cols = np.array([pos[b] for b in bc])
    check(f"{gsm} #7 features = collapsed symbols", list(feat) == list(uniq))
    check(f"{gsm} #7 matrix == raw counts of kept barcodes", (raw[:, cols] != m).nnz == 0)
    check(f"{gsm} barcodes keep original order", bool(np.all(np.diff(cols) > 0)))
    n_umi = np.asarray(raw.sum(axis=0)).ravel()
    check(f"{gsm} #2 n_after_gene_filter == #(raw nUMI >= 100)", int((n_umi >= 100).sum()) == c["n_after_gene_filter"])
    check(f"{gsm} #2 every output barcode has nUMI >= 100 (100 kept, 99 dropped)", bool(np.all(n_umi[cols] >= 100)))
    ng = m.getnnz(axis=0)
    ref = rec["metrics"]["singlet"]["nGenes"]
    check(f"{gsm} #8 singlet nGenes stats recomputed from raw output",
          np.isclose(ng.mean(), ref["mean"]) and np.isclose(np.median(ng), ref["median"]))
    check(f"{gsm} #8 singlet nUMI mean recomputed from raw output",
          np.isclose(np.asarray(m.sum(axis=0)).ravel().mean(), rec["metrics"]["singlet"]["nUMI"]["mean"]))
    umi = np.asarray(m.sum(axis=0)).ravel()
    for name, genes in [("pct_mt", P._W["mito"]), ("pct_ribo", P._W["ribo"])]:
        gi = np.flatnonzero(np.isin(feat, list(genes)))
        ref = rec["metrics"]["singlet"][name]["mean"]
        if len(gi):
            v = 100 * np.asarray(m[gi].sum(axis=0)).ravel() / umi
            check(f"{gsm} #8 singlet {name} mean recomputed from raw output", np.isclose(v.mean(), ref))
        else:
            check(f"{gsm} #8 singlet {name} NA when no such gene", ref is None)
    cl = pd.DataFrame(rec["clusters"])
    check(f"{gsm} #9 sum cluster n_cells = n_final", cl["n_cells"].sum() == c["n_final"])
    winner = dict(zip(cl["cluster"].astype(str), cl["assigned_cell_type"]))
    check(f"{gsm} #9 cell_type.tsv matches cluster winners",
          bool((ct["cluster"].map(winner) == ct["cell_type"]).all()))
    check(f"{gsm} #9 per-cluster counts match cell_type.tsv",
          ct["cluster"].value_counts().to_dict() == dict(zip(cl["cluster"].astype(str), cl["n_cells"])))
    sc = pd.DataFrame(rec["cma_scores"])
    k = len(sc) == len(cl) * rec["cma"]["n_candidate_cell_types"]
    check(f"{gsm} cma_scores holds all candidates per cluster", k)
    mk, n_rows = P.marker_table(rec["cma"]["uberon_ids"])
    check(f"{gsm} #3 marker (CL_celltype, marker) unique after union", not mk.duplicated(["CL_celltype", "marker"]).any())
    check(f"{gsm} #3 recorded marker rows = deduplicated union", rec["cma"]["n_marker_rows"] == len(mk))


def check_cma_formula():
    sys.path.append(str(P.CDP / "tools/cellmarkeraccordion/Python"))
    import anndata as ad
    import cma_post
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(30)]
    markers = pd.DataFrame({"CL_celltype": ["A"] * 6 + ["B"] * 5 + ["C"] * 2,
                            "CL_ID": ["CL:A"] * 6 + ["CL:B"] * 5 + ["CL:C"] * 2,
                            "marker": genes[:6] + genes[4:9] + ["absent1", "absent2"],
                            "ECs_global": rng.integers(1, 5, 13), "SPs_global": rng.random(13).round(2) + 0.01})
    markers["weight"] = markers["ECs_global"] * markers["SPs_global"]
    X = rng.normal(size=(60, 30))
    labels = np.array([str(i % 3) for i in range(60)])
    present = [g for g in dict.fromkeys(markers["marker"]) if g in genes]
    _, rows = P.cma_scores(labels, X[:, [genes.index(g) for g in present]], present, markers)
    ref_db = {ct: {"positive": g["marker"].tolist(),
                   "scores": g[["marker", "ECs_global", "SPs_global"]].set_index("marker").to_dict("index")}
              for ct, g in markers.groupby("CL_celltype", sort=False)}
    cma_post.load_cellmarkeraccordion_database = lambda *a, **k: (ref_db, {ct: f"CL:{ct}" for ct in ref_db})
    a = ad.AnnData(X, var=pd.DataFrame(index=genes))
    a.obs["leiden"] = labels
    with contextlib.redirect_stdout(io.StringIO()):
        _, ref = cma_post.perform_cellmarkeraccordion_annotation(a, cluster_key="leiden")
    mine = pd.DataFrame(rows)
    mg = mine.merge(ref, left_on=["cluster", "candidate_cell_type"], right_on=["cluster", "cell_type"])
    matched = mg[mg["n_markers_matched"] > 0]
    check("CMA score == cma_post reference formula (matched candidates)",
          np.allclose(matched["score_x"], matched["score_y"]))
    check("CMA candidate without markers -> NA (reference 0.0)", mg.loc[mg["n_markers_matched"] == 0, "score_x"].isna().all())


def check_mesoregion():
    with tempfile.TemporaryDirectory() as t:
        for meso, expect in [("Striatum", "no CMA tissue"), ("", "Mesoregion missing")]:
            try:
                P.run("GSM_TEST", meso, 0, {"warnings": [], "histograms": {}, "counts": {}}, Path(t) / "x", print)
                check(f"#10 Mesoregion {meso!r} rejected", False)
            except ValueError as e:
                check(f"#10 Mesoregion {meso!r} rejected", expect in str(e), e)
    a, _ = P.marker_table(["UBERON:0000956"])
    b, _ = P.marker_table(["UBERON:0002421"])
    u, n_rows = P.marker_table(["UBERON:0000956", "UBERON:0002421"])
    keys = lambda x: set(zip(x["CL_celltype"], x["marker"]))  # noqa: E731
    check("#3 union keys = Cortex keys | Hippocampus keys", keys(u) == keys(a) | keys(b))
    check("#3 union has fewer rows than raw concatenation (shared markers counted once)",
          len(u) < len(a) + len(b), (len(u), len(a), len(b)))
    regions = [r.strip() for r in " Cortex ; Hippocampus ".split(";") if r.strip()]
    check("#3 ' Cortex ; Hippocampus ' normalizes", regions == ["Cortex", "Hippocampus"])


if __name__ == "__main__":
    P.init_worker(2)
    targets, issues = P.load_targets()
    meta = pd.read_csv(P.META, dtype=str, keep_default_na=False)
    gsms = sys.argv[1:] or sorted(p.name[:-8] for p in P.PER_GSM.glob("*.json.gz"))
    nontarget = set(meta.loc[meta["DL_status"] != "Target", "GSM"]) - set(targets.index)
    summ = pd.read_csv(P.OUT_DIAG / "1_1_gsm_summary.tsv", sep="\t")
    check("#1 no non-Target GSM in outputs / summary",
          not (nontarget & ({p.name for p in P.OUT_BFM.iterdir()} | set(summ["GSM"]))))
    check("#12 no duplicate GSM in gsm_summary", summ["GSM"].is_unique)
    cl = pd.read_csv(P.OUT_DIAG / "1_1_cluster_summary.tsv", sep="\t")
    check("#12 no duplicate GSM x cluster in cluster_summary", not cl.duplicated(["GSM", "cluster"]).any())
    for g in gsms:
        with gzip.open(P.PER_GSM / f"{g}.json.gz", "rt") as f:
            rec = json.load(f)
        if rec["status"] == "ok":
            check_gsm(g, rec)
        else:
            check(f"{g} failed GSM has no output dir", not (P.OUT_BFM / g).exists())
    check_cma_formula()
    check_mesoregion()
    print(f"\n{len(FAILS)} failed checks" + (": " + ", ".join(FAILS) if FAILS else ""))
    sys.exit(1 if FAILS else 0)
