"""Acceptance checks for s2_1_1_ddqc_scrublet_CMA.py outputs (CLAUDE.md "Validation / acceptance tests").

Usage: python script/s2_1_1_ddqc_scrublet_CMA_check.py [GSM ...] [--workers N] [--threads T]
       (default: every GSM with a record, 1 worker x 2 BLAS threads)
Recomputes from data/original/bfm independently of the pipeline's intermediate state and prints PASS / FAIL per check.
Also recomputes every sample's CMA labels from its output matrix with the separate R accordion() port of
test/cma_accordion/test_accordion_r_port.py, checks the marker-weight / cluster rules against hand-computed values on
synthetic data, and the Mesoregion handling (union, whitespace, unsupported regions).
"""

import contextlib
import gzip
import io
import json
import re
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse

import s2_1_1_ddqc_scrublet_CMA as P

sys.path.append(str(P.REPO / "test/cma_accordion"))
import test_accordion_r_port as T  # noqa: E402

_TDB = {}


def test_db():
    if "db" not in _TDB:
        _TDB["db"] = pd.read_csv(T.DB, low_memory=False, encoding="utf-8-sig")
    return _TDB["db"]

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


def check_split(gsm, rec, raw_bc):
    """Samples of a GSM partition its barcodes by library tag (one sample named GSM when not split)."""
    sp = rec["replicate_split"]
    reps = sp["replicates"]
    names = [r["sample"] for r in reps]
    check(f"{gsm} samples = record units", names == [u["sample"] for u in rec["units"]])
    check(f"{gsm} sample barcode counts add up to the input", sum(r["n_barcodes"] for r in reps) == len(raw_bc))
    tags = P.library_tags(raw_bc)
    if not sp["split"]:
        check(f"{gsm} unsplit GSM -> one sample named GSM", names == [gsm])
        check(f"{gsm} unsplit GSM has at most one library tag", tags is None or len(set(tags)) == 1)
        return {gsm: np.ones(len(raw_bc), bool)}
    check(f"{gsm} split GSM has one sample per distinct tag, named GSM_1..n",
          names == [f"{gsm}_{k}" for k in range(1, len(set(tags)) + 1)]
          and [r["tag"] for r in reps] == sorted(set(tags), key=P.natural_key))
    return {r["sample"]: tags == r["tag"] for r in reps}


def check_gsm(gsm, rec, u, raw, uniq, raw_bc, member):
    s = u["sample"]
    d = P.OUT_BFM / s
    gsm = s
    c = u["counts"]
    bc = pd.read_csv(d / "barcodes.tsv.gz", header=None, dtype=str, keep_default_na=False)[0].to_numpy()
    feat = pd.read_csv(d / "features.tsv.gz", header=None, dtype=str, keep_default_na=False, sep="\t")[0].to_numpy()
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    m = scipy.io.mmread(d / "matrix.mtx.gz").tocsr()
    check(f"{gsm} #4 funnel monotone",
          c["n_input"] >= c["n_nonzero_barcodes"] >= c["n_after_cell_calling"] >= c["n_after_ddqc"] >= c["n_final"])
    check(f"{gsm} #4 scrublet input = singlet + doublet", c["n_singlet"] + c["n_doublet"] == c["n_after_ddqc"])
    check(f"{gsm} #5 matrix cols = barcodes = cell_type rows = n_final",
          m.shape[1] == len(bc) == len(ct) == c["n_final"], (m.shape, len(bc), len(ct), c["n_final"]))
    check(f"{gsm} #6 unique barcodes, same order", len(set(bc)) == len(bc) and list(ct["barcode"]) == list(bc))
    check(f"{gsm} integer counts", np.issubdtype(m.dtype, np.integer))

    pos = {b: i for i, b in enumerate(raw_bc)}
    cols = np.array([pos[b] for b in bc])
    check(f"{gsm} every output barcode belongs to this sample", bool(member[cols].all()))
    check(f"{gsm} n_input = barcodes of this sample", c["n_input"] == int(member.sum()))
    check(f"{gsm} #7 features = collapsed symbols", list(feat) == list(uniq))
    check(f"{gsm} #7 matrix == raw counts of kept barcodes", (raw[:, cols] != m).nnz == 0)
    check(f"{gsm} barcodes keep original order", bool(np.all(np.diff(cols) > 0)))
    n_umi = np.asarray(raw.sum(axis=0)).ravel()
    check(f"{gsm} #2 n_nonzero_barcodes == #(raw nUMI >= 1)", int((n_umi[member] >= 1).sum()) == c["n_nonzero_barcodes"])
    if not u["cell_calling"]["raw_matrix"]:
        check(f"{gsm} #2 not raw: n_after_cell_calling == #(raw nUMI >= 1) (no nUMI threshold)",
              c["n_after_cell_calling"] == c["n_nonzero_barcodes"])
    check(f"{gsm} #2 every output barcode has nUMI >= 1", bool(np.all(n_umi[cols] >= 1)))
    ng = m.getnnz(axis=0)
    ref = u["metrics"]["singlet"]["nGenes"]
    check(f"{gsm} #8 singlet nGenes stats recomputed from raw output",
          np.isclose(ng.mean(), ref["mean"]) and np.isclose(np.median(ng), ref["median"]))
    check(f"{gsm} #8 singlet nUMI mean recomputed from raw output",
          np.isclose(np.asarray(m.sum(axis=0)).ravel().mean(), u["metrics"]["singlet"]["nUMI"]["mean"]))
    umi = np.asarray(m.sum(axis=0)).ravel()
    for name, genes in [("pct_mt", P._W["mito"]), ("pct_ribo", P._W["ribo"])]:
        gi = np.flatnonzero(np.isin(feat, list(genes)))
        ref = u["metrics"]["singlet"][name]["mean"]
        if len(gi):
            v = 100 * np.asarray(m[gi].sum(axis=0)).ravel() / umi
            check(f"{gsm} #8 singlet {name} mean recomputed from raw output", np.isclose(v.mean(), ref))
        else:
            check(f"{gsm} #8 singlet {name} NA when no such gene", ref is None)
    cl = pd.DataFrame(u["clusters"])
    check(f"{gsm} #9 sum cluster n_cells = n_final", cl["n_cells"].sum() == c["n_final"])
    winner = dict(zip(cl["cluster"].astype(str), cl["assigned_cell_type"]))
    check(f"{gsm} #9 cell_type.tsv matches cluster winners",
          bool((ct["cluster"].map(winner) == ct["cell_type"]).all()))
    check(f"{gsm} #9 per-cluster counts match cell_type.tsv",
          ct["cluster"].value_counts().to_dict() == dict(zip(cl["cluster"].astype(str), cl["n_cells"])))
    cls = P._W["classes"]
    check(f"{gsm} class column = class table of cell_type",
          bool((ct["cell_type"].map(lambda x: P.UNKNOWN if x == P.UNKNOWN else cls[x]) == ct["class"]).all()))
    check(f"{gsm} class_counts match cell_type.tsv",
          {k: v for k, v in u["cma"]["class_counts"].items() if v} == ct["class"].value_counts().to_dict())
    sc = pd.DataFrame(u["cma_scores"])
    k = len(sc) == (0 if u["cma"]["clustering_skipped"] else len(cl) * u["cma"]["n_candidate_cell_types"])
    check(f"{gsm} cma_scores holds all candidates per cluster", k)
    # independent recomputation from the output matrix (test/cma_accordion port)
    if not u["cma"]["clustering_skipped"]:
        tm = T.tissue_markers(test_db(), ";".join(r.strip() for r in rec["Mesoregion"].split(";")))
        mt = T.accordion_table(tm, set(feat))
        mine = P.accordion_table(P.tissue(rec["Mesoregion"])[2], set(feat))
        key = ["CL_celltype", "marker"]
        a, b = mt.sort_values(key).reset_index(drop=True), mine.sort_values(key).reset_index(drop=True)
        check(f"{gsm} #3 accordion marker table == test port",
              a[key].equals(b[key]) and np.allclose(a["combined_score"], b["combined_score"]))
        if len(mt):
            new = T.annotate(m.tocsc().astype(np.float64), feat, ct["cluster"].to_numpy(), mt)
            check(f"{gsm} #9 cluster labels == test port recomputed from the output",
                  all(new[str(r["cluster"])] == r["assigned_cell_type"] for r in u["clusters"]),
                  [(r["cluster"], r["assigned_cell_type"], new[str(r["cluster"])]) for r in u["clusters"]
                   if new[str(r["cluster"])] != r["assigned_cell_type"]][:5])


def check_cma_formula():
    """Hand-computed R accordion() weights and cluster rules on a synthetic marker table."""
    # A: 6 markers (m0..m5), B: 5 (m4..m8), C: 2 (dropped by min_n_marker); m4 / m5 shared by A and B;
    # m0 listed by two resources for A
    rows = [("A", f"m{i}", "r1") for i in range(6)] + [("A", "m0", "r2")] + [("B", f"m{i}", "r1") for i in range(4, 9)] + [
        ("C", "m0", "r1"), ("C", "m9", "r1")]
    tm = pd.DataFrame(rows, columns=["CL_celltype", "marker", "resource"]).assign(
        CL_ID=lambda d: "CL:" + d["CL_celltype"], marker_type="positive")
    mt = P.accordion_table(tm, {f"m{i}" for i in range(10)})
    check("#CMA min_n_marker drops C (2 markers)", set(mt["CL_celltype"]) == {"A", "B"})
    r = mt.set_index(["CL_celltype", "marker"])
    # before min_n_marker: L = 3 cell types, ECs in [1, 2]; SPs(m0) = 2 (A, C), SPs(m4) = 2, SPs(m1) = 1
    # rescale(SPs, (3, 1) -> (1, 3)): SPs 1 -> 3, 2 -> 2; then range [2, 3] -> [1, 2]: 3 -> 2, 2 -> 1
    ok = (np.isclose(r.loc[("A", "m0"), "ECs_reg"], np.log10(2) + 1) and np.isclose(r.loc[("A", "m1"), "ECs_reg"], 1)
          and np.isclose(r.loc[("A", "m1"), "SPs_reg"], np.log10(2) + 1)
          and np.isclose(r.loc[("A", "m4"), "SPs_reg"], 1)
          and np.isclose(r.loc[("A", "m0"), "combined_score"], (np.log10(2) + 1) * 1))
    check("#CMA ECs_reg / SPs_reg / combined_score == hand values", ok, mt.to_string())
    big = pd.DataFrame([("A", f"g{i}", "r1") for i in range(40)], columns=["CL_celltype", "marker", "resource"]).assign(
        CL_ID="CL:A", marker_type="positive")
    check("#CMA max_n_marker keeps 30", len(P.accordion_table(big, {f"g{i}" for i in range(40)})) == 30)
    # cluster rules: cluster 0 cells all favour A (positive), cluster 1 all scores negative -> Unknown
    mk = list(dict.fromkeys(mt["marker"]))
    Z = np.zeros((20, len(mk)))
    a_only = [mk.index(g) for g in ["m1", "m2", "m3"]]
    Z[:10, a_only] = 1.0
    Z[10:] = -1.0
    labels = np.array(["0"] * 10 + ["1"] * 10)
    csum, rows = P.accordion_scores(labels, Z, mt, {"A": "exc", "B": "inh"})
    res = {x["cluster"]: x["assigned_cell_type"] for x in csum}
    check("#CMA cluster with positive q75 -> its type; all-negative -> Unknown", res == {"0": "A", "1": P.UNKNOWN}, res)
    ra = mt[mt["CL_celltype"] == "A"]
    exp = (ra.set_index("marker").loc[["m1", "m2", "m3"], "combined_score"].sum()
           / np.sqrt((ra["ECs_reg"] * ra["SPs_reg"]).sum()))
    got = [x["q75_score"] for x in rows if x["cluster"] == "0" and x["candidate_cell_type"] == "A"][0]
    check("#CMA cell score = sum(z * combined) / sqrt(sum(ECs_reg * SPs_reg))", np.isclose(got, exp), (got, exp))
    # one cell favouring B strongly: B's cluster q75 stays 0 (19 cells score 0), so the cluster stays A
    Z2 = np.zeros((20, len(mk)))
    Z2[:, a_only] = 0.1
    Z2[0, [mk.index(g) for g in ["m6", "m7", "m8"]]] = 10.0
    c2, _ = P.accordion_scores(np.array(["0"] * 20), Z2, mt, {"A": "exc", "B": "inh"})
    check("#CMA a single outlier cell does not relabel the cluster", c2[0]["assigned_cell_type"] == "A", c2[0])


def check_mesoregion():
    for meso, expect in [("Striatum", "no CMA tissue"), ("", "Mesoregion missing")]:
        try:
            P.tissue(meso)
            check(f"#10 Mesoregion {meso!r} rejected", False)
        except ValueError as e:
            check(f"#10 Mesoregion {meso!r} rejected", expect in str(e), e)
    a, _ = P.tissue_markers(["UBERON:0000956"])
    b, _ = P.tissue_markers(["UBERON:0002421"])
    u, _ = P.tissue_markers(["UBERON:0000956", "UBERON:0002421"])
    key = ["CL_celltype", "marker", "resource"]
    keys = lambda x: set(map(tuple, x[key].to_numpy()))  # noqa: E731
    check("#3 union rows = Cortex | Hippocampus (one per cell type, marker, resource)", keys(u) == keys(a) | keys(b))
    check("#3 union rows unique", not u.duplicated(key).any())
    regions = [r.strip() for r in " Cortex ; Hippocampus ".split(";") if r.strip()]
    check("#3 ' Cortex ; Hippocampus ' normalizes", regions == ["Cortex", "Hippocampus"])
    t = pd.read_csv(P.CLASS_TABLE)
    check("class table covers every cell type of the tissues", set(P._W["db"]["CL_celltype"]) <= set(t["CL_celltype"]))


def check_one(g):
    """All per-GSM checks for one GSM (runs in a worker); returns the printed lines and the failed check names."""
    FAILS.clear()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        with gzip.open(P.PER_GSM / f"{g}.json.gz", "rt") as f:
            rec = json.load(f)
        dirs = {d.name for d in P.gsm_output_dirs(g)}
        ok = {u["sample"] for u in rec.get("units", []) if u["status"] == "ok"}
        check(f"{g} output dirs = ok samples (no stale GSM / GSM_k dir)", dirs == ok, (sorted(dirs), sorted(ok)))
        if rec.get("units"):
            raw, uniq, raw_bc = raw_collapsed(g)
            member = check_split(g, rec, raw_bc)
            for u in rec["units"]:
                if u["status"] == "ok":
                    check_gsm(g, rec, u, raw, uniq, raw_bc, member[u["sample"]])
    return buf.getvalue(), list(FAILS)


if __name__ == "__main__":
    import argparse
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    ap = argparse.ArgumentParser()
    ap.add_argument("gsm", nargs="*", help="GSMs to check (default: every GSM with a record)")
    ap.add_argument("--workers", type=int, default=1, help="GSMs checked in parallel")
    ap.add_argument("--threads", type=int, default=2, help="BLAS threads per worker")
    args = ap.parse_args()
    P.init_worker(args.threads)
    targets, issues = P.load_targets()
    meta = pd.read_csv(P.META, dtype=str, keep_default_na=False)
    gsms = args.gsm or sorted(p.name[:-8] for p in P.PER_GSM.glob("*.json.gz"))
    nontarget = set(meta.loc[meta["DL_status"] != "Target", "GSM"]) - set(targets.index)
    summ = pd.read_csv(P.OUT_DIAG / "1_1_gsm_summary.tsv", sep="\t")
    out_gsms = {re.sub(r"_\d+$", "", p.name) for p in P.OUT_BFM.iterdir() if not p.name.startswith(".")}
    check("#1 no non-Target GSM in outputs / summary", not (nontarget & (out_gsms | set(summ["GSM"]))),
          sorted(nontarget & (out_gsms | set(summ["GSM"])))[:10])
    check("#12 no duplicate sample in gsm_summary", summ["sample"].is_unique)
    cl = pd.read_csv(P.OUT_DIAG / "1_1_cluster_summary.tsv", sep="\t")
    check("#12 no duplicate sample x cluster in cluster_summary", not cl.duplicated(["sample", "cluster"]).any())
    # results come back in GSM order, so the output is the same for any --workers
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn"),
                             initializer=P.init_worker, initargs=(args.threads,)) as ex:
        for text, fails in ex.map(check_one, gsms):
            print(text, end="", flush=True)
            FAILS.extend(fails)
    check_cma_formula()
    check_mesoregion()
    print(f"\n{len(FAILS)} failed checks" + (": " + ", ".join(FAILS) if FAILS else ""))
    sys.exit(1 if FAILS else 0)
