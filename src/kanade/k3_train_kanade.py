"""Runtime patches + training loop for upstream Kanade (tools/kanade @2addc420, upstream unmodified).

Rewritten 2026-10-22 (the original test/kanade/code/k3_train_kanade.py was lost with test/).
Used by script/s3_1_1_run_kanade.py train:
    sys.path.insert(0, REPO / "src/kanade"); import k3_train_kanade as k3

Patches (upstream pitfalls, see memory kanade-test-decisions):
  convert_category_fixed   label -> index from sorted(unique labels) instead of set() (hash-order dependent, and
                           computed separately for the train / test loaders upstream). Applied on import.
  predictor_forward_logits Predictor returns logits; upstream applies softmax and then F.cross_entropy softmaxes again
                           (double softmax kills the many-class batch head). Assign to km.Predictor.forward.
  encoder_forward_log1p    encoder input = log1p(counts); the ZINB reconstruction still uses raw counts.
                           Assign to km.Encoder.forward.
  SparseLoader             CSR mini-batch loader (upstream densifies the whole matrix).
  KanadeGrouped            train / val from obs["split"] (upstream: random cell split), label maps from all cells.
  train_early_stop         own loop; early stopping on val criterion = (recon + KL + pred) per cell; best weights
                           restored; loss_history.csv written.
"""
import subprocess
import threading
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn.functional as F
import torch.optim as optim

import kanade.functions as kf
import kanade.kanade_module as km
from kanade import kanade_config
from kanade.kanade import Kanade


# ---------------------------------------------------------------- patches
def convert_category_fixed(adata, col_name):
    y = np.asarray(adata.obs[col_name]).astype(str).tolist()
    d = {x: i for i, x in enumerate(sorted(set(y)))}
    return d, torch.tensor([d[x] for x in y], dtype=torch.long)


kf.convert_category = convert_category_fixed
km.convert_category = convert_category_fixed  # kanade_module did `from .functions import *`


def predictor_forward_logits(self, z):
    return self.fc(z)


def encoder_forward_log1p(self, x):
    x = self.model(torch.log1p(x))
    return self.fc_mu(x), self.fc_log_var(x)


# ---------------------------------------------------------------- data
class SparseLoader:
    """Iterates (X_dense, y_1 .. y_k, batch) mini-batches from a CSR matrix; same tuple layout as DataLoader_kanade."""

    def __init__(self, X, ys, batch_size, shuffle, seed=0, drop_singleton=True):
        self.X = sp.csr_matrix(X, dtype=np.float32)
        self.ys = ys
        self.batch_size = batch_size
        self.shuffle = shuffle
        self.drop_singleton = drop_singleton  # BatchNorm cannot train on a batch of 1
        self.gen = torch.Generator().manual_seed(seed)
        self.dataset = range(self.X.shape[0])  # len(loader.dataset) = number of cells

    def __len__(self):
        return (self.X.shape[0] + self.batch_size - 1) // self.batch_size

    def __iter__(self):
        n = self.X.shape[0]
        order = torch.randperm(n, generator=self.gen).numpy() if self.shuffle else np.arange(n)
        for i in range(0, n, self.batch_size):
            idx = order[i:i + self.batch_size]
            if self.drop_singleton and len(idx) < 2:
                continue
            x = torch.from_numpy(self.X[idx].toarray())
            yield (x, *[y[idx] for y in self.ys])


class KanadeGrouped(Kanade):
    """Kanade with the train / val split taken from obs["split"] and label maps built on all cells."""
    sparse_loader = True

    def generate_kanade_loader(self, adata, supervised_columns, unsupervised_dim, batch_column, predictor_type,
                               filter_sizes, mini_batch_size, do_train_test_split=True, test_ratio=0.1, split_seed=0):
        split = adata.obs["split"].astype(str).to_numpy()
        if not set(split) <= {"train", "val"}:
            raise ValueError(f"obs.split must be train / val, got {sorted(set(split))}")
        ys, maps = [], {}
        for col, t in zip(supervised_columns, predictor_type):
            if t.upper() in ("R", "REGRESSOR"):
                ys.append(torch.tensor(adata.obs[col].to_numpy(np.float32)).reshape(-1, 1))
            else:
                maps[col], y = convert_category_fixed(adata, col)
                ys.append(y)
        maps["batch"], y = convert_category_fixed(adata, batch_column)
        ys.append(y)
        self.train_index = np.flatnonzero(split == "train")
        self.test_index = np.flatnonzero(split == "val")
        if not self.sparse_loader:
            raise NotImplementedError("only the sparse loader is implemented")
        mk = lambda idx, shuffle, s: SparseLoader(adata.X[idx], [y[idx] for y in ys], mini_batch_size, shuffle, seed=s)
        self.train_loader = mk(self.train_index, True, self.learning_seed)
        self.test_loader = mk(self.test_index, False, 0) if len(self.test_index) else None
        for ld in (self.train_loader, self.test_loader):
            if ld is not None:
                ld.y_map_dict = maps


# ---------------------------------------------------------------- training
TERMS = ["recon", "kl", "pred", "batch", "indep"]


def _f(v):
    return float(v.item()) if torch.is_tensor(v) else float(v)


def _run_epoch(knd, loader, optimizer=None):
    """One pass; returns per-cell sums of the weighted loss terms (+ total)."""
    model, lf, dev = knd.model, knd.loss_fn, kanade_config.device
    train = optimizer is not None
    model.train(train)
    acc = dict.fromkeys(["total"] + TERMS, 0.0)
    n = 0
    with torch.set_grad_enabled(train):
        for loaded in loader:
            x = loaded[0].to(dev, non_blocking=True)
            ys = [l.to(dev, non_blocking=True) for l in loaded[1:-1]]
            yb = loaded[-1].to(dev, non_blocking=True)
            mu_prob, theta, pi, scale, sup_pred, batch_pred, mu, log_var = model(x)
            loss = lf(x, mu_prob * scale, theta, pi, mu, log_var, sup_pred, batch_pred, ys, yb)
            if train:
                optimizer.zero_grad()
                loss.backward()
                optimizer.step()
            acc["total"] += _f(loss)
            for k, v in zip(TERMS, [lf.recon_loss, lf.kl_divergence, lf.supervised_predictor_loss,
                                   lf.batch_predictor_loss, lf.independence_loss]):
                acc[k] += _f(v)
            n += x.shape[0]
    return {k: v / n for k, v in acc.items()}


def train_early_stop(knd, out, n_epochs, lr, patience):
    """Adam; criterion = val (recon + KL + pred) per cell; stop after `patience` epochs without improvement.
    Best weights are restored into knd.model and saved to out/model.pth. Returns (best_epoch, epochs_run)."""
    out = str(out)
    knd.model_file = f"{out}/model.pth"
    knd.log_file = f"{out}/loss_history.csv"
    if knd.test_loader is None:
        raise ValueError("early stopping needs val cells (obs.split == 'val')")
    opt = optim.Adam(knd.model.parameters(), lr=lr)
    best, best_ep, best_state, rows = np.inf, 0, None, []
    ep = 0
    for ep in range(1, n_epochs + 1):
        t = time.time()
        tr = _run_epoch(knd, knd.train_loader, opt)
        va = _run_epoch(knd, knd.test_loader)
        crit = va["recon"] + va["kl"] + va["pred"]
        if crit < best:
            best, best_ep = crit, ep
            best_state = {k: v.detach().clone() for k, v in knd.model.state_dict().items()}
            torch.save(best_state, knd.model_file)
        sec = time.time() - t
        rows.append({"epoch": ep, **{f"train_{k}": v for k, v in tr.items()},
                     **{f"val_{k}": v for k, v in va.items()}, "val_criterion": crit, "best_epoch": best_ep,
                     "sec": round(sec, 1)})
        pd.DataFrame(rows).to_csv(knd.log_file, index=False)
        print(f"epoch {ep} train {tr['total']:.1f} val {va['total']:.1f} crit {crit:.2f} best {best_ep} ({sec:.1f}s)",
              flush=True)
        if not np.isfinite(tr["total"]):
            raise FloatingPointError(f"non-finite training loss at epoch {ep}")
        if ep - best_ep >= patience:
            break
    knd.model.load_state_dict(best_state)
    knd.model.eval()
    return best_ep, ep


# ---------------------------------------------------------------- GPU info
def gpu_name():
    return torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu"


class GpuSampler:
    """Samples nvidia-smi utilisation / memory of the visible GPU every `interval` s in a daemon thread."""

    def __init__(self, interval=10.0):
        self.samples, self._stop = [], threading.Event()
        self.interval = interval
        self.uuid = None
        if torch.cuda.is_available():
            try:
                self.uuid = str(torch.cuda.get_device_properties(0).uuid)
                self.uuid = self.uuid if self.uuid.startswith("GPU-") else "GPU-" + self.uuid
            except Exception:
                self.uuid = None
            self._t = threading.Thread(target=self._loop, daemon=True)
            self._t.start()

    def _loop(self):
        while not self._stop.is_set():
            try:
                q = ["nvidia-smi", "--query-gpu=uuid,utilization.gpu,memory.used", "--format=csv,noheader,nounits"]
                for line in subprocess.run(q, capture_output=True, text=True, timeout=10).stdout.strip().splitlines():
                    u, util, mem = [s.strip() for s in line.split(",")]
                    if self.uuid is None or u == self.uuid:
                        self.samples.append((float(util), float(mem)))
                        break
            except Exception:
                pass
            self._stop.wait(self.interval)

    def summary(self):
        self._stop.set()
        if not self.samples:
            return {"n_samples": 0}
        a = np.array(self.samples)
        return {"n_samples": len(a), "interval_sec": self.interval, "util_pct_mean": round(float(a[:, 0].mean()), 1),
                "util_pct_median": float(np.median(a[:, 0])), "util_pct_max": float(a[:, 0].max()),
                "mem_used_mib_max": float(a[:, 1].max()), "note": "whole GPU (includes other processes)"}
