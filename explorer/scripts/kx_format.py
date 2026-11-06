"""Shared quantisation / packing / schema helpers for the Kanade UMAP Explorer (no anndata needed)."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np

SCHEMA_VERSION = 1
GENES_PER_CHUNK = 32
MISSING = 15
MODES = ("detected-positive", "pooled-all")


def quantize_gene(values: np.ndarray, mode: str) -> np.ndarray:
    """Return uint8 codes for one gene over the pooled WT+AD cells.

    detected-positive: raw==0 -> 0; strictly positive finite values -> deciles 1..10; non-finite -> 15.
    pooled-all:        all finite values -> deciles 1..10 (0 never used); non-finite -> 15.
    Ties: values are grouped by exact value; each group gets the average-rank percentile
    p = (n_below + n_equal/2) / n and bin = min(10, floor(p*10)+1), so equal values share a bin.
    """
    if mode not in MODES:
        raise ValueError(f"unknown quantization mode {mode!r}")
    v = np.asarray(values, dtype=np.float64)
    codes = np.full(v.shape, MISSING, dtype=np.uint8)
    finite = np.isfinite(v)
    if mode == "detected-positive":
        if np.any(v[finite] < 0):
            raise ValueError("detected-positive requires a non-negative layer with true zero semantics; "
                             "use pooled-all for signed (e.g. Kanade R2) values")
        codes[finite & (v == 0)] = 0
        use = finite & (v > 0)
    else:
        use = finite
    if not use.any():
        return codes
    x = v[use]
    uniq, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    below = np.cumsum(cnt) - cnt
    p = (below + cnt / 2.0) / x.size
    b = np.minimum(10, np.floor(p * 10).astype(np.int64) + 1).astype(np.uint8)
    codes[use] = b[inv]
    return codes


def bin_minima(values: np.ndarray, codes: np.ndarray) -> list:
    """Smallest input value in each decile bin 1..10 (None if the bin is empty); for tooltips/legends."""
    out = []
    for b in range(1, 11):
        m = codes == b
        out.append(float(np.min(values[m])) if m.any() else None)
    return out


def pack_nibbles(codes: np.ndarray) -> bytes:
    """Even cell index -> low nibble, odd -> high nibble; pad with 15 (missing) nibble if N is odd."""
    c = np.asarray(codes, dtype=np.uint8)
    if np.any((c > 10) & (c != MISSING)):
        raise ValueError("reserved code present")
    if c.size % 2:
        c = np.append(c, np.uint8(MISSING))
    return (c[0::2] | (c[1::2] << 4)).astype(np.uint8).tobytes()


def unpack_nibbles(buf: bytes, n_cells: int) -> np.ndarray:
    a = np.frombuffer(buf, dtype=np.uint8)
    out = np.empty(a.size * 2, dtype=np.uint8)
    out[0::2] = a & 0x0F
    out[1::2] = a >> 4
    return out[:n_cells]


def stride(n_cells: int) -> int:
    return math.ceil(n_cells / 2)


def write_chunks(out_dir: Path, code_iter, n_cells: int, n_genes: int):
    """code_iter yields uint8 arrays (len n_cells), one per gene in order. Returns [(chunk_file, idx)]."""
    (out_dir / "expression").mkdir(parents=True, exist_ok=True)
    refs, buf, ci = [], bytearray(), 0
    for gi, codes in enumerate(code_iter):
        buf += pack_nibbles(codes)
        refs.append((f"expression/chunk_{gi // GENES_PER_CHUNK:03d}.bin", gi % GENES_PER_CHUNK))
        if (gi + 1) % GENES_PER_CHUNK == 0 or gi + 1 == n_genes:
            (out_dir / f"expression/chunk_{ci:03d}.bin").write_bytes(bytes(buf))
            buf, ci = bytearray(), ci + 1
    return refs


def norm_sex(x) -> str | None:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return None
    s = str(x).strip().lower()
    if s in ("m", "male", "1"): return "Male"
    if s in ("f", "female", "0"): return "Female"
    return None if s in ("", "nan", "unknown", "na", "none", "mixed") else str(x)


AGE_TO_WEEKS = {"weeks": 1.0, "days": 1 / 7, "months": 52.1775 / 12, "years": 52.1775}
