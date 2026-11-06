import sys, numpy as np, pytest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parents[1]))
from kx_format import *

@pytest.mark.parametrize("n", [1, 2, 7, 10, 33])
def test_roundtrip(n):
    c = np.random.default_rng(n).choice([0, *range(1, 11), 15], n).astype(np.uint8)
    assert (unpack_nibbles(pack_nibbles(c), n) == c).all()
    assert len(pack_nibbles(c)) == stride(n)

def test_nibble_order():
    assert pack_nibbles(np.array([3, 5], np.uint8)) == bytes([3 | 5 << 4])

def test_detected_positive_zero_and_ties():
    v = np.array([0, 0, 1, 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, np.nan])
    c = quantize_gene(v, "detected-positive")
    assert (c[:2] == 0).all() and c[-1] == MISSING and (c[2:5] == c[2]).all()
    assert c[2:13].min() >= 1 and c[2:13].max() <= 10

def test_pooled_all_negative_not_undetected():
    v = np.linspace(-5, 5, 100); c = quantize_gene(v, "pooled-all")
    assert (c >= 1).all() and (c <= 10).all() and not (c == 0).any()
    assert np.bincount(c)[1:].min() >= 9
    with pytest.raises(ValueError): quantize_gene(v, "detected-positive")

def test_edge_cases():
    assert (quantize_gene(np.zeros(5), "detected-positive") == 0).all()
    assert len(set(quantize_gene(np.full(5, 3.0), "detected-positive"))) == 1
    assert (quantize_gene(np.full(4, np.nan), "pooled-all") == MISSING).all()

def test_common_thresholds_wt_ad():
    wt = np.arange(1, 101, dtype=float); ad = wt + 50
    pooled = quantize_gene(np.concatenate([wt, ad]), "detected-positive")
    assert pooled[:100].mean() < pooled[100:].mean()  # same scale, AD shifted higher
