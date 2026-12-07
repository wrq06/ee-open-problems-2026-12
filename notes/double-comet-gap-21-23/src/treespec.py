"""Tree adjacency spectral gap helpers for the double-comet census."""
from __future__ import annotations

from typing import Iterable, List, Optional, Sequence, Tuple
import numpy as np

# OEIS A000055 free-tree counts used as sanity checks
TREE_COUNTS = {
    2: 1, 3: 1, 4: 2, 5: 3, 6: 6, 7: 11, 8: 23, 9: 47, 10: 106,
    11: 235, 12: 551, 13: 1301, 14: 3159, 15: 7741, 16: 19320,
    17: 48629, 18: 123867, 19: 317955, 20: 823065,
    21: 2144505, 22: 5623756, 23: 14828074, 24: 39299897,
}


def double_comet_adj(n: int, k: int) -> np.ndarray:
    """Adjacency matrix of balanced double comet C(k, n-2k)."""
    p = n - 2 * k
    if p < 1 or 2 * k + p != n:
        raise ValueError(f"invalid double comet n={n} k={k}")
    A = np.zeros((n, n), dtype=np.float64)
    for i in range(p - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    for j in range(k):
        A[0, p + j] = A[p + j, 0] = 1.0
        A[p - 1, p + k + j] = A[p + k + j, p - 1] = 1.0
    return A


def gap_float64(A: np.ndarray) -> float:
    w = np.linalg.eigvalsh(A)
    return float(w[-1] - w[-2])


def dc_table(n: int) -> Tuple[float, List[int], dict]:
    best = None
    best_ks: List[int] = []
    gaps = {}
    for k in range(0, (n - 2) // 2 + 1):
        g = gap_float64(double_comet_adj(n, k))
        gaps[k] = g
        if best is None or g < best - 1e-14:
            best, best_ks = g, [k]
        elif abs(g - best) <= 1e-14:
            best_ks.append(k)
    assert best is not None
    return best, best_ks, gaps


def gap_mpmath(A: np.ndarray, dps: int = 50) -> float:
    """High-precision spectral gap via mpmath (symmetric QR)."""
    import mpmath as mp

    mp.mp.dps = dps
    M = mp.matrix(A.tolist())
    # eigh for real symmetric
    ew = mp.eigsy(M, eigvals_only=True)
    ew = sorted((mp.mpf(x) for x in ew), reverse=True)
    return float(ew[0] - ew[1])


def decode_sparse6(s: str) -> np.ndarray:
    """Decode a single sparse6 string to a dense 0-1 adjacency matrix.

    Implements the sparse6 bit-stream format (McKay/nauty). No networkx.
    """
    if not s or s[0] != ":":
        raise ValueError("not sparse6")
    data = [ord(c) - 63 for c in s[1:]]
    if not data:
        raise ValueError("empty sparse6")
    if data[0] <= 62:
        n = data[0]
        idx = 1
    else:
        if len(data) < 4:
            raise ValueError("bad sparse6 n")
        n = (data[1] << 12) + (data[2] << 6) + data[3]
        idx = 4
    # bitstream
    bits: List[int] = []
    for x in data[idx:]:
        for k in range(5, -1, -1):
            bits.append((x >> k) & 1)

    def read_bits(k: int, pos: list) -> int:
        v = 0
        for _ in range(k):
            if pos[0] >= len(bits):
                return -1
            v = (v << 1) | bits[pos[0]]
            pos[0] += 1
        return v

    k = 1
    while (1 << k) < n:
        k += 1
    A = np.zeros((n, n), dtype=np.float64)
    v = 0
    pos = [0]
    while True:
        b = read_bits(1, pos)
        if b < 0:
            break
        x = read_bits(k, pos)
        if x < 0:
            break
        if b == 1:
            v += 1
        if x > v:
            v = x
        elif v < n and x < n:
            A[x, v] = A[v, x] = 1.0
        else:
            break
        if v >= n:
            break
    return A


def find_gentreeg(extra: Optional[Sequence[str]] = None) -> Optional[str]:
    """Locate gentreeg: PATH, env GENTREEG, or common relative tool paths."""
    import os
    import shutil
    from pathlib import Path

    env = os.environ.get("GENTREEG")
    if env and Path(env).is_file() and os.access(env, os.X_OK):
        return env
    which = shutil.which("gentreeg")
    if which:
        return which
    here = Path(__file__).resolve().parent
    candidates = [
        here / ".." / "tools" / "gentreeg",
        here / ".." / ".." / "tools" / "nauty27r4" / "gentreeg",
        Path("tools/nauty27r4/gentreeg"),
        Path("../tools/nauty27r4/gentreeg"),
    ]
    if extra:
        candidates = [Path(p) for p in extra] + candidates
    for c in candidates:
        c = c.resolve()
        if c.is_file() and os.access(c, os.X_OK):
            return str(c)
    return None
