"""Straight linear k-tree end-to-end resistance helpers."""
from __future__ import annotations

from fractions import Fraction
from typing import List, Tuple

import numpy as np


def S(k: int) -> int:
    """sum_{j=1}^k j^2 = k(k+1)(2k+1)/6."""
    return k * (k + 1) * (2 * k + 1) // 6


def laplacian_linear_k_tree(n: int, k: int) -> np.ndarray:
    L = np.zeros((n, n), dtype=object)
    for i in range(n):
        for j in range(i + 1, min(n, i + k + 1)):
            L[i, i] += 1
            L[j, j] += 1
            L[i, j] -= 1
            L[j, i] -= 1
    return L


def resistance_end_to_end_float(n: int, k: int) -> float:
    """r(1,n) via grounded Laplacian (float64)."""
    L = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, min(n, i + k + 1)):
            L[i, i] += 1
            L[j, j] += 1
            L[i, j] -= 1
            L[j, i] -= 1
    M = L[1:, 1:]
    b = np.zeros(n - 1)
    b[-1] = -1.0
    v = np.linalg.solve(M, b)
    return float(-v[-1])


def resistance_end_to_end_fraction(n: int, k: int) -> Fraction:
    """Exact r(1,n) as Fraction via integer Bareiss-free LU over rationals (numpy object + Fraction)."""
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, min(n, i + k + 1)):
            L[i][i] += 1
            L[j][j] += 1
            L[i][j] -= 1
            L[j][i] -= 1
    # Delete row/col 0; solve M v = e with e[-1]=-1
    m = n - 1
    M = [[L[i + 1][j + 1] for j in range(m)] for i in range(m)]
    b = [Fraction(0)] * m
    b[-1] = Fraction(-1)
    # Gaussian elimination
    for col in range(m):
        # pivot
        piv = col
        while piv < m and M[piv][col] == 0:
            piv += 1
        if piv == m:
            raise RuntimeError("singular")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            b[col], b[piv] = b[piv], b[col]
        pivot = M[col][col]
        for r in range(col + 1, m):
            if M[r][col] == 0:
                continue
            factor = M[r][col] / pivot
            for c in range(col, m):
                M[r][c] -= factor * M[col][c]
            b[r] -= factor * b[col]
    # back sub
    v = [Fraction(0)] * m
    for i in range(m - 1, -1, -1):
        s = b[i]
        for j in range(i + 1, m):
            s -= M[i][j] * v[j]
        v[i] = s / M[i][i]
    return -v[-1]


def cut_current_affine(A: Fraction, k: int) -> Fraction:
    """Net rightward current across a bulk cut for voltage v_i = A*i."""
    # Each length-d edge carries current A*d; d such edges cross each cut.
    return A * sum(Fraction(d * d) for d in range(1, k + 1))
