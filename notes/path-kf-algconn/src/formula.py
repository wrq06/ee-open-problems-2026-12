"""Optimal path weights for max algebraic connectivity at fixed Kirchhoff index."""
from __future__ import annotations

import math
from typing import List, Tuple


def f(j: int, n: int) -> float:
    if j <= 0 or j >= n:
        return 0.0
    return math.sqrt(j * (n - j))


def delta(j: int, n: int) -> float:
    """Unnormalized optimal edge resistance on edge j (1..n-1)."""
    return 2.0 - f(j + 1, n) / f(j, n) - f(j - 1, n) / f(j, n)


def optimal_resistances(n: int) -> List[float]:
    return [delta(j, n) for j in range(1, n)]


def maximal_product(n: int) -> float:
    """Max of lambda_2 * Kf over positive edge resistances on P_n."""
    return sum(j * (n - j) * delta(j, n) for j in range(1, n))


def maximal_product_closed(n: int) -> float:
    """Equivalent form: n(n^2-1)/3 - 2 * sum_{j=1}^{n-2} sqrt(j(j+1)(n-j)(n-j-1))."""
    s = n * (n * n - 1) / 3.0
    cross = 0.0
    for j in range(1, n - 1):
        cross += math.sqrt(j * (j + 1) * (n - j) * (n - j - 1))
    return s - 2.0 * cross


def kirchhoff_path(r: List[float]) -> float:
    n = len(r) + 1
    return sum(r[k] * (k + 1) * (n - (k + 1)) for k in range(len(r)))


def algebraic_connectivity(r: List[float]) -> float:
    import numpy as np

    n = len(r) + 1
    c = [1.0 / x for x in r]
    L = np.zeros((n, n))
    for i, ci in enumerate(c):
        L[i, i] += ci
        L[i + 1, i + 1] += ci
        L[i, i + 1] -= ci
        L[i + 1, i] -= ci
    ev = np.linalg.eigvalsh(L)
    return float(ev[1])


def product(r: List[float]) -> float:
    return algebraic_connectivity(r) * kirchhoff_path(r)
