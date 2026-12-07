"""Exact unit-resistor effective resistances via a grounded Laplacian inverse."""
from __future__ import annotations

import itertools
from fractions import Fraction
from typing import Iterable, List, Sequence, Tuple

Edge = Tuple[int, int]


def pairwise_resistances(
    n_verts: int,
    edges: Sequence[Edge],
    terminals: Sequence[int],
) -> List[Fraction]:
    """Return R(i,j) for all pairs among terminals, as exact Fractions.

    Uses the Moore–Penrose formula realized by grounding vertex 0:
    R(a,b) = G(a,a) + G(b,b) - 2 G(a,b), where G is the inverse of the
    Laplacian with row/column 0 deleted (G(0,·)=G(·,0)=0).
    """
    N = n_verts
    L = [[0] * N for _ in range(N)]
    for u, v in edges:
        if u == v:
            raise ValueError("loops are forbidden")
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1

    idx = list(range(1, N))
    m = N - 1
    A = [[Fraction(L[i][j]) for j in idx] for i in idx]
    # Augment with identity and row-reduce to invert.
    M = [row[:] + [Fraction(int(i == j)) for j in range(m)] for i, row in enumerate(A)]
    for col in range(m):
        piv = None
        for r in range(col, m):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("Laplacian reduced matrix singular (graph disconnected?)")
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        M[col] = [x / div for x in M[col]]
        for r in range(m):
            if r == col:
                continue
            fac = M[r][col]
            if fac != 0:
                M[r] = [M[r][c] - fac * M[col][c] for c in range(2 * m)]
    inv = [[M[i][m + j] for j in range(m)] for i in range(m)]
    pos = {v: i for i, v in enumerate(idx)}

    def entry(u: int, v: int) -> Fraction:
        if u == 0 or v == 0:
            return Fraction(0)
        return inv[pos[u]][pos[v]]

    out: List[Fraction] = []
    for a, b in itertools.combinations(terminals, 2):
        out.append(entry(a, a) + entry(b, b) - 2 * entry(a, b))
    return out


def degrees(n_verts: int, edges: Sequence[Edge]) -> List[int]:
    deg = [0] * n_verts
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return deg


def has_forbidden_deg2_terminal(n_terminals: int, edges: Sequence[Edge]) -> bool:
    """True if some terminal of degree 2 has both distinct neighbors also terminals."""
    from collections import defaultdict

    g = defaultdict(list)
    deg = [0] * (max(max(e) for e in edges) + 1)
    for u, v in edges:
        g[u].append(v)
        g[v].append(u)
        deg[u] += 1
        deg[v] += 1
    for t in range(n_terminals):
        if deg[t] == 2:
            nbrs = set(g[t])
            if len(nbrs) == 2 and all(x < n_terminals for x in nbrs):
                return True
    return False


def ceil_three_halves(n: int) -> int:
    return (3 * n + (n % 2)) // 2
