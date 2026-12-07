#!/usr/bin/env python3
"""Float-screen + exact-verify Kirchhoff Soltes graphs among biconnected graphs.

A graph is Kirchhoff Soltes iff Kf(G)=Kf(G-v) for every vertex v
(requires G-v connected for all v, i.e. G is 2-connected).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from numpy.linalg import eigvalsh, LinAlgError

try:
    import sympy as sp
except ImportError:
    sp = None


def parse_graph6(line: str) -> np.ndarray:
    """Parse a single graph6 line to a dense 0/1 adjacency matrix (float64)."""
    s = line.strip()
    if not s:
        raise ValueError("empty")
    if s.startswith(">>graph6<<"):
        s = s[10:]
    data = [ord(c) - 63 for c in s]
    n = data[0]
    if n >= 63:
        raise ValueError("extended graph6 not supported")
    A = np.zeros((n, n), dtype=np.float64)
    bits = []
    for x in data[1:]:
        for b in range(5, -1, -1):
            bits.append((x >> b) & 1)
    k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]:
                A[i, j] = A[j, i] = 1.0
            k += 1
    return A


def laplacian(A: np.ndarray) -> np.ndarray:
    d = A.sum(axis=1)
    return np.diag(d) - A


def kf_float(L: np.ndarray, eps: float = 1e-9) -> float:
    w = eigvalsh(L)
    w = w[w > eps]
    n = L.shape[0]
    if w.size != n - 1:
        # singular beyond kernel / disconnected
        return float("nan")
    return float(n * np.sum(1.0 / w))


def is_soltes_float(A: np.ndarray, tol: float = 1e-6) -> bool:
    n = A.shape[0]
    L = laplacian(A)
    try:
        k0 = kf_float(L)
    except LinAlgError:
        return False
    if not np.isfinite(k0):
        return False
    for v in range(n):
        mask = np.ones(n, dtype=bool)
        mask[v] = False
        A2 = A[np.ix_(mask, mask)]
        # G-v must be connected: check kernel of Laplacian is 1-dim
        L2 = laplacian(A2)
        k1 = kf_float(L2)
        if not np.isfinite(k1):
            return False
        if abs(k0 - k1) > tol:
            return False
    return True


def spanning_trees(L: sp.Matrix) -> sp.Integer:
    """Any cofactor of Laplacian = number of spanning trees."""
    n = L.rows
    if n == 1:
        return sp.Integer(1)
    M = L[: n - 1, : n - 1]
    return sp.Integer(M.det())


def resistance_exact(L: sp.Matrix, i: int, j: int, tau: sp.Integer) -> sp.Rational:
    """r_ij = det(L without rows/cols i,j) / tau."""
    if i == j:
        return sp.Rational(0)
    n = L.rows
    idx = [k for k in range(n) if k != i and k != j]
    if not idx:
        return sp.Rational(0)
    M = L.extract(idx, idx)
    return sp.Rational(M.det(), tau)


def kf_exact(A_int: list[list[int]]) -> sp.Rational:
    n = len(A_int)
    L = sp.zeros(n)
    for i in range(n):
        deg = 0
        for j in range(n):
            if i == j:
                continue
            if A_int[i][j]:
                L[i, j] = -1
                deg += 1
        L[i, i] = deg
    tau = spanning_trees(L)
    if tau == 0:
        raise ValueError("disconnected")
    s = sp.Rational(0)
    for i in range(n):
        for j in range(i + 1, n):
            s += resistance_exact(L, i, j, tau)
    return sp.together(s)


def adj_int(A: np.ndarray) -> list[list[int]]:
    n = A.shape[0]
    return [[int(A[i, j]) for j in range(n)] for i in range(n)]


def is_soltes_exact(A: np.ndarray) -> tuple[bool, dict]:
    if sp is None:
        raise RuntimeError("sympy required for exact check")
    n = A.shape[0]
    Ai = adj_int(A)
    k0 = kf_exact(Ai)
    details = {"Kf": str(k0), "per_vertex": []}
    ok = True
    for v in range(n):
        Ai2 = [row[:v] + row[v + 1 :] for r, row in enumerate(Ai) if r != v]
        k1 = kf_exact(Ai2)
        details["per_vertex"].append({"v": v, "Kf_Gv": str(k1), "equal": bool(k1 == k0)})
        if k1 != k0:
            ok = False
            break
    details["is_soltes"] = ok
    return ok, details


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--tol", type=float, default=1e-6)
    ap.add_argument("--mod", type=int, default=1)
    ap.add_argument("--res", type=int, default=0)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--max-edges", type=int, default=None)
    ap.add_argument("--min-edges", type=int, default=None)
    args = ap.parse_args()

    # Read graph6 from stdin (fed by nauty-geng)
    t0 = time.time()
    n_seen = 0
    n_float_hit = 0
    exact_hits = []
    float_hits_g6 = []

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        n_seen += 1
        A = parse_graph6(line)
        if A.shape[0] != args.n:
            raise SystemExit(f"n mismatch: {A.shape[0]} vs {args.n}")
        if not is_soltes_float(A, tol=args.tol):
            continue
        n_float_hit += 1
        float_hits_g6.append(line)
        ok, det = is_soltes_exact(A)
        if ok:
            exact_hits.append({"graph6": line, "details": det})

        if n_seen % 200000 == 0:
            print(
                f"[progress n={args.n} res={args.res}/{args.mod}] "
                f"seen={n_seen} float_hits={n_float_hit} exact={len(exact_hits)} "
                f"elapsed={time.time()-t0:.1f}s",
                file=sys.stderr,
                flush=True,
            )

    result = {
        "n": args.n,
        "res": args.res,
        "mod": args.mod,
        "tol": args.tol,
        "graphs_seen": n_seen,
        "float_hits": n_float_hit,
        "float_hits_graph6": float_hits_g6,
        "exact_soltes": exact_hits,
        "elapsed_sec": time.time() - t0,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2))
    print(json.dumps({k: result[k] for k in ("n", "graphs_seen", "float_hits", "exact_soltes", "elapsed_sec")}, indent=2, default=str))


if __name__ == "__main__":
    main()
