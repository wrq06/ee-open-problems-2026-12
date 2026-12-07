#!/usr/bin/env python3
"""Screen connected graphs for equiresistance (all edges same effective resistance)."""
from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.linalg import solve, LinAlgError

try:
    import sympy as sp
except ImportError:
    sp = None


def parse_graph6(line: str) -> np.ndarray:
    s = line.strip()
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


def edges_of(A: np.ndarray) -> list[tuple[int, int]]:
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0.5]


def is_equi_float(A: np.ndarray, tol: float = 1e-8) -> tuple[bool, float | None]:
    """Return (ok, common_r_or_None). Uses grounded Laplacian at vertex 0."""
    n = A.shape[0]
    edges = edges_of(A)
    if not edges:
        return True, 0.0
    m = len(edges)
    target = (n - 1) / m
    deg = A.sum(axis=1)
    L = np.diag(deg) - A
    # If disconnected, fail
    Lg = L[1:, 1:]
    try:
        # quick connectivity: try factor
        for i, j in edges:
            b = np.zeros(n)
            b[i] = 1.0
            b[j] = -1.0
            v = np.zeros(n)
            v[1:] = solve(Lg, b[1:])
            r = float(v[i] - v[j])
            if abs(r - target) > tol:
                return False, None
    except LinAlgError:
        return False, None
    return True, target


def laplacian_sym(A: np.ndarray) -> "sp.Matrix":
    n = A.shape[0]
    L = sp.zeros(n)
    for i in range(n):
        deg = 0
        for j in range(n):
            if i == j:
                continue
            if A[i, j] > 0.5:
                L[i, j] = -1
                deg += 1
        L[i, i] = deg
    return L


def resistance_exact(L: "sp.Matrix", i: int, j: int) -> "sp.Rational":
    """r_ij via cofactors: det(L[{i,j}^c]) / tau."""
    n = L.rows
    if i == j:
        return sp.Rational(0)
    # tau = any cofactor
    tau = L[: n - 1, : n - 1].det()
    idx = [k for k in range(n) if k != i and k != j]
    if not idx:
        return sp.Rational(0)
    num = L.extract(idx, idx).det()
    return sp.Rational(num, tau)


def is_equi_exact(A: np.ndarray) -> tuple[bool, dict]:
    if sp is None:
        raise RuntimeError("sympy required")
    n = int(A.shape[0])
    edges = edges_of(A)
    m = len(edges)
    target = sp.Rational(n - 1, m) if m else sp.Rational(0)
    L = laplacian_sym(A)
    # spanning trees
    tau = L[: n - 1, : n - 1].det()
    if tau == 0:
        return False, {"error": "disconnected", "n": n, "m": m}
    vals = []
    ok = True
    for i, j in edges:
        # use same formula as resistance_exact
        idx = [k for k in range(n) if k != i and k != j]
        num = L.extract(idx, idx).det() if idx else 0
        r = sp.Rational(num, tau)
        vals.append({"edge": [i, j], "r": str(r)})
        if r != target:
            ok = False
            break
    deg = [int(A[i].sum()) for i in range(n)]
    return ok, {
        "n": n,
        "m": m,
        "target": str(target),
        "tau": str(tau),
        "degrees": deg,
        "is_equiresistant": ok,
        "edge_resistances": vals if ok else vals[:3],
    }


def classify(A: np.ndarray) -> str:
    n = A.shape[0]
    m = len(edges_of(A))
    cyclomatic = m - n + 1
    deg = A.sum(1)
    if cyclomatic == 0:
        return "tree"
    if cyclomatic == 1:
        return "unicyclic"
    if cyclomatic == 2:
        # two cycles sharing a vertex?
        # cut vertices?
        return "bicyclic"
    if np.allclose(deg, deg[0]):
        return f"c{cyclomatic}_regular_deg{int(deg[0])}"
    return f"c{cyclomatic}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--res", type=int, default=0)
    ap.add_argument("--mod", type=int, default=1)
    args = ap.parse_args()

    t0 = time.time()
    seen = 0
    float_hits = 0
    exact_hits = []
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        seen += 1
        A = parse_graph6(line)
        okf, _ = is_equi_float(A, tol=args.tol)
        if not okf:
            continue
        float_hits += 1
        oke, det = is_equi_exact(A)
        if oke:
            exact_hits.append(
                {
                    "graph6": line,
                    "class": classify(A),
                    "details": det,
                }
            )
        if seen % 500000 == 0:
            print(
                f"[n={args.n} {args.res}/{args.mod}] seen={seen} float={float_hits} exact={len(exact_hits)} t={time.time()-t0:.1f}s",
                file=sys.stderr,
                flush=True,
            )

    out = {
        "n": args.n,
        "res": args.res,
        "mod": args.mod,
        "tol": args.tol,
        "graphs_seen": seen,
        "float_hits": float_hits,
        "exact_equiresistant": exact_hits,
        "elapsed_sec": time.time() - t0,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2))
    # compact stdout
    print(
        json.dumps(
            {
                "n": args.n,
                "graphs_seen": seen,
                "float_hits": float_hits,
                "exact_count": len(exact_hits),
                "exact_graph6": [h["graph6"] for h in exact_hits],
                "classes": [h["class"] for h in exact_hits],
                "elapsed_sec": out["elapsed_sec"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
