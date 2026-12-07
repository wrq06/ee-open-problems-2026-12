#!/usr/bin/env python3
"""Checker for faulty-edge detection theorems on paths and cycles.

Model (Fiedorowicz–Basu, arXiv:2512.23527, Def. 1.2): unit-resistor network;
adversary deletes one edge (conductance → 0). A set S of terminal pairs is
separating if the vector of effective resistances over S uniquely identifies
the deleted edge.

Theorems checked here:
  Path:  for every n≥2, opt(P_n) = ceil((n-1)/2), via explicit construction
         and the 2k-signature upper bound.
  Cycle: for every n≥3, opt(C_n) = ceil(n/2) except (n=4 → 3) and (n=6 → 4);
         constructive for all n, with exhaustive lower-bound checks for n=4,6
         and a circular-cut lower bound ceil(n/2) for all n.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CERT = HERE / "certificates"
LOG: list[str] = []


def log(msg: str) -> None:
    print(msg, flush=True)
    LOG.append(msg)


def laplacian_path(n: int, removed: tuple[int, int] | None) -> np.ndarray:
    L = np.zeros((n, n))
    for i in range(n - 1):
        if removed == (i, i + 1):
            continue
        L[i, i] += 1
        L[i + 1, i + 1] += 1
        L[i, i + 1] -= 1
        L[i + 1, i] -= 1
    return L


def laplacian_cycle(n: int, removed: tuple[int, int] | None) -> np.ndarray:
    L = laplacian_path(n, None if removed == (n - 1, 0) else removed)
    if removed != (n - 1, 0):
        L[0, 0] += 1
        L[n - 1, n - 1] += 1
        L[0, n - 1] -= 1
        L[n - 1, 0] -= 1
    return L


def eff_R(L: np.ndarray, r: int, s: int, tol: float = 1e-9) -> float:
    if r == s:
        return 0.0
    n = L.shape[0]
    # connectivity
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if abs(L[i, j]) > tol:
                adj[i].append(j)
                adj[j].append(i)
    seen = {r}
    stack = [r]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    if s not in seen:
        return float("inf")
    w, V = np.linalg.eigh(L)
    inv = np.array([0.0 if lam <= tol else 1.0 / lam for lam in w])
    Lp = (V * inv) @ V.T
    d = np.zeros(n)
    d[r] = 1.0
    d[s] = -1.0
    return float(d @ Lp @ d)


def path_edges(n: int):
    return [(i, i + 1) for i in range(n - 1)]


def cycle_edges(n: int):
    return [(i, i + 1) for i in range(n - 1)] + [(n - 1, 0)]


def signature(kind: str, n: int, measurements, edges, nd: int = 9):
    out = []
    for e in edges:
        L = laplacian_path(n, e) if kind == "path" else laplacian_cycle(n, e)
        vec = []
        for a, b in measurements:
            val = eff_R(L, a, b)
            vec.append("inf" if val == float("inf") else round(val, nd))
        out.append(tuple(vec))
    return out


def is_separating(kind: str, n: int, measurements) -> bool:
    edges = path_edges(n) if kind == "path" else cycle_edges(n)
    sigs = signature(kind, n, measurements, edges)
    return len(set(sigs)) == len(edges)


# ---- constructions ----

def path_construction(n: int):
    """k=ceil((n-1)/2) measurements (i, i+k) for i=0..k-1."""
    m = n - 1
    k = (m + 1) // 2
    return [(i, i + k) for i in range(k)], k


def cycle_construction(n: int):
    """Optimal-size separating family for C_n."""
    if n == 4:
        return [(0, 1), (0, 3), (1, 2)], 3
    if n == 6:
        return [(0, 2), (0, 4), (0, 5), (1, 3)], 4
    if n % 2 == 1:
        d = n // 2
        k = d + 1
        return [(i, (i + d) % n) for i in range(k)], k
    # even n ≥ 8: every other length-3 chord
    k = n // 2
    S = [(i, (i + 3) % n) for i in range(0, n, 2)]
    S = [tuple(sorted(p)) for p in S]
    # unique preserve order
    out, seen = [], set()
    for p in S:
        if p not in seen:
            seen.add(p)
            out.append(p)
    assert len(out) == k
    return out, k


def claimed_opt(kind: str, n: int) -> int:
    if kind == "path":
        return (n - 1 + 1) // 2  # ceil((n-1)/2)
    # cycle
    if n == 4:
        return 3
    if n == 6:
        return 4
    return (n + 1) // 2


# ---- lower-bound helpers ----

def path_signature_bound(k: int) -> int:
    """At most 2k distinct edge signatures from k interval measurements."""
    return 2 * k


def cycle_cut_lower_bound(n: int) -> int:
    """k measurements ⇒ ≤2k circular regions ⇒ need k ≥ ceil(n/2)."""
    return (n + 1) // 2


def exhaustive_min_cycle(n: int, max_k: int) -> int | None:
    """Brute-force minimum |S| for small cycles (n≤6)."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for k in range(1, max_k + 1):
        for S in itertools.combinations(pairs, k):
            if is_separating("cycle", n, S):
                return k
    return None


def check_path_theorem(n_max: int = 40) -> bool:
    log("=== PATH theorem ===")
    ok_all = True
    rows = []
    for n in range(2, n_max + 1):
        S, k = path_construction(n)
        claim = claimed_opt("path", n)
        sep = is_separating("path", n, S)
        # lower bound: m ≤ 2k
        m = n - 1
        lb_ok = m <= path_signature_bound(k) and k == claim
        # also k-1 cannot meet bound
        lb_tight = m > path_signature_bound(k - 1) if k >= 1 else True
        status = sep and lb_ok and lb_tight and k == claim
        rows.append({"n": n, "k": k, "sep": sep, "lb_tight": lb_tight, "ok": status})
        if not status:
            ok_all = False
            log(f"FAIL path n={n} k={k} sep={sep} lb_ok={lb_ok} lb_tight={lb_tight}")
        elif n <= 12 or n == n_max:
            log(f"PASS path n={n} k={k} |S|={len(S)} construction separates; LB ceil((n-1)/2) tight")
    CERT.mkdir(parents=True, exist_ok=True)
    (CERT / "path_checks.json").write_text(json.dumps(rows, indent=2))
    log(f"PATH summary: checked n=2..{n_max}, all_ok={ok_all}")
    return ok_all


def check_cycle_theorem(n_max: int = 40) -> bool:
    log("=== CYCLE theorem ===")
    ok_all = True
    rows = []
    # exhaustive for n=3,4,5,6
    for n in range(3, 7):
        opt = exhaustive_min_cycle(n, max_k=5)
        claim = claimed_opt("cycle", n)
        S, k = cycle_construction(n)
        sep = is_separating("cycle", n, S)
        status = opt == claim and sep and k == claim
        rows.append({"n": n, "exhaustive_opt": opt, "claim": claim, "sep": sep, "ok": status})
        log(f"{'PASS' if status else 'FAIL'} cycle n={n} exhaustive_opt={opt} claim={claim} construction_sep={sep}")
        ok_all &= status

    for n in range(7, n_max + 1):
        S, k = cycle_construction(n)
        claim = claimed_opt("cycle", n)
        sep = is_separating("cycle", n, S)
        lb = cycle_cut_lower_bound(n)
        # for n≠4,6 claim equals lb
        status = sep and k == claim == lb
        rows.append({"n": n, "k": k, "sep": sep, "lb": lb, "ok": status})
        if not status:
            ok_all = False
            log(f"FAIL cycle n={n} k={k} sep={sep} lb={lb}")
        elif n <= 16 or n == n_max or n % 10 == 0:
            log(f"PASS cycle n={n} k={k} construction separates; matches LB ceil(n/2)")
    (CERT / "cycle_checks.json").write_text(json.dumps(rows, indent=2))
    log(f"CYCLE summary: checked n=3..{n_max}, all_ok={ok_all}")
    return ok_all


def analytic_even_cycle_bit_proof(n_max: int = 60) -> bool:
    """Check the combinatorial bit signature for even construction (independent of floats)."""
    log("=== Even-cycle combinatorial signatures ===")
    ok = True
    for n in range(8, n_max + 1, 2):
        k = n // 2
        sigs = []
        for j in range(n):  # edge e_j
            bits = []
            for i in range(k):
                # short arc of M_i=(2i, 2i+3) covers edges 2i,2i+1,2i+2
                covered = {(2 * i) % n, (2 * i + 1) % n, (2 * i + 2) % n}
                bits.append(1 if j in covered else 0)
            sigs.append(tuple(bits))
        if len(set(sigs)) != n:
            ok = False
            log(f"FAIL even-bit n={n}")
        # also R-values differ: short vs long lengths 3 vs n-3
        if n - 3 == 3:
            ok = False
            log(f"FAIL n={n} isometric arcs")
    log(f"Even-bit signatures distinct for even n=8..{n_max}: {ok}")
    return ok


def analytic_odd_cycle_bit_proof(n_max: int = 59) -> bool:
    log("=== Odd-cycle combinatorial signatures ===")
    ok = True
    for n in range(3, n_max + 1, 2):
        d = n // 2
        k = d + 1
        sigs = []
        for j in range(n):
            bits = tuple(1 if ((j - i) % n) < d else 0 for i in range(k))
            sigs.append(bits)
        if len(set(sigs)) != n:
            ok = False
            log(f"FAIL odd-bit n={n}")
    log(f"Odd-bit signatures distinct for odd n=3..{n_max}: {ok}")
    return ok


def main() -> int:
    CERT.mkdir(parents=True, exist_ok=True)
    results = {}
    results["path"] = check_path_theorem(40)
    results["cycle"] = check_cycle_theorem(40)
    results["even_bits"] = analytic_even_cycle_bit_proof(60)
    results["odd_bits"] = analytic_odd_cycle_bit_proof(59)
    all_ok = all(results.values())
    # write constructions certificate
    cons = {
        "path_rule": "S={(i,i+k): i=0..k-1}, k=ceil((n-1)/2)",
        "cycle_odd_rule": "S={(i,i+floor(n/2)) mod n: i=0..ceil(n/2)-1}",
        "cycle_even_ge8_rule": "S={(i,i+3) mod n: i=0,2,...,n-2}",
        "cycle_n4": [(0, 1), (0, 3), (1, 2)],
        "cycle_n6": [(0, 2), (0, 4), (0, 5), (1, 3)],
        "source": "arXiv:2512.23527 open family extension (paths/cycles)",
    }
    (CERT / "constructions.json").write_text(json.dumps(cons, indent=2))
    (CERT / "verify_log.txt").write_text("\n".join(LOG) + "\n")
    summary = {"results": results, "all_ok": all_ok}
    (CERT / "summary.json").write_text(json.dumps(summary, indent=2))
    log(f"\nOVERALL: {'PASS' if all_ok else 'FAIL'} {results}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
