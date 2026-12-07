#!/usr/bin/env python3
"""Verify opt(W_n)=2 (n≥4) and opt(W_3)=3 for open-circuit fault ID on wheels.

Construction: measure hub–rim pairs (0,h) and (1,h).
R0h / R1h after deleting one edge admit closed forms via the Green function
of the grounded rim operator 3I−A_{C_n} (Sherman–Morrison).
"""
from __future__ import annotations
import json, itertools, sys
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
CERT = HERE / "certificates"
LOG: list[str] = []

def log(msg: str) -> None:
    print(msg, flush=True)
    LOG.append(msg)

def G_matrix(n: int):
    A = sp.zeros(n)
    for i in range(n):
        A[i, i] = 3
        A[i, (i + 1) % n] -= 1
        A[i, (i - 1) % n] -= 1
    return A.inv().applyfunc(sp.simplify)

def green_signatures(n: int):
    G = G_matrix(n)
    alpha = G[0, 0]
    one = sp.simplify(1 - alpha)
    delta = sp.simplify(1 - 2 * alpha + 2 * G[0, 1])
    spoke = []
    for t in range(n):
        s0 = sp.simplify(alpha + G[0, t] ** 2 / one)
        s1 = sp.simplify(alpha + G[1, t] ** 2 / one)
        spoke.append((s0, s1))
    rim = []
    for t in range(n):
        r0 = sp.simplify(alpha + (G[0, t] - G[0, (t + 1) % n]) ** 2 / delta)
        r1 = sp.simplify(alpha + (G[1, t] - G[1, (t + 1) % n]) ** 2 / delta)
        rim.append((r0, r1))
    return {
        "alpha": alpha,
        "delta": delta,
        "one_minus_alpha": one,
        "spoke": spoke,
        "rim": rim,
        "G_row0": [G[0, j] for j in range(n // 2 + 1)],
    }

def check_green(n_max: int = 40) -> bool:
    log("=== Green-function construction (exact) ===")
    rows = []
    ok_all = True
    for n in range(4, n_max + 1):
        t = green_signatures(n)
        # G decay on 0..floor(n/2)
        g = t["G_row0"]
        decay = all(sp.simplify(g[i] - g[i + 1]) > 0 for i in range(len(g) - 1))
        su = len(set(t["spoke"]))
        ru = len(set(t["rim"]))
        inter = set(t["spoke"]) & set(t["rim"])
        # |d0-d1|<=1 style: ordered distances injective for spokes via unique recovery
        # (checked by su==n)
        ok = decay and su == n and ru == n and len(inter) == 0
        rows.append({
            "n": n, "decay": bool(decay), "spoke_unique": su, "rim_unique": ru,
            "intersection": len(inter), "ok": ok,
            "alpha": str(t["alpha"]), "delta": str(t["delta"]),
        })
        if n <= 12 or n == n_max or not ok:
            log(f"{'PASS' if ok else 'FAIL'} green n={n} decay={decay} spoke={su}/{n} rim={ru}/{n} inter={len(inter)}")
        ok_all &= ok
    CERT.mkdir(parents=True, exist_ok=True)
    (CERT / "green_checks.json").write_text(json.dumps(rows, indent=2))
    log(f"Green summary n=4..{n_max}: all_ok={ok_all}")
    return ok_all

def laplacian_np(n, removed=None):
    hub = n
    N = n + 1
    L = np.zeros((N, N))
    edges = [(i, (i + 1) % n) for i in range(n)] + [(i, hub) for i in range(n)]
    for u, v in edges:
        if removed is not None and tuple(sorted((u, v))) == tuple(sorted(removed)):
            continue
        L[u, u] += 1; L[v, v] += 1; L[u, v] -= 1; L[v, u] -= 1
    return L

def eff_R(L, r, s, tol=1e-10):
    if r == s:
        return 0.0
    n = L.shape[0]
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if abs(L[i, j]) > tol:
                adj[i].append(j); adj[j].append(i)
    seen = {r}; st = [r]
    while st:
        u = st.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v); st.append(v)
    if s not in seen:
        return float("inf")
    w, V = np.linalg.eigh(L)
    inv = np.array([0.0 if lam <= tol else 1.0 / lam for lam in w])
    Lp = (V * inv) @ V.T
    d = np.zeros(n); d[r] = 1.0; d[s] = -1.0
    return float(d @ Lp @ d)

def check_one_probe_lb(n_max: int = 30) -> bool:
    log("=== Lower bound: every single probe collides (n=4..N) ===")
    ok_all = True
    rows = []
    for n in range(4, n_max + 1):
        N = n + 1
        edges = [(i, (i + 1) % n) for i in range(n)] + [(i, n) for i in range(n)]
        bad = []
        for a, b in itertools.combinations(range(N), 2):
            cols = []
            for e in edges:
                L = laplacian_np(n, e)
                cols.append(round(eff_R(L, a, b), 9))
            if len(set(cols)) == len(edges):
                bad.append((a, b))
        ok = len(bad) == 0
        rows.append({"n": n, "separating_singletons": bad, "ok": ok})
        if n <= 10 or n == n_max or not ok:
            log(f"{'PASS' if ok else 'FAIL'} one-probe LB n={n} bad={bad}")
        ok_all &= ok
    (CERT / "one_probe_lb.json").write_text(json.dumps(rows, indent=2))
    return ok_all

def check_W3() -> bool:
    log("=== W_3 exhaustive ===")
    n = 3
    edges = [(i, (i + 1) % n) for i in range(n)] + [(i, n) for i in range(n)]
    pairs = list(itertools.combinations(range(4), 2))
    def sep(S):
        cols = []
        for e in edges:
            L = laplacian_np(n, e)
            cols.append(tuple(round(eff_R(L, a, b), 10) for a, b in S))
        return len(set(cols)) == len(edges)
    found = None
    for k in range(1, 5):
        for S in itertools.combinations(pairs, k):
            if sep(S):
                found = (k, S)
                break
        if found:
            break
    ok = found is not None and found[0] == 3
    log(f"{'PASS' if ok else 'FAIL'} W3 opt={found}")
    (CERT / "W3.json").write_text(json.dumps({"opt": found[0] if found else None, "S": found[1] if found else None}, indent=2, default=list))
    return ok

def check_distance_lemma(n_max: int = 60) -> bool:
    """(dist(0,t), dist(1,t)) uniquely determines t on C_n for all t."""
    log("=== Distance lemma (spoke locating) ===")
    ok_all = True
    for n in range(3, n_max + 1):
        seen = {}
        bad = False
        for t in range(n):
            d0 = min(t % n, (-t) % n)
            d1 = min((t - 1) % n, (1 - t) % n)
            key = (d0, d1)
            if key in seen:
                bad = True
                break
            seen[key] = t
        ok = (not bad) and len(seen) == n
        if n <= 12 or n == n_max or not ok:
            log(f"{'PASS' if ok else 'FAIL'} dist-lemma n={n}")
        ok_all &= ok
    return ok_all

def main() -> int:
    CERT.mkdir(parents=True, exist_ok=True)
    r1 = check_distance_lemma(80)
    r2 = check_green(40)
    r3 = check_one_probe_lb(24)
    r4 = check_W3()
    all_ok = r1 and r2 and r3 and r4
    summary = {"dist_lemma": r1, "green": r2, "one_probe_lb": r3, "W3": r4, "all_ok": all_ok}
    (CERT / "summary.json").write_text(json.dumps(summary, indent=2))
    (CERT / "verify_log.txt").write_text("\n".join(LOG) + "\n")
    (CERT / "constructions.json").write_text(json.dumps({
        "for_n_ge_4": "S={(0,hub),(1,hub)}",
        "W3": "any 3 edges of K4 that separate; exhaustive opt=3",
        "model": "Fiedorowicz–Basu arXiv:2512.23527 open-circuit single edge deletion",
    }, indent=2))
    log(f"\nOVERALL: {'PASS' if all_ok else 'FAIL'} {summary}")
    return 0 if all_ok else 1

if __name__ == "__main__":
    sys.exit(main())
