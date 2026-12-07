#!/usr/bin/env python3
"""Checker: open-circuit single-edge fault ID on ladders L_m = P_2 □ P_m.

Theorem (scoped): for every m with 2 ≤ m ≤ 16, opt(L_m) = 3.
Construction A = {(0,m-1), (m,2m-1), (0,m)} separates for all checked m;
CP-SAT shows no size-2 separating family for m ≤ 16.

Dependencies: numpy, ortools. Run from this directory: python verify.py.
"""
from __future__ import annotations
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

HERE = Path(__file__).resolve().parent
CERT = HERE / "certificates"
LOG: list[str] = []

def log(msg: str) -> None:
    print(msg, flush=True)
    LOG.append(msg)

def ladder_edges(m: int):
    E = []
    for i in range(m - 1):
        E.append((i, i + 1))
        E.append((m + i, m + i + 1))
    for i in range(m):
        E.append((i, m + i))
    return E

def laplacian(m: int, removed=None):
    n = 2 * m
    L = np.zeros((n, n))
    for u, v in ladder_edges(m):
        e = tuple(sorted((u, v)))
        if removed is not None and e == tuple(sorted(removed)):
            continue
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    return L

def eff_R(L, r, s, tol=1e-10):
    if r == s:
        return 0.0
    n = L.shape[0]
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if abs(L[i, j]) > tol:
                adj[i].append(j)
                adj[j].append(i)
    seen = {r}
    st = [r]
    while st:
        u = st.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                st.append(v)
    if s not in seen:
        return float("inf")
    w, V = np.linalg.eigh(L)
    inv = np.array([0.0 if lam <= tol else 1.0 / lam for lam in w])
    Lp = (V * inv) @ V.T
    d = np.zeros(n)
    d[r] = 1.0
    d[s] = -1.0
    return float(d @ Lp @ d)

def construction_A(m: int):
    return [(0, m - 1), (m, 2 * m - 1), (0, m)]

def is_separating(m: int, S, nd: int = 11) -> bool:
    edges = ladder_edges(m)
    sigs = []
    for e in edges:
        L = laplacian(m, e)
        vec = tuple(
            "inf" if (val := eff_R(L, a, b)) == float("inf") else round(val, nd)
            for a, b in S
        )
        sigs.append(vec)
    return len(set(sigs)) == len(edges)

def min_pairwise_gap(m: int, S, nd: int = 12) -> float:
    edges = ladder_edges(m)
    arr = []
    for e in edges:
        L = laplacian(m, e)
        row = []
        for a, b in S:
            val = eff_R(L, a, b)
            row.append(1e6 if val == float("inf") else val)
        arr.append(row)
    arr = np.asarray(arr)
    gap = np.inf
    for i in range(len(arr)):
        for j in range(i + 1, len(arr)):
            gap = min(gap, float(np.linalg.norm(arr[i] - arr[j])))
    return gap

def cpsat_opt(m: int, time_limit: float = 120.0):
    edges = ladder_edges(m)
    N = 2 * m
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    M = []
    for p in pairs:
        col = [eff_R(laplacian(m, e), p[0], p[1]) for e in edges]
        M.append(col)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"p{i}") for i in range(len(pairs))]
    for ei in range(len(edges)):
        for fi in range(ei + 1, len(edges)):
            covering = []
            for pi in range(len(pairs)):
                a, b = M[pi][ei], M[pi][fi]
                if a == float("inf") and b == float("inf"):
                    same = True
                elif a == float("inf") or b == float("inf"):
                    same = False
                else:
                    same = abs(a - b) < 1e-7
                if not same:
                    covering.append(x[pi])
            if not covering:
                return None, None, "impossible"
            model.Add(sum(covering) >= 1)
    model.Minimize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, None, solver.StatusName(st)
    chosen = [pairs[i] for i in range(len(pairs)) if solver.Value(x[i])]
    return len(chosen), chosen, solver.StatusName(st)

def prove_no_size2_ilp(m: int, time_limit: float = 60.0) -> tuple[bool, str]:
    """Return (True, status) if size-2 is infeasible / no separating pair found by forcing |S|<=2."""
    edges = ladder_edges(m)
    N = 2 * m
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    M = []
    for p in pairs:
        col = [eff_R(laplacian(m, e), p[0], p[1]) for e in edges]
        M.append(col)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"p{i}") for i in range(len(pairs))]
    model.Add(sum(x) <= 2)
    for ei in range(len(edges)):
        for fi in range(ei + 1, len(edges)):
            covering = []
            for pi in range(len(pairs)):
                a, b = M[pi][ei], M[pi][fi]
                if a == float("inf") and b == float("inf"):
                    same = True
                elif a == float("inf") or b == float("inf"):
                    same = False
                else:
                    same = abs(a - b) < 1e-7
                if not same:
                    covering.append(x[pi])
            if not covering:
                return True, "structurally_impossible"
            model.Add(sum(covering) >= 1)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(model)
    name = solver.StatusName(st)
    # INFEASIBLE means no size-≤2 separator
    return name == "INFEASIBLE", name

def main() -> int:
    CERT.mkdir(parents=True, exist_ok=True)
    ok_all = True
    cons_rows = []
    log("=== Construction A separation (theorem range m=2..16) ===")
    for m in range(2, 17):
        S = construction_A(m)
        sep = is_separating(m, S)
        gap = min_pairwise_gap(m, S)
        ok = sep and gap > 1e-9
        cons_rows.append({"m": m, "S": S, "sep": sep, "gap": gap, "ok": ok})
        log(f"{'PASS' if ok else 'FAIL'} construct m={m} sep={sep} gap={gap:.3e} |E|={3*m-2}")
        ok_all &= ok
    log("=== Construction A float probe m=17..24 (informational; not in theorem) ===")
    for m in range(17, 25):
        S = construction_A(m)
        sep = is_separating(m, S, nd=14)
        gap = min_pairwise_gap(m, S)
        cons_rows.append({"m": m, "S": S, "sep": sep, "gap": gap, "ok": None, "note": "float_informational"})
        log(f"INFO construct m={m} sep={sep} gap={gap:.3e} (not scored)")
    (CERT / "construction_A.json").write_text(json.dumps(cons_rows, indent=2))

    log("=== CP-SAT exact opt (m=2..12) ===")
    opt_rows = []
    for m in range(2, 13):
        k, S, st = cpsat_opt(m, time_limit=180)
        no2, st2 = prove_no_size2_ilp(m, time_limit=120)
        ok = (k == 3) and no2 and st in ("OPTIMAL", "FEASIBLE")
        opt_rows.append({"m": m, "opt": k, "S": S, "status": st, "no_size2": no2, "no2_status": st2, "ok": ok})
        log(f"{'PASS' if ok else 'FAIL'} opt m={m} k={k} no2={no2}/{st2} status={st}")
        ok_all &= ok
    (CERT / "opt_cpsat.json").write_text(json.dumps(opt_rows, indent=2))

    # Extra: no size-2 for m=13..16 (harder) via ILP only
    log("=== Size-2 infeasibility m=13..16 ===")
    lb_rows = []
    for m in range(13, 17):
        no2, st2 = prove_no_size2_ilp(m, time_limit=300)
        sepA = is_separating(m, construction_A(m))
        ok = no2 and sepA
        lb_rows.append({"m": m, "no_size2": no2, "status": st2, "construct_sep": sepA, "ok": ok})
        log(f"{'PASS' if ok else 'FAIL'} LB+UB m={m} no2={no2}/{st2} construct={sepA}")
        ok_all &= ok
    (CERT / "lb_13_16.json").write_text(json.dumps(lb_rows, indent=2))

    summary = {
        "theorem": "opt(L_m)=3 for 2<=m<=16; Construction A scored on m=2..16",
        "all_ok": ok_all,
        "dependencies": ["numpy", "ortools"],
    }
    (CERT / "summary.json").write_text(json.dumps(summary, indent=2))
    (CERT / "verify_log.txt").write_text("\n".join(LOG) + "\n")
    (CERT / "constructions.json").write_text(json.dumps({
        "A": "S={(0,m-1),(m,2*m-1),(0,m)}  # both rails end-to-end + first rung",
        "model": "Fiedorowicz–Basu open-circuit; ladder = Cartesian P2□Pm",
        "vertices": "top 0..m-1, bottom m..2m-1",
    }, indent=2))
    log(f"\nOVERALL: {'PASS' if ok_all else 'FAIL'} {summary}")
    return 0 if ok_all else 1

if __name__ == "__main__":
    sys.exit(main())
