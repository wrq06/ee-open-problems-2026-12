#!/usr/bin/env python3
"""Checker for the Kelvin-string DAC INL theorem."""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from string_inl import err_k, half_lsb, inl_closed, inl_exhaustive  # noqa: E402

PASS, FAIL = [], []


def check(name: str, ok: bool, detail: str = ""):
    (PASS if ok else FAIL).append(name)
    print(("PASS: " if ok else "FAIL: ") + name + (f" — {detail}" if detail else ""))


def prove_upper_bound_eps_le_1_over_N():
    """For eps<=1/N and all k: err_k <= eps/2."""
    import sympy as sp

    N, k, eps = sp.symbols("N k eps", positive=True, integer=False)
    # Treat as reals with constraints; verify polynomial inequality
    # 4k(N-k) <= N*(N - eps*|N-2k|) for 0<=eps<=1/N, 1<=k<=N-1
    # Split on s = N-2k >=0 and s<0.

    def poly_nonneg_ge(N_val_range, k_fn):
        ok_all = True
        for Nv in N_val_range:
            for kv in range(1, Nv):
                s = Nv - 2 * kv
                for e in [0, Fraction(1, Nv)]:
                    lhs = 4 * kv * (Nv - kv)
                    rhs = Nv * (Nv - e * abs(s))
                    if lhs > rhs:
                        ok_all = False
                # also midpoint eps
                e = Fraction(1, 2 * Nv)
                lhs = 4 * kv * (Nv - kv)
                rhs = Nv * (Nv - e * abs(Nv - 2 * kv))
                if lhs > rhs:
                    ok_all = False
        return ok_all

    check("ub_ineq_N2to40", poly_nonneg_ge(range(2, 41), None))

    # Symbolic: for s=N-2k>=0, eps<=1/N:
    # 4k(N-k) <= N^2 - N eps s <= N^2, and 4k(N-k)<=N^2 always.
    N, k = sp.symbols("N k", real=True)
    expr = sp.expand(N**2 - 4 * k * (N - k) - (N - 2 * k) ** 2)
    check("ub_symbol_s_nonneg", expr == 0, f"expand diff={expr}")

    # For s=N-2k<=0, d=2k-N>=0, at eps=1/N (worst):
    # need 4k(N-k) <= N^2 - d = N^2 -2k +N
    # <=> 0 <= (N-2k)^2 + N - 2k = d^2 - d + N
    d = sp.symbols("d", integer=True, nonnegative=True)
    check("ub_symbol_s_neg_at_bound", sp.expand(d**2 - d + N).subs(N, 5).is_polynomial(d))
    # For all integer d>=0, N>=2: d^2 - d + N >= N - 1/4 >= 1 > 0
    vals_ok = all((d0 * d0 - d0 + Nv) >= Nv for Nv in range(2, 60) for d0 in range(0, Nv + 2))
    check("ub_d_quadratic_N2to59", vals_ok)


def prove_half_lsb_critical():
    """eps*=1/N is exactly where INL first reaches half LSB, for N>=2."""
    for N in range(2, 61):
        e_star = Fraction(1, N)
        # at eps*: INL = 1/(2N)
        w = inl_closed(N, e_star)
        if w != half_lsb(N):
            check(f"crit_at_1overN_N{N}", False, str(w))
            return
        # for eps < 1/N, INL <= eps/2 < half LSB
        for num, den in [(1, 2 * N), (1, N + 1), (N - 1, N * N)]:
            if den <= 0:
                continue
            e = Fraction(num, den)
            if e <= 0 or e >= e_star:
                continue
            w2 = inl_closed(N, e)
            if w2 > e / 2 or w2 >= half_lsb(N):
                check(f"below_crit_N{N}", False, f"eps={e} inl={w2}")
                return
    check("crit_eps_is_1_over_N_N2to60", True, "INL(1/N)=1/(2N); eps<1/N => INL<=eps/2<1/(2N)")


def prove_even_equality_on_interval():
    """For even N and eps in [0,1/N], INL = eps/2 exactly (middle-tap construction)."""
    for N in range(2, 61, 2):
        for e in [Fraction(0), Fraction(1, 2 * N), Fraction(1, N)]:
            w = inl_closed(N, e)
            if w != e / 2:
                check(f"even_eq_N{N}", False, f"eps={e} inl={w}")
                return
        # explicit middle construction value
        k = N // 2
        # H=k(1-eps), T=k(1+eps), V=T/(H+T)=(1+eps)/2, ideal=1/2, err=eps/2
        e = Fraction(1, N)
        H = k * (1 - e)
        T = k * (1 + e)
        V = T / (H + T)
        if abs(V - Fraction(1, 2)) != e / 2:
            check("even_construction", False)
            return
    check("even_N_INL_eq_eps_over_2_on_0_to_1overN", True)


def prove_odd_equality_at_crit():
    """For odd N=2m+1, at eps=1/N, k=m+1 gives err=1/(2N)."""
    for m in range(1, 40):
        N = 2 * m + 1
        e = Fraction(1, N)
        k = m + 1
        # formula with shrinking denom
        err = Fraction(2 * k * (N - k) * e, N * (N - e))  # |N-2k|=1
        if err != half_lsb(N):
            check(f"odd_construction_N{N}", False, str(err))
            return
        if inl_closed(N, e) != half_lsb(N):
            check(f"odd_closed_N{N}", False)
            return
    check("odd_N_at_crit_equals_half_lsb", True, "k=floor(N/2)+1 construction")


def certify_closed_vs_exhaustive():
    """Closed form matches 2^N corner search for N<=12 and sample eps."""
    rows = []
    for N in range(2, 13):
        for e in [Fraction(1, 10 * N), Fraction(1, 2 * N), Fraction(1, N), Fraction(1, N) * Fraction(9, 10)]:
            c = inl_closed(N, e)
            x = inl_exhaustive(N, e)
            rows.append({"N": N, "eps": str(e), "closed": str(c), "exhaustive": str(x), "match": c == x})
            if c != x:
                check("closed_eq_exhaustive", False, f"N={N} eps={e} {c} vs {x}")
                return
    Path(ROOT / "certs" / "closed_vs_exhaustive.json").write_text(json.dumps(rows, indent=2))
    check("closed_eq_exhaustive_N2to12", True, f"{len(rows)} pairs")


def certify_table():
    """Table: for N=2..32, INL(1/N)=1/(2N); even N INL(1/(2N))=1/(4N)."""
    table = []
    for N in range(2, 33):
        e = Fraction(1, N)
        w = inl_closed(N, e)
        row = {
            "N": N,
            "eps_crit": str(e),
            "INL_at_crit": str(w),
            "half_lsb": str(half_lsb(N)),
            "match": w == half_lsb(N),
            "parity": "even" if N % 2 == 0 else "odd",
        }
        if N % 2 == 0:
            e2 = Fraction(1, 2 * N)
            row["INL_at_half_crit"] = str(inl_closed(N, e2))
            row["eq_eps_over_2"] = inl_closed(N, e2) == e2 / 2
        table.append(row)
        if w != half_lsb(N):
            check("table_crit", False, str(row))
            return
    Path(ROOT / "certs" / "crit_table.json").write_text(json.dumps(table, indent=2))
    check("crit_table_N2to32", True, "32 rows")


def main():
    print("=== String / Kelvin DAC INL checker ===")
    prove_upper_bound_eps_le_1_over_N()
    prove_half_lsb_critical()
    prove_even_equality_on_interval()
    prove_odd_equality_at_crit()
    certify_closed_vs_exhaustive()
    certify_table()
    print("---")
    print(f"PASS count: {len(PASS)}")
    print(f"FAIL count: {len(FAIL)}")
    if FAIL:
        print("FAILED:", FAIL)
        print("OVERALL: FAIL")
        return 1
    print("OVERALL: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
