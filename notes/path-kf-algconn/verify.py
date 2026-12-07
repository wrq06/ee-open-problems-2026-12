#!/usr/bin/env python3
"""Certificate checks for the path Kirchhoff–algebraic-connectivity theorem."""
from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from formula import (  # noqa: E402
    algebraic_connectivity,
    delta,
    kirchhoff_path,
    maximal_product,
    maximal_product_closed,
    optimal_resistances,
    product,
)

PASS = 0
FAIL = 0


def check(name: str, cond: bool) -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"PASS {name}")
    else:
        FAIL += 1
        print(f"FAIL {name}")


def main() -> int:
    # Delta positivity and palindromicity
    for n in range(2, 41):
        d = [delta(j, n) for j in range(1, n)]
        check(f"delta_pos_n{n}", all(x > 0 for x in d))
        check(f"delta_pal_n{n}", all(abs(d[i] - d[-1 - i]) < 1e-12 for i in range(len(d))))

    # Two formulas for M_n
    for n in range(2, 61):
        a = maximal_product(n)
        b = maximal_product_closed(n)
        check(f"M_eq_n{n}", abs(a - b) < 1e-9)

    # Literature constants
    check("M2", abs(maximal_product(2) - 2) < 1e-12)
    check("M3", abs(maximal_product(3) - 4) < 1e-12)
    check("M4", abs(maximal_product(4) - (20 - 8 * math.sqrt(3))) < 1e-9)
    check("M5", abs(maximal_product(5) - (28 - 8 * math.sqrt(6))) < 1e-9)
    # arXiv:2306.08187 Corollary 5.6 product for P4
    check("P4_lit_product", abs(maximal_product(4) - 10 * (2 - 4 * math.sqrt(3) / 5)) < 1e-9)

    # Optimal ray attains M_n
    for n in range(2, 26):
        r = optimal_resistances(n)
        check(f"opt_attains_n{n}", abs(product(r) - maximal_product(n)) < 1e-8)

    # Random competitors stay below M_n
    import random

    rng = random.Random(0)
    for n in range(2, 16):
        Mn = maximal_product(n)
        ok = True
        for _ in range(2000):
            r = [rng.random() + 0.02 for _ in range(n - 1)]
            if product(r) > Mn + 1e-6:
                ok = False
                break
        check(f"rand_le_n{n}", ok)

    # Strict increase
    for n in range(3, 81):
        check(f"increase_{n}", maximal_product(n) > maximal_product(n - 1) + 1e-12)

    # rho inequality numerator at integer m>=2
    def num(z: float) -> float:
        return 2304 * z**3 - 7040 * z**2 + 7136 * z - 2401

    for m in range(2, 200):
        check(f"rho_num_m{m}", num(m * m) > 0)
        # derivative of cubic at z=m^2
        d = 6912 * (m * m) ** 2 - 14080 * (m * m) + 7136
        if m >= 2:
            check(f"rho_deriv_m{m}", d > 0)

    # Direct difference identity sample
    for n in [4, 5, 6, 10, 20, 40]:
        diff = maximal_product(n) - maximal_product(n - 1)
        poly = n * (n - 1)
        end = 2 * math.sqrt(2 * (n - 1) * (n - 2))
        s = 0.0
        for j in range(1, n - 2):
            m = n - j - 1
            s += 2 * (
                math.sqrt(2)
                * math.sqrt(j * (j + 1))
                / math.sqrt(1 + math.sqrt(1 - 1 / (m * m)))
            )
        check(f"diff_id_n{n}", abs(diff - (poly - end - s)) < 1e-7)

    # T_n - (n-1/2) S_n >= sqrt(2)-5/8, and implies M increment
    floor = math.sqrt(2) - 5.0 / 8.0
    check("increment_floor_positive", floor > 0)

    def T_minus_half_S(n: int) -> float:
        h = math.sqrt((n - 1) * (n - 2))
        S = h - n + 3.0 - math.sqrt(2)
        T = 1.5 * (n - 1) - math.sqrt(2) * h
        return T - (n - 0.5) * S

    for n in range(4, 201):
        val = T_minus_half_S(n)
        check(f"T_S_floor_n{n}", val >= floor - 1e-12)
        check(f"inc_gt_floor_n{n}", maximal_product(n) - maximal_product(n - 1) > 2 * floor - 1e-9)

    print(f"\n{PASS} PASS / {FAIL} FAIL")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
