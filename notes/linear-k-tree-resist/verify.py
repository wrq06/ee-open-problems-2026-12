#!/usr/bin/env python3
"""Verifier for linear k-tree end-to-end resistance density."""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from resist import (  # noqa: E402
    S,
    cut_current_affine,
    resistance_end_to_end_float,
    resistance_end_to_end_fraction,
)

PASS = 0
FAIL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"PASS {name}")
    else:
        FAIL += 1
        print(f"FAIL {name}: {detail}")


def main() -> int:
    # 1) S(k) formula
    for k in range(1, 12):
        check(f"S_formula_k={k}", S(k) == sum(j * j for j in range(1, k + 1)))

    # 2) Affine cut current
    for k in range(1, 9):
        A = Fraction(1, S(k))
        check(f"cut_current_k={k}", cut_current_affine(A, k) == 1)

    # 3) Exact small deltas vs certificate / density
    cert_path = ROOT / "certificates" / "deltas.json"
    data = json.loads(cert_path.read_text())
    for entry in data["exact"]:
        k = entry["k"]
        n = entry["n"]
        delta = Fraction(entry["delta"])
        got = resistance_end_to_end_fraction(n, k) - resistance_end_to_end_fraction(n - 1, k)
        check(f"exact_delta_k={k}_n={n}", got == delta, f"got {got}")
        # error to 1/S
        err = abs(got - Fraction(1, S(k)))
        check(f"exact_err_recorded_k={k}_n={n}", err == Fraction(entry["err_abs"]))

    # 4) Float asymptotics: for each k, at large n, |Delta - 1/S| small
    for k in range(1, 9):
        Sk = S(k)
        n = max(80, 15 * k)
        d = resistance_end_to_end_float(n + 1, k) - resistance_end_to_end_float(n, k)
        err = abs(d - 1.0 / Sk)
        check(f"float_asym_k={k}_n={n}", err < 1e-9, f"err={err}")

    # 5) R_n = n/S + C + tiny: consecutive constants agree
    for k in range(1, 7):
        Sk = float(S(k))
        n1, n2 = 60, 80
        c1 = resistance_end_to_end_float(n1, k) - n1 / Sk
        c2 = resistance_end_to_end_float(n2, k) - n2 / Sk
        check(f"constant_stable_k={k}", abs(c1 - c2) < 1e-9, f"c1={c1} c2={c2}")

    # 6) Monotonic approach sample: |err| decreases for k=2 exact sequence in cert
    errs = [Fraction(e["err_abs"]) for e in data["exact"] if e["k"] == 2]
    check("k2_err_geometric", all(errs[i + 1] < errs[i] for i in range(len(errs) - 1)))

    # 7) Characteristic symbol nonnegativity spot-check
    for k in [1, 2, 3, 4, 5]:
        ok = True
        for th in np.linspace(0.01, np.pi, 200):
            lam = sum(2 * (1 - np.cos(j * th)) for j in range(1, k + 1))
            if lam <= 0:
                ok = False
                break
        # near 0: lam / th^2 -> S(k)
        th = 1e-4
        lam = sum(2 * (1 - np.cos(j * th)) for j in range(1, k + 1))
        ratio = lam / th**2
        check(f"symbol_pos_k={k}", ok)
        check(f"symbol_curvature_k={k}", abs(ratio - S(k)) < 1e-4, f"ratio={ratio}")

    print(f"\n{PASS} PASS / {FAIL} FAIL")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
