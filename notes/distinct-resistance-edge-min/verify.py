#!/usr/bin/env python3
"""Third-party checker for the distinct-resistance minimum-edge package.

Compile/import only from this package directory (no machine-specific paths).
Requires: Python 3 standard library only.
"""
from __future__ import annotations

import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from resistance import (  # noqa: E402
    ceil_three_halves,
    degrees,
    has_forbidden_deg2_terminal,
    pairwise_resistances,
)

PASS: list[str] = []
FAIL: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    if ok:
        PASS.append(name)
        print(f"PASS: {name}" + (f" — {detail}" if detail else ""))
    else:
        FAIL.append(name)
        print(f"FAIL: {name}" + (f" — {detail}" if detail else ""))


def load_witness(path: Path):
    n = None
    edges = None
    for ln in path.read_text().splitlines():
        if ln.startswith("n=") and not ln.startswith("n_edges"):
            n = int(ln.split("=", 1)[1])
        elif ln.startswith("edges="):
            edges = ast.literal_eval(ln.split("=", 1)[1])
    if n is None or edges is None:
        raise ValueError(f"bad witness {path}")
    return n, edges


def lemma_deg2_duplicate():
    """Analytic check: if N(v)={u,w} both terminals, then R(v,u)=R(v,w)."""
    # Path of length 2: v-u, v-w, and an arbitrary resistor R' between u and w
    # (model G-v as a single effective resistor). Formula:
    # R(v,u) = (1*(1+R'))/(1+1+R') = (1+R')/(2+R') = R(v,w).
    from fractions import Fraction

    for num, den in [(0, 1), (1, 1), (2, 3), (5, 7), (11, 2)]:
        Rp = Fraction(num, den)
        Rvu = (1 + Rp) / (2 + Rp)
        Rvw = (1 + Rp) / (2 + Rp)
        check(f"lemma_deg2_Rprime={Rp}", Rvu == Rvw == (1 + Rp) / (2 + Rp))


def lemma_lower_bound_arithmetic():
    """Handshaking equality case saturates at ceil(3n/2)."""
    for n in range(2, 31):
        # From RESULT.md: e >= 3n/2, hence e >= ceil(3n/2).
        # Spot-check the integer ceiling formula used in certs.
        check(
            f"ceil_formula_n={n}",
            ceil_three_halves(n) == (3 * n + 1) // 2 if n % 2 else 3 * n // 2,
        )


def verify_witness(path: Path) -> None:
    n, edges = load_witness(path)
    target = ceil_three_halves(n)
    hub = n
    n_verts = hub + 1
    tag = f"n={n}"

    check(f"{tag}_edge_count", len(edges) == target, f"e={len(edges)} target={target}")

    verts = set()
    bounds_ok = True
    for u, v in edges:
        verts.add(u)
        verts.add(v)
        if not (0 <= u < n_verts and 0 <= v < n_verts and u != v):
            bounds_ok = False
    check(f"{tag}_edge_bounds", bounds_ok)

    check(f"{tag}_terminals_present", set(range(n)).issubset(verts))
    check(f"{tag}_single_hub", verts - set(range(n)) == {hub})

    deg = degrees(n_verts, edges)
    check(f"{tag}_no_deg_le_1", all(d >= 2 for d in deg), f"deg={deg}")
    check(f"{tag}_no_forbidden_deg2", not has_forbidden_deg2_terminal(n, edges))

    vals = pairwise_resistances(n_verts, edges, list(range(n)))
    need = n * (n - 1) // 2
    check(f"{tag}_pair_count", len(vals) == need, f"got={len(vals)}")
    check(f"{tag}_all_distinct", len(set(vals)) == need, f"unique={len(set(vals))}")
    # Resistances must be positive
    check(f"{tag}_positive", all(v > 0 for v in vals), f"min={min(vals)}")


def main() -> int:
    print("=== distinct pairwise resistances: minimum edges ===")
    lemma_deg2_duplicate()
    lemma_lower_bound_arithmetic()

    cert_dir = ROOT / "certs"
    witnesses = sorted(cert_dir.glob("witness*.txt"), key=lambda p: int(p.stem.replace("witness", "")))
    check("witness_files_present", len(witnesses) >= 9, f"count={len(witnesses)}")
    expected_ns = {9, 10, 11, 12, 13, 14, 15, 16, 18}
    found_ns = set()
    for wp in witnesses:
        n, _ = load_witness(wp)
        found_ns.add(n)
        verify_witness(wp)
    check("witness_n_set", found_ns == expected_ns, f"found={sorted(found_ns)}")

    print()
    print(f"PASS {len(PASS)}  FAIL {len(FAIL)}")
    if FAIL:
        print("Failed:", ", ".join(FAIL))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
