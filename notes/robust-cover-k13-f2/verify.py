#!/usr/bin/env python3
"""Verify k=13, f=2 robust cyclic difference-cover extrema.

Default: independently check both witnesses by full deletion, check exclusion
receipts, and live-rerun the faster exclusions v in {50,51,52,53}.

Pass --full to also live-rerun v in {46,47,48,49} (several minutes each).
The solver is always compiled from this package's src/vertex_cover.cpp.
"""
from __future__ import annotations

import subprocess
import sys
from itertools import combinations
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PASS, FAIL = [], []


def check(name: str, ok: bool, detail: str = ""):
    (PASS if ok else FAIL).append(name)
    print(("PASS: " if ok else "FAIL: ") + name + (f" — {detail}" if detail else ""))


def is_robust(period: int, sites: list[int], f: int = 2) -> bool:
    sites = list(sites)
    if len(sites) != len(set(sites)):
        return False
    if any(x < 0 or x >= period for x in sites):
        return False
    for failed in combinations(range(len(sites)), f):
        live = [sites[i] for i in range(len(sites)) if i not in failed]
        if not live:
            return False
        cov = [False] * period
        cov[0] = True  # lag 0 via a site twice
        for i, a in enumerate(live):
            for j, b in enumerate(live):
                if i == j:
                    continue
                cov[(b - a) % period] = True
        if not all(cov):
            return False
    return True


def counting_bound(k: int = 13, f: int = 2) -> tuple[int, int]:
    lim = comb(k, 2) // (f + 1)
    return 2 * lim, 2 * lim + 1  # max even, max odd by counting


def compile_solver() -> Path:
    src = ROOT / "src" / "vertex_cover.cpp"
    binp = Path("/tmp/vc_k13_f2_verify")
    if not src.is_file():
        raise FileNotFoundError(f"missing solver source: {src}")
    subprocess.check_call(["g++", "-O3", "-std=c++17", "-o", str(binp), str(src)])
    return binp


def main() -> int:
    full = "--full" in sys.argv
    print("=== Robust cyclic covers k=13 f=2 checker ===")
    even_max_count, odd_max_count = counting_bound()
    check("counting_even_le_52", even_max_count == 52, str(even_max_count))
    check("counting_odd_le_53", odd_max_count == 53, str(odd_max_count))

    w44 = [int(x) for x in (ROOT / "certs" / "w_44_13_2.txt").read_text().split()]
    w45 = [int(x) for x in (ROOT / "certs" / "w_45_13_2.txt").read_text().split()]
    check("witness_44_len", len(w44) == 13, str(w44))
    check("witness_45_len", len(w45) == 13, str(w45))
    check("witness_44_robust", is_robust(44, w44, 2))
    check("witness_45_robust", is_robust(45, w45, 2))

    for v in [46, 47, 48, 49, 50, 51, 52, 53]:
        text = (ROOT / "certs" / f"excl_{v}.out").read_text().strip()
        check(f"excl_receipt_v{v}", text.startswith("exclusion"), text)

    binp = compile_solver()
    live = [46, 47, 48, 49, 50, 51, 52, 53] if full else [50, 51, 52, 53]
    for v in live:
        out = subprocess.check_output(
            [str(binp), str(v), "13", "2", "0", f"/tmp/live_{v}.txt"],
            text=True,
        )
        check(f"live_excl_v{v}", out.strip().startswith("exclusion"), out.strip())

    # The finite claim: existence at 44/45 plus exclusion of every larger
    # counting-feasible period.
    check(
        "finite_claim_44_and_45",
        all(n in PASS for n in [
            "witness_44_robust",
            "witness_45_robust",
        ]) and all(f"excl_receipt_v{v}" in PASS for v in range(46, 54)),
        "max even period 44 and max odd period 45, given the solver exclusions",
    )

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
