#!/usr/bin/env python3
"""Third-party checker for the double-comet spectral-gap census (n=21,22,23).

Dependencies: Python 3, numpy, mpmath.
Optional for full re-enumeration: nauty `gentreeg` on PATH, or set env GENTREEG,
or place a binary at tools/gentreeg / tools/nauty27r4/gentreeg relative to CWD.

Does not import or compile from machine-specific absolute workspace paths.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from treespec import (  # noqa: E402
    TREE_COUNTS,
    decode_sparse6,
    dc_table,
    double_comet_adj,
    find_gentreeg,
    gap_float64,
    gap_mpmath,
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


def load_cert() -> dict:
    path = ROOT / "certificates" / "results_21_23.json"
    return json.loads(path.read_text())


def check_certificate_schema(cert: dict) -> None:
    check("has_results", isinstance(cert.get("results"), list) and len(cert["results"]) >= 1)
    check("all_pass_flag", cert.get("all_pass") is True)
    for r in cert["results"]:
        n = r["n"]
        check(f"n{n}_tree_count", r["trees"] == TREE_COUNTS.get(n), f"got {r['trees']}")
        check(f"n{n}_pass", r.get("pass") is True)
        check(f"n{n}_no_hp_counterexample", r.get("n_below_mpmath", 0) == 0)
        check(f"n{n}_near_nonempty", r.get("near_count", 0) >= 1)


def check_dc_gaps(cert: dict) -> None:
    for r in cert["results"]:
        n = r["n"]
        best64, ks64, gaps64 = dc_table(n)
        check(
            f"n{n}_dc_best64_matches_cert",
            abs(best64 - r["dc_best_float64"]) < 1e-12,
            f"{best64} vs {r['dc_best_float64']}",
        )
        check(f"n{n}_best_ks64", ks64 == r["best_ks_float64"])
        # mpmath recomputation of DC side
        dc_mp = {k: gap_mpmath(double_comet_adj(n, k), dps=50) for k in gaps64}
        best_mp = min(dc_mp.values())
        check(
            f"n{n}_dc_best_mp_matches_cert",
            abs(best_mp - r["dc_best_mpmath"]) < 1e-14,
            f"{best_mp} vs {r['dc_best_mpmath']}",
        )
        check(
            f"n{n}_float64_mpmath_dc_agree",
            abs(best64 - best_mp) < 1e-12,
            f"delta={abs(best64-best_mp)}",
        )


def check_near_mpmath(cert: dict) -> None:
    for r in cert["results"]:
        n = r["n"]
        dc_mp = r["dc_best_mpmath"]
        for i, item in enumerate(r.get("near", [])):
            A = decode_sparse6(item["sparse6"])
            check(f"n{n}_near{i}_shape", A.shape == (n, n))
            gmp = gap_mpmath(A, dps=50)
            check(
                f"n{n}_near{i}_mp_recompute",
                abs(gmp - item["gap_mp"]) < 1e-14,
                f"{gmp} vs {item['gap_mp']}",
            )
            check(
                f"n{n}_near{i}_not_below_dc",
                gmp >= dc_mp - 1e-15,
                f"gmp={gmp} dc={dc_mp}",
            )
        # unique minimizer at mpmath level among near window
        mins = [it["gap_mp"] for it in r.get("near", [])]
        if mins:
            m = min(mins)
            nmin = sum(1 for x in mins if abs(x - m) <= 1e-15)
            check(f"n{n}_unique_hp_minimizer_in_window", nmin == 1, f"nmin={nmin}")
            check(f"n{n}_hp_min_equals_dc", abs(m - dc_mp) <= 1e-15)


def small_census(gentreeg: str, nmax: int = 16) -> None:
    for n in range(2, nmax + 1):
        best, ks, _ = dc_table(n)
        proc = subprocess.Popen(
            [gentreeg, str(n)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        ntrees = 0
        min_seen = None
        n_below = 0
        while True:
            ln = proc.stdout.readline()
            if not ln:
                break
            ln = ln.strip()
            if not ln or ln.startswith(">"):
                continue
            A = decode_sparse6(ln)
            ntrees += 1
            g = gap_float64(A)
            if min_seen is None or g < min_seen:
                min_seen = g
            if g < best - 1e-9:
                n_below += 1
        proc.wait()
        check(
            f"small_n{n}_count",
            ntrees == TREE_COUNTS[n],
            f"{ntrees} vs {TREE_COUNTS[n]}",
        )
        check(f"small_n{n}_min_is_dc", n_below == 0 and abs(min_seen - best) <= 1e-9)


def main() -> int:
    cert = load_cert()
    check_certificate_schema(cert)
    check_dc_gaps(cert)
    check_near_mpmath(cert)

    full = "--full" in sys.argv
    g = find_gentreeg()
    if g:
        print(f"gentreeg: {g}")
        if full:
            print("Running full re-enumeration for n=21..23 (slow)...")
            # defer to collect_near semantics: at least small census always
            small_census(g, 16)
            # optional full: verify tree counts and no float64 counterexamples
            for r in cert["results"]:
                n = r["n"]
                best = r["dc_best_float64"]
                proc = subprocess.Popen(
                    [g, str(n)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
                )
                ntrees = n_below = 0
                min_seen = None
                while True:
                    ln = proc.stdout.readline()
                    if not ln:
                        break
                    ln = ln.strip()
                    if not ln or ln.startswith(">"):
                        continue
                    A = decode_sparse6(ln)
                    ntrees += 1
                    g64 = gap_float64(A)
                    if min_seen is None or g64 < min_seen:
                        min_seen = g64
                    if g64 < best - 1e-9:
                        n_below += 1
                proc.wait()
                check(f"full_n{n}_count", ntrees == TREE_COUNTS[n])
                check(f"full_n{n}_no_below", n_below == 0)
                check(f"full_n{n}_min", abs(min_seen - best) <= 1e-9)
        else:
            small_census(g, 16)
    else:
        print("WARN: gentreeg not found; skipped enumeration checks (certificate + mpmath only)")
        check("gentreeg_optional_skip", True, "enumeration skipped")

    print(f"\n{len(PASS)} passed, {len(FAIL)} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
