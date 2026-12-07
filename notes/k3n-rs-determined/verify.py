#!/usr/bin/env python3
"""Certificates that K_{3,5}, K_{3,6} and K_{3,7} are determined by their
resistance spectra (a finite slice of Liu–Pan–Jin–Li, arXiv:2512.14195,
Conjecture 4.1). Default: exact arithmetic plus the recorded --full log.
Pass --full to re-run nauty geng censuses (set NAUTY_GENG if needed).
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction

PASS = FAIL = 0

# Foster-compatible edge counts, and geng -c -d2 totals (nauty 27r4).
FOSTER_EDGES = {
    5: (12, 13, 14, 15),
    6: (12, 13, 14, 15, 16, 17, 18),
    7: (15, 16, 17, 18, 20, 21, 22),
}
GENG_D2_COUNTS = {
    5: {12: 513, 13: 845, 14: 1113, 15: 1214},
    6: {12: 707, 13: 2287, 14: 5553, 15: 10723, 16: 17117, 17: 23207, 18: 27213},
    7: {15: 29001, 16: 77898, 17: 173249, 18: 328095, 20: 781665, 21: 1008935, 22: 1169655},
}
UNIQUE_G6 = {5: "G?B~vo", 6: "H??F~z{", 7: "I???F~}~_"}


def ok(cond: bool, msg: str) -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"PASS {msg}")
    else:
        FAIL += 1
        print(f"FAIL {msg}")


def target_rs(n: int) -> Counter:
    return Counter(
        {
            Fraction(2, n): 3,
            Fraction(2, 3): n * (n - 1) // 2,
            Fraction(n + 2, 3 * n): 3 * n,
        }
    )


def make_K3n(n: int):
    N = n + 3
    A = [[0] * N for _ in range(N)]
    for i in range(3):
        for j in range(3, N):
            A[i][j] = A[j][i] = 1
    return A


def invert_frac(M):
    n = len(M)
    A = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pivval = A[col][col]
        A[col] = [x / pivval for x in A[col]]
        for r in range(n):
            if r == col or A[r][col] == 0:
                continue
            fac = A[r][col]
            A[r] = [A[r][c] - fac * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def exact_RS(A) -> Counter:
    n = len(A)
    L = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        L[i][i] = Fraction(sum(A[i]))
        for j in range(n):
            if A[i][j]:
                L[i][j] = Fraction(-1)
    M = [[L[i][j] + Fraction(1, n) for j in range(n)] for i in range(n)]
    Minv = invert_frac(M)
    Lp = [[Minv[i][j] - Fraction(1, n) for j in range(n)] for i in range(n)]
    return Counter(Lp[i][i] + Lp[j][j] - 2 * Lp[i][j] for i in range(n) for j in range(i + 1, n))


def foster_edge_counts(n: int):
    rhs = 3 * n * (n + 2)
    counts = set()
    for e1 in range(4):
        for e3 in range(n * (n - 1) // 2 + 1):
            rem = rhs - 6 * e1 - 2 * n * e3
            if rem >= 0 and rem % (n + 2) == 0:
                e2 = rem // (n + 2)
                if e2 >= 0:
                    counts.add(e1 + e2 + e3)
    return tuple(sorted(counts))


def graph6_to_adj(g6: str):
    data = g6.strip()
    n = ord(data[0]) - 63
    bits = []
    for c in data[1:]:
        v = ord(c) - 63
        for b in range(5, -1, -1):
            bits.append((v >> b) & 1)
    A = [[0] * n for _ in range(n)]
    k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]:
                A[i][j] = A[j][i] = 1
            k += 1
    return A


def is_K3n(A, n: int) -> bool:
    N = n + 3
    if len(A) != N:
        return False
    deg = sorted(sum(row) for row in A)
    if deg != [3] * n + [n] * 3:
        return False
    hubs = [i for i, row in enumerate(A) if sum(row) == n]
    if len(hubs) != 3:
        return False
    if any(A[hubs[i]][hubs[j]] for i in range(3) for j in range(i + 1, 3)):
        return False
    leaves = [i for i in range(N) if i not in hubs]
    if any(A[a][b] for a, b in ((i, j) for i in leaves for j in leaves if i < j)):
        return False
    return all(A[h][x] for h in hubs for x in leaves)


def find_geng():
    env = os.environ.get("NAUTY_GENG")
    if env and os.path.isfile(env):
        return env
    from shutil import which

    return which("geng")


def census_unique(n: int, geng: str) -> bool:
    import numpy as np

    tgt = target_rs(n)
    ft = Counter({round(float(k), 8): v for k, v in tgt.items()})
    N = n + 3
    hits = []
    for e in FOSTER_EDGES[n]:
        proc = subprocess.Popen(
            [geng, "-c", "-d2", str(N), f"{e}:{e}"],
            stdout=subprocess.PIPE,
            text=True,
            stderr=subprocess.DEVNULL,
        )
        for line in proc.stdout:
            g6 = line.strip()
            if not g6:
                continue
            A = graph6_to_adj(g6)
            deg = np.array([sum(r) for r in A], float)
            L = np.diag(deg) - np.array(A, float)
            w, V = np.linalg.eigh(L)
            if w[1] < 1e-9:
                continue
            Lp = sum(np.outer(V[:, i], V[:, i]) / w[i] for i in range(1, N))
            vals = Counter(
                round(float(Lp[i, i] + Lp[j, j] - 2 * Lp[i, j]), 8)
                for i in range(N)
                for j in range(i + 1, N)
            )
            if vals == ft and exact_RS(A) == tgt:
                hits.append(g6)
        proc.wait()
    return hits == [UNIQUE_G6[n]]


def main() -> int:
    full = "--full" in sys.argv
    print("=== K_3,n resistance-spectrum determination (n=5,6,7) ===")

    for n in (5, 6, 7):
        ok(exact_RS(make_K3n(n)) == target_rs(n), f"exact RS(K_3,{n})")
        ok(1 not in target_rs(n), f"n={n}: pendant resistance 1 is outside RS")
        ok(foster_edge_counts(n) == FOSTER_EDGES[n], f"n={n}: Foster-compatible |E| set")
        A = graph6_to_adj(UNIQUE_G6[n])
        ok(is_K3n(A, n) and exact_RS(A) == target_rs(n), f"n={n}: recorded graph6 is K_3,{n}")

    cert_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs")
    log_path = os.path.join(cert_dir, "full_verify.log")
    text = open(log_path, encoding="utf-8", errors="replace").read() if os.path.isfile(log_path) else ""
    for n, t in ((5, "0.3s"), (6, "6.2s"), (7, "300.2s")):
        needle = f"--full exact census unique for n={n} ({t})"
        ok(needle in text, f"recorded --full uniqueness for n={n}")

    if full:
        geng = find_geng()
        ok(geng is not None, "nauty geng available")
        if geng:
            for n in (5, 6, 7):
                # Confirm the installed geng reproduces the recorded counts.
                N = n + 3
                counts_ok = True
                for e, expected in GENG_D2_COUNTS[n].items():
                    proc = subprocess.run(
                        [geng, "-c", "-d2", str(N), f"{e}:{e}", "-u"],
                        text=True,
                        capture_output=True,
                    )
                    # nauty prints ">Z <count> graphs ..." on stderr or stdout
                    blob = (proc.stdout or "") + (proc.stderr or "")
                    if f"{expected} graphs" not in blob:
                        counts_ok = False
                        break
                ok(counts_ok, f"n={n}: geng -c -d2 counts match the table")
                t0 = time.time()
                ok(
                    census_unique(n, geng),
                    f"--full exact census unique for n={n} ({time.time() - t0:.1f}s)",
                )

    print(f"\n{PASS} PASS / {FAIL} FAIL")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
