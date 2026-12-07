#!/usr/bin/env python3
"""Independent checker for the Kirchhoff Soltes uniqueness package."""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from screen_soltes import (  # noqa: E402
    is_soltes_exact,
    is_soltes_float,
    kf_exact,
    parse_graph6,
)

PASS = []
FAIL = []


def check(name: str, ok: bool, detail: str = ""):
    if ok:
        PASS.append(name)
        print(f"PASS: {name}" + (f" — {detail}" if detail else ""))
    else:
        FAIL.append(name)
        print(f"FAIL: {name}" + (f" — {detail}" if detail else ""))


def theorem_cycles_only_c5():
    """Analytic: Kf(C_n)=n(n^2-1)/12, Kf(P_{n-1})=(n-1)n(n-2)/6; equal iff n=5."""
    import sympy as sp

    n = sp.symbols("n", integer=True, positive=True)
    kf_c = n * (n**2 - 1) / 12
    kf_p = (n - 1) * n * (n - 2) / 6
    eq = sp.simplify(sp.Eq(kf_c, kf_p))
    # (n^2-1)/12 = (n-1)(n-2)/6
    diff = sp.together(kf_c - kf_p)
    # n(n^2-1)/12 - n(n-1)(n-2)/6 = n[(n^2-1) - 2(n-1)(n-2)]/12
    poly = sp.simplify((n**2 - 1) - 2 * (n - 1) * (n - 2))
    # = n^2 - 1 - 2(n^2 - 3n + 2) = n^2 - 1 - 2n^2 + 6n - 4 = -n^2 + 6n - 5
    # = -(n-1)(n-5)
    fact = sp.factor(poly)
    roots = sp.solve(poly, n)
    check(
        "analytic_cycles_poly",
        fact == -(n - 1) * (n - 5) or fact == (1 - n) * (n - 5) or sp.expand(fact) == sp.expand(-(n - 1) * (n - 5)),
        f"fact={fact}",
    )
    check("analytic_cycles_roots", set(roots) == {1, 5}, f"roots={roots}")
    # direct numeric for n=3..20
    only = []
    for nn in range(3, 21):
        kc = nn * (nn * nn - 1) // 12
        kp = (nn - 1) * nn * (nn - 2) // 6
        if kc == kp:
            only.append(nn)
    check("analytic_cycles_n3to20", only == [5], f"hits={only}")


def theorem_cut_vertex_excluded():
    """If v is a cut vertex, G-v is disconnected, so Kf(G-v) is undefined
    in the connected-network model; hence G cannot be Kirchhoff Soltes."""
    # Structural: tested on a concrete path-with-chord? Use two triangles sharing a vertex.
    # Bowtie: two K3 sharing one vertex — cut vertex at the center.
    # Adjacency of bowtie on 5 verts: 0-1-2-0 and 0-3-4-0
    A = np.zeros((5, 5), float)
    for i, j in [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]:
        A[i, j] = A[j, i] = 1
    # vertex 0 is a cut vertex; G-0 has two components
    mask = np.ones(5, bool)
    mask[0] = False
    A2 = A[np.ix_(mask, mask)]
    # Laplacian of A2 should have kernel dim 2
    L2 = np.diag(A2.sum(1)) - A2
    w = np.linalg.eigvalsh(L2)
    ker = int(np.sum(np.abs(w) < 1e-9))
    check("cut_vertex_bowtie_kernel", ker == 2, f"ker={ker}")
    check("cut_vertex_not_float_soltes", not is_soltes_float(A), "bowtie rejected")


def check_c5_certificate():
    g6 = "DUW"
    A = parse_graph6(g6)
    okf = is_soltes_float(A)
    oke, det = is_soltes_exact(A)
    check("c5_float", okf)
    check("c5_exact", oke and det["Kf"] == "10", str(det))
    # degrees all 2
    check("c5_is_cycle", np.allclose(A.sum(1), 2))


def rerun_census(n: int) -> dict:
    out = ROOT / "certs" / f"verify_n{n}.json"
    cmd = f"nauty-geng -q -C {n} | {sys.executable} {ROOT/'screen_soltes.py'} --n {n} --out {out}"
    t0 = time.time()
    subprocess.check_call(cmd, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    data = json.loads(out.read_text())
    data["_wall"] = time.time() - t0
    return data


def main():
    print("=== Kirchhoff Soltes uniqueness checker ===")
    theorem_cycles_only_c5()
    theorem_cut_vertex_excluded()
    check_c5_certificate()

    # Re-run full biconnected census n=3..10 (independent of stored shards)
    summary = {}
    for n in range(3, 11):
        d = rerun_census(n)
        summary[n] = {
            "seen": d["graphs_seen"],
            "float_hits": d["float_hits"],
            "exact": [e["graph6"] for e in d["exact_soltes"]],
            "sec": round(d["elapsed_sec"], 3),
        }
        if n == 5:
            ok = d["float_hits"] == 1 and [e["graph6"] for e in d["exact_soltes"]] == ["DUW"]
        else:
            ok = d["float_hits"] == 0 and d["exact_soltes"] == []
        # known OEIS A002218 counts for biconnected unlabeled
        expected = {
            3: 1,
            4: 3,
            5: 10,
            6: 56,
            7: 468,
            8: 7123,
            9: 194066,
            10: 9743542,
        }
        check(f"census_n{n}_count", d["graphs_seen"] == expected[n], f"seen={d['graphs_seen']}")
        check(f"census_n{n}_soltes", ok, str(summary[n]))

    # Sparse certificates n=11..14 must exist and report zero
    for n in range(11, 15):
        p = ROOT / "certs" / f"sparse_n{n}.json"
        d = json.loads(p.read_text())
        check(
            f"sparse_n{n}_zero",
            d["float_hits"] == 0 and d["exact_soltes"] == [] and d["graphs_seen"] > 0,
            f"seen={d['graphs_seen']}",
        )

    # Write summary artifact
    (ROOT / "certs" / "verify_summary.json").write_text(json.dumps(summary, indent=2))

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
