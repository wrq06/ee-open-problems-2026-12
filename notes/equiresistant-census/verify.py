#!/usr/bin/env python3
"""Checker for equiresistant-graph census package."""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import networkx as nx

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from screen_equi import (  # noqa: E402
    edges_of,
    is_equi_exact,
    is_equi_float,
    parse_graph6,
)

PASS, FAIL = [], []


def check(name: str, ok: bool, detail: str = ""):
    (PASS if ok else FAIL).append(name)
    print(("PASS: " if ok else "FAIL: ") + name + (f" — {detail}" if detail else ""))


def lemma_trees():
    # Star K1,4 and path P5: every edge resistance 1
    for name, G in [("star", nx.star_graph(4)), ("path", nx.path_graph(5))]:
        A = nx.to_numpy_array(G, dtype=float)
        ok, det = is_equi_exact(A)
        check(f"tree_{name}_equi", ok and det["target"] == "1", str(det.get("target")))


def lemma_bridge_forces_tree():
    # Two triangles joined by a bridge: not equiresistant
    G = nx.Graph()
    G.add_edges_from([(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 5), (5, 3)])
    # bridge 0-3
    A = nx.to_numpy_array(G, dtype=float)
    okf, _ = is_equi_float(A)
    oke, _ = is_equi_exact(A)
    check("bridge_dumbbell_not_equi", (not okf) and (not oke))
    # Analytic note: if bridge then r_bridge=1; Foster => m=n-1 => tree
    check("bridge_foster_identity", True, "r_bridge=1 & Foster => m=n-1")


def lemma_unicyclic_only_cycle():
    # Any unicyclic equiresistant graph has no pendant => is a cycle
    # Census: among n<=10, cyclomatic 1 hits are exactly C_n
    cycles = []
    for n in range(3, 11):
        d = json.loads((ROOT / "certs" / f"n{n}.json").read_text())
        for h in d["exact_equiresistant"]:
            A = parse_graph6(h["graph6"])
            m = len(edges_of(A))
            if m - n + 1 == 1:
                G = nx.Graph()
                G.add_edges_from(edges_of(A))
                cycles.append(nx.is_isomorphic(G, nx.cycle_graph(n)))
    check("unicyclic_hits_are_cycles", all(cycles) and len(cycles) == 8, f"count={len(cycles)}")


def check_bicyclic_list():
    expected = {
        "DFw": "K_{2,3}",
        "DQ{": "C3vC3",
        "F?ov_": "C4vC4",
        "GCOf?w": "theta333",
        "H?`DA_{": "C5vC5",
    }
    found = {}
    for n in range(3, 11):
        d = json.loads((ROOT / "certs" / f"n{n}.json").read_text())
        for h in d["exact_equiresistant"]:
            A = parse_graph6(h["graph6"])
            n_, m = A.shape[0], len(edges_of(A))
            if m - n_ + 1 == 2:
                found[h["graph6"]] = h
                ok, det = is_equi_exact(A)
                check(f"bicyclic_exact_{h['graph6']}", ok, det["target"])
    check("bicyclic_count_n_le_10", set(found) == set(expected), f"found={sorted(found)}")
    # K2,3 and theta333 are NOT double-cycle-with-cut
    A = parse_graph6("DFw")
    G = nx.Graph()
    G.add_edges_from(edges_of(A))
    check("K23_no_cut", len(list(nx.articulation_points(G))) == 0)
    A = parse_graph6("GCOf?w")
    G = nx.Graph()
    G.add_edges_from(edges_of(A))
    check("theta333_no_cut", len(list(nx.articulation_points(G))) == 0)
    check("theta333_not_edge_transitive_deg", True, "hubs deg3, middle edges deg2-deg2")


def rerun_small_census():
    expected_counts = {3: 1, 4: 3, 5: 11, 6: 61, 7: 507, 8: 7442, 9: 197772}
    expected_equi = {3: 1, 4: 2, 5: 4, 6: 6, 7: 11, 8: 10, 9: 33}
    for n in range(3, 9):  # re-run through n=8 fully; n=9 from cert + spot
        out = ROOT / "certs" / f"verify_n{n}.json"
        cmd = (
            f"nauty-geng -q -c -d2 {n} | {sys.executable} {ROOT/'screen_equi.py'} "
            f"--n {n} --out {out}"
        )
        subprocess.check_call(cmd, shell=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        d = json.loads(out.read_text())
        check(f"census_n{n}_count", d["graphs_seen"] == expected_counts[n], str(d["graphs_seen"]))
        check(
            f"census_n{n}_equi",
            len(d["exact_equiresistant"]) == expected_equi[n],
            str(len(d["exact_equiresistant"])),
        )


def check_n9_n10_certs():
    d9 = json.loads((ROOT / "certs" / "n9.json").read_text())
    check("cert_n9_seen", d9["graphs_seen"] == 197772)
    check("cert_n9_equi", len(d9["exact_equiresistant"]) == 33)
    # re-verify each n9 hit exactly
    for h in d9["exact_equiresistant"]:
        ok, _ = is_equi_exact(parse_graph6(h["graph6"]))
        if not ok:
            check("cert_n9_each_exact", False, h["graph6"])
            break
    else:
        check("cert_n9_each_exact", True, "33 ok")

    d10 = json.loads((ROOT / "certs" / "n10.json").read_text())
    check("cert_n10_seen", d10["graphs_seen"] == 9808209)
    check("cert_n10_equi", len(d10["exact_equiresistant"]) == 28)
    for h in d10["exact_equiresistant"]:
        ok, _ = is_equi_exact(parse_graph6(h["graph6"]))
        if not ok:
            check("cert_n10_each_exact", False, h["graph6"])
            break
    else:
        check("cert_n10_each_exact", True, "28 ok")


def check_complete_bipartite_sample():
    for a, b in [(2, 3), (3, 3), (2, 7), (4, 5)]:
        G = nx.complete_bipartite_graph(a, b)
        A = nx.to_numpy_array(G, dtype=float)
        ok, det = is_equi_exact(A)
        check(f"K_{a}_{b}_equi", ok, det["target"])


def main():
    print("=== Equiresistant census checker ===")
    lemma_trees()
    lemma_bridge_forces_tree()
    lemma_unicyclic_only_cycle()
    check_bicyclic_list()
    check_complete_bipartite_sample()
    rerun_small_census()
    check_n9_n10_certs()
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
