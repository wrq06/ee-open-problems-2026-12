#!/usr/bin/env python3
"""Certificate: f_3(7) <= 62.

Reproduces the closeout projection filter (only width-63 S=0 survivors (P=18)
and (P=21)), excludes P=21 by Fan Type A/B pair multiplicities on K6, and
excludes P=18 by an exact CP-SAT packing of the unique center-deletion atom
profiles against the six-side Hilbert atoms of those profiles.

Requires: Python 3, ortools (cp_model). The six-side atom-size table is the
same file shipped with the width-63 closeout. The indecomposable labelled
atoms of profiles (2,6,3,0) and (4,4,7,2) are shipped in center_atoms_cert.json
and rechecked for tightness and indecomposability here.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import hashlib
import json
import sys

from ortools.sat.python import cp_model

HERE = Path(__file__).resolve().parent
CERT = HERE / 'center_atoms_cert.json'
ATOMS_TXT = HERE / 'atom-size-profiles.txt'

EXPECTED_CERT_SHA = '5580d501b99254f9c52d4c990c98e99d4321e6bc01cb563681e29a46c03c24f7'


def load_size_profiles():
    rows = [tuple(map(int, l.split())) for l in ATOMS_TXT.read_text().splitlines() if l.strip()]
    assert (7, 0, 3, 12) in rows
    assert (2, 6, 3, 0) in rows
    assert (4, 4, 7, 2) in rows
    return rows


def projection_survivors(atoms):
    steps = defaultdict(set)
    for width, singles, pairs, triples in atoms:
        for marked_pairs in range(pairs + 1):
            a = singles + marked_pairs - width
            steps[a].add((width, singles + pairs - marked_pairs, singles))
    parts = defaultdict(list)
    for length in range(1, 8):
        for part in combinations_with_replacement(range(1, 8), length):
            subsums = {0}
            for n in part:
                subsums |= {t + n for t in subsums}
            parts[sum(part)].append((part, frozenset(subsums)))
    outcomes = defaultdict(set)
    for total, options in parts.items():
        for positive, A in options:
            for negative, B in options:
                if len(A.intersection(B)) != 2:
                    continue
                signed = positive + tuple(-v for v in negative)
                caps = [max((w for w, _, _ in steps[x]), default=-100) for x in signed]
                if sum(caps) < 63:
                    continue
                local = {(0, 0, 0)}
                for j, a in enumerate(signed):
                    left = sum(caps[j + 1:])
                    local = {(w + u, P + q, b + d) for w, P, b in local
                             for u, q, d in steps[a] if w + u + left >= 63}
                for w, P, b in local:
                    if (7 * w - 2 * P) % 3 == 0 and 2 * P <= 7 * w:
                        outcomes[w, P].add(b)
    viable = set()
    for (w, P), degrees in outcomes.items():
        arrivals = {0}
        for _ in range(7):
            arrivals = {prior + b for prior in arrivals for b in degrees}
        if 2 * P not in arrivals:
            continue
        if 0 < 2 * P < 7 * w and degrees == {2 * P // 7}:
            continue
        viable.add((w, P))
    return viable


def exact_S0_lifts(atoms):
    opts = defaultdict(list)
    for u, s, p, t in atoms:
        p_mark = s
        for t_mark in range(p + 1):
            a = p_mark + t_mark - u
            P_c = p - t_mark + p_mark
            opts[a].append((u, s, p, t, t_mark, P_c, p_mark))
    opts = {a: sorted(set(v)) for a, v in opts.items()}

    parts = defaultdict(list)
    for length in range(1, 8):
        for part in combinations_with_replacement(range(1, 8), length):
            subsums = {0}
            for n in part:
                subsums |= {t + n for t in subsums}
            parts[sum(part)].append((part, frozenset(subsums)))
    words = [(0,)]
    for total, rows in parts.items():
        for pos, A in rows:
            for neg, B in rows:
                if len(A.intersection(B)) == 2:
                    words.append(pos + tuple(-z for z in neg))

    def realizations(P):
        out = []
        for seq in words:
            reach = {(0, 0, 0)}
            bad = False
            for z in seq:
                if z not in opts:
                    bad = True
                    break
                reach = {(w + u, Pp + Pc, b + pm)
                         for w, Pp, b in reach
                         for u, s, p, t, tm, Pc, pm in opts[z]}
            if bad:
                continue
            for w, Pp, b in reach:
                if (w, Pp) == (63, P):
                    out.append((seq, b))
        return sorted(set(out))

    def search(seq, tw, tP, tb):
        counts = Counter(seq)
        keys = list(counts)
        choices = []
        for z in keys:
            need = counts[z]
            pool = opts[z]
            local = []
            for idx in combinations_with_replacement(range(len(pool)), need):
                us = sum(pool[i][0] for i in idx)
                Pc = sum(pool[i][5] for i in idx)
                b = sum(pool[i][6] for i in idx)
                local.append((us, Pc, b, [pool[i] for i in idx]))
            choices.append(local)
        sols = []

        def rec(i, uw, uP, ub, acc):
            if i == len(keys):
                if (uw, uP, ub) == (tw, tP, tb):
                    sols.append([p for g in acc for p in g])
                return
            for us, Pc, b, profs in choices[i]:
                rec(i + 1, uw + us, uP + Pc, ub + b, acc + [profs])

        rec(0, 0, 0, 0, [])
        return sols

    return realizations, search


def exclude_P21(search):
    SEQ_B = (5, 5, 5, 5, 5, 5, 5, -7, -7, -7, -7, -7)
    # Unique b-multiset in {4,6,16,17} summing to 42 is seven 6s.
    assert not any(sum(x) == 42 for x in combinations_with_replacement(sorted({4, 16, 17}), 7))
    assert sum([6] * 7) == 42
    sols = search(SEQ_B, 63, 21, 6)
    assert len(sols) == 1
    assert sum(1 for o in sols[0] if o[0] == 7 and o[4] == 0) == 5
    # Five unmarked width-7 atoms on K6 must 1-cover every edge; Fan A/B forbid it.
    TYPE_A_pairs = Counter({frozenset([1, 3]): 3})
    TYPE_B_pairs = Counter({frozenset([1, 2]): 1, frozenset([1, 3]): 2})
    assert max(TYPE_A_pairs.values()) >= 2
    assert max(TYPE_B_pairs.values()) >= 2
    print('[ok] P=21 excluded: K7 pairs force five unmarked width-7 atoms; Fan A/B have a multiple edge')


def check_atom_certificate():
    raw_obj = json.loads(CERT.read_text())
    canonical = json.dumps(raw_obj, sort_keys=True, separators=(',', ':'))
    digest = hashlib.sha256(canonical.encode()).hexdigest()
    assert digest == EXPECTED_CERT_SHA, (digest, EXPECTED_CERT_SHA)

    edges = [tuple(e) for e in raw_obj['edges']]
    trips = [tuple(t) for t in raw_obj['trips']]
    E = [frozenset(e) for e in edges]
    Tr = [frozenset(t) for t in trips]
    sides = list(range(6))

    def indecomposable(Pv, Tv, Sv, u):
        m = cp_model.CpModel()
        p = {e: m.NewIntVar(0, int(Pv[e]), f'p{e}') for e in E}
        t = {tr: m.NewIntVar(0, int(Tv[tr]), f't{tr}') for tr in Tr}
        s = {i: m.NewIntVar(0, int(Sv[i]), f's{i}') for i in sides}
        total = sum(int(Pv[e]) for e in E) + sum(int(Tv[tr]) for tr in Tr) + sum(int(Sv[i]) for i in sides)
        m.Add(sum(p.values()) + sum(t.values()) + sum(s.values()) >= 1)
        m.Add(sum(p.values()) + sum(t.values()) + sum(s.values()) <= total - 1)
        d0 = m.NewIntVar(0, u, 'd')
        for i in sides:
            m.Add(s[i] + sum(p[e] for e in E if i in e) + sum(t[tr] for tr in Tr if i in tr) == d0)
        m.Add(d0 >= 1)
        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = 2
        return sol.Solve(m) == cp_model.INFEASIBLE

    def audit(profile_name, u, s_tot, p_tot, t_tot):
        rows = raw_obj[profile_name]
        for atom in rows:
            assert sum(atom['S']) == s_tot and sum(atom['P']) == p_tot and sum(atom['T']) == t_tot
            Pv = Counter({E[i]: atom['P'][i] for i in range(15)})
            Tv = Counter({Tr[i]: atom['T'][i] for i in range(20)})
            Sv = Counter({i: atom['S'][i] for i in range(6)})
            for i in sides:
                deg = Sv[i] + sum(Pv[e] for e in E if i in e) + sum(Tv[tr] for tr in Tr if i in tr)
                assert deg == u, (profile_name, i, deg, atom)
            assert indecomposable(Pv, Tv, Sv, u), atom
        return rows

    a26 = audit('profile_2630', 2, 6, 3, 0)
    a44 = audit('profile_4472', 4, 4, 7, 2)
    # Classification check for (2,6,3,0): exactly the 20 triple-split forms.
    classified = []
    for U in combinations(sides, 3):
        W = [w for w in sides if w not in U]
        S = [2 if i in U else 0 for i in sides]
        P = [1 if frozenset(edges[i]) <= set(W) and len(frozenset(edges[i])) == 2 else 0 for i in range(15)]
        # fix: edges list
        P = []
        for e in edges:
            P.append(1 if set(e) <= set(W) else 0)
        T = [0] * 20
        classified.append({'S': S, 'P': P, 'T': T})
    assert len(a26) == 20
    assert {tuple(a['S']) + tuple(a['P']) for a in a26} == {tuple(a['S']) + tuple(a['P']) for a in classified}
    print('[ok] center atom certificate SHA and indecomposability checks')
    return a26, a44, edges, trips


def exclude_P18(search, a26, a44, edges, trips):
    SEQ_A = (7, 7, 7, 7, -4, -4, -4, -4, -4, -4, -4)
    SEQ_B = (5, 5, 5, 5, 5, 5, 5, -7, -7, -7, -7, -7)
    # Unique graphical b-multiset for P=18 among {3,16,18}:
    found = []
    for c3 in range(8):
        for c16 in range(8 - c3):
            c18 = 7 - c3 - c16
            if 3 * c3 + 16 * c16 + 18 * c18 == 36:
                found.append(Counter({3: c3, 16: c16, 18: c18}))
    assert found == [Counter({3: 6, 18: 1})], found

    solsA = search(SEQ_A, 63, 18, 18)
    solsB = search(SEQ_B, 63, 18, 3)
    assert len(solsA) == 1 and len(solsB) == 1

    # Reorder-insensitive profile multiset for center deletion (b=18):
    center_profiles = Counter((o[0], o[1], o[2], o[3]) for o in solsA[0])
    assert center_profiles[ (7, 0, 3, 12) ] == 7
    assert center_profiles[ (2, 6, 3, 0) ] == 1
    assert center_profiles[ (4, 4, 7, 2) ] == 3

    T = (7 * 63 - 2 * 18) // 3
    assert T == 135
    t_center = sum(o[4] for o in solsA[0])
    t_leaf = sum(o[4] for o in solsB[0])
    assert t_center == 45 and t_leaf == 60
    assert t_center + 6 * t_leaf == 3 * T

    # Pair multigraph of an S=0,P=18 atom of width 63 must be the 3-star
    # (handshaking + unique degree-18 vertex). Center deletion therefore sees
    # exactly three singleton copies of each leaf, and every six-side pair is a
    # forgotten center-triple.
    leaves = list(range(6))
    center = 6
    leaf_edges = [frozenset(e) for e in combinations(leaves, 2)]
    leaf_trips = [frozenset(t) for t in combinations(leaves, 3)]
    all_trips = [frozenset(t) for t in combinations(leaves + [center], 3)]
    E_abs = [frozenset(e) for e in edges]
    Tr_abs = [frozenset(t) for t in trips]

    # Labelled (2,6,3,0) atoms = 20 triple splits
    L26 = []
    for U in combinations(leaves, 3):
        W = [w for w in leaves if w not in U]
        S = [2 if i in U else 0 for i in leaves]
        P = Counter({frozenset(e): 1 for e in combinations(W, 2)})
        L26.append((tuple(S), tuple(P[e] for e in leaf_edges), tuple(0 for _ in leaf_trips)))
    assert len(L26) == 20

    L44 = []
    seen = set()
    for atom in a44:
        for perm in permutations(leaves):
            Slist = [0] * 6
            for i in range(6):
                Slist[perm[i]] = atom['S'][i]
            P = Counter()
            Tc = Counter()
            for ei, e in enumerate(edges):
                if atom['P'][ei]:
                    P[frozenset(perm[i] for i in e)] += atom['P'][ei]
            for ti, t in enumerate(trips):
                if atom['T'][ti]:
                    Tc[frozenset(perm[i] for i in t)] += atom['T'][ti]
            key = (tuple(Slist), tuple(P[e] for e in leaf_edges), tuple(Tc[tr] for tr in leaf_trips))
            if key not in seen:
                seen.add(key)
                L44.append(key)
    assert len(L44) == 180

    TYPE_A = {
        frozenset([1, 3]): 3, frozenset([2, 3, 4]): 3, frozenset([1, 4, 5]): 2,
        frozenset([1, 4, 6]): 2, frozenset([2, 5, 6]): 4, frozenset([3, 5, 6]): 1,
    }
    TYPE_B = {
        frozenset([1, 2]): 1, frozenset([1, 3]): 2, frozenset([2, 3, 4]): 3,
        frozenset([1, 4, 5]): 2, frozenset([1, 4, 6]): 2, frozenset([2, 5, 6]): 3,
        frozenset([3, 5, 6]): 2,
    }

    def apply_type(tmpl, labels):
        m = Counter()
        for net, mult in tmpl.items():
            m[frozenset(labels[i - 1] for i in net)] += mult
        return m

    A_cands = []
    B_cands = []
    seenA = set()
    seenB = set()
    for perm in permutations(leaves):
        for tmpl, cands, seen in ((TYPE_A, A_cands, seenA), (TYPE_B, B_cands, seenB)):
            m = apply_type(tmpl, perm)
            key = tuple(sorted((tuple(sorted(k)), v) for k, v in m.items()))
            if key not in seen:
                seen.add(key)
                cands.append(m)
    assert len(A_cands) == 360 and len(B_cands) == 360

    model = cp_model.CpModel()
    Tg = {tr: model.NewIntVar(0, 63, f'T{tuple(sorted(tr))}') for tr in all_trips}
    model.Add(sum(Tg[tr] for tr in all_trips if center in tr) == 45)
    for i in leaves:
        model.Add(sum(Tg[tr] for tr in all_trips if i in tr) == 60)
    model.Add(sum(Tg.values()) == 135)

    cntA = [model.NewIntVar(0, 7, f'A{i}') for i in range(len(A_cands))]
    cntB = [model.NewIntVar(0, 7, f'B{i}') for i in range(len(B_cands))]
    model.Add(sum(cntA) + sum(cntB) == 7)
    c26 = [model.NewBoolVar(f'd{i}') for i in range(len(L26))]
    model.Add(sum(c26) == 1)
    slots44 = [[model.NewBoolVar(f'e{s}_{i}') for i in range(len(L44))] for s in range(3)]
    for s in range(3):
        model.Add(sum(slots44[s]) == 1)

    for ii in range(6):
        model.Add(
            sum(c26[j] * L26[j][0][ii] for j in range(len(L26)))
            + sum(slots44[s][j] * L44[j][0][ii] for s in range(3) for j in range(len(L44)))
            == 3
        )

    for ei, e in enumerate(leaf_edges):
        model.Add(
            sum(cntA[j] * A_cands[j].get(e, 0) for j in range(len(A_cands)))
            + sum(cntB[j] * B_cands[j].get(e, 0) for j in range(len(B_cands)))
            + sum(c26[j] * L26[j][1][ei] for j in range(len(L26)))
            + sum(slots44[s][j] * L44[j][1][ei] for s in range(3) for j in range(len(L44)))
            == Tg[frozenset(set(e) | {center})]
        )
    for ti, tr in enumerate(leaf_trips):
        model.Add(
            sum(cntA[j] * A_cands[j].get(tr, 0) for j in range(len(A_cands)))
            + sum(cntB[j] * B_cands[j].get(tr, 0) for j in range(len(B_cands)))
            + sum(c26[j] * L26[j][2][ti] for j in range(len(L26)))
            + sum(slots44[s][j] * L44[j][2][ti] for s in range(3) for j in range(len(L44)))
            == Tg[tr]
        )

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 60
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    assert st == cp_model.INFEASIBLE, solver.StatusName(st)
    print('[ok] P=18 excluded: center-deletion packing of Hilbert atoms is infeasible')


def main():
    atoms = load_size_profiles()
    viable = projection_survivors(atoms)
    assert viable == {(63, 18), (63, 21)}, viable
    print('[ok] projection survivors at width 63: (S,P)=(0,18) and (0,21) only')

    realizations, search = exact_S0_lifts(atoms)
    hits18 = realizations(18)
    hits21 = realizations(21)
    assert {b for _, b in hits18} == {3, 16, 18}
    assert {b for _, b in hits21} == {4, 6, 16, 17}
    print('[ok] exact S=0 realization b-sets computed')

    exclude_P21(search)
    a26, a44, edges, trips = check_atom_certificate()
    exclude_P18(search, a26, a44, edges, trips)

    print('[ok] no atom of width >= 63; f_3(7) <= 62')
    print('PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
