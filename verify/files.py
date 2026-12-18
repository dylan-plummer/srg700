"""Checks on the four graph files in graphs/, using only the files (no builder).

For each graph: strong regularity, complement relation, automorphism group order (bliss).
For the two graphs of degree 243, the structure is read off the graph:
  - vertices 0..24 form an independent set P, every other vertex has exactly 9 neighbors in P;
  - sites = classes of vertices with equal neighborhoods in P (25 classes of 27, a symmetric 2-(25,9,3) design);
  - inside a site, non-adjacency is an equivalence relation with 3 classes of 9 (the c-partition);
  - for two sites i, j joined by some edge, vertices of V_i with equal neighborhoods in V_j form the label
    partition; the pairs of sites with edges form a Steiner triple system (100 triples), and on each triple the
    three label partitions are matched by the edges.
The label partitions are fitted by affine functions on F_3^3 (vertex 25+27i+9x+3y+c = (x,y,c) in site i), and the
linear system sum_{i in T} L_iT(u_i) = 0 of the note is solved by exhaustive search over its solution space:
we list every 25-clique and every independent 25-set disjoint from P that meets each site once."""
import itertools
import sys
from collections import Counter
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FILES = [('srg700_243_90_81.g6', (700, 243, 90, 81)), ('srg700_243_90_81_twist.g6', (700, 243, 90, 81)),
         ('srg700_456_293_304.g6', (700, 456, 293, 304)), ('srg700_456_293_304_twist.g6', (700, 456, 293, 304))]
VEC = list(itertools.product(range(3), repeat=3))   # (x, y, c) in order 9x + 3y + c


def read(name):
    return nx.to_numpy_array(nx.read_graph6(ROOT / 'graphs' / name), dtype=np.int64, nodelist=range(700))


def is_srg(A, prm):
    n, k, lam, mu = prm
    S = np.rint(A.astype(float) @ A.astype(float)).astype(np.int64)
    return (A == A.T).all() and not A.diagonal().any() and (A.sum(1) == k).all() and \
        (S == (k - mu) * np.eye(n, dtype=np.int64) + (lam - mu) * A + mu).all()


def rank3(rows):
    """rank over F_3 of a list of integer rows."""
    M = np.array(rows, dtype=np.int64) % 3
    r = 0
    for col in range(M.shape[1]):
        piv = next((i for i in range(r, len(M)) if M[i, col]), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * M[r, col]) % 3          # 1/x = x in F_3
        for i in range(len(M)):
            if i != r and M[i, col]:
                M[i] = (M[i] - M[i, col] * M[r]) % 3
        r += 1
    return r


def nullspace_solutions(rows, rhs):
    """all solutions over F_3 of rows . u = rhs (small solution space)."""
    M = np.concatenate([np.array(rows, dtype=np.int64) % 3, (np.array(rhs, dtype=np.int64) % 3)[:, None]], 1)
    n = M.shape[1] - 1
    r, pivots = 0, []
    for col in range(n):
        piv = next((i for i in range(r, len(M)) if M[i, col]), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * M[r, col]) % 3
        for i in range(len(M)):
            if i != r and M[i, col]:
                M[i] = (M[i] - M[i, col] * M[r]) % 3
        pivots.append(col)
        r += 1
    if any(M[i, n] for i in range(r, len(M))):
        return []
    free = [c for c in range(n) if c not in pivots]
    sols = []
    for vals in itertools.product(range(3), repeat=len(free)):
        u = np.zeros(n, dtype=np.int64)
        u[free] = vals
        for i, c in enumerate(pivots):
            u[c] = (M[i, n] - M[i, free] @ np.array(vals, dtype=np.int64)) % 3 if free else M[i, n]
        sols.append(u)
    return sols


def structure(A):
    n = 700
    P = list(range(25))
    assert not A[np.ix_(P, P)].any(), 'core not independent'
    assert (A[25:, :25].sum(1) == 9).all()
    keys = Counter(tuple(A[v, :25]) for v in range(25, n))
    assert len(keys) == 25 and set(keys.values()) == {27}
    for i in range(25):            # the vertex numbering puts site i at 25+27i .. 25+27i+26
        rows = {tuple(A[25 + 27 * i + t, :25]) for t in range(27)}
        assert len(rows) == 1
    D = np.array([A[25 + 27 * i, :25] for i in range(25)])
    assert (D @ D.T == 6 * np.eye(25, dtype=np.int64) + 3).all() and (D.T @ D == 6 * np.eye(25, dtype=np.int64) + 3).all()
    site = lambda i: list(range(25 + 27 * i, 52 + 27 * i))
    for i in range(25):
        B = A[np.ix_(site(i), site(i))]
        assert (B == (np.array([v[2] for v in VEC])[:, None] != np.array([v[2] for v in VEC])[None, :])).all()
    # pairs of sites with edges
    E = np.array([[int(A[np.ix_(site(i), site(j))].any()) if i != j else 0 for j in range(25)] for i in range(25)])
    assert (E.sum(1) == 24).all()                       # every pair of sites is joined
    # label partitions: classes of V_i by neighborhoods in V_j; the triple through i,j = {i,j,k} where the
    # partitions of V_i towards j and towards k coincide and V_j, V_k neighborhoods match
    part = {}
    for i in range(25):
        for j in range(25):
            if i != j:
                cls = {}
                for t, v in enumerate(site(i)):
                    cls.setdefault(tuple(A[v, site(j)]), []).append(t)
                assert sorted(map(len, cls.values())) == [9, 9, 9]
                part[i, j] = frozenset(frozenset(c) for c in cls.values())
    triples = set()
    for i, j in itertools.combinations(range(25), 2):
        third = [k for k in range(25) if k not in (i, j) and part[i, k] == part[i, j] and part[j, k] == part[j, i]]
        assert len(third) == 1
        triples.add(frozenset((i, j, third[0])))
    assert len(triples) == 100
    triples = sorted(tuple(sorted(T)) for T in triples)
    return D, triples, part, site


def affine_fit(values):
    """the affine function (a,b,c,e) on F_3^3 with the given 27 values, or None."""
    for a, b, c, e in itertools.product(range(3), repeat=4):
        if all((a * x + b * y + c * z + e) % 3 == values[t] for t, (x, y, z) in enumerate(VEC)):
            return (a, b, c, e)
    return None


def transversals(A, D, triples, site):
    """solve the linear system read off the graph; return ranks, 25-cliques and independent transversals."""
    rows, rhs = [], []
    for T in triples:
        i0 = T[0]
        # name the classes of V_{i0} by 0,1,2 in order of their smallest element, carry names along the edges
        names = {}
        cls0 = sorted(part_of(A, site, i0, T[1]), key=min)
        for name, C in enumerate(cls0):
            for t in C:
                names[i0, t] = name
        row, const = [0] * 75, 0
        for i in T:
            if i != i0:
                for t, v in enumerate(site(i)):
                    u0 = next(s for s in range(27) if A[site(i0)[s], v])     # a neighbor in V_{i0}
                    names[i, t] = names[i0, u0]
            f = affine_fit([names[i, t] for t in range(27)])
            assert f is not None, 'label partition is not affine'
            a, b, c, e = f
            row[3 * i:3 * i + 3] = [a, b, c]
            const += e
        rows.append(row)
        rhs.append(-const)
    rk = (rank3(rows), rank3([r + [s] for r, s in zip(rows, rhs)]))
    sols = nullspace_solutions(rows, rhs)
    cliques = cocliques = 0
    for u in sols:
        verts = [25 + 27 * i + 9 * u[3 * i] + 3 * u[3 * i + 1] + u[3 * i + 2] for i in range(25)]
        S = A[np.ix_(verts, verts)]
        cliques += int(S.sum() == 25 * 24)
        cocliques += int(S.sum() == 0)
    return rk, len(sols), cliques, cocliques


def part_of(A, site, i, j):
    cls = {}
    for t, v in enumerate(site(i)):
        cls.setdefault(tuple(A[v, site(j)]), []).append(t)
    return list(cls.values())


def main():
    ok = True
    mats = {}
    for name, prm in FILES:
        A = read(name)
        mats[name] = A
        good = is_srg(A, prm)
        G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
        aut = G.count_automorphisms(sh='fl')
        print(f'{name}: srg{prm} {good}; |Aut| = {aut}', flush=True)
        ok &= good
    for base in ('srg700_243_90_81', 'srg700_243_90_81_twist'):
        comp = base.replace('243_90_81', '456_293_304')
        same = (mats[comp + '.g6'] == 1 - np.eye(700, dtype=np.int64) - mats[base + '.g6']).all()
        print(f'{comp}.g6 is the complement of {base}.g6: {same}')
        ok &= same
    expect = {'srg700_243_90_81.g6': ((73, 73), 9, 9, 0), 'srg700_243_90_81_twist.g6': ((75, 76), 0, 0, 0)}
    for name in expect:
        A = mats[name]
        D, triples, part, site = structure(A)
        res = transversals(A, D, triples, site)
        print(f'{name}: structure read off the graph (core, 25 sites, triplane, c-partitions, 100 triples, affine labels);'
              f' ranks {res[0]}, {res[1]} solutions, {res[2]} transversal 25-cliques, {res[3]} transversal independent 25-sets')
        ok &= res == expect[name]
    # Section 4 combinatorics: triples inside the sets J_p, and closures of non-triples
    D, triples, _, _ = structure(mats['srg700_243_90_81.g6'])
    Tset = [set(T) for T in triples]
    J = [{i for i in range(25) if D[i, p]} for p in range(25)]
    hist = Counter(sum(T <= Jp for T in Tset) for Jp in J)
    third = {}
    for T in triples:
        for i, j in itertools.permutations(T, 2):
            third[i, j] = (set(T) - {i, j}).pop()
    big = 0
    for S0 in itertools.combinations(range(25), 3):
        if set(S0) in Tset:
            continue
        S = set(S0)
        while True:
            S2 = S | {third[i, j] for i, j in itertools.permutations(S, 2)}
            if S2 == S or len(S2) > 9:
                break
            S = S2
        big += len(S2) > 9
    print('triples inside the 25 sets J_p:', dict(sorted(hist.items())), '; non-triples whose closure exceeds 9:', big, 'of 2200')
    ok &= max(hist) <= 6 and big == 2200
    print('FILES PASS' if ok else 'FILES FAIL')
    sys.exit(0 if ok else 1)


main()
