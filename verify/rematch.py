"""Checks for Sections 8 and 9 (rematching lines), independent of construct/fano700/*.py.

Data read: construct/fano700/{triplane.txt, forms.txt, data/labels.txt, data/matching.txt} and the graph files
graphs/srg700_*_rematch.g6.  The builder below is written from the description in the note:
  direct(...)  is Construction 2.1 with explicit affine labels L_iT(u) = f.u + e;
  rematch(...) keeps the edges inside each Fano group and the edges at the core, and pulls every other edge back
               along the destination-to-source line bijections.
Checks, in order:
  A. the witness: graph files = rematch(direct(labels), matching); strong regularity; then, read off the graph only,
     sites, lines, source sites, neighborhood counts between sites, the local codegree test (positive control: the
     direct graph G of Section 3), cliques through core point 17, and |Aut| (bliss);
  B. the indexed family: Steiner triple system and Fano subsystems, directions, flags, the rank-14 and rank-75
     systems, frames, the closure 4, 10, 18, 25, the colored triplane (refinement and bliss), the system of
     Section 9 for independent transversals (ranks 75/76), and the exact count with the inclusion-exclusion formula
     tested by brute force on small cases;
  C. random members of the family: strong regularity, the codegree test, asymmetry and pairwise non-isomorphism
     (bliss), with two positive controls showing that the two normalizations of the index are needed, and random
     non-mixed rematchings (Theorem 8.1 needs no condition on the bijections).
Usage: python verify/rematch.py [members]   (default 3 random members; about 6 minutes)."""
import itertools
import random
import sys
from collections import Counter
from math import comb, factorial, perm, prod, log2
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
PKG = ROOT / 'construct' / 'fano700'
VEC = np.array(list(itertools.product(range(3), repeat=3)))      # index 9x + 3y + c
FAILS = []


def check(ok, msg):
    print(('PASS ' if ok else 'FAIL ') + msg, flush=True)
    if not ok:
        FAILS.append(msg)


def read_graph(name):
    return nx.to_numpy_array(nx.read_graph6(ROOT / 'graphs' / name), dtype=np.int64, nodelist=range(700))


def is_srg(A, prm):
    n, k, lam, mu = prm
    S = np.rint(A.astype(float) @ A.astype(float)).astype(np.int64)
    return bool((A == A.T).all() and not A.diagonal().any() and (A.sum(1) == k).all() and
                (S == (k - mu) * np.eye(n, dtype=np.int64) + (lam - mu) * A + mu).all())


def rank3(rows):
    M = np.array(rows, dtype=np.int64) % 3
    r = 0
    for col in range(M.shape[1]):
        piv = next((i for i in range(r, len(M)) if M[i, col]), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * M[r, col]) % 3
        for i in range(len(M)):
            if i != r and M[i, col]:
                M[i] = (M[i] - M[i, col] * M[r]) % 3
        r += 1
    return r


def site(i):
    return slice(25 + 27 * i, 52 + 27 * i)


def group_of_site(i):
    return i // 7 if i < 21 else 3 + (i - 21)        # groups 0, 1, 2 are Fano groups, 3..6 the single sites


# ---------------------------------------------------------------- builder
def direct(D, triples):
    """triples: list of (sites, forms (3 x 3), constants (3)); label at site sites[t] is forms[t].u + constants[t]."""
    A = np.zeros((700, 700), dtype=np.int64)
    for i in range(25):
        for p in range(25):
            if D[i][p]:
                A[p, site(i)] = A[site(i), p] = 1
        A[site(i), site(i)] = VEC[:, 2][:, None] != VEC[:, 2][None, :]
    for sites, forms, consts in triples:
        lab = [(VEC @ np.array(f) + e) % 3 for f, e in zip(forms, consts)]
        for a, b in itertools.combinations(range(3), 2):
            blk = (lab[a][:, None] == lab[b][None, :]).astype(np.int64)
            A[site(sites[a]), site(sites[b])] = blk
            A[site(sites[b]), site(sites[a])] = blk.T
    return A


def vertex(i, x, y, c):
    return 25 + 27 * i + 9 * x + 3 * y + c


def source_map(maps):
    """sigma(destination vertex) = source vertex; maps[g][9r+3y+c] = source line 9r'+3y'+c' (r, r' local sites)."""
    sigma = np.arange(700)
    for g, pi in enumerate(maps):
        for r, y, c, x in itertools.product(range(7), range(3), range(3), range(3)):
            rs, rest = divmod(pi[9 * r + 3 * y + c], 9)
            sigma[vertex(7 * g + r, x, y, c)] = vertex(7 * g + rs, x, rest // 3, rest % 3)
    return sigma


def rematch(A, maps):
    sigma = source_map(maps)
    grp = np.full(700, -1)
    for i in range(25):
        grp[site(i)] = group_of_site(i)
    keep = (grp[:, None] == grp[None, :]) | (grp[:, None] < 0) | (grp[None, :] < 0)
    return np.where(keep, A, A[np.ix_(sigma, sigma)])


INV = [9 * r + 3 * (-y % 3) + (-c % 3) for r in range(7) for y in range(3) for c in range(3)]   # (y,c) -> (-y,-c)


# ---------------------------------------------------------------- graph-only tools
def distinct_neighborhoods(A, i, j):
    return len({A[u, site(j)].tobytes() for u in range(site(i).start, site(i).stop)})


def codegree_passers(A):
    """vertices u such that every row of the local codegree matrix on N(u) has exactly 27 entries divisible by 9."""
    out = []
    for u in range(len(A)):
        V = np.flatnonzero(A[u])
        S = A[np.ix_(V, V)].astype(float)
        C = np.rint(S @ S.T).astype(np.int64)
        if ((C % 9 == 0).sum(1) == 27).all():
            out.append(u)
    return out


def igraph_of(A):
    return ig.Graph.Adjacency(A.tolist(), mode='undirected')


def canon(A):
    G = igraph_of(A)
    return tuple(sorted(tuple(sorted(e)) for e in G.permute_vertices(G.canonical_permutation(sh='fl')).get_edgelist()))


# ---------------------------------------------------------------- data
def load():
    D = [[int(ch) for ch in row] for row in (PKG / 'triplane.txt').read_text().split()]
    rows = []
    for line in (PKG / 'forms.txt').read_text().splitlines():
        kind, i, j, k, f1, f2, f3, flags = line.split()
        rows.append(dict(kind=kind, sites=[int(i), int(j), int(k)],
                         forms=[[int(ch) for ch in f] for f in (f1, f2, f3)], flags=flags))
    labels = []
    for line in (PKG / 'data' / 'labels.txt').read_text().splitlines():
        z = list(map(int, line.split()))
        labels.append((z[:3], [z[3:6], z[6:9], z[9:12]], z[12:15]))
    maps = [list(map(int, line.split())) for line in (PKG / 'data' / 'matching.txt').read_text().splitlines()]
    return D, rows, labels, maps


def internal(t):
    return max(t) < 21 and min(t) // 7 == max(t) // 7


def direction(f):
    f = [v % 3 for v in f]
    return min(tuple(f), tuple(-v % 3 for v in f))


BASE_LINES = [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5)]


def plane_reps():
    """lexicographically first permutation of range(7) for each of the 30 labeled Fano planes."""
    seen = {}
    for p in itertools.permutations(range(7)):
        key = frozenset(frozenset(p[i] for i in t) for t in BASE_LINES)
        seen.setdefault(key, p)
    return list(seen.values())


# ---------------------------------------------------------------- A. the witness
def part_a(D, labels, maps):
    print('== A. the witness graph')
    A = read_graph('srg700_243_90_81_rematch.g6')
    B = read_graph('srg700_456_293_304_rematch.g6')
    check(is_srg(A, (700, 243, 90, 81)) and is_srg(B, (700, 456, 293, 304)), 'witness and complement are srg')
    check(bool((A + B + np.eye(700, dtype=np.int64) == 1).all()), 'the two files are complements')
    A0 = direct(D, labels)
    check(is_srg(A0, (700, 243, 90, 81)), 'direct graph from labels.txt is srg (Theorem 1.1)')
    check(bool((rematch(A0, maps) == A).all()), 'witness = rematching of the direct graph by matching.txt')
    for g, pi in enumerate(maps):
        check(sorted(pi) == list(range(63)) and pi[1] < pi[2] and
              all(len({pi[9 * r + k] // 9 for k in range(9)}) >= 2 for r in range(7)),
              'group %d: bijection, orientation pi(1)<pi(2), every destination site mixed' % g)
    old = open(ROOT / 'construct/site700/triplane.txt').read().split()
    RHO = [19, 4, 10, 11, 24, 2, 23, 6, 16, 22, 3, 21, 8, 0, 20, 12, 18, 13, 7, 5, 17, 14, 9, 1, 15]
    check(all(''.join(map(str, D[i])) == old[RHO[i]] for i in range(25)),
          'triplane: block i is block rho(i) of the Section 3 triplane, rho as in Section 9')

    print('-- read off the graph')
    P = list(range(25))
    check(not A[np.ix_(P, P)].any() and (A[25:, :25].sum(1) == 9).all(), 'P independent, 9 core neighbors')
    keys = Counter(A[u, :25].tobytes() for u in range(25, 700))
    check(len(keys) == 25 and set(keys.values()) == {27} and
          all(len({A[u, :25].tobytes() for u in range(site(i).start, site(i).stop)}) == 1 for i in range(25)),
          'sites = classes of equal core neighborhoods (25 x 27)')
    nu = np.array([[distinct_neighborhoods(A, i, j) if i != j else 0 for j in range(25)] for i in range(25)])
    G0 = read_graph('srg700_243_90_81.g6')
    nu0 = {distinct_neighborhoods(G0, i, j) for i in range(25) for j in range(25) if i != j}
    check(nu0 == {3}, 'control: in G of Section 3 every site has 3 neighborhoods in every other site')
    check(nu0 == {3} and all(nu[i, j] >= 6 for i in range(21) for j in range(21, 25)),
          'witness: every Fano site has >= 6 neighborhoods in every single site (min %d, max %d)'
          % (nu[:21, 21:].min(), nu[:21, 21:].max()))
    related = [[j for j in range(25) if j != i and nu[i, j] == 3 and nu[j, i] == 3] for i in range(25)]
    check(all(len(related[i]) == 3 for i in range(21, 25)) and all(len(related[i]) >= 6 for i in range(21)),
          'related sites: 3 for each single site, >= 6 for each Fano site')
    ok = True
    for i in range(21):
        g = i // 7
        others = [j for j in range(7 * g, 7 * g + 7) if j != i]
        cls = Counter(np.concatenate([A[u, site(j)] for j in others]).tobytes()
                      for u in range(site(i).start, site(i).stop))
        lines = {}
        for x, y, c in VEC:
            key = np.concatenate([A[vertex(i, x, y, c), site(j)] for j in others]).tobytes()
            lines.setdefault(key, set()).add((y, c))
        ok &= sorted(cls.values()) == [3] * 9 and all(len(v) == 1 for v in lines.values())
    check(ok, 'lines: in each Fano site, equal neighborhoods in its group = the 9 lines (fixed y, c)')
    ok = True
    for g in range(3):
        U = list(range(site(7 * g).start, site(7 * g + 6).stop))
        nb = {u: frozenset(np.flatnonzero(A[u, site(21)])) for u in U}
        rel = {u: frozenset(v for v in U if nb[u] == nb[v] or not nb[u] & nb[v]) for u in U}
        classes = set(rel.values())
        ok &= len(classes) == 7 and all(len(c) == 27 for c in classes) and all(u in rel[u] for u in U)
        ok &= all(rel[v] == rel[u] for u in U for v in rel[u])          # an equivalence relation
        pi = maps[g]
        for u in U:
            for v in U:
                lu = 9 * ((u - 25) // 27 - 7 * g) + (u - 25) % 9
                lv = 9 * ((v - 25) // 27 - 7 * g) + (v - 25) % 9
                ok &= (v in rel[u]) == (pi[lu] // 9 == pi[lv] // 9)
    check(ok, 'source sites: "equal or disjoint neighborhoods in site 21" = 7 classes of 27 = matching.txt')
    pc = codegree_passers(G0)
    check(set(range(25)) <= set(pc), 'control: in G of Section 3 the 25 core points pass the codegree test '
          '(%d vertices pass)' % len(pc))
    pa = codegree_passers(A)
    check(len(pa) == 0, 'witness: no vertex passes the codegree test (Remark 9.4)')
    nb17 = np.flatnonzero(A[17])
    om = igraph_of(A[np.ix_(nb17, nb17)]).clique_number()
    check(om + 1 < 28, 'largest clique through core point 17 has %d vertices (< 28)' % (om + 1))
    aut = igraph_of(A).count_automorphisms(sh='fl')
    check(aut == 1, '|Aut| = 1 (bliss)')
    om = igraph_of(A).clique_number()
    check(om == 17, 'clique number %d (Example 9.3)' % om)
    return A0


# ---------------------------------------------------------------- B. the indexed family
def mixed_count(k, m):
    """bijections of k*m lines (k sites of m lines) with no destination site taking all lines from one source."""
    return sum((-1) ** r * comb(k, r) * perm(k, r) * factorial(m) ** r * factorial(k * m - m * r)
               for r in range(k + 1))


def mixed_brute(k, m):
    n = 0
    for p in itertools.permutations(range(k * m)):
        n += all(len({p[m * s + t] // m for t in range(m)}) > 1 for s in range(k))
    return n


def part_b(D, rows, labels):
    print('== B. the indexed family')
    T = [r['sites'] for r in rows]
    pairs = sorted(tuple(sorted(p)) for t in T for p in itertools.combinations(t, 2))
    check(pairs == list(itertools.combinations(range(25), 2)), 'forms.txt: 100 triples form an STS(25)')
    for g in range(3):
        sub = sorted(tuple(t) for t in T if internal(t) and t[0] // 7 == g)
        check(len(sub) == 7 and sorted(tuple(7 * g + v for v in l) for l in BASE_LINES) == sub,
              'Fano subsystem on sites %d..%d' % (7 * g, 7 * g + 6))
    check(all((r['kind'] == 'F') == internal(r['sites']) for r in rows), 'tags F = internal triples (21)')
    ok = True
    for i in range(25):
        dirs = [(0, 0, 1)]
        for r in rows:
            if i in r['sites']:
                f = r['forms'][r['sites'].index(i)]
                dirs.append(direction(f))
                if i < 21:
                    ok &= (f[0] == 0) == internal(r['sites'])
        ok &= len(dirs) == 13 and len(set(dirs)) == 13 and all(any(d) for d in dirs)
    check(ok, 'each site: c and its 12 forms are the 13 directions; at Fano sites internal forms have x-coeff 0, '
          'external ones not')
    # labels.txt is the member of Example 9.3: the listed triples and forms (base planes, identity permutations,
    # signs +), all constants 0 except 1 at the first position flagged a or b (site 12 of the triple {3,12,14})
    first = next((h, j) for h, r in enumerate(rows) for j in (1, 2) if r['kind'] == 'E' and r['flags'][j - 1] in 'ab')
    want = [(r['sites'], r['forms'], [int((h, j) == first) for j in range(3)]) for h, r in enumerate(rows)]
    check(len(labels) == 100 and all((list(s), [list(f) for f in F], list(c)) == w for (s, F, c), w in zip(labels, want))
          and rows[first[0]]['sites'] == [3, 12, 14] and first[1] == 1,
          'labels.txt = Appendix A with the choices of Example 9.3 (constant 1 at site 12 of {3,12,14})')
    flags = Counter(ch for r in rows if r['kind'] == 'E' for ch in r['flags'])
    check(flags['-'] == 75 and flags['a'] + flags['b'] == 83 and sum(flags.values()) == 158,
          'flags: 75 dashes, 83 positions a or b (%s)' % dict(flags))
    free = [0] * 25
    pinned = [[] for _ in range(25)]
    dashed, edges = [], []
    for r in rows:
        if r['kind'] == 'F':
            continue
        t, f = r['sites'], r['forms']
        pinned[t[0]].append(f[0])
        for j, tag in zip((1, 2), r['flags']):
            if tag == 'a':
                free[t[j]] += 1
            else:
                pinned[t[j]].append(f[j])
            if tag == '-':
                row = [0] * 75
                for v in range(3):
                    row[3 * t[0] + v] += f[0][v]
                    row[3 * t[j] + v] -= f[j][v]
                dashed.append(row)
                edges.append((t[0], t[j]))
    check(rank3(dashed) == 75 and len(dashed) == 75, 'dashed comparisons: 75 equations of rank 75')
    comp = {0}
    for _ in range(25):
        comp |= {v for e in edges if comp & set(e) for v in e}
    check(len(comp) == 25, 'dashed comparisons connect all 25 sites')
    for i in range(21, 25):
        pinned[i].append([0, 0, 1])
    check(all(any(all(rank3(list(s)) == 3 for s in itertools.combinations(q, 3))
                  for q in itertools.combinations(L, 4)) for L in pinned),
          'every site has 4 pinned directions, any 3 independent')
    print('   movable forms (positions a) by site:', free)
    S, sizes = set(range(21, 25)), [4]
    while True:
        new = S | {v for t in T if max(t) >= 21 and len(S & set(t)) >= 2 for v in t}
        if new == S:
            break
        S = new
        sizes.append(len(S))
    check(sizes == [4, 10, 18, 25], 'closure from the single sites: %s' % sizes)
    reps = plane_reps()
    check(len(reps) == 30, '30 labeled Fano planes')
    ok = True
    for g in range(3):
        base = [r for r in rows if r['kind'] == 'F' and r['sites'][0] // 7 == g]
        for p in reps:
            eqs = []
            for r in base:
                t = [7 * g + p[s - 7 * g] for s in r['sites']]
                f = r['forms']
                for j in (1, 2):
                    row = [0] * 14
                    for v in (1, 2):
                        row[2 * (t[0] - 7 * g) + v - 1] += f[0][v]
                        row[2 * (t[j] - 7 * g) + v - 1] -= f[j][v]
                    eqs.append(row)
            ok &= rank3(eqs) == 14
    check(ok, 'internal translations: 14 equations of rank 14 in every group, for all 30 planes')
    # colored triplane: points, Fano sites, single sites
    inc = ig.Graph([(p, 25 + i) for i in range(25) for p in range(25) if D[i][p]])
    color = [0] * 25 + [1] * 21 + [2] * 4
    check(inc.count_automorphisms(sh='fl', color=color) == 1, 'colored triplane incidence graph is rigid (bliss)')
    c, sizes = color[:], [3]
    adj = inc.get_adjlist()
    while True:
        key = [(c[v], tuple(sorted(c[w] for w in adj[v]))) for v in range(50)]
        order = {k: n for n, k in enumerate(sorted(set(key)))}
        c = [order[k] for k in key]
        if len(order) == sizes[-1]:
            break
        sizes.append(len(order))
    check(sizes == [3, 6, 13, 32, 48, 50], 'color refinement: %s' % sizes)
    s17 = [i for i in range(7) if D[i][17]]
    check(len(s17) == 5 and any(set(t) not in [set(l) for l in BASE_LINES] for t in itertools.combinations(s17, 3)),
          'core point 17 lies in 5 sites of the first Fano group %s, which contain a non-collinear triple' % s17)
    # Section 9: independent transversals in source coordinates (witness labels)
    eq = []
    for sites, forms, consts in labels:
        if internal(sites):
            continue
        row = [0] * 76
        for s, f, e in zip(sites, forms, consts):
            for v in range(3):
                row[3 * s + v] += f[v]
            row[75] += e
        eq.append(row)
    r1, r2 = rank3([e[:75] for e in eq]), rank3(eq)
    check(len(eq) == 79 and (r1, r2) == (75, 76), 'witness: 79 external label-sum equations, ranks %d and %d '
          '(no independent transversal)' % (r1, r2))
    # count
    for k, m in [(2, 2), (2, 3), (3, 2), (2, 4), (4, 2), (3, 3)]:
        check(mixed_count(k, m) == mixed_brute(k, m), 'inclusion-exclusion = brute force for %d sites of %d lines'
              % (k, m))
    M = mixed_count(7, 9)
    check(M % 2 == 0, 'M even')
    M //= 2
    N = (30 * M) ** 3 * prod(factorial(f) for f in free) * 2 ** 83 * ((3 ** 83 - 1) // 2)
    print('   M = %d' % M)
    print('   N = 2^%.3f' % log2(N))
    check(N > 2 ** 1206 and 80 * N > 81 * 2 ** 1206 and not N > 2 ** 1207, '2^1206 < 80N/81 < N < 2^1207')
    v1 = (factorial(12) ** 25 * 36 ** 100) // (perm(700, 25) * 23328 ** 25)
    print('   for comparison, Theorem 6.1: 2^%.1f' % log2(v1))
    return free


# ---------------------------------------------------------------- C. random members
def member(D, rows, rng, plane=None, signs=None, perms=None, consts=None, maps=None):
    """a member of the indexed family; returns (triples, maps).  Choices not given are random."""
    reps = plane_reps()
    rows = [dict(r, forms=[list(f) for f in r['forms']]) for r in rows]
    apos = [[(h, j) for h, r in enumerate(rows) for j in (1, 2)
             if r['kind'] == 'E' and r['flags'][j - 1] == 'a' and r['sites'][j] == i] for i in range(25)]
    abpos = [(h, j) for h, r in enumerate(rows) for j in (1, 2) if r['kind'] == 'E' and r['flags'][j - 1] in 'ab']
    if perms is None:
        perms = [rng.sample(range(len(a)), len(a)) for a in apos]
    for a, p in zip(apos, perms):
        old = [rows[h]['forms'][j] for h, j in a]
        for (h, j), q in zip(a, p):
            rows[h]['forms'][j] = old[q]
    if signs is None:
        signs = [rng.choice((1, -1)) for _ in abpos]
    for (h, j), s in zip(abpos, signs):
        rows[h]['forms'][j] = [s * v % 3 for v in rows[h]['forms'][j]]
    if consts is None:
        while True:
            consts = [rng.randrange(3) for _ in abpos]
            if any(consts):
                break
        last = max(n for n, v in enumerate(consts) if v)
        consts = [v * consts[last] % 3 for v in consts]          # normalize: last nonzero entry +1
    if plane is None:
        plane = [rng.randrange(30) for _ in range(3)]
    triples = []
    cmap = dict(zip(abpos, consts))
    for h, r in enumerate(rows):
        sites = r['sites']
        if r['kind'] == 'F':
            g = sites[0] // 7
            p = reps[plane[g]]
            sites = [7 * g + p[s - 7 * g] for s in sites]
        triples.append((sites, r['forms'], [0] + [cmap.get((h, j), 0) for j in (1, 2)]))
    if maps is None:
        maps = []
        for g in range(3):
            while True:
                pi = rng.sample(range(63), 63)
                if all(len({pi[9 * r + k] // 9 for k in range(9)}) >= 2 for r in range(7)):
                    break
            if pi[1] > pi[2]:
                pi = [pi[INV[l]] for l in range(63)]
            maps.append(pi)
    return triples, maps


def part_c(D, rows, A0, k):
    print('== C. random members (%d) and controls' % k)
    rng = random.Random(20261221)
    keys, graphs = [], []
    for n in range(k):
        triples, maps = member(D, rows, rng)
        A = rematch(direct(D, triples), maps)
        ok = is_srg(A, (700, 243, 90, 81))
        pc = codegree_passers(A)
        aut = igraph_of(A).count_automorphisms(sh='fl')
        keys.append(canon(A))
        graphs.append((triples, maps))
        check(ok and not pc and aut == 1, 'member %d: srg, no codegree passers, |Aut| = 1' % n)
    check(len(set(keys)) == k, 'the %d members are pairwise non-isomorphic' % k)
    triples, maps = graphs[0]
    A = rematch(direct(D, triples), maps)
    flipped = [maps[0], [maps[1][INV[l]] for l in range(63)], maps[2]]
    Ai = rematch(direct(D, triples), flipped)
    check(not (Ai == A).all() and canon(Ai) == keys[0],
          'control: inverting the lines of one group (pi -> pi o iota) gives an isomorphic graph')
    neg = [(s, f, [-e % 3 for e in c]) for s, f, c in triples]
    nmaps = [[INV[pi[INV[l]]] for l in range(63)] for pi in maps]
    An = rematch(direct(D, neg), nmaps)
    check(not (An == A).all() and canon(An) == keys[0],
          'control: negating all constants (with nu o pi o iota) gives an isomorphic graph')
    ok = True
    for n in range(2):
        maps = [rng.sample(range(63), 63) for _ in range(3)]
        maps[0] = list(range(9)) + rng.sample(range(9, 63), 54)       # destination site 0 is pure
        ok &= is_srg(rematch(A0, maps), (700, 243, 90, 81))
    check(ok and (rematch(A0, [list(range(63))] * 3) == A0).all(),
          'Theorem 8.1: arbitrary bijections (identity, and random ones with a pure site) give srg')


if __name__ == '__main__':
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    D, rows, labels, maps = load()
    A0 = part_a(D, labels, maps)
    part_b(D, rows, labels)
    part_c(D, rows, A0, k)
    print('REMATCH ' + ('PASS' if not FAILS else 'FAIL: %s' % FAILS))
    sys.exit(1 if FAILS else 0)
