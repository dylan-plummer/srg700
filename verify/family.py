"""Independent builder for Theorem 1.1 of the note (q in {2,3,4,5,8,9}), written from the
statement only, with every free choice randomized: direction assignment at each site, label bijections at every
incidence, relabeling of the design points and of the Steiner system.  Checks A^2 = (k-mu) I + (lam-mu) A + mu J."""
import itertools, os, random, sys
import numpy as np
TRIPLANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'construct', 'site700', 'triplane.txt')

IRRED = {4: (2, [1, 1]), 8: (2, [1, 1, 0]), 9: (3, [2, 0])}   # x^k = sum c_i x^i: x^2=x+1, x^3=x+1, x^2=-1


def field(q):
    """addition and multiplication tables of GF(q); elements are integers whose base-p digits are the
    coefficients of a polynomial in x (so 0 and 1 are the field's 0 and 1)."""
    if q in (2, 3, 5, 7, 11, 13, 17):
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
        return np.array(add), np.array(mul)
    p, red = IRRED[q]
    k = len(red)
    dig = lambda a: [(a // p ** i) % p for i in range(k)]
    num = lambda c: sum(ci * p ** i for i, ci in enumerate(c))
    def pmul(a, b):
        prod = [0] * (2 * k - 1)
        for i, x in enumerate(dig(a)):
            for j, y in enumerate(dig(b)):
                prod[i + j] = (prod[i + j] + x * y) % p
        for e in range(2 * k - 2, k - 1, -1):          # reduce x^e = x^(e-k) * sum red_i x^i
            c, prod[e] = prod[e], 0
            for i, r in enumerate(red):
                prod[e - k + i] = (prod[e - k + i] + c * r) % p
        return num(prod[:k])
    add = [[num([(x + y) % p for x, y in zip(dig(a), dig(b))]) for b in range(q)] for a in range(q)]
    mul = [[pmul(a, b) for b in range(q)] for a in range(q)]
    M = np.array(mul)
    assert all(sorted(M[a, 1:]) == list(range(1, q)) for a in range(1, q)), 'not a field'
    return np.array(add), M


def dot(f, x, A, M):
    s = 0
    for fi, xi in zip(f, x):
        s = A[s, M[fi, xi]]
    return s

def projective_points(q, d):
    pts = []
    for v in itertools.product(range(q), repeat=d):
        if any(v) and v[next(i for i, c in enumerate(v) if c)] == 1:
            pts.append(v)
    return pts

def proj_design(q, d, A, M):
    """points = projective points of PG(d-1,q), blocks = hyperplanes: 2-((q^d-1)/(q-1), (q^{d-1}-1)/(q-1), .)"""
    P = projective_points(q, d)
    return [frozenset(i for i, p in enumerate(P) if dot(h, p, A, M) == 0) for h in P], len(P)

def designs(q, d):
    """symmetric 2-(w,a,b) design (blocks as sets of points 0..w-1) and Steiner 2-(w,q,1) (blocks of size q)."""
    a, b = q ** (d - 1), q ** (d - 2)
    w = q * a - q + 1
    if d == 2:                      # projective plane of order q-1, twice
        A, M = field(q - 1)
        lines, n = proj_design(q - 1, 3, A, M)
        assert n == w and all(len(L) == q for L in lines)
        return lines, lines, w, a, b
    if q == 2:                      # complement of PG(d-1... ) hyperplanes of PG(d,2) has w = 2^d - 1 points
        A, M = field(2)
        hyp, n = proj_design(2, d, A, M)
        assert n == w
        blocks = [frozenset(range(w)) - h for h in hyp]
        return blocks, [frozenset(p) for p in itertools.combinations(range(w), 2)], w, a, b
    if (q, d) == (3, 3):
        rows = open(TRIPLANE).read().split()
        blocks = [frozenset(p for p in range(25) if r[p] == '1') for r in rows]
        sts = [frozenset((t + x) % 25 for x in s) for s in [(0, 1, 3), (0, 4, 11), (0, 5, 13), (0, 6, 15)] for t in range(25)]
        return blocks, sts, w, a, b
    raise ValueError

def build(q, d, seed):
    rng = random.Random(seed)
    A, M = field(q)
    blocks, steiner, w, a, b = designs(q, d)
    # check designs
    for B1, B2 in itertools.combinations(blocks, 2):
        assert len(B1 & B2) == b
    assert all(len(B) == a for B in blocks) and len(blocks) == w
    assert sorted(p for T in steiner for p in itertools.combinations(sorted(T), 2)) == list(itertools.combinations(range(w), 2))
    # random relabelings: sites of the Steiner system vs blocks of the design
    sigma = list(range(w)); rng.shuffle(sigma)
    steiner = [frozenset(sigma[i] for i in T) for T in steiner]
    vecs = list(itertools.product(range(q), repeat=d))
    N = len(vecs)
    cidx = d - 1                     # c = last coordinate
    dirs = [f for f in projective_points(q, d) if f != tuple([0] * (d - 1) + [1])]
    through = {i: [t for t, T in enumerate(steiner) if i in T] for i in range(w)}
    assert all(len(v) == len(dirs) for v in through.values())
    label = {}
    for i in range(w):
        ds = dirs[:]; rng.shuffle(ds)
        for t, f in zip(through[i], ds):
            perm = list(range(q)); rng.shuffle(perm)
            label[i, t] = np.array([perm[dot(f, x, A, M)] for x in vecs])
    n = w + w * N
    Adj = np.zeros((n, n), dtype=np.int64)
    site = lambda i: slice(w + N * i, w + N * (i + 1))
    cvals = np.array([x[cidx] for x in vecs])
    for i in range(w):
        for p in blocks[i]:
            Adj[p, site(i)] = Adj[site(i), p] = 1
        Adj[site(i), site(i)] = cvals[:, None] != cvals[None, :]
    for t, T in enumerate(steiner):
        for i, j in itertools.combinations(sorted(T), 2):
            E = (label[i, t][:, None] == label[j, t][None, :]).astype(np.int64)
            Adj[site(i), site(j)] = E; Adj[site(j), site(i)] = E.T
    return Adj, (n, q * a * a, a * a + (q - 2) * a, a * a)

def is_srg(Adj, prm):
    n, k, lam, mu = prm
    F = Adj.astype(np.float64)
    S = np.rint(F @ F).astype(np.int64)
    I = np.eye(n, dtype=np.int64)
    return (Adj.sum(1) == k).all() and (S == (k - mu) * I + (lam - mu) * Adj + mu).all()

if __name__ == '__main__':
    # argument: number of random members per parameter set at order <= 255 (default 5); 'iso' k: also compare
    # k random members of order 700 up to isomorphism with bliss (about 5 minutes per member)
    reps = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1] != 'iso' else 5
    ok = True
    for q, d, r in [(3, 2, reps), (4, 2, reps), (2, 3, reps), (2, 4, reps), (5, 2, 2), (2, 5, 1), (3, 3, 3)]:
        good = all(is_srg(*build(q, d, 1000 * q + 100 * d + s)) for s in range(r))
        _, prm = build(q, d, 0)
        print(f'q={q} d={d} srg{prm}: {r} random members {"OK" if good else "FAIL"}', flush=True)
        ok &= good
    if 'big' in sys.argv:        # d = 2 beyond the table: projective planes of orders 7 and 8
        for q in (8, 9):
            Adj, prm0 = build(q, 2, 77 + q)
            good = is_srg(Adj, prm0)
            prm = prm0
            assert prm == ((q * q - q + 1) * (q * q + 1), q ** 3, q * q + (q - 2) * q, q * q)
            print(f'q={q} d=2 srg{prm}: 1 random member {"OK" if good else "FAIL"}', flush=True)
            ok &= good
    if 'iso' in sys.argv:
        import igraph as ig
        k = int(sys.argv[sys.argv.index('iso') + 1])
        keys, auts = set(), []
        for s in range(k):
            A, _ = build(3, 3, 5000 + s)
            G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
            auts.append(G.count_automorphisms(sh='fl'))
            keys.add(tuple(sorted(G.permute_vertices(G.canonical_permutation(sh='fl')).get_edgelist())))
        print(f'{k} random members of order 700: {len(keys)} isomorphism classes, |Aut| = {auts}')
        ok &= len(keys) == k
    print('FAMILY PASS' if ok else 'FAMILY FAIL')
    sys.exit(0 if ok else 1)
