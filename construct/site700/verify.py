"""Independent readback and checks. Run with python -S verify.py, with no third-party packages."""
from collections import Counter
from itertools import combinations, product
from math import factorial, perm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = 700


def read_graph6(path):
    # One unlabeled undirected graph in the medium-order graph6 encoding.
    data = path.read_bytes()
    assert data[-1:] == b'\n'
    seq = [x - 63 for x in data[:-1]]
    assert all(0 <= v < 64 for v in seq)
    assert seq[:4] == [63, 0, 10, 60]   # 10*64+60 = 700
    assert len(seq) == 4 + (N*(N-1)//2 + 5)//6
    bits = ((x >> i) & 1 for x in seq[4:] for i in reversed(range(6)))
    adj = [0]*N
    for j in range(N):
        for i in range(j):
            if next(bits):
                adj[j] |= 1 << i
                adj[i] |= 1 << j
    assert not any(bits)
    return adj


def check_srg(adj, k, lam, mu):
    assert all(x.bit_count() == k and not (x >> i & 1) for i, x in enumerate(adj))
    counts = Counter()
    for i, j in combinations(range(N), 2):
        assert (adj[i] >> j & 1) == (adj[j] >> i & 1)
        v = (adj[i] & adj[j]).bit_count()
        assert v == (lam if adj[i] >> j & 1 else mu), (i, j, v)
        counts[v] += 1
    assert counts == {lam: N*k//2, mu: N*(N-1-k)//2}
    print('SRG', (N,k,lam,mu), 'unordered pair counts by common neighbors', dict(counts))


def triplane():
    raw = (ROOT / 'triplane.txt').read_text().splitlines()
    assert len(raw) == 25 and all(len(r)==25 and set(r)=={'0','1'} for r in raw)
    B = [{p for p in range(25) if r[p]=='1'} for r in raw]
    dual = [{i for i in range(25) if p in B[i]} for p in range(25)]
    for system in (B, dual):
        assert all(len(row)==9 for row in system)
        assert all(len(x & y)==3 for x,y in combinations(system,2))
    return B, dual


def triples():
    # Index the unique triple through any ordered pair by the starter difference.
    pair = {}
    triple = {}
    for n, (a, b) in enumerate([(1,3), (4,11), (5,13), (6,15)]):
        for t in range(25):
            block = {t, (t+a)%25, (t+b)%25}
            label = 25*n + t
            triple[label] = block
            for i in block:
                for j in block-{i}:
                    assert (i,j) not in pair
                    pair[i,j] = label
    assert len(pair)==600 and len(triple)==100
    return pair, triple


def small_clique_checks(dual, pair, triple):
    # Every 9-set closed under completing triples would contain a nontriple
    # whose closure is contained in that 9-set.
    hist = Counter(sum(b <= J for b in triple.values()) for J in dual)
    assert max(hist) <= 6
    closures = Counter()
    for i,j,k in combinations(range(25),3):
        if k in triple[pair[i,j]]:
            continue
        S = {i,j,k}
        while len(S) <= 9:
            T = set().union(*(triple[pair[u,v]] for u,v in combinations(S,2)))
            assert S < T, (i,j,k,S)
            S = T
        closures[len(S)] += 1
    assert sum(closures.values()) == 2200
    print('Triple counts on core neighborhoods', dict(sorted(hist.items())))
    print('All 2200 nontriples generate more than nine labels.')


def rank(A):
    # Column elimination via incremental row-space bases, over the prime field.
    rows = {}
    for line in A:
        a = [v%3 for v in line]
        while any(a):
            j = next(i for i,u in enumerate(a) if u)
            if j not in rows:
                rows[j] = [(x*a[j])%3 for x in a]
                break
            a = [(x-a[j]*b)%3 for x,b in zip(a,rows[j])]
    return len(rows)


def labels(triple, twist):
    functions = [(i,j,k) for i,j in [(1,0),(0,1),(1,1),(1,2)] for k in range(3)]
    linear = [[0]*75 for _ in range(100)]
    shift = [0]*100
    values = {}
    for i in range(25):
        through = sorted(t for t in triple if i in triple[t])
        assert len(through)==12
        for t, v in zip(through, functions):
            sign = -1 if twist and (i,t) in [(0,0),(0,25)] else 1
            extra = int(twist and (i,t)==(2,2))
            a,b,c = [sign*x for x in v]
            linear[t][3*i:3*i+3] = [a,b,c]
            shift[t] += extra
            values[i,t] = [(a*x+b*y+c*z+extra)%3 for x,y,z in product(range(3), repeat=3)]
    ranks = rank(linear), rank([v+[s] for v,s in zip(linear,shift)])
    print('Triple equation ranks', ranks)
    assert ranks == ((75,76) if twist else (73,73))
    return values


def match_construction(adj, B, pair, values):
    for u,v in combinations(range(N),2):
        if v < 25:
            want = False
        elif u < 25:
            want = u in B[(v-25)//27]
        else:
            i,x = divmod(u-25,27)
            j,y = divmod(v-25,27)
            if i == j:
                want = x%3 != y%3
            else:
                t = pair[i,j]
                want = values[i,t][x] == values[j,t][y]
        assert want == (adj[u] >> v & 1), (u,v)


def check_core_fixed(adj):
    # Invariant of v: for each h, count triangles containing v whose
    # three vertices have exactly h common neighbors in the graph.
    hist = [[0]*91 for _ in adj]
    for i, neighbors in enumerate(adj):
        for j in range(i+1, N):
            if not (neighbors >> j & 1):
                continue
            common = neighbors & adj[j]
            rest = common >> (j+1)
            while rest:
                k = j + (rest & -rest).bit_length()
                h = (common & adj[k]).bit_count()
                hist[i][h] += 1
                hist[j][h] += 1
                hist[k][h] += 1
                rest &= rest-1
    assert all(sum(row)==243*90//2 for row in hist)
    assert all(hist.count(row)==1 for row in hist[:25])
    print('All 25 core vertices individually distinguished by triangle counts.')


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions for this verifier')
    assert 12 * 9 * factorial(3)**3 == 23328
    numerator = (3**25-1) * factorial(12)**25 * 36**100
    denominator = 3**25 * perm(700,25) * 23328**25
    assert numerator > 3 * 10**192 * denominator
    print('Isomorphism class bound in Section 4 exceeds 3 * 10^192.')
    B,dual = triplane()
    pair,triple = triples()
    small_clique_checks(dual, pair, triple)
    for suffix in ('', '_twist'):
        print('Checking', suffix or 'base')
        G = read_graph6(ROOT / ('srg700_243_90_81'+suffix+'.g6'))
        H = read_graph6(ROOT / ('srg700_456_293_304'+suffix+'.g6'))
        assert all((G[i]^H[i]) == (1<<N)-1-(1<<i) for i in range(N))
        check_srg(G,243,90,81)
        check_srg(H,456,293,304)
        match_construction(G,B,pair,labels(triple,bool(suffix)))
        check_core_fixed(G)
        if not suffix:
            assert all(G[i] >> j & 1 for i,j in combinations(range(25,N,27),2))
    print('All graph files, parameters, design inputs and construction rules verified.')


if __name__ == '__main__':
    main()
