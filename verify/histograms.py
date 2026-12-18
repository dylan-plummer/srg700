"""Proposition 5.1: triangle histograms.  For a vertex x, h_x(t) = number of triangles {x,y,z} whose three vertices
have exactly t common neighbors.  Reports how the core points are separated in G and G'."""
import sys
from collections import Counter
import networkx as nx
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def hist(A):
    n = len(A)
    H = np.zeros((n, 91), dtype=np.int64)
    for x in range(n):
        N = np.flatnonzero(A[x])
        for y in N[N > x]:
            W = np.flatnonzero(A[x] & A[y])
            W = W[W > y]
            if len(W) == 0:
                continue
            t = (A[np.ix_(W, np.flatnonzero(A[x] & A[y]))]).sum(1)   # |N(x) & N(y) & N(w)|
            for w, tv in zip(W, t):
                H[x, tv] += 1; H[y, tv] += 1; H[w, tv] += 1
    return H


ok = True
for name in ('srg700_243_90_81.g6', 'srg700_243_90_81_twist.g6'):
    A = nx.to_numpy_array(nx.read_graph6(ROOT / 'graphs' / name), dtype=np.int64, nodelist=range(700)).astype(bool)
    H = hist(A)
    rows = [tuple(r) for r in H]
    core_unique = all(rows.count(rows[p]) == 1 for p in range(25))
    support = lambda r: [t for t in range(91) if r[t]]
    core_min = {min(support(rows[p])) for p in range(25)}
    site_min = {min(support(rows[v])) for v in range(25, 700)}
    core_max = {max(support(rows[p])) for p in range(25)}
    site_max = {max(support(rows[v])) for v in range(25, 700)}
    classes = Counter(Counter(rows).values())
    print(f'{name}: each core histogram unique: {core_unique}; vertex classes by histogram (size: count) {dict(sorted(classes.items()))}')
    print(f'   smallest t on a triangle: core {sorted(core_min)}, sites {sorted(site_min)};  largest t: core {sorted(core_max)}, sites {sorted(site_max)}')
    sep = max(core_min) < min(site_min) or min(core_min) > max(site_min)
    print(f'   smallest t separates core from sites: {sep}')
    ok &= core_unique
print('HISTOGRAMS PASS' if ok else 'HISTOGRAMS FAIL')
sys.exit(0 if ok else 1)
