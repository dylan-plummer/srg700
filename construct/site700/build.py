"""Generate two SRGs and their complements. NumPy and NetworkX required."""
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parent


def sts():
    base = [(0, 1, 3), (0, 4, 11), (0, 5, 13), (0, 6, 15)]
    triples = [sorted((i + t) % 25 for i in b) for b in base for t in range(25)]
    assert sorted(e for b in triples for e in combinations(b, 2)) == list(combinations(range(25), 2))
    return triples


def site(i):
    return slice(25 + 27*i, 52 + 27*i)


def build(twist=False):
    D = np.array([list(map(int, s)) for s in (ROOT / 'triplane.txt').read_text().split()], int)
    assert D.shape == (25, 25) and np.array_equal(D @ D.T, 3 + 6*np.eye(25))
    triples = sts()
    x, y, c = np.indices((3, 3, 3)).reshape(3, -1)
    forms = np.stack([x, y, x+y, x-y])
    A = np.zeros((700, 700), dtype=int)
    labels = {}
    for i in range(25):
        v = site(i)
        A[v, :25] = D[i]
        A[:25, v] = D[i, :, None]
        A[v, v] = c[:, None] != c
        for h, t in enumerate(j for j, b in enumerate(triples) if i in b):
            a, b = divmod(h, 3)
            labels[i, t] = (forms[a] + b*c) % 3
    if twist:
        for t in (0, 25):
            labels[0, t] = -labels[0, t] % 3
        labels[2, 2] = (labels[2, 2] + 1) % 3
    for t, block in enumerate(triples):
        for i, j in combinations(block, 2):
            A[site(i), site(j)] = labels[i, t][:, None] == labels[j, t]
            A[site(j), site(i)] = A[site(i), site(j)].T
    return A


def write(A, suffix):
    for X, k, lam, mu in [(A, 243, 90, 81), (1-np.eye(700, dtype=int)-A, 456, 293, 304)]:
        assert not X.diagonal().any() and (X.T == X).all() and np.isin(X, [0, 1]).all()
        assert (X.sum(0) == k).all()
        assert (X @ X == (k-mu)*np.eye(700, dtype=int) + (lam-mu)*X + mu).all()
        path = ROOT / f'srg700_{k}_{lam}_{mu}{suffix}.g6'
        nx.write_graph6(nx.from_numpy_array(X), path, header=False)
        print(path.name, 'verified')


if __name__ == '__main__':
    write(build(), '')
    write(build(True), '_twist')
