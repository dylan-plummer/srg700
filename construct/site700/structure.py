"""Optional additional invariants from graph6 only, using NumPy, NetworkX and python-igraph."""
from pathlib import Path
from collections import Counter
import numpy as np
import networkx as nx
import igraph as ig


def analyze(file):
    A = nx.to_numpy_array(nx.read_graph6(file), dtype=np.int32)
    # Vertex invariant from the distribution of common neighbor counts
    # for adjacent and nonadjacent pairs within this vertex's neighborhood.
    colors = {}
    lab = []
    for row in A:
        i = np.flatnonzero(row)
        B = A[i][:, i]
        hist = np.bincount((B @ B + 256*B).ravel())
        lab.append(colors.setdefault(hist.tobytes(), len(colors)))
    G = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    print(file.name, 'vertex color class sizes', Counter(Counter(lab).values()), flush=True)
    print('Aut order', G.count_automorphisms(color=lab), flush=True)


if __name__ == '__main__':
    for file in sorted(Path(__file__).resolve().parent.glob('srg700_243*.g6')):
        analyze(file)
