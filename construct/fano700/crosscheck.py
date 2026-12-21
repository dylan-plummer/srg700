"""Independent parsing and automorphism and clique tests for an example."""
from pathlib import Path
import sys
import networkx as nx
import numpy as np
import igraph as ig


def test(base):
    for k in [243,456]:
        a = nx.to_numpy_array(nx.read_graph6(base/f'700_{k}.g6'),dtype=np.int64)
        g = ig.Graph.Adjacency(a.tolist(),mode='undirected')
        e = np.eye(700,dtype=np.int64)
        d = a@a
        if not np.array_equal(a,a.T) or a.diagonal().any() or not (d.diagonal()==k).all():
            raise ValueError('input')
        p = (k,d[a==1][0],d[(a+e)==0][0])
        if not np.all(d[a==1]==p[1]) or not np.all(d[a+e==0]==p[2]):
            raise ValueError('common neighbors')
        group = g.count_automorphisms()
        if group!=1:
            raise ValueError('group')
        print('PASS',700,*p,'|Aut|',group,flush=True)
        if k==243:
            x = g.clique_number()
            print('Clique number',x,flush=True)


if __name__=='__main__':
    test(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'data')
