"""Figure 2 of the note (fig_rematch.tikz), drawn from graphs/srg700_243_90_81_rematch.g6 (the witness).
(a) site 0 of the graph before rematching, which is obtained from the witness by the inverse rematching
    (matching.txt), colored by the partition by neighborhoods in site 1 (internal triple {0,1,2}) and in
    site 7 (external triple {0,7,18});
(b) the 63 lines of the group G_0 of the witness, colored by their source site.  Source sites are read off the graph
    (equal or disjoint neighborhoods in site 21) and named by the partition they induce on site 21;
(c) the number of distinct neighborhoods of each site of G_0 in each single site, in the witness.
Every drawn partition and number is asserted against the data in construct/fano700 (labels.txt, matching.txt).
Run: python make_fig_rematch.py [OUTDIR]   (writes fig_rematch.tikz)"""
import itertools
import os
import sys
import networkx as nx
import numpy as np
from figstyle import VAL, BOX, value_legend

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
PKG = os.path.join(ROOT, 'construct', 'fano700', 'data')
A = nx.to_numpy_array(nx.read_graph6(os.path.join(ROOT, 'graphs', 'srg700_243_90_81_rematch.g6')),
                      dtype=np.int64, nodelist=range(700))
MAPS = [list(map(int, l.split())) for l in open(os.path.join(PKG, 'matching.txt'))]
LAB = {}
for line in open(os.path.join(PKG, 'labels.txt')):
    z = list(map(int, line.split()))
    for t in range(3):
        LAB[z[t], tuple(z[:3])] = (z[3 + 3 * t:6 + 3 * t], z[12 + t])
VEC = list(itertools.product(range(3), repeat=3))           # (x, y, c), index 9x + 3y + c
SRC = ['srcA', 'srcB', 'srcC', 'srcD', 'srcE', 'srcF', 'srcG']   # Okabe-Ito, defined in srg700.tex


def site(i):
    return list(range(25 + 27 * i, 52 + 27 * i))


def triple(i, j):
    return next(T for (s, T) in LAB if s == i and j in T)


def values(i, T):
    f, e = LAB[i, T]
    return [(f[0] * x + f[1] * y + f[2] * c + e) % 3 for x, y, c in VEC]


def partition(M, i, j):
    cls = {}
    for t, v in enumerate(site(i)):
        cls.setdefault(M[v, site(j)].tobytes(), set()).add(t)
    return set(map(frozenset, cls.values()))


def level_sets(vals):
    return {frozenset(t for t in range(27) if vals[t] == a) for a in range(3)}


# the graph before rematching: undo the matching on all edges that are not kept
sigma = np.arange(700)
for g, pi in enumerate(MAPS):
    for r, y, c, x in itertools.product(range(7), range(3), range(3), range(3)):
        rs, rest = divmod(pi[9 * r + 3 * y + c], 9)
        sigma[25 + 27 * (7 * g + r) + 9 * x + 3 * y + c] = 25 + 27 * (7 * g + rs) + 9 * x + 3 * (rest // 3) + rest % 3
grp = np.full(700, -1)
for i in range(25):
    grp[site(i)] = i // 7 if i < 21 else i - 18
keep = (grp[:, None] == grp[None, :]) | (grp[:, None] < 0) | (grp[None, :] < 0)
sinv = np.argsort(sigma)
A0 = np.where(keep, A, A[np.ix_(sinv, sinv)])
S0 = A0 @ A0
assert (A0 == A0.T).all() and (A0.sum(1) == 243).all() and (S0 == 162 * np.eye(700) + 9 * A0 + 81).all()
assert all(len(partition(A0, i, j)) == 3 for i in range(25) for j in range(25) if i != j)

# (a) internal and external labels at site 0 of A0
T_int, T_ext = triple(0, 1), triple(0, 7)
assert T_int == (0, 1, 2) and T_ext == (0, 7, 18)
v_int, v_ext = values(0, T_int), values(0, T_ext)
assert partition(A0, 0, 1) == level_sets(v_int) and partition(A0, 0, 7) == level_sets(v_ext)
line = lambda t: (VEC[t][1], VEC[t][2])
assert all(len({v_int[t] for t in range(27) if line(t) == l}) == 1 for l in itertools.product(range(3), repeat=2))
assert all(len({v_ext[t] for t in range(27) if line(t) == l}) == 3 for l in itertools.product(range(3), repeat=2))

# (b) source sites of the lines of G_0 in the witness, read off the graph
U = [v for i in range(7) for v in site(i)]
nb = {u: frozenset(np.flatnonzero(A[u, site(21)])) for u in U}
cls = {u: frozenset(v for v in U if nb[u] == nb[v] or not nb[u] & nb[v]) for u in U}
classes = set(cls.values())
assert len(classes) == 7 and all(len(k) == 27 for k in classes)
name = {}
for K in classes:
    part = {nb[u] for u in K}                                   # local indices in site 21
    hits = [s for s in range(7) if level_sets(values(21, triple(21, s))) == part]
    assert len(hits) == 1
    name[K] = hits[0]
source = {}                                                     # (destination site r, y, c) -> source site
for r, y, c in itertools.product(range(7), range(3), range(3)):
    ks = {name[cls[25 + 27 * r + 9 * x + 3 * y + c]] for x in range(3)}
    assert len(ks) == 1
    source[r, y, c] = ks.pop()
    assert source[r, y, c] == MAPS[0][9 * r + 3 * y + c] // 9

# (c) distinct neighborhoods of the sites of G_0 in the single sites
NU = [[len(partition(A, i, j)) for j in range(21, 25)] for i in range(7)]
assert all(n >= 6 for row in NU for n in row)

out = [r'\begin{tikzpicture}[x=1cm,y=1cm,font=\scriptsize]']


def title(x, y, letter, text):
    out.append(r'\node[anchor=west,font=\small] at (%.2f,%.2f) {\textbf{(%s)}\ %s};' % (x, y, letter, text))


def draw_site(x0, y0, colors, ss=0.27, dd=0.31, gap=0.27, caption=None):
    for t, (x, y, c) in enumerate(VEC):
        out.append(r'\fill[%s] (%.3f,%.3f) rectangle ++(%.3f,%.3f);'
                   % (colors[t], x0 + c * (2 * dd + ss + gap) + x * dd, y0 + y * dd, ss, ss))
    w, h = 3 * (2 * dd + ss) + 2 * gap, 2 * dd + ss
    out.append(r'\draw[%s] (%.3f,%.3f) rectangle (%.3f,%.3f);' % (BOX, x0 - 0.07, y0 - 0.07, x0 + w + 0.07, y0 + h + 0.07))
    for c in range(3):
        xs = x0 + c * (2 * dd + ss + gap)
        out.append(r'\node[anchor=north,black!60] at (%.3f,%.3f) {$c=%d$};' % (xs + dd + ss / 2, y0 - 0.1, c))
        if c:
            out.append(r'\draw[black!25] (%.3f,%.3f) -- (%.3f,%.3f);' % (xs - gap / 2, y0 - 0.04, xs - gap / 2, y0 + h + 0.04))
    if caption:
        out.append(r'\node[anchor=south] at (%.3f,%.3f) {%s};' % (x0 + w / 2, y0 + h + 0.1, caption))
    return w


# panel (a)
title(0, 4.55, 'a', 'lines of a site; labels before rematching')
w = draw_site(0.1, 2.75, [VAL[v] for v in v_int], caption=r'internal, $\{0,1,2\}$: $2y+2c$')
draw_site(0.1 + w + 0.5, 2.75, [VAL[v] for v in v_ext], caption=r'external, $\{0,7,18\}$: $x+c$')
value_legend(out, 0.0, 2.1)

# panel (c)
xc = 8.15
title(xc, 4.55, 'c', 'neighborhoods in single sites')
out.append(r'\node[anchor=east] at (%.2f,%.2f) {site};' % (xc + 0.55, 4.05))
for jj, j in enumerate(range(21, 25)):
    out.append(r'\node at (%.2f,%.2f) {$%d$};' % (xc + 0.95 + 0.55 * jj, 4.05, j))
for i in range(7):
    yy = 3.7 - 0.3 * i
    out.append(r'\node[anchor=east] at (%.2f,%.2f) {$%d$};' % (xc + 0.55, yy, i))
    for jj in range(4):
        out.append(r'\node at (%.2f,%.2f) {$%d$};' % (xc + 0.95 + 0.55 * jj, yy, NU[i][jj]))
out.append(r'\draw[black!30] (%.2f,%.2f) -- (%.2f,%.2f);' % (xc + 0.65, 1.7, xc + 0.65, 4.2))
out.append(r'\draw[black!30] (%.2f,%.2f) -- (%.2f,%.2f);' % (xc + 0.1, 3.87, xc + 2.85, 3.87))

# panel (b)
title(0, 1.45, 'b', r'the $63$ lines of $G_0$ in the witness, colored by source site')
cs, cp, bw = 0.3, 0.33, 1.45
for r in range(7):
    x0 = 0.1 + bw * r
    for y, c in itertools.product(range(3), range(3)):
        s = source[r, y, c]
        moved = MAPS[0][9 * r + 3 * y + c] != 9 * r + 3 * y + c
        px, py = x0 + c * cp, 0.0 + y * cp
        out.append(r'\fill[%s] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (SRC[s], px, py, cs, cs))
        if moved:
            out.append(r'\draw[black,line width=0.8pt] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (px, py, cs, cs))
        if s != r:
            out.append(r'\node[font=\tiny\bfseries] at (%.3f,%.3f) {%d};' % (px + cs / 2, py + cs / 2, s))
    out.append(r'\node at (%.3f,%.3f) {site $%d$};' % (x0 + 1.5 * cp - 0.015, -0.25, r))
out.append(r'\node[anchor=west,black!60] at (%.2f,%.2f) {cell $(y,c)$: line, $y$ up, $c$ right};' % (0.1 + bw * 7 - 0.1, 0.65))
out.append(r'\node[anchor=west,black!60] at (%.2f,%.2f) {outlined: line moved};' % (0.1 + bw * 7 - 0.1, 0.3))
leg = r'\quad'.join(r'\tikz[baseline=-0.1ex]\fill[%s] (0,0) rectangle (0.19,0.19);\,$%d$' % (SRC[s], s) for s in range(7))
out.append(r'\node[anchor=west] at (%.2f,%.2f) {source site:\ %s};' % (0.0, -0.75, leg))
out.append(r'\end{tikzpicture}')

outdir = sys.argv[1] if len(sys.argv) > 1 else HERE
open(os.path.join(outdir, 'fig_rematch.tikz'), 'w').write('\n'.join(out) + '\n')
print('wrote fig_rematch.tikz; neighborhood counts', NU)
