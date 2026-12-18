"""Figure 1 of the note, drawn from graphs/srg700_243_90_81.g6.
(a) the site V_0 colored by its layers (edges inside the site) and by its label toward the triple {0,12,17}
(b) the 12 triples through site 0, by starter, with the label of V_0 on each
(c) the triple {0, 22, 23}: each site colored by its label toward it; a vertex u of V_0 and its neighbors there
(d) where a non-adjacent pair u in V_0, v in V_22 finds its 81 common neighbors (core, own sites, third site, other sites)
Every colored partition is checked against the labels of the note.
Run: python make_fig.py  (writes fig_construction.tikz)"""
import itertools
import math
import os
import networkx as nx
import numpy as np
from figstyle import S, D, VAL, EMPTY, BOX, PANEL, HEAD, square, ring, panel_letter, value_legend

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
A = nx.to_numpy_array(nx.read_graph6(os.path.join(ROOT, 'graphs', 'srg700_243_90_81.g6')), dtype=int, nodelist=range(700))
VEC = list(itertools.product(range(3), repeat=3))
site = lambda i: list(range(25 + 27 * i, 52 + 27 * i))
STARTERS = [(0, 1, 3), (0, 4, 11), (0, 5, 13), (0, 6, 15)]
TRIPLES = {25 * h + t: sorted((t + x) % 25 for x in st) for h, st in enumerate(STARTERS) for t in range(25)}
FORMS = [(1, 0), (0, 1), (1, 1), (1, 2)]               # x, y, x+y, x-y


def label(i, tid):
    """label of site i toward triple tid in the base graph: (h-th form) + j c, by the order of incidences."""
    through = sorted(t for t, T in TRIPLES.items() if i in T)
    h, j = divmod(through.index(tid), 3)
    a, b = FORMS[h]
    return [(a * x + b * y + j * c) % 3 for x, y, c in VEC], (h, j)


def check_partition(i, k, tid):
    """the partition of V_i by neighborhoods in V_k equals the level sets of label(i, tid)."""
    lab, _ = label(i, tid)
    cls = {}
    for t, v in enumerate(site(i)):
        cls.setdefault(tuple(A[v, site(k)]), set()).add(t)
    want = {frozenset(t for t in range(27) if lab[t] == val) for val in range(3)}
    assert set(map(frozenset, cls.values())) == want


GAP = 0.27


def sq(out, x, y, side, color, outline=False):
    out.append(r'\fill[%s] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (color, x, y, side, side))
    if outline:
        out.append(r'\draw[black,line width=0.8pt] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (x, y, side, side))


def draw_site(out, x0, y0, colors, ss=0.27, dd=0.31, gap=GAP, title=None, rings=(), outline=(), frame=True):
    """three 3x3 layers c = 0,1,2 (x to the right, y up) starting at (x0, y0); returns the width."""
    for t, (x, y, c) in enumerate(VEC):
        px = x0 + c * (2 * dd + ss + gap) + x * dd
        py = y0 + y * dd
        sq(out, px, py, ss, colors[t], outline=t in outline)
        if t in rings:
            out.append(r'\draw[black,line width=1.1pt] (%.3f,%.3f) circle (0.23);' % (px + ss / 2, py + ss / 2))
            out.append(r'\node[anchor=east] at (%.3f,%.3f) {$u$};' % (px - 0.3, py + ss / 2))
    w = 3 * (2 * dd + ss) + 2 * gap
    if frame:
        out.append(r'\draw[%s] (%.3f,%.3f) rectangle (%.3f,%.3f);' % (BOX, x0 - 0.07, y0 - 0.07, x0 + w + 0.07, y0 + 2 * dd + ss + 0.07))
        for c in (1, 2):
            xs = x0 + c * (2 * dd + ss + gap) - gap / 2
            out.append(r'\draw[black!25] (%.3f,%.3f) -- (%.3f,%.3f);' % (xs, y0 - 0.04, xs, y0 + 2 * dd + ss + 0.04))
    if title:
        out.append(r'\node[anchor=south] at (%.3f,%.3f) {%s};' % (x0 + w / 2, y0 + 2 * dd + ss + 0.1, title))
    return w


def fmt_form(h, j):
    base = ['x', 'y', 'x+y', 'x-y'][h]
    return base + ['', '+c', '+2c'][j]


def title(out, x, y, letter, text):
    out.append(r'\node[anchor=west,font=\small] at (%.2f,%.2f) {\textbf{(%s)}\ %s};' % (x, y, letter, text))


def petals(out, cx, yc, R, through):
    types = ['tySite', 'tyE2', 'tyE3', 'tyE4']
    for n, t in enumerate(through):
        h, jj = divmod(n, 3)
        assert h == t // 25
        others = [k for k in TRIPLES[t] if k]
        ang0 = math.pi / 2 - 2 * math.pi * n / 12
        pts = [(cx + R * math.cos(ang0 + (e - 0.5) * 0.33), yc + R * math.sin(ang0 + (e - 0.5) * 0.33), k) for e, k in enumerate(others)]
        out.append(r'\fill[%s!25] (%.3f,%.3f) -- (%.3f,%.3f) -- (%.3f,%.3f) -- cycle;' % (types[h], cx, yc, pts[0][0], pts[0][1], pts[1][0], pts[1][1]))
        out.append(r'\draw[%s,line width=0.9pt,line join=round] (%.3f,%.3f) -- (%.3f,%.3f) -- (%.3f,%.3f) -- cycle;' % (types[h], cx, yc, pts[0][0], pts[0][1], pts[1][0], pts[1][1]))
        for px, py, k in pts:
            out.append(r'\fill[white] (%.3f,%.3f) circle (0.15); \draw[black!50] (%.3f,%.3f) circle (0.15); \node[font=\tiny] at (%.3f,%.3f) {%d};' % (px, py, px, py, px, py, k))
        lx, ly = cx + (R + 0.95) * math.cos(ang0), yc + (R + 0.5) * math.sin(ang0)
        out.append(r'\node[font=\tiny] at (%.3f,%.3f) {$%s$};' % (lx, ly, fmt_form(h, jj)))
    out.append(r'\fill[white] (%.3f,%.3f) circle (0.17); \draw[black] (%.3f,%.3f) circle (0.17); \node[font=\scriptsize] at (%.3f,%.3f) {0};' % (cx, yc, cx, yc, cx, yc))


def main():
    out = [HEAD]
    through = sorted(t for t, T in TRIPLES.items() if 0 in T)
    ss, dd, gp = 0.22, 0.26, 0.22
    W = 3 * (2 * dd + ss) + 2 * gp
    # (a) one site: the reserved partition (layers) and one label
    title(out, -0.45, 1.55, 'a', r'one site $V_0=\mathbb F_3^3$')
    draw_site(out, 0.0, 0.0, [VAL[c] for (x, y, c) in VEC], ss=ss, dd=dd, gap=gp)
    tid_a = 62
    assert TRIPLES[tid_a] == [0, 12, 17]
    check_partition(0, 12, tid_a)
    lab, (h, j) = label(0, tid_a)
    assert (h, j) == (2, 1)
    xa2 = W + 0.7
    draw_site(out, xa2, 0.0, [VAL[v] for v in lab], ss=ss, dd=dd, gap=gp)
    out.append(r'\node[anchor=north,align=center,font=\scriptsize] at (%.3f,-0.15) {layers $c=0,1,2$:\\ edges inside $V_0$};' % (W / 2))
    out.append(r'\node[anchor=north,align=center,font=\scriptsize] at (%.3f,-0.15) {label $x+y+c$:\\ edges to the triple $\{0,12,17\}$};' % (xa2 + W / 2))
    value_legend(out, 0.0, -1.2)
    # (b) the 12 triples through site 0
    R = 1.5
    cx, yc = 2 * W + 0.7 + 3.85, -0.05
    title(out, 2 * W + 1.7, 1.55, 'b', r'the $12$ triples through site $0$')
    petals(out, cx, yc - 0.75, R, through)
    # (c) the triple {0,22,23}
    tid = 22
    T = TRIPLES[tid]
    assert T == [0, 22, 23]
    for i, k in itertools.permutations(T, 2):
        check_partition(i, k, tid)
    u = VEC.index((1, 2, 0))
    uv = site(0)[u]
    yb = -4.45
    title(out, -0.45, yb + 1.45, 'c', r'edges between the sites of a triple')
    step = W + 0.55
    names = {0: r'$V_0$, label $x+c$', 22: r'$V_{22}$, label $x+2c$', 23: r'$V_{23}$, label $x+c$'}
    for n, i in enumerate(T):
        lab, (h, j) = label(i, tid)
        nbrs = {t for t, v in enumerate(site(i)) if A[uv, v]} if i else set()
        if i:
            assert len(nbrs) == 9 and all(lab[t] == label(0, tid)[0][u] for t in nbrs)
        draw_site(out, n * step, yb, [VAL[v] for v in lab], ss=ss, dd=dd, gap=gp,
                  title=r'\scriptsize ' + names[i], rings=(u,) if i == 0 else (), outline=nbrs)
    out.append(r'\node[anchor=west,align=left,font=\scriptsize] at (%.3f,%.3f) {$u$ is adjacent to the\\ outlined vertices: those\\ of its color in $V_{22}$, $V_{23}$};' % (3 * step - 0.2, yb + 0.37))
    # (d) common neighbors of a non-adjacent pair
    vv = next(v for v in site(22) if not A[uv, v])
    kout = 5
    yd = yb - 2.2
    title(out, -0.45, yd + 1.2, 'd', r'where $u\in V_0$ and $v\in V_{22}$, not adjacent, have their $81$ common neighbors')
    U, Vn = set(np.flatnonzero(A[uv])), set(np.flatnonzero(A[vv]))
    COL = {(1, 0): 'tyE4', (0, 1): 'tyE2', (1, 1): 'black', (0, 0): 'black!10'}
    col = lambda x: COL[(int(x in U), int(x in Vn))]
    ds, dd2, dg = 0.17, 0.2, 0.15
    x = 0.0
    blocks = []
    for p in range(25):
        sq(out, x + (p % 5) * dd2, yd + (4 - p // 5) * dd2 - 0.2, ds, col(p))
    blocks.append((x, 5 * dd2 - 0.03, r'core', len(U & Vn & set(range(25)))))
    x += 5 * dd2 + 0.5
    roles = {0: r'site of $u$', 22: r'site of $v$', 23: r'third site', kout: r'any other site'}
    for i in (0, 22, 23, kout):
        w_ = draw_site(out, x, yd, [col(v) for v in site(i)], ss=ds, dd=dd2, gap=dg)
        if i in (0, 22):
            t = u if i == 0 else site(22).index(vv)
            px = x + VEC[t][2] * (2 * dd2 + ds + dg) + VEC[t][0] * dd2
            py = yd + VEC[t][1] * dd2
            out.append(r'\draw[black,line width=1.0pt] (%.3f,%.3f) circle (0.16);' % (px + ds / 2, py + ds / 2))
            out.append(r'\node[anchor=east,font=\scriptsize] at (%.3f,%.3f) {$%s$};' % (px - 0.2, py + ds / 2, 'u' if i == 0 else 'v'))
        blocks.append((x, w_, roles[i] + (r' $V_{%d}$' % i), len(U & Vn & set(site(i)))))
        x += w_ + 0.55
    for k in range(25):
        if k not in T:
            assert len(U & Vn & set(site(k))) == 3
    assert [b[3] for b in blocks] == [3, 6, 6, 0, 3] and len(U & Vn) == 81
    for (bx, bw, txt, c), extra in zip(blocks, ['', '', '', '', r' $\times22$']):
        out.append(r'\node[anchor=north,align=center,font=\scriptsize] at (%.3f,%.3f) {%s\\ \textbf{%d}%s};' % (bx + bw / 2, yd - 0.22, txt, c, extra))
    leg = [r'\tikz[baseline=-0.1ex]\fill[%s] (0,0) rectangle (0.2,0.2);' % COL[k] for k in [(1, 0), (0, 1), (1, 1)]]
    out.append(r'\node[anchor=north west,font=\scriptsize] at (0,%.3f) {%s neighbor of $u$ only\quad %s of $v$ only\quad %s common neighbor;\quad $3+6+6+0+22\cdot3=81$};' % (yd - 0.95, *leg))
    out.append(r'\end{tikzpicture}')
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fig_construction.tikz'), 'w').write('\n'.join(out) + '\n')
    print('fig_construction.tikz written; partitions, neighborhoods and the common neighbors in (d) checked against the graph')


main()
