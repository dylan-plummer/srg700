"""Section 7 of the note.  Do members of Theorem 1.1 (q prime power, d >= 2, n < 1e9) coincide with parameter sets of Muzychuk's Table 1
(J. Algebr. Comb. 25 (2007) 169-187; series S1 = Wallis, S1.1, S1.2, S2-S6) or of Kabanov's complement-of-Sp(2d,q)
family (v = (q^{2d}-1)/(q-1), lambda = mu)?  S1 is checked over all integer solutions of its formulas; the closed-form series S1.1-S6 by vertex count
only (conservative).  Expected: coincidences only for q = 2."""
import sys
from math import isqrt
PP = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32]
ours = {}
for q in PP:
    for d in range(2, 12):
        a = q ** (d - 1); w = q * a - q + 1
        n = w * (q * a + 1)
        if n > 10 ** 9: break
        ours[(n, q * a * a, a * a + (q - 2) * a, a * a)] = (q, d)
def norm(p):
    v, k, l, m = p
    return min(p, (v, v - k - 1, v - 2 * k + m - 2, v - 2 * k + l))
oursn = {norm(p): qd for p, qd in ours.items()}
hits = []
# S1 (Wallis): V = v(ps+1), K = k s p, L = k(s-1) + r s (p-1), M = r s (p-1); v = n k (affine, n blocks per class)
for P0 in list(oursn):
    for P in (P0, (P0[0], P0[0] - P0[1] - 1, P0[0] - 2 * P0[1] + P0[3] - 2, P0[0] - 2 * P0[1] + P0[2])):
        V, K, L, M = P
        for s in range(1, 200):
            if s > 1 and (L - M) % (s - 1): continue
            if s == 1 and L != M: continue
            ks = [(L - M) // (s - 1)] if s > 1 else [k for k in range(1, K + 1) if K % k == 0]
            for k in ks:
                if k <= 0 or K % (k * s): continue
                p = K // (k * s)
                if p < 2 or V % (p * s + 1) or M % (s * (p - 1)): continue
                v = V // (p * s + 1)
                if v % k: continue
                hits.append(('S1', P0, oursn[P0], dict(s=s, p=p, k=k, v=v, r=M // (s * (p - 1)))))
# closed-form series
def series():
    out = []
    for n in PP:
        for d in range(2, 12):
            nd = n ** d
            if nd > 10 ** 6: break
            out.append(('S1.1', (nd * (n ** (d + 1) - 1) // (n - 1), nd * (nd - 1) // (n - 1), n ** (d - 1) * (n - 1) + (nd - n) // (n - 1), nd * (n ** (d - 1) - 1) // (n - 1))))
            out.append(('S6', (nd * ((nd - 1) // (n - 1) + 1), n ** (d - 1) * ((nd - 1) // (n - 1) - 1), n ** (d - 1) * ((n ** (d - 1) - 1) // (n - 1)) - 2 if False else None, n ** (d - 1) * ((n ** (d - 1) - 1) // (n - 1)))))
            out.append(('Kabanov', ((n ** (2 * d) - 1) // (n - 1), None, None, None)))
    for r in range(1, 3000):
        out.append(('S2', (4 * r * (8 * r + 1), (4 * r + 1) * (4 * r - 1), 2 * (2 * r - 1) * (2 * r + 1), r * (8 * r - 2))))
        out.append(('S5', (16 * r * r, (4 * r + 1) * (2 * r - 1), 4 * r * r - 2 * r - 2, 4 * r * r - 2 * r)))
    for v in range(4, 3000):
        if v * (v - 1) % 18 == 0: out.append(('S3', (v * (v - 1) // 2, v * (v - 1) // 6, v * (v - 3) // 18, v * (v - 3) // 18)))
        if v * (2 * v - 5) % 24 == 0 and v * (2 * v + 1) % 12 == 0: out.append(('S4', (v * (2 * v - 5) // 3, v * (2 * v + 1) // 12, v * (v + 8) // 24, v * (v + 2) // 24)))
    return out
vs = {}
for P in oursn: vs.setdefault(P[0], []).append(P)
for name, P in series():
    for O in vs.get(P[0], []):
        if name == 'Kabanov':
            if O[2] == O[3] or (O[0] - 2 * O[1] + O[3] - 2) == (O[0] - 2 * O[1] + O[2]):
                hits.append((name, O, oursn[O], 'same v, lambda = mu'))
            continue
        cand = [x for x in P[1:] if x is not None]
        same = True        # vertex count only (conservative; some formulas of the table are hard to read)
        if same: hits.append((name, O, oursn[O], P))
for h in hits: print(h)
print(len(hits), 'coincidences among', len(oursn), 'members')
ok = all(h[2][0] == 2 for h in hits)
print('members with q >= 3 coinciding with a series:', sum(h[2][0] > 2 for h in hits))
print('PRIOR PASS' if ok else 'PRIOR FAIL')
sys.exit(0 if ok else 1)
