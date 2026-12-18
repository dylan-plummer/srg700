"""Which open rows can the srg700 mechanism reach in its natural generality?  (necessary conditions only)

Sites V_i = F_q^d (N = q^d, a = q^(d-1)), i = 1..w.  A Steiner 2-(w,s,1) design on the sites; at each site its
r = (w-1)/(s-1) blocks get distinct directions from a set S of r points of the dual PG(d-1,q); vertices of two sites
in a common block T are adjacent when their labels (level sets of the assigned forms) agree.  Inside a site:
Cay(F_q^d, X), X = nonzero multiples of the points v with |S cap v^perp| = sig1 (S a projective two-intersection
set with intersection numbers sig1 for v in X, sig0 otherwise; X is then the dual two-weight set).  A core of h
vertices (empty, clique or srg), site i joined completely to the kappa core points of B_i, any two sites sharing
theta core points.  srg700: q=d=3, S = all directions but c, s=3, core independent of size 25.

Pair counts (as in the srg700 proof):
 same site, v = u - u':   kappa + cn_X(v) + (s-1) a |S cap v^perp|            = lam if v in X else mu
 different sites (block T): theta + 2 [delta tau (q-1) + (1-delta)(m1 - tau)] + delta (s-2) a + (w-s) a/q
                                                                               = lam if adjacent else mu
   (tau = points of the dual set on a hyperplane f^perp, f in S; m1 = |X|/(q-1))
 core p, site vertex u:   e_delta + delta |X| + a (rho - delta) = lam/mu, e_delta = core neighbors of p in B_i
 two core points:         core common neighbors + N zeta = lam/mu (zeta = sites containing both)."""
import csv, itertools, math, os, sys
from fractions import Fraction as Fr

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
PP = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37]


def open_rows():
    out = []
    for r in csv.DictReader(open(os.path.join(BASE, 'verify', 'open_rows_20261209.csv'))):
        if r['status'].strip() != '?':
            continue
        try:
            v, k, l, m = int(r['v']), int(r['k']), int(r['lam']), int(r['mu'])
        except ValueError:
            continue
        out.append((v, k, l, m))
        out.append((v, v - k - 1, v - 2 * k + m - 2, v - 2 * k + l))
    return sorted(set(out))


def P(q, d):
    return (q ** d - 1) // (q - 1)


def two_intersection(q, d, rmax):
    """feasible (r, sig1, sig0, m1, tau, tau0): S has r points, hyperplanes meet it in sig1 (m1 of them = X)
    or sig0; tau = |X-points on f^perp| for f in S, tau0 for f not in S.  Also the degenerate S = all-but-one."""
    Pd, Pd1, Pd2 = P(q, d), P(q, d - 1), P(q, d - 2)          # P(q,0) = 0
    res = []
    for r in range(1, min(Pd, rmax + 1)):
        for s1 in range(0, min(r, Pd1) + 1):
            for s0 in range(0, min(r, Pd1) + 1):
                if s1 == s0:
                    continue
                num = r * Pd1 - s0 * Pd
                if num % (s1 - s0):
                    continue
                m1 = num // (s1 - s0)
                m0 = Pd - m1
                if m1 <= 0 or m0 <= 0:
                    continue
                # pairs of points of S on a common hyperplane
                if s1 * (s1 - 1) * m1 + s0 * (s0 - 1) * m0 != r * (r - 1) * Pd2:
                    continue
                if (m1 * s1) % r or (m1 * (Pd1 - s1)) % (Pd - r):
                    continue
                tau, tau0 = m1 * s1 // r, m1 * (Pd1 - s1) // (Pd - r)
                res.append((r, s1, s0, m1, tau, tau0))
    return res


def cayley_params(q, d, m1, tau, tau0, r):
    """Cay(F_q^d, X), |X| = (q-1) m1; eigenvalues q tau - m1 (on the (q-1) r characters from S) and q tau0 - m1."""
    N = q ** d
    k = (q - 1) * m1
    t1, t0 = q * tau - m1, q * tau0 - m1
    f1, f0 = (q - 1) * r, (q - 1) * (P(q, d) - r)
    # srg from k and eigenvalues (if one class is empty, not srg; skip)
    if t1 == t0:
        return None
    rr, ss = max(t1, t0), min(t1, t0)
    mu = k + rr * ss
    lam = mu + rr + ss
    # sanity: trace condition
    if k + f1 * t1 + f0 * t0 != 0:
        return None
    return k, lam, mu


def srg_feasible(h, k, l, m):
    if k == 0 or k == h - 1:
        return True
    if k * (k - l - 1) != (h - k - 1) * m:
        return False
    D = (l - m) ** 2 + 4 * (k - m)
    if m == 0:
        return l == k - 1
    rt = math.isqrt(D)
    if rt * rt != D:
        # conference
        return h % 4 == 1 and k == (h - 1) // 2 and l == (h - 5) // 4 and m == (h - 1) // 4
    if (l - m + rt) % 2:
        return False
    r, s = (l - m + rt) // 2, (l - m - rt) // 2
    f = Fr(-(h - 1) * s - k, r - s)
    return f.denominator == 1 and 0 <= f <= h - 1


CONTROLS = [(700, 243, 90, 81), (70, 27, 12, 9), (221, 64, 24, 16), (546, 125, 40, 25), (63, 32, 16, 16), (255, 128, 64, 64), (1023, 512, 256, 256)]


def main():
    rows = sorted(set(open_rows()) | set(CONTROLS))
    found = []
    for q in PP:
        for d in range(2, 12):
            N = q ** d
            if N > 1300:
                break
            a = q ** (d - 1)
            TI = two_intersection(q, d, 1300 // N - 1)
            for (r, s1, s0, m1, tau, tau0) in TI:
                cp = cayley_params(q, d, m1, tau, tau0, r)
                if cp is None:
                    continue
                kX, lX, mX = cp
                for s in range(2, 60):
                    w = r * (s - 1) + 1
                    if w * N > 1300:
                        break
                    if (w * (w - 1)) % (s * (s - 1)) or (s > 2 and w < s * s - s + 1 and w != s):
                        continue
                    if (w - s) * a % q:
                        continue
                    for (v, k, lam, mu) in rows:
                        h = v - w * N
                        if h < 0:
                            continue
                        # same site: kappa from both equations
                        k1 = lam - lX - (s - 1) * a * s1
                        k0 = mu - mX - (s - 1) * a * s0
                        if k1 != k0 or k1 < 0 or k1 > h:
                            continue
                        kappa = k1
                        if kappa + kX + r * (s - 1) * a != k:
                            continue
                        th1 = lam - 2 * tau * (q - 1) - (s - 2) * a - (w - s) * a // q
                        th0 = mu - 2 * (m1 - tau) - (w - s) * a // q
                        if th1 != th0 or th1 < 0 or th1 > kappa:
                            continue
                        theta = th1
                        if h == 0:
                            if kappa or theta:
                                continue
                            found.append((v, k, lam, mu, q, d, r, s1, s0, s, w, h, 'no core', ''))
                            continue
                        if (w * kappa) % h:
                            continue
                        rho = w * kappa // h
                        if kappa * (rho - 1) != (w - 1) * theta:
                            continue
                        kP = k - rho * N
                        if kP < 0 or kP > h - 1:
                            continue
                        e1 = lam - kX - a * (rho - 1)
                        e0 = mu - a * rho
                        if not (0 <= e1 <= kP and 0 <= e0 <= kP):
                            continue
                        if kP * rho != rho * e1 + (w - rho) * e0:
                            continue
                        # core graph: srg(h,kP,lP,mP) with lam - lP = N z1, mu - mP = N z0, rho(kappa-1) = kP z1 + (h-1-kP) z0
                        cores = []
                        for lP in range(0, max(kP, 1)):
                            if (lam - lP) % N or lam < lP:
                                continue
                            for mP in range(0, kP + 1):
                                if (mu - mP) % N or mu < mP:
                                    continue
                                z1, z0 = (lam - lP) // N, (mu - mP) // N
                                if kP == 0:
                                    if lP or mP or z1:
                                        continue
                                if rho * (kappa - 1) != kP * z1 + (h - 1 - kP) * z0:
                                    continue
                                if not srg_feasible(h, kP, lP, mP):
                                    continue
                                cores.append(f'core srg({h},{kP},{lP},{mP}) zeta={z1}/{z0}')
                        if kP == 0 and not cores:
                            z0 = Fr(mu, N)
                            if z0.denominator == 1 and rho * (kappa - 1) == (h - 1) * z0:
                                cores.append(f'core empty({h}) zeta={z0}')
                        if cores:
                            found.append((v, k, lam, mu, q, d, r, s1, s0, s, w, h, '; '.join(sorted(set(cores))),
                                          f'kappa={kappa} theta={theta} rho={rho} X=Cay srg({N},{kX},{lX},{mX})'))
    for f in found:
        print(f'{f[0]}_{f[1]}_{f[2]}_{f[3]}  q={f[4]} d={f[5]} |S|={f[6]} sig={f[7]}/{f[8]} s={f[9]} w={f[10]} h={f[11]}  {f[12]}  {f[13]}')
    rows_found = {f[:4] for f in found}
    print(len(found), 'configurations on', len(rows_found), 'rows')
    ok = rows_found == set(CONTROLS) and len(found) == len(CONTROLS)
    print('open rows reached:', sorted(r for r in rows_found if r in set(open_rows())))
    print('REACH PASS' if ok else 'REACH FAIL')
    sys.exit(0 if ok else 1)


main()
