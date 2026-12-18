"""Members of the family of Theorem 1.1 with q > 2 and fewer than 2,000,000 vertices, for the prime powers q such
that a projective plane of order q - 1 is known (q - 1 a prime power).  Prints the rows of Table 2 of the note and
checks that every parameter set is feasible (integral eigenvalues and multiplicities).  For q = 2 the parameters are
(2^{2d}-1, 2^{2d-1}, 2^{2d-2}, 2^{2d-2}), those of the symplectic graphs, and are omitted.

Inputs: symmetric 2-(w, q^{d-1}, q^{d-2}) design, w = q^d - q + 1, and Steiner 2-(w, q, 1) design.
  d = 2: both are the projective plane of order q - 1.
  d >= 3: symmetric design by [BJL] as stated in [HP] (q > 2, q - 1 a plane order);
          Steiner design: q = 3, 4, 5 by Hanani (w = 1 mod 6, 12, 20); q = 9, w = 721 known [ABG04]; else open to us."""
import sys
from fractions import Fraction as Fr
from math import isqrt

LIMIT = 2_000_000
QS = [3, 4, 5, 8, 9, 17, 32]                 # q - 1 = 2, 3, 4, 7, 8, 16, 31
CHECKED = {(3, 3): 'files', (8, 2): 'random', (9, 2): 'random', (3, 2): 'random', (4, 2): 'random', (5, 2): 'random'}
IN_TABLE = {(3, 2): '+', (4, 2): '+', (5, 2): '+', (3, 3): '? (this note)'}


def steiner(q, d, w):
    if d == 2:
        return 'plane'
    if q in (3, 4, 5):
        assert (w - 1) % {3: 6, 4: 12, 5: 20}[q] == 0
        return 'Hanani'
    if (q, w) == (9, 721):
        return 'ABG04'
    return 'open'


ok = True
rows = []
for q in QS:
    for d in range(2, 12):
        a, b = q ** (d - 1), q ** (d - 2)
        w = q * a - q + 1
        n, k, lam, mu = w * (q * a + 1), q * a * a, a * a + (q - 2) * a, a * a
        if n >= LIMIT:
            break
        # feasibility: eigenvalues (q-1)a and -a, multiplicities
        r, s = (q - 1) * a, -a
        assert r + s == lam - mu and r * s == mu - k
        f = Fr(-(n - 1) * s - k, r - s)
        ok &= f.denominator == 1 and 0 < f < n - 1
        st = steiner(q, d, w)
        sym = 'plane' if d == 2 else 'BJL'
        rows.append((n, k, lam, mu, q, d, w, a, int(f), n - 1 - int(f), sym, st, IN_TABLE.get((q, d), 'beyond'), CHECKED.get((q, d), '')))
rows.sort()
for r in rows:
    print('n=%-8d k=%-7d lam=%-6d mu=%-6d q=%-2d d=%d w=%-5d S(2,%d,%d)  mult %d/%d  sym:%s steiner:%s table:%s checked:%s'
          % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[7] * r[6], r[8], r[9], r[10], r[11], r[12], r[13]))
print('FAMILY TABLE PASS' if ok else 'FAMILY TABLE FAIL')
sys.exit(0 if ok else 1)
