"""Exact arithmetic for the counting bound (Theorem 5.1) and the spectrum of srg(700,243,90,81)."""
from fractions import Fraction as Fr
from math import factorial, perm, log10
import sys

# spectrum: k = 243, eigenvalues 18 and -9 with multiplicities f, g
k, lam, mu, n = 243, 90, 81, 700
r, s = 18, -9
assert r + s == lam - mu and r * s == mu - k
f = Fr(-(n - 1) * s - k, r - s)
g = n - 1 - f
print('spectrum: 243^1, 18^%s, (-9)^%s' % (f, g))
ok = (f, g) == (224, 475)

# per-site maps preserving the c-partition and permuting the 13 parallel classes of planes
per_site = 12 * 9 * factorial(3) ** 3
N = factorial(12) ** 25 * 36 ** 100                 # labeled graphs for fixed designs
good = Fr(3 ** 25 - 1, 3 ** 25) * N                 # with no transversal clique / independent set
bound = good / (perm(700, 25) * per_site ** 25)
print('per-site maps:', per_site)
print('labeled graphs N = (12!)^25 36^100 = 10^%.2f' % log10(N))
print('isomorphism classes > 10^%.4f' % (log10(bound.numerator) - log10(bound.denominator)))
ok &= per_site == 23328 and bound > 3 * 10 ** 192 and bound < 4 * 10 ** 192
print('BOUNDS PASS' if ok else 'BOUNDS FAIL')
sys.exit(0 if ok else 1)
