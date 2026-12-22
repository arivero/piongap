"""Checks for two-cubes.md: expansions, Wick numbers, constants and the free two-cube difference. Runs in about a second."""
from collections import Counter
from itertools import product

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive, kv

# (2): v(z) = |z|^2/2 - log W(2|z|), W(r) = 2 I_1(r)/r
r, g, c = sp.symbols("r g c", positive=True)
W = lambda x: sum((x / 2) ** (2 * k) / (sp.factorial(k) * sp.factorial(k + 1)) for k in range(7))
v = sp.series(r ** 2 / 2 - sp.log(W(2 * r)), r, 0, 8).removeO()
assert v.coeff(r, 2) == 0 and v.coeff(r, 4) == sp.Rational(1, 24)
laplacian = sp.expand(sp.diff(v, r, 2) + 3 * sp.diff(v, r) / r)
assert laplacian.coeff(r, 2) == 1

# (4): with covariance g per component E|p|^4 = 24 g^2, E|p|^2 = 4 g; the mean of b^2 F is stationary at g = c_4
mean = sp.Rational(24, 24) * g ** 2 - sp.Rational(4, 2) * c * g
assert sp.diff(mean, g) == 2 * g - 2 * c


# Wick number 192 = 8 n (n + 2) for n = 4, from the generating function E exp(u|p|^2 + w|q|^2) = det^(-n/2)
u, w, t = sp.symbols("u w t")
gen = ((1 - 2 * u) * (1 - 2 * w) - 4 * u * w * t ** 2) ** -2
second = sp.expand(sp.diff(gen, u, 2, w, 2).subs({u: 0, w: 0}))           # E |p|^4 |q|^4
assert second.coeff(t, 4) == 192

# c_4 and the sum in (8)
c4 = quad(lambda s: ive(0, 2 * s) ** 4, 0, np.inf, limit=400)[0]
assert abs(c4 - 0.1549333902) < 1e-8
total, orbit = 0.0, Counter(tuple(sorted(map(abs, x))) for x in product(range(-4, 5), repeat=4))
for x, m in orbit.items():
    f = lambda s: np.prod([ive(k, 2 * s) for k in x])
    total += m * (quad(f, 0, 40, limit=200)[0] + quad(f, 40, np.inf, limit=200)[0]) ** 4
print("c_4 = %.10f   sum G_0^4 = %.6e   sigma^2/2 = %.5f m*^4" % (c4, total, total / 6 / c4 ** 2))


# (1): one free scalar, lattice difference against the image series
def spectrum(n):
    s = 4 * np.sin(np.pi * np.arange(n) / n) ** 2
    return s[:, None, None, None] + s[None, :, None, None] + s[None, None, :, None] + s[None, None, None, :]


def lattice(n, x):
    return -0.5 * (16 * np.log(spectrum(n) + (x / n) ** 2).sum() - np.log(spectrum(2 * n) + (x / n) ** 2).sum())


norms = Counter(sum(k * k for k in n) for n in product(range(-6, 7), repeat=4) if any(k % 2 for k in n))
series = lambda x: 4 * x * x / np.pi ** 2 * sum(m * kv(2, x * np.sqrt(q)) / q for q, m in norms.items())
for x in (2.0, 4.0):
    a, b = lattice(12, x), lattice(24, x)
    limit = b + (b - a) / 3                                                 # corrections are of order 1/n^2
    print("m U = %g: lattice %.5f, series %.5f" % (x, limit, series(x)))
    assert abs(limit / series(x) - 1) < 2e-3

# rate: g_U - g_2U = a^2 D(U), and the largest correction to (1) is 64 c_4^2 U^4 D(U) a / B^3
x = 2.0
images = x / (4 * np.pi ** 2) * sum(m * kv(1, x * np.sqrt(q)) / np.sqrt(q) for q, m in norms.items())       # U^2 D(U)
gap = {n: n ** 2 * ((1 / (spectrum(n) + (x / n) ** 2)).mean() - (1 / (spectrum(2 * n) + (x / n) ** 2)).mean()) for n in (12, 24)}
assert abs((4 * gap[24] - gap[12]) / 3 / images - 1) < 2e-3
print("m* U = 2: U^2 D(U) = %.5f, correction %.1f a/U against the limit %.2f" % (images, 64 * np.sqrt(c4) * x ** 3 * images, 4 * series(x)))

x0 = brentq(lambda x: 4 * series(x) - np.log(20 / 19), 5, 12)
print("4 Q_free = log(20/19) at m* U = %.3f, criterion gives m*/%.1f" % (x0, 5 * x0))
