"""Geometry of the bent path in half-window.md, section 2.

This script tests geometry only; the analytic proof does not depend on it.
It checks the corner interval (2), that both legs A -> N -> B are future
timelike and lie in the zero set (1) with margins, and that the ball
|k|^2 + s^2 <= (W + b)^2 at wave time W lies in the union of the open double
cones of (A_+, B) and (A_-, B). Part A is exact (Fractions, d = 1); part B is
floating point in d = 1, 2, 3 with a fixed seed.
"""
import math
import random
from fractions import Fraction as F


def in_zero_set(w, nk, nka, D1, M1, L):
    """The point with |k| = nk and |k - a| = nka lies in the zero set (margins)."""
    return w > D1 - nka and ((nk < L and w < M1) or (nk >= L and w < nk))


def setup(L, D, na, Mp, b):
    """Margins from fixed fractions of the slack, the corner interval and P."""
    assert D >= 0 and Mp > 2*D and D + na < min(2*L, Mp) and 0 < b < Mp - 2*D
    d = min(Mp - 2*D - b, min(2*L, Mp) - D - na) / 8
    D1, D2, W, M2, M1 = D + d, D + 2*d, D + 3*d, Mp - d, Mp - d/2
    assert D < D1 < D2 < W and 2*W + b < M2 < M1 < Mp
    assert D2 + na < min(2*L, M2)
    lo, hi = D2 + na - L, min(L, M2 - L)
    assert lo < hi                                                  # check 1
    P = (W + b + na + L)**2 / (W - D2) + L + na + 1
    assert P > L + na
    assert P*P + (W + b + na)**2 < (P + W - D2)**2 and 2*W + b < M2  # check 4
    return D1, D2, W, M2, M1, lo, hi, P


# Part A: exact, d = 1, Lam = 1 (every condition is homogeneous in lengths).
L = F(1)
T = ([F(0), F(1)] + [F(k, 7) for k in range(1, 7)]
     + [F(1, 2**i) for i in (2, 10, 40, 90)]
     + [1 - F(1, 2**i) for i in (2, 10, 40, 90)])
choices = 0
for j in (1, 5, 20, 60):
    eps = F(1, 2**j)
    fractions = sorted({eps, F(1, 2), 1 - eps})
    for D, a in ((2*L - eps, 0), (3*L/2 - eps, L/2), (3*L/2 - eps, -L/2),
                 (0, 2*L - eps), (0, eps - 2*L), (0, 0), (L/3, L/4),
                 (L/3, -L/4), (L - eps, eps/2)):
        D, a = F(D), F(a)
        m0 = max(2*D, D + abs(a))
        for Mp in sorted({m0 + eps, m0 + 1, 5*L, 20*L}):
            if Mp <= m0:
                continue
            for fraction in fractions:
                b = (Mp - 2*D)*fraction
                D1, D2, W, M2, M1, lo, hi, P = setup(L, D, abs(a), Mp, b)
                choices += 1
                for f in fractions:
                    wN = lo + f*(hi - lo)
                    assert lo < wN < hi and wN < L and wN < M1      # corner
                    for sg in (1, -1):
                        A, N, B = (D2 - P, a + sg*P), (wN, sg*L), (M2, F(0))
                        assert N[0] - A[0] > abs(N[1] - A[1])        # check 2
                        assert B[0] - N[0] > abs(B[1] - N[1])
                        for t in T:                                  # check 3
                            w, k = A[0] + t*(N[0] - A[0]), A[1] + t*(N[1] - A[1])
                            assert abs(k) >= L
                            assert in_zero_set(w, abs(k), abs(k - a), D1, M1, L)
                            w, k = N[0] + t*(B[0] - N[0]), N[1] + t*(B[1] - N[1])
                            assert abs(k) <= L
                            assert in_zero_set(w, abs(k), abs(k - a), D1, M1, L)
print(f"exact part (d = 1): {choices} rational parameter choices passed")

# Part B: floating point, d = 1, 2, 3, fixed seed.
rng = random.Random(604406)


def unit(d):
    v = [rng.gauss(0, 1) for _ in range(d)]
    n = math.hypot(*v)
    return [x/n for x in v]


points = 0
for trial in range(3000):
    d = 1 + trial % 3
    L = rng.uniform(0.5, 3)
    E = rng.uniform(0, 1.99*L)
    D = E + (2*L - E)*10**rng.uniform(-4, math.log10(0.5))
    Mp = 2*D + 10**rng.uniform(-2, math.log10(6))
    na = 0.0 if trial % 7 == 0 else rng.uniform(0, 0.99)*(min(2*L, Mp) - D)
    a = [na*x for x in unit(d)]
    b = (Mp - 2*D)*rng.uniform(0.01, 0.99)
    D1, D2, W, M2, M1, lo, hi, P = setup(L, D, na, Mp, b)
    wN = lo + rng.uniform(0.001, 0.999)*(hi - lo)
    e = unit(d)
    ts = [1e-6, 1 - 1e-6] + [rng.random() for _ in range(8)]
    for sg in (1, -1):
        A = (D2 - P, [ai + sg*P*ei for ai, ei in zip(a, e)])
        N = (wN, [sg*L*ei for ei in e])
        # Corner N: |k| = Lam exactly, so it must obey both legs' rules.
        assert wN < L and wN < M1 and wN > D1 - math.dist(N[1], a)
        assert N[0] - A[0] > math.dist(N[1], A[1]) and M2 - wN > L  # check 2
        points += 1
        for t in [0.0] + ts:                                         # check 3
            w = A[0] + t*(N[0] - A[0])
            k = [x + t*(y - x) for x, y in zip(A[1], N[1])]
            nk = math.hypot(*k)
            assert nk >= L and in_zero_set(w, nk, math.dist(k, a), D1, M1, L)
            w = N[0] + (1 - t)*(M2 - N[0])
            k = [t*y for y in N[1]]
            nk = math.hypot(*k)
            assert nk <= L and in_zero_set(w, nk, math.dist(k, a), D1, M1, L)
            points += 2
    R = W + b                                                        # check 4
    for i in range(60):
        v = unit(d + 1)
        r = R if i < 6 else R*rng.random()**(1/(d + 1))
        k, s = [r*x for x in v[:d]], r*v[d]
        assert M2 - W > math.hypot(*k, s)
        assert any(W - (D2 - P) > math.hypot(*[ki - ai - sg*P*ei for ki, ai, ei
                                              in zip(k, a, e)], s)
                   for sg in (1, -1))
        points += 1
print(f"float part (d = 1, 2, 3): 3000 random parameter sets, {points} points passed")
