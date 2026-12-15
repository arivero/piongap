#!/usr/bin/env python3
"""Independent oscillator, collision and normalization checks for charge-descent.md.

Python 3, mpmath and NumPy. The oscillator algebra is tested with fractions
as Laurent polynomials, with no sampling of the insertion point or truncation
between a charge and the insertion. The curvature quadrature is numerical.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb, factorial, isqrt, prod

import mpmath as mp
import numpy as np


def plus(*terms):
    out = defaultdict(F)
    for factor, term in terms:
        for i, value in term.items():
            out[i] += factor * value
    return {i: x for i, x in out.items() if x}


def times(left, right):
    out = defaultdict(F)
    for i, x in left.items():
        for j, y in right.items():
            out[i + j] += x * y
    return {i: x for i, x in out.items() if x}


def partitions(n, k, modes):
    if k > modes:
        if n == 0:
            yield ()
        return
    for j in range(n // k + 1):
        for rest in partitions(n - k * j, k + 1, modes):
            yield (j,) + rest


def basis(top):
    for cost in range(top + 1):
        for b in range(-isqrt(top) - 1, isqrt(top) + 2):
            n = cost - (3 * b * b - b) // 2
            if n >= 0:
                for occupation in partitions(n, 1, top):
                    yield cost, b, occupation


def gram(m):
    return prod((3 * k)**j * factorial(j) for k, j in enumerate(m, 1))


def determinant(m, n):
    """Output m, input n, in the unnormalized A_{-k} basis. Eq. (7) of the control."""
    return prod(sum(F(comb(b, j) * (-3)**(b - j),
                      k**(a - j) * factorial(a - j))
                    for j in range(min(a, b) + 1))
                for k, (a, b) in enumerate(zip(m, n), 1))


@lru_cache(None)
def one_mode(a, b, k, p):
    # E_x(p A/3) translates A_{-k} by p(z^k-z^{-k}), then multiplies.
    result = {}
    for j in range(min(a, b) + 1):
        d = a + b - 2 * j
        coeff = F(comb(b, j) * p**d, (3 * k)**(a - j) * factorial(a - j))
        power = {k * (d - 2 * l): (-1)**l * comb(d, l) for l in range(d + 1)}
        result = plus((1, result), (coeff, power))
    return result


def vertex(out, inp, p):
    _, b, m = out
    _, c, n = inp
    if b != c:
        return {}
    result = {2 * b * p: F(1)}
    for k, (a, b) in enumerate(zip(m, n), 1):
        if a + b:
            result = times(result, one_mode(a, b, k, p))
    return result


def multiply(left, right):
    out = defaultdict(dict)
    index = rows(right)
    for (i, k), row in left.items():
        for j, col in index.get(k, []):
            out[i, j] = plus((1, out[i, j]), (1, times(row, col)))
    return {ij: v for ij, v in out.items() if v}


def rows(mat):
    index = defaultdict(list)
    for (i, j), poly in mat.items():
        index[i].append((j, poly))
    return index


def combine(*terms):
    keys = set().union(*(mat for _, mat in terms))
    result = {ij: plus(*((s, mat.get(ij, {})) for s, mat in terms)) for ij in keys}
    return {ij: v for ij, v in result.items() if v}


def variation(q, mat, odd=False):
    return combine((1, multiply(q, mat)), (1 if odd else -1, multiply(mat, q)))


def ordered(q, adj, mat):
    # q and adj are sqrt(3) times the physical charges for omega=1.
    left = variation(q, variation(adj, mat), odd=True)
    right = variation(adj, variation(q, mat), odd=True)
    return left, right


def check_box(top=6):
    states = list(basis(top))
    idx = {s: i for i, s in enumerate(states)}
    weights = [gram(n) for _, _, n in states]
    q, adj = {}, {}
    for i, (e, b, m) in enumerate(states):
        for j, (f, c, n) in enumerate(states):
            if e == f and b == c + 1:
                v = determinant(m, n)
                if v:
                    q[i, j] = {0: v}
                    adj[j, i] = {0: v * weights[i] / weights[j]}
    assert not multiply(q, q)
    assert variation(q, adj, odd=True) == {
        (i, i): {0: 3 * s[0]} for i, s in enumerate(states) if s[0]}
    i_b = idx[1, 1, (0,) * top]
    i_m = idx[1, 0, (1,) + (0,) * (top - 1)]
    assert q[i_b, i_m][0] == -3 and adj[i_m, i_b][0] == -1

    def test_sum(mat, left, right):
        comm = {ij: plus((states[ij[0]][0] - states[ij[1]][0], poly))
                for ij, poly in mat.items() if states[ij[0]][0] != states[ij[1]][0]}
        assert combine((F(1, 3), left), (F(1, 3), right)) == comm

    for k in range(1, top + 1):
        rho = {}
        for j, (e, b, n) in enumerate(states):
            if n[k-1]:
                m = list(n)
                m[k-1] -= 1
                i = idx[e-k, b, tuple(m)]
                rho[i, j] = {0: F(3*k*n[k-1], 2)}
                rho[j, i] = {0: F(1, 2)}
        left, right = ordered(q, adj, rho)
        test_sum(rho, left, right)
        i = idx[k, 0, (0,)*(k-1) + (1,) + (0,)*(top-k)]
        for op, sign in ((left, 1), (right, -1)):
            assert op.get((0, i), {}).get(0, 0) / 6 == F(-3*k*(k+sign), 8)

    def vp(p):
        return {(i, j): vertex(a, b, p) for i, a in enumerate(states)
                for j, b in enumerate(states) if a[1] == b[1]}

    x, v = vp(1), vp(-2)
    left, right = ordered(q, adj, x)
    test_sum(x, left, right)
    diff = combine((1, right), (-1, left))
    # Multiply the difference identity by 3(z-z^{-1}) h^{1/3}.
    for ij in set(x) | set(v) | set(diff):
        u = x.get(ij, {})
        dz = {j: j*c for j, c in u.items()}
        lhs = times({1: 1, -1: -1}, plus((1, diff.get(ij, {})), (3, dz)))
        rhs = times({1: 2}, plus((1, u), (-1, v.get(ij, {}))))
        assert lhs == rhs, (ij, lhs, rhs)
    print(f"box through grade {top}: {len(states)} states, {len(x)} neutral entries, "
          "both orderings, doublet and full Laurent identity passed")


def kernel_coefficient(n):
    # Coefficient in cosh(3 log((4-(x-y)^2)/(4-(x+y)^2)))/9.
    arg = {(j, 2*k-j): F(6 * comb(2*k, j), k * 4**k) for k in range(1, n+1)
           for j in range(1, min(2*k, n+1), 2) if 2*k-j <= n}
    power, total = {(0, 0): F(1)}, F(0)
    for m in range(1, n+1):
        nxt = defaultdict(F)
        for (i, j), a in power.items():
            for (p, q), b in arg.items():
                if i+p <= n and j+q <= n:
                    nxt[i+p, j+q] += a*b
        power = nxt
        if not m % 2:
            total += power[n, n] / (9 * factorial(m))
    return total


def check_reflection():
    vals = [kernel_coefficient(n) for n in (2, 4, 6, 8)]
    assert vals == [F(1, 2), F(31, 48), F(2039, 2304), F(2397, 2048)]
    print("S product, diagonal coefficients:", *vals)
    # Coefficients through order u^2 in 1+(1+u)^(-2/3)-2(1+u/4)^(-4/3).
    series = [F(1), F(0), F(0)]
    for scale, exponent, slope in ((1, F(-2, 3), 1), (-2, F(-4, 3), F(1, 4))):
        for i in range(3):
            series[i] += scale * slope**i * prod(exponent-j for j in range(i)) / factorial(i)
    assert series == [0, 0, F(13, 36)]
    print("X product, first reflected coefficient:", series[2])


def check_integrals():
    mp.mp.dps = 40
    a = mp.mpf(1)/3
    # Invert the exterior of the unit disk, integrate the polar angle, then
    # set radius^(2/3) = 1-u^3. The last substitution resolves the cusp.
    def radial(u):
        z = (1-u**3)**3
        return 0 if z == 1 else u**2 * mp.hyp2f1(2*a, 2*a, 1, z)
    value = 18 * mp.pi * mp.quad(radial, [0, mp.mpf(".5"), 1])
    target = mp.pi * (mp.gamma(a) / mp.gamma(2*a))**3
    assert abs(value - target) < mp.mpf("1e-22")
    print("plane identity coefficient / lambda:", mp.nstr(value, 16))

    # Use both reflected halves of the box and avoid sin(pi) roundoff.
    def shift(phase, particle):
        def integrand(x):
            y = mp.sin(x)**2
            w = mp.exp(1j*phase*x)
            osc = {"M": -16*y/3, "N2": -8*mp.sin(2*x)**2/3,
                   "N11": -32*y/3 + 128*y*y/9, "B": mp.expm1(4j*x)}[particle]
            return (w*osc + mp.exp(1j*phase*mp.pi)*mp.conj(w*osc)) / y**(2*a)
        return mp.quad(integrand, [0, mp.pi/2]) / mp.beta(5*a/2, mp.mpf(".5"))

    states = ["M", "B", "N2", "N11"]
    uniform = [shift(0, name) for name in states]
    assert all(abs(x-y) < mp.mpf("1e-24")
               for x, y in zip(uniform, (-16*a, -3, -4, -16*a*a)))
    flowed = shift(-2*a, "M")
    assert abs(flowed - shift(-2*a, "B")) < mp.mpf("1e-24")
    slope = -2 * flowed.real * mp.beta(5*a/2, mp.mpf(".5")) / 2**(4*a)
    assert abs(slope - 4*mp.pi/3) < mp.mpf("1e-24")
    print("uniform slopes:", *(mp.nstr(x.real, 10) for x in uniform),
          " / flowed common slope at omega=lambda=1:", mp.nstr(slope, 14))


def check_heat_kernel():
    """Compare the complex Gaussian and displaced kernels and the centre step."""
    mp.mp.dps = 40
    for r in (mp.mpf(".03"), mp.mpf(".65"), mp.mpf(".99")):
        def logk(x, y):
            return (r*x*y - r*r*(x*x+y*y)/2)/(1-r*r)
        for x, y, u, v in ((2, 1, -3, 5), (1, -2, 0, 1), (-2, 5, 3, 0)):
            s, shift = mp.mpc(u, v), u/(1+r)
            exponent = (s*x - s.conjugate()*y - (s*s).real
                        + logk(x-s, y+s.conjugate()))
            translated = (shift*(x-y) - 2*shift**2 + logk(x-2*shift, y+2*shift)
                          + (u*u+v*v)/(1+r))
            assert abs(exponent.real-translated) < mp.mpf("1e-32")
    # Abel sum of the undamped sine series in (48), including its zero mode.
    for theta in (mp.pi/5, 2*mp.pi/3, 9*mp.pi/10):
        for chi in (0, mp.pi/2, mp.pi, 7*mp.pi/4):
            phase = 2*theta - 2*sum(mp.arg(1-mp.exp(1j*(theta+sign*chi)))
                                    for sign in (-1, 1))
            step = 2*mp.pi * (min(chi, 2*mp.pi-chi) < theta)
            assert abs(phase-step) < mp.mpf("1e-32")
    print("displaced Mehler kernel and folded 2pi centre phase passed")


def curvature(order, start=0.0):
    """Coefficients of 1 and c in (58) with dimensionless time >= start."""
    roots, w = np.polynomial.legendre.leggauss(order)
    roots, w = (roots+1)/2, w/2
    a, b, d = roots[:, None, None], roots[None, :, None], roots[None, None, :]
    weights = w[:, None, None] * w[None, :, None] * w[None, None, :]
    pi = np.pi

    def piece(x, y, v, t, jac):
        # y = pi-x, u = y(1-v). Use t = tanh(time/2).
        floor = np.tanh(start/2)
        t = floor + (1-floor)*t
        h = 4*np.sin(y*v/2)*np.sin(y*(1-v/2))
        scaled = 4*(np.sin(x/2)**2+t*t*np.cos(x/2)**2)
        log_ratio = (4/3)*np.log1p(h*(1-t*t)/scaled)
        common = 8*weights*jac*y*h**(-4/3)*(1-floor)/(1-t*t)

        def trig(s):
            return 2*np.sin(2*s)*np.sin(4*s/3)

        return np.array([np.sum(common*trig(x)*np.expm1(log_ratio)),
                         np.sum(common*trig(y*(1-v))*np.expm1(-log_ratio))])

    # Cubic changes remove endpoint powers. On x <= pi/2 split the cube
    # into the six orderings to resolve the joint small-x, small-t corner.
    y = pi/2*a**3
    ans = piece(pi-y, y, b**3, d, 4.5*pi*a*a*b*b)
    for p, v, t in permutations((a**3, (a*b)**3, (a*b*d)**3)):
        x = pi/2*p
        ans += piece(x, pi-x, v, t, 13.5*pi*a**8*b**5*d**2)
    return ans


def spectral_tail(start, levels):
    """Independent oscillator sum for the time tail of (56), real lambda=1."""
    third = mp.mpf(1)/3

    @lru_cache(None)
    def harmonic(b, k):
        # Integral of (2 sin x)^(-4/3) times exp(i w x), by continuation.
        # The complete Laurent polynomial vanishes at both ends for n>0.
        w = 4*b-2*third+k
        return (mp.pi * mp.expjpi(w/2) * mp.gamma(-third) *
                mp.rgamma(third+w/2) * mp.rgamma(third-w/2))

    total = 0
    for n in range(1, levels+1):
        for occupations in partitions(n, 1, n):
            poly, norm = {0: 1}, mp.mpf(1)
            for k, count in enumerate(occupations, 1):
                if count:
                    norm *= (4*third/k)**count / factorial(count)
                    for _ in range(count):
                        poly = times(poly, {k: 1, -k: -1})
            for b in (0, 1):
                amp = sum(harmonic(b, k) * int(c) for k, c in poly.items())
                total += (-1)**b * norm * (2*amp.real)**2 * mp.exp(-n*start)/n
    return total


def check_curvature():
    # Enclose the elementary sign bounds of Appendix C, independent of
    # numerical integration of the three-variable kernel.
    iv = mp.iv
    iv.dps = 25
    pi = iv.pi

    def bound_piece(start, end, constant, slope):
        def prim(x, k):
            return (-(constant+slope*x)*iv.cos(k*x)/k +
                    slope*iv.sin(k*x)/(k*k))
        return sum(prim(end, k)-prim(start, k) for k in (iv.mpf(1)/3, iv.mpf(7)/3))

    mid, last = pi/2, 3*pi/4
    for sign, lower in ((1, "0.10"), (-1, "2.30")):
        slope = -2 if sign == 1 else -1
        positive = (iv.mpf("1.14")*bound_piece(0, pi/4, pi, slope) +
                    bound_piece(pi/4, mid, pi, slope))
        neg = iv.mpf("1.17") * bound_piece(
            mid, last, iv.mpf("1.26")*pi, iv.mpf("-1.26") + (sign < 0))
        if sign == 1:
            neg -= iv.mpf("0.83") * bound_piece(last, pi, 0, 1)
        assert positive+neg > iv.mpf(lower)
    print("both elementary lower bounds on the curvature are strictly positive")
    v = curvature(32)
    assert np.max(abs(v-curvature(20))) < 1e-8
    tail = curvature(32, start=1) @ np.array([1.0, -0.5])
    assert abs(float(spectral_tail(1, 20))-tail) < 1e-9
    print(f"second-order coefficient = {v[0]:.9f} {v[1]:+.9f} c, "
          f"real lambda: {v[0]-v[1]/2:.9f}, time >=1: {tail:.9f}")


if __name__ == "__main__":
    check_box()
    check_reflection()
    check_integrals()
    check_heat_kernel()
    check_curvature()
