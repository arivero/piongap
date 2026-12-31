#!/usr/bin/env python3
"""Finite controls for gluino-decoupling.md. Python 3 standard library only."""
import cmath
from fractions import Fraction as Q
from itertools import product, permutations
from math import exp, factorial, fsum, log, log1p, sqrt, tanh


def log_bounds(x):
    """Rational enclosure of log(x) for x >= 1."""
    assert x >= 1

    def series(v):
        z = (v - 1) / (v + 1)
        low = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(16))
        return low, low + 2*z**33 / (33*(1-z*z))

    count = 0
    while x > 2:
        x /= 2
        count += 1
    return tuple(a + count*b for a, b in zip(series(x), series(Q(2))))


def certify_margin():
    # The SU(3) branch cost increases with z = exp(-x) on [0,1).
    z_upper = 1 / sum(Q(6**k, factorial(k)) for k in range(30))
    c_anchor = log_bounds((1+2*z_upper)**2/(1+2*z_upper*z_upper))[1]
    # rho <= 1/(12n). The upper bound is largest at the smallest allowed n.
    tail = Q(2*8*8, 12**4)/(1-Q(1, (12*6)**2))
    assert c_anchor < Q(9879, 10**6) and tail < Q(62, 10000)
    budget = c_anchor + Q(1, 100) + Q(25, 1000) + tail
    threshold = log_bounds(Q(20, 19))[0]
    assert budget < threshold
    print("Conditional budget upper bound %.10f, target %.10f" %
          (float(budget), float(threshold)))

    # Recheck the rate factor used from YM-gap, box-purity.md Eq. (5).
    w = Q(33, 1250)
    assert 2*w/(1+w)**2 >= Q(1, 20)
    lo, hi = log_bounds(1/w)
    phi_hi = log_bounds((1+w)**2/(1+w*w))[1]
    dphi = 2*(1-w)/((1+w)*(1+w*w))
    rate_lo = lo - 3*(phi_hi+w*w*(1+2*hi))/(w*dphi)
    assert rate_lo > Q(1, 5)
    print("One-box rate factor lower bound %.10f" % float(rate_lo))


def branches(x, y):
    omega = complex(-0.5, sqrt(3)/2)
    terms = [cmath.exp(x*omega**k + y*omega.conjugate()**k) for k in range(3)]
    result = sum(terms)
    assert abs(result.imag) < 1e-10 and result.real > 0
    return result.real


def reference_cost(x, y):
    return 2*log(branches(x, y)) - log(branches(2*x, 2*y))


def check_references():
    for x in (0, 0.1, 1, 2, 4):
        assert abs(branches(x, 0)-3*fsum(x**(3*k)/factorial(3*k)
                                         for k in range(30))) < 1e-11
        expected = 2*log1p(2*exp(-3*x)) - log1p(2*exp(-6*x))
        assert abs(reference_cost(x, x)-expected) < 1e-12
    x_min = log(38+2*sqrt(370))
    assert abs(reference_cost(x_min/3, x_min/3)-log(20/19)) < 1e-12
    # Mixed coefficient at u=v=0 in units of (Sigma V)^2.
    # (1/3) sum omega^k = 0, (1/3) sum |omega^k|^2 = 1.
    h = .0002
    cross = (reference_cost(h, h)-reference_cost(h, 0)
             -reference_cost(0, h)+reference_cost(0, 0))/h**2
    assert abs(cross+2) < 1e-6
    print("Vacuum threshold x = %.10f; at x=6 cost %.10f, remaining %.10f" %
          (x_min, reference_cost(2, 2), log(20/19)-reference_cost(2, 2)))


def check_derivative():
    for energies, slopes in [([0, 0, 1], [1, -1, 2]),
                             ([0, .9, 2.2, 6], [0, -.3, 1, -3]),
                             ([2, 3.5, 6], [1, 2, 4])]:
        for t in (0.25, 1.0, 3):
            w = [exp(-t*e) for e in energies]
            z, zz = fsum(w), fsum(x*x for x in w)
            single = fsum(x*v for x, v in zip(w, slopes))/z
            double = fsum(x*x*v for x, v in zip(w, slopes))/zz
            diff = -2*t*fsum(w[i]*w[j]*(w[i]-w[j])*(slopes[j]-slopes[i])
                              for j in range(len(w)) for i in range(j))/(z*zz)
            assert abs(diff-2*t*(double-single)) < 1e-12
    print("Ordinary thermal derivative and pair identity agree")


def spin_trace(steps):
    """Trace of an ordered product of spin projectors P^(+/-).
    Multiply in the Clifford basis of increasing subsets of {0,1,2,3}.
    Only the identity has nonzero trace.
    """
    poly = {0: Q(1)}
    for mu, sign in steps:
        new = {}
        for subset, x in poly.items():
            dest = subset ^ (1 << mu)
            inversions = (subset >> (mu+1)).bit_count()
            new[subset] = new.get(subset, 0) + x/2
            new[dest] = new.get(dest, 0) + x*sign*(-1)**inversions/2
        poly = new
    return 4*poly[0]


def check_wilson():
    for mu in range(4):
        assert spin_trace(((mu, 1), (mu, -1))) == 0
    for mu, nu in permutations(range(4), 2):
        paths = {path for path in permutations(((mu, -1), (nu, -1),
                                                (mu, 1), (nu, 1)))}
        terms = [spin_trace(path) for path in paths]
        assert terms.count(Q(-1, 2)) == 8 and terms.count(0) == 16
        assert -Q(1, 2) * Q(2**4, 4)*sum(terms) == 8
    print("Eight nonzero four-hop paths per plaquette, log Pf coefficient +8 kappa^4")


def check_oscillators():
    # The chiral axes cannot distinguish the two paths.
    for u, v in product([0., .25, 1., 10.], repeat=2):
        if u*v:
            continue
        assert (1-exp(-(1+u*v)))/(1-exp(-1/(1+u*v))) == 1
    for m in (1, 10, 100):
        a = 1+m*m
        soft = log(tanh(a/2)/tanh(1/(2*a)))
        fixed = log(tanh(a/2)/tanh(.5))
        assert soft > fixed and 0 <= fixed < .78
        print("u=v=%g: soft boson %.6f, fixed boson %.6f" % (m, soft, fixed))


if __name__ == "__main__":
    certify_margin()
    check_references()
    check_derivative()
    check_wilson()
    check_oscillators()
