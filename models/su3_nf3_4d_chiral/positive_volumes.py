#!/usr/bin/env python3
"""Positive-mass SU(3) pole test, with no input from the Dashen calculation.

Run with Python 3, SymPy and SciPy. Add --arb with python-flint installed
to enclose the Bessel evaluations, arithmetic and omitted images in balls.
Table order is X, Y, Z, P, N, with PN the off-diagonal canonical mass entry.
"""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from math import exp, isclose, log, sqrt

from sympy import I, Matrix, Rational as Q, diag, eye, simplify, sqrt as root, trace, zeros

D = diag(1, 4, 9)
N = 14  # include the full cube ||n||_infinity <= N


def modes():
    """Diagonalize the LO neutral Hessian in the 3,8 basis."""
    groups = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        e = zeros(3)
        e[i, j] = 1
        groups.append([e + e.T, I * (e.T - e)])
    neutral = [diag(1, -1, 0), diag(1, 1, -2) / root(3)]
    h = Matrix(2, 2, lambda i, j: trace(D * neutral[i] * neutral[j]))
    for _, _, (vec,) in sorted(h.eigenvects()):
        a = sum((x * u for x, u in zip(vec.normalized(), neutral)), zeros(3))
        groups.append([simplify(a if a[0, 0] > 0 else -a)])
    all_modes = sum(groups, [])
    assert Matrix(8, 8, lambda i, j: trace(all_modes[i] * all_modes[j])) == 2 * eye(8)
    b = [trace(D * g[0]**2) for g in groups]
    assert b == [5, 10, 13, Q(14, 3), 14]
    return groups, b


def potential(h):
    # Euclidean quartic potential of U = exp(-i tr(arcsin H)/3)(sqrt(1-H²)+iH).
    return trace(D * h**4) / 8 - trace(D * h) * trace(h**3) / 18


def quadratic(a, groups):
    """Tree kinetic and mass terms followed by both vertices per internal mass."""
    b = trace(D * a**2)
    kin = [8 * trace(a**2) * trace(D), 8 * b, 0, 0, 0]
    mass = [0, 0, 32 * trace(D) * b, 32 * trace(D * a)**2,
            16 * trace(D*a*D*a + D**2*a**2)]
    z, v = [], []
    for g in groups:
        z.append(sum(trace((a*q + q*a)**2) / 8 for q in g))
        # W(a+q)+W(a-q)-2W(a)-2W(q) = 2 [x² y²] W(x a + y q).
        v.append(sum(potential(a+q) + potential(a-q) - 2*potential(a)
                     - 2*potential(q) for q in g))
    return Matrix([kin, mass, z, v])


def coefficients():
    groups, b = modes()
    a = [g[0] for g in groups]
    entries = [quadratic(u, groups) for u in a]
    entries.append((quadratic(a[3]+a[4], groups) - entries[3] - entries[4])/2)
    tree, scalar, laplace = [], [], []
    for entry, pole in zip(entries, b + [(b[3] + b[4])/2]):
        kin, mass, z, v = [entry.row(i) for i in range(4)]
        tree.append(mass - pole * kin)
        scalar.append((v - pole * z) * diag(*b))
        laplace.append(-z * diag(*b)**2)
    tree, scalar, laplace = [simplify(Matrix.vstack(*rows))
                             for rows in (tree, scalar, laplace)]
    loop = scalar + laplace
    # Counterterm running cancels the scale derivative including PN.
    gammas = Matrix([Q(1, 8), Q(3, 8), Q(11, 144), 0, Q(5, 48)])
    assert tree * gammas + 2 * loop * Matrix.ones(5, 1) == zeros(6, 1)

    # First-order eigenvalue derivatives. Remove all three LO input shifts.
    jac = Matrix(5, 3, lambda i, j: (a[i]**2)[j, j])
    rows = (-jac[3:, :] * jac[:3, :].inv()).row_join(eye(2))
    local = rows * tree[:5, :]
    assert local == Matrix([Q(400, 21), Q(324, 7)]) * Matrix([[0, -Q(8, 3), 0, 32, 16]])
    row = rows.row(0) - local[0, 3]/local[1, 3] * rows.row(1)
    assert row == Matrix([[-260, -15, 132, 243, -100]]) / 243
    assert row * jac == zeros(1, 3) and row * tree[:5, :] == zeros(1, 5)
    assert Matrix([[1, 1]]) * rows * loop[:5, :] == Matrix([[2, 2, 2, -3, -3]]) * diag(*b)**2/3
    c = row * loop[:5, :]
    assert c == Matrix([[6500, 1500, -22308, -5292, 19600]]) / 243 and sum(c) == 0
    print("LO b", b, "neutral modes", a[3].diagonal(), a[4].diagonal())
    print("Local pole coefficients (L4,...,L8)", tree, sep="\n")
    print("Pole log/image coefficients", loop, sep="\n")
    print("Neutral residual rows", rows, "combined weights", c)
    return b, row, scalar, laplace


def images(b, row, scalar, laplace, balls):
    if balls:
        from flint import arb, ctx
        ctx.prec = 160

        def num(x):
            # The only irrational coefficients are rational multiples of sqrt(3).
            rational, factor = x.as_coeff_Mul()
            assert factor in (1, root(3))
            p, q = rational.as_numer_denom()
            return arb(int(p))/int(q) * (1 if factor == 1 else arb(3).sqrt())

        one, exponential, logarithm = arb(1), arb.exp, arb.log
    else:
        from scipy.special import kv
        num, one, exponential, logarithm = float, 1., exp, log

    @lru_cache(None)
    def kernel(x2):
        x = num(x2).sqrt() if balls else sqrt(float(x2))
        k1, k2, k3 = [x.bessel_k(n) if balls else kv(n, x) for n in (1, 2, 3)]
        # For f = K1(x)/x, f''+3f'/x = K3(x)/x - 4 K2(x)/x².
        # At a purely spatial image -d_0² f = -f'/x = K2(x)/x² in mass units.
        return 4*k1/x, 4*(k3 - 4*k2/x)/x, 4*k2/x**2

    counts = Counter(sum(k*k for k in n) for n in product(range(-N, N+1), repeat=3))
    del counts[0]
    # At shell max |n_i|=k there are 24k²+2 sites. For x>=4k,
    # K1(x) <= exp(-x)*sqrt(pi/(2(x-1))) using cosh u <= exp(u²/2)
    # and cosh u >= 1+u²/2 in its integral. Thus 4 K1(x)/x <= exp(-4k)/k.
    # For K2 replace x-1 by x-4. The same tail bounds 4 K2(x)/x² for k>=15.
    q = exponential(-4*one)
    tail = 26 * q**(N+1) * (N+1-N*q) / (1-q)**2
    print("Tail bound per image sum", tail)

    def dot(u, v):
        return sum(num(x) * y for x, y in zip(u, v))

    loop = scalar + laplace
    print("Infinite coefficient", dot(row * loop[:5, :], [logarithm(num(x)) for x in b]))
    shifts, u = [], []
    for j in (4, 5, 6):
        g, h, temporal = [], [], []
        for m in b:
            terms = [(w, *kernel(r2 * j*j*m/b[3])) for r2, w in counts.items()]
            g.append(sum(w*s for w, s, _, _ in terms))
            h.append(sum(w*d for w, _, d, _ in terms))
            temporal.append(sum(w*t for w, _, _, t in terms))
        # Check the derivative contraction separately for every pole and PN.
        for i in range(6):
            raw = dot(scalar.row(i), g) + dot(laplace.row(i), h)
            reduced = dot(loop.row(i), g)
            assert raw.overlaps(reduced) if balls else isclose(raw, reduced, abs_tol=1e-12)
        if balls:
            g = [s + arb(0, tail) for s in g]
            temporal = [s + arb(0, tail) for s in temporal]
        poles = [dot(loop.row(i), g) for i in range(6)]
        shifts.append(dot(row, poles[:5]))
        # Only the nonuniversal part of the order-six L1 insertion survives.
        u.append(dot(row * diag(*b)**3, temporal))
        print("j =", j, "squared-pole shifts and PN", *poles)
        print("C shift", shifts[-1], "L1 shape U", u[-1])
    a, d = [s - shifts[-1] for s in shifts[:2]]
    ratio = a/d
    print("Differences", a, d, "ratio", ratio)
    assert abs(ratio - num(Q("2.86579469"))) < num(Q("5e-9"))
    slope = 32 * (u[0] - u[2] - ratio * (u[1] - u[2])) / d
    print("Coefficient of L1^r t/F0² in ratio", slope)
    assert abs(slope - num(Q("44.25859254"))) < num(Q("5e-9"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arb", action="store_true", help="use python-flint ball arithmetic")
    images(*coefficients(), parser.parse_args().arb)
