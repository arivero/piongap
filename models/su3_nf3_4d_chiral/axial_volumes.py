#!/usr/bin/env python3
"""Neutral axial residues and the finite-time measurement in axial-volumes.md.

Run with Python 3, SymPy, NumPy and SciPy. Pass --triples to include the
three-Goldstone spectral sum. All numerical evaluations use binary64.
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from math import ceil, exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import kv
import sympy as sp

from positive_volumes import D, modes, quadratic

KAPPA = log(sqrt(3))/(sqrt(3)-1)
JS = (2.5, 3, 4, 5, 6)
K95 = sqrt(-2*log(.05))
H = np.array([1., -4., 4.])
LAMBDA = np.array([1., .5, .25])
X0 = .1


def comm(a, b):
    return a @ b - b @ a


def coefficients():
    """Compute each current and wavefunction vertex in two coordinates."""
    groups, b = modes()
    a = [g[0] for g in groups]
    p, n = a[3:]
    assert sp.trace(p*n) == sp.trace(D*p*n) == 0
    axial = []
    for g, mass in zip(groups, b):
        total = 0
        for q in g:
            # Square-root chart, then exponential chart.
            current = sp.trace(p*q*n*q)/4
            z = sp.trace((p*q + q*p)*(n*q + q*n))/8
            f = current - z/2
            c = sp.trace(comm(p, q)*comm(n, q))
            current_exp = -sp.trace(p*comm(q, comm(q, n)))/12
            z_exp = c/24
            assert sp.simplify(f - c/16) == 0
            assert sp.simplify(f - current_exp + z_exp/2) == 0
            total += f
        axial.append(total*mass)
    s = sp.simplify(sp.Matrix([axial]))
    assert s == sp.Matrix([[45, -240, 195, 0, 0]])/(28*sp.sqrt(3))
    assert sum(s) == sum(x/m for x, m in zip(s, b)) == 0

    # Compare against the five diagonal pole responses, including both
    # members of each charged pair. Keep the canonical PN entry separate.
    entries = [quadratic(u, groups) for u in a]
    entries.append((quadratic(p+n, groups)-entries[3]-entries[4])/2)
    mass = sp.diag(*b)
    rows = []
    for entry, pole in zip(entries, b+[(b[3]+b[4])/2]):
        z, v = entry.row(2), entry.row(3)
        rows.append((v - z*(pole*sp.eye(5)+mass))*mass)
    t = sp.simplify(sp.Matrix.vstack(*rows))
    null = sp.Matrix([507, -338, 125, 0, 0])
    assert t[:5, :].rank() == 4 and t[:5, :]*null == sp.zeros(5, 1)
    assert sp.Matrix([[39, -52, 25, 0, 0]])*t[:5, :] == sp.zeros(1, 5)
    assert (s*null)[0] == 3055*sp.sqrt(3)/2
    assert t[:5, :].col_join(s).rank() == 5
    print("S", s, "S n =", (s*null)[0])
    return np.array(b, float), np.array(s, float)[0], np.array(t, float)


def images(b, j):
    """Image cube. The omitted shells have max norm k>=25, x>=2.5 k."""
    counts = Counter(sum(k*k for k in n) for n in product(range(-24, 25), repeat=3))
    del counts[0]
    radii = np.sqrt(list(counts))
    y = j*np.sqrt(b/b[3])[:, None]*radii[None, :]
    return (4*kv(1, y)/y) @ np.array(list(counts.values()))


def proper_time(b, s, j):
    """Independent integral of the divided difference, with a Jacobi transform."""
    def integrand(u):
        a = j*j/(4*u*b[3])
        # Far in the tail even the shortest image is negligible.
        if a > 750:
            return 0.
        beta = max(a, pi*pi/a)
        delta = 2*sum(exp(-beta*n*n) for n in range(1, 7))
        images3 = (delta*(3 + delta*(3 + delta)) if a >= pi
                   else (pi/a)**1.5*(1+delta)**3 - 1)
        return images3 * np.dot(s[:3]/b[:3], np.exp(-u*b[:3])) / u**2
    return quad(integrand, 0, np.inf, epsabs=1e-13, epsrel=1e-13)[0]


def check_spectrum():
    """Synthetic example of interpolation and the omitted-weight bound."""
    energy = np.array([1., sqrt(3), 3., 3.7])
    residues = np.array([[1.1, .05, .02, -.03], [-.08, .95, .03, .04]])

    def correlator(time):
        return (residues * (energy*np.exp(-energy*time)/2)) @ residues.T

    t1, t2 = .7, .8
    kernels = np.array([energy[:2]*np.exp(-energy[:2]*t) for t in (t1, t2)])
    d1, d2 = kernels[:, 0]-kernels[:, 1]
    weights = np.array([d2, -d1])/(d2-d1)
    assert (weights > 0).all()
    value = weights @ kernels
    np.testing.assert_allclose(value[0], value[1], rtol=1e-14)
    measured = 2*(weights[0]*correlator(t1)+weights[1]*correlator(t2))/value[0]
    gram = residues[:, :2] @ residues[:, :2].T
    residual = measured-gram
    assert min(np.linalg.eigvalsh(residual)) > 0
    step, threshold = .5, 2.9
    a, b = np.exp(step*energy[:2])
    lower = np.prod(1-np.exp(-step*(threshold-energy[:2])))

    def bound(time):
        filt = (correlator(time) - (a+b)*correlator(time+step)
                + a*b*correlator(time+2*step))
        return np.diag(filt)/lower

    caps = 2*(weights[0]*bound(t1)+weights[1]*bound(t2))/value[0]
    assert (np.diag(residual) <= caps).all() and abs(residual[0, 1]) <= sqrt(np.prod(caps))
    print("Synthetic mixed residual and upper bound", residual[0, 1], sqrt(np.prod(caps)))


def check_contractions():
    """Noncommuting matrices test the two propagator identities exactly."""
    m = sp.Rational(1, 7)
    d0, k = sp.Matrix([[3, 1], [2, 4]]), sp.Matrix([[1, 2], [0, 1]])
    a, b, c = [(d0+x*m*k).inv() for x in (1, 4, 9)]
    ab, bc, abc = a*k*b, b*k*c, a*k*b*k*c
    assert a-b == 3*m*ab and b-c == 5*m*bc
    pair = sp.kronecker_product
    assert (5*pair(a, a) - 8*pair(b, b) + 3*pair(c, c)
            == 120*m*m*(pair(a, abc)+pair(ab, bc)+pair(abc, c)))


def forecasts(b, t, g, values):
    """Same two simultaneous error budgets as positive-volumes.md."""
    np.testing.assert_allclose([H.sum(), H@LAMBDA, H@(LAMBDA*np.log(LAMBDA))],
                               [1., 0., 0.], atol=1e-15)
    noise = np.linalg.norm(H/LAMBDA)
    print("j    axial prediction     absolute SD    fractional SD    P/X      pole SD")
    for j in (2.5, 3, 4):
        r = values[j]-values[6]
        # Independent errors on G_PN/F0² and fractional X errors of .001.
        var_den = .001**2*(H@H)
        assert K95*sqrt(var_den) < .05
        budget = r*sqrt((.045/K95)**2 - var_den)
        absolute = budget*X0/(7*sqrt(2)*noise)
        relative = budget/(np.linalg.norm(H)*np.hypot(values[j], values[6]))
        # Compare using a P-to-X ratio of shifts, retaining the shared scales.
        da, db = (t @ (g[j]-g[6]))[[3, 0]]
        ratio = da/db
        cap = min(.05*abs(db)/b[0], .045*abs(da)/np.hypot(b[3], ratio*b[0]))
        pole = cap*X0/(14*K95*sqrt(2)*noise)
        print(f"{j:3g}  {r:.12f}  {absolute:.7g}   {relative:.7g}  {ratio:.9f}  {pole:.7g}")
    delta = g[3]-g[6]
    theta = t[5]@delta/(b[4]-b[3])
    slope = -((1+sqrt(3))+(sqrt(3)-1)*theta/(values[3]-values[6]))/2
    print("3-6 common clock log slope, projected remainder factor",
          slope, abs(H) @ LAMBDA**2)


def three_vertices(basis, d, aa, abc):
    """Current i into three fields, with all matrix generators Hermitian.

    Return the three coefficients multiplying their energies in H_i. Check
    the Ward identity with a separate quartic strong vertex (all outgoing).
    """
    fields = [basis[k] for k in (aa, *abc)]
    masses = np.array([np.trace(d@a@a).real for a in fields])
    w, v, coeff, deriv = 0j, 0j, np.zeros(3, complex), np.zeros((4, 4), complex)
    for i, j, k, l in permutations(range(4)):
        a, b, c, e = (fields[q] for q in (i, j, k, l))
        v += np.trace(d@a@b@c@e)/24
        deriv[j, l] -= np.trace(comm(a, b)@comm(c, e))/48
        if i == 0:
            w += np.trace(d@a@b@c@e)/6
            coeff[l-1] += np.trace(a@comm(b, comm(c, e)))/12
    # t=1. The check uses both static and moving on-shell momenta.
    momenta = np.array([[.3, -.4, 1.], [-.9, .2, -.8], [.6, .2, -.2]])
    for p in (np.zeros_like(momenta), momenta):
        energies = np.sqrt(masses[1:] + np.sum(p*p, axis=1))
        four = np.column_stack([energies, p])
        four = np.vstack([-four.sum(axis=0), four])
        dot = four @ np.diag([1., -1., -1., -1.]) @ four.T
        strong = v + np.sum(deriv*dot)
        assert abs(energies.sum()*(coeff@energies) + strong - w) < 1e-10
    vector = w - masses[0]*coeff
    assert np.max(abs(vector.imag)) < 1e-12
    return vector.real


def three_groups():
    """Group identical phase space after summing all ordered flavour triples."""
    groups, b = modes()
    basis = [np.array(a, complex) for a in sum(groups, [])]
    d = np.array(D, float)
    masses = [float(m/b[3]) for m, g in zip(b, groups) for _ in g]
    matrices = defaultdict(lambda: np.zeros((3, 3)))
    for abc in combinations_with_replacement(range(8), 3):
        v, w = [three_vertices(basis, d, a, abc) for a in (6, 7)]
        key = tuple(masses[i] for i in abc)
        matrices[key] += len(set(permutations(abc)))*np.outer(v, w)
    matrices = {key: a for key, a in matrices.items() if abs(a).max() > 1e-12}
    assert len(matrices) == 11
    # Independent SU(2) benchmark, equal masses and all three pions at rest.
    pauli = [a[:2, :2] for a in basis[:2]] + [np.diag([1., -1.])]
    rest = sum((sum(three_vertices(pauli, np.eye(2)/2, 0, abc))/8)**2
               for abc in product(range(3), repeat=3))/24
    assert abs(rest-5/512) < 1e-14
    print("SU(2) rest benchmark", rest)
    return matrices


def radial_bins(nmax):
    """Count ordered n,m,-n-m by squared norms with a permutation-symmetric cut.

    Fix a cubic-orbit representative of n, visit every m in the ball, then
    restore n's orbit size. Return batches to limit memory use.
    """
    size = nmax*nmax+1
    m = np.indices((2*nmax+1,)*3, dtype=np.int32).reshape(3, -1).T-nmax
    mm = np.sum(m*m, axis=1, dtype=np.int32)
    m, mm = m[mm < size], mm[mm < size]
    orbits = defaultdict(list)
    for n in combinations_with_replacement(range(nmax+1), 3):
        nn = sum(i*i for i in n)
        if nn < size:
            orbits[nn].append(n)
    buffer, length = [], 0
    for nn, reps in orbits.items():
        counts = np.zeros(size*size, dtype=np.int64)
        for n in reps:
            mult = len(set(permutations(n)))*2**(3-n.count(0))
            rr = nn + mm + 2*(m @ np.array(n, np.int32))
            keep = rr < size
            counts += mult*np.bincount(mm[keep]*size+rr[keep], minlength=size*size)
        ij = np.flatnonzero(counts)
        buffer.append(np.array([np.full_like(ij, nn), ij//size, ij%size, counts[ij]], float))
        length += len(ij)
        if length > 100000:
            yield np.hstack(buffer)
            buffer, length = [], 0
    if buffer:
        yield np.hstack(buffer)


def check_bins():
    def sq(n):
        return sum(i*i for i in n)

    ball = [n for n in product(range(-2, 3), repeat=3) if sq(n) <= 4]
    exact = Counter((sq(n), sq(m), sq(tuple(a+b for a, b in zip(n, m))))
                    for n, m in product(ball, repeat=2))
    got = {tuple(row[:3]): row[3] for block in radial_bins(2) for row in block.T}
    assert got == {key: value for key, value in exact.items() if key[2] <= 4}


def three_shift(j, matrices):
    c = 2*pi/j
    nmax = ceil(13*j/3)
    total = rest = 0.
    for block in radial_bins(nmax):
        rn, rm, rr = block[:3]*c**2
        for (x, y, z), mat in matrices.items():
            a, b, d = np.sqrt(rn+x), np.sqrt(rm+y), np.sqrt(rr+z)
            energy = a+b+d
            num = (a*(mat[0, 0]*a + (mat[0, 1]+mat[1, 0])*b + (mat[0, 2]+mat[2, 0])*d)
                   + b*(mat[1, 1]*b + (mat[1, 2]+mat[2, 1])*d) + mat[2, 2]*d*d)
            den = (energy**2-1)*(energy**2-3)*a*b*d
            terms = block[-1]*np.exp(-KAPPA*(energy-1))*num/(den*24*j**6)
            total += terms.sum()
            if block[0, 0] == 0:
                rest += terms[0]
    # Analytic truncation bound, separate from floating point errors.
    q = exp(-2*KAPPA*c)
    n = nmax
    geometric = q**n*(n*n/(1-q)+2*n*q/(1-q)**2+q*(1+q)/(1-q)**3)
    bound = 9*512*168**2*exp(KAPPA)*(2+1/n)**6*geometric/(8*24*c**4*j**6)
    assert bound < 1e-10
    print(f"j={j}, cut={n}, rest={rest:.10g}, full={total:.10g}, tail<={bound:.3g}")
    return total


def main(triples):
    b, s, t = coefficients()
    bulk = s @ np.log(b)
    print("Bulk", bulk, "clock", KAPPA)
    g = {j: images(b, j) for j in JS}
    values = {}
    for j in JS:
        excess = s @ g[j]
        assert abs(proper_time(b, s, j)-excess) < 1e-12
        values[j] = bulk + excess
        print(f"j={j:g}, excess={excess:.12f}, total={values[j]:.12f}")
    assert abs(values[3]-values[6]-.18602427212729) < 1e-12
    check_spectrum()
    check_contractions()
    forecasts(b, t, g, values)
    if triples:
        check_bins()
        matrices = three_groups()
        shifts = {j: three_shift(j, matrices) for j in (3, 4, 6)}
        assert shifts[3] < 0 < shifts[4] < shifts[6]
        bias = (shifts[3]-shifts[6])*((4*pi)**2*X0/14)**2*7/X0
        print("Unprojected 3-6 tree correction and fraction", bias, bias/(values[3]-values[6]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--triples", action="store_true", help="sum all three-Goldstone channels")
    main(parser.parse_args().triples)
