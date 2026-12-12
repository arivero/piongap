"""Wilson five-point function at fixed physical separation on an infinite lattice.

Use the temporal pole exactly, then a cubature of the three spatial
momenta. Compare the diagonal x-y component independently using its
temporal and spatial spin coefficients. All masses here are free ones.
"""

from itertools import permutations
from math import pi, sqrt
from functools import lru_cache

import numpy as np
from scipy.special import kv, roots_legendre


@lru_cache(maxsize=None)
def rule(order):
    x, w = roots_legendre(order)
    u = (1+x)/2
    p = pi*u*u
    return p, u*w


def measured(axis_s, axis_v, diagonal_s, diagonal_v):
    """Using displacement vectors in units of one physical leg, not a site."""
    g = 8*(axis_s**2 + axis_v**2)
    raw = 48*sqrt(2)*(2*axis_s*axis_v*diagonal_v**3
                      + 3*diagonal_s*axis_v**2*diagonal_v**2)
    return raw / g**2.5


def continuum(x):
    def line(r):
        if not x:
            return 0., 1/(2*pi**2*r**4)
        return x**2*kv(1, x*r)/(4*pi**2*r), x**2*kv(2, x*r)/(4*pi**2*r*r)
    return measured(*line(1), *line(sqrt(2)))


def lattice(n, x, order):
    """Pole mass times separation x, n lattice steps per leg."""
    m0 = np.expm1(x/n)
    p, w = rule(order)
    u = 2*np.sin(p/2)**2
    v = np.sin(p)
    w2 = w[:, None]*w
    t2 = u[:, None]+u
    sq2 = u[:, None]**2 + u**2
    sin2 = v[:, None]**2+v**2
    entries = np.zeros(5)
    for k in range(order):
        delta = m0 + u[k]+t2
        a = 1+delta
        energy = 2*np.arcsinh(np.sqrt((delta**2+v[k]**2+sin2)/(4*a)))
        weight = np.exp(-n*energy)/(2*a) * w[k] * w2
        scalar = (delta**2 + 2*m0 + u[k]**2+sq2)/(2*a)
        scalar_sum = np.sum(weight*scalar/np.sinh(energy))
        vector_sum = np.sum(weight)
        c = np.cos(n*p[k])
        entries += [scalar_sum, vector_sum, c*scalar_sum, c*vector_sum,
                    np.sin(n*p[k])*v[k]*np.sum(weight/np.sinh(energy))]
    return entries


def trace_control():
    """Contract all 24 routes without the simplex formula."""
    pauli = (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
             np.diag([1, -1]))
    gamma = np.array([np.kron(pauli[0], np.eye(2))] +
                     [np.kron(pauli[1], a) for a in pauli])
    g5 = np.linalg.multi_dot(list(gamma))
    points = np.vstack([np.zeros(4), np.eye(4)])
    for n, x in [(1, 0), (3, .2), (8, 1.)]:
        terms = lattice(n, x, 72)
        def block(i, j):
            displacement = points[i] - points[j]
            s, b = terms[:2] if not i*j else terms[2:4]
            return (s*np.eye(4) + b*np.einsum("i,ijk->jk", displacement, gamma)) @ g5
        norm = 2*(block(0, 1) @ block(1, 0)).trace().real
        traces = []
        for perm in permutations(range(1, 5)):
            order = (0,) + perm + (0,)
            parity = (-1)**sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
            trace = np.linalg.multi_dot([block(i, j) for i, j in zip(order, order[1:])])
            traces.append(2*parity*trace.trace())
        np.testing.assert_allclose(traces, np.repeat(traces[0], 24), rtol=2e-13, atol=1e-32)
        direct = sum(traces)/(2*sqrt(2)*norm**2.5)
        np.testing.assert_allclose(direct, measured(*terms[:4]), atol=1e-14)


def main():
    trace_control()
    print("     n           R5(0)         n^3 R5(0)        R5(0.1)           R5(1)")
    for n in (1, 2, 4, 8, 16, 32, 64):
        group = []
        for x in (0., .1, 1.):
            a = lattice(n, x, 72)
            b = lattice(n, x, 104)
            assert abs(b[3]-b[4]) < 3e-8*b[1], (n, x, b)
            result = measured(*b[:4])
            assert abs(result-measured(*a[:4])) < 2e-6*abs(result), (n, x, a, b)
            group.append(result)
        print(f"{n:6}  {group[0]:15.9g}  {group[0]*n**3:15.10f}"
              f"  {group[1]:15.10f}  {group[2]:15.10f}", flush=True)
    print(f" limit  {0:15d}  {9/64:15.10f}  {continuum(.1):15.10f}  {continuum(1.):15.10f}")
    assert abs(group[0]*n**3 - 9/64) < .003
    assert abs(continuum(1e-7)*1e7 - 3/128) < 1e-12


if __name__ == "__main__":
    main()
