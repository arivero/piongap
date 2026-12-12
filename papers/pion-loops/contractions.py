"""Checks on collapsed powers and on the two light cones in four dimensions.

The two calculations use the cycle signs and explicit matrices, independently
of the rank counting of the Clifford grades in algebra.py.
"""

from itertools import permutations
import math
import sympy as sp


def reflected_moment(power, rank):
    """Two matchings of power quark and antiquark legs. Unit spin weight."""
    z = sp.Symbol("z")
    value = 0
    for perm in permutations(range(power)):
        seen, cycles = set(), 0
        for i in perm:
            if i in seen:
                continue
            cycles += 1
            while i not in seen:
                seen.add(i)
                i = perm[i]
        value += (-1)**(power-cycles) * (z*rank)**cycles
    # Hold the first matching fixed and restore its permutation count.
    expected = sp.prod(rank*z-i for i in range(power))
    assert sp.expand(value - expected) == 0
    return sp.factor(value * math.factorial(power))


def check_light_cones():
    eye = sp.eye
    x = sp.Matrix([[0, 1], [1, 0]])
    y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    z = sp.diag(1, -1)
    tensor = sp.kronecker_product
    g = [tensor(x, eye(2))] + [sp.I*tensor(y, s) for s in (x,y,z)]
    beta = g[0]
    alphas = [beta*w for w in g[1:]]
    k = sp.I*beta*tensor(z, eye(2))
    basis = [sp.Matrix([5, 3, 0, 4]), sp.Matrix([13, -5, 12, 0])]
    u, v = [sum((p[i]*g[i] for i in range(4)), sp.zeros(4)) for p in basis]
    assert (u*u).expand() == (v*v).expand() == sp.zeros(4)
    assert (u*v*u*v).rank() == 2 and (v*v*u*u).expand() == sp.zeros(4)
    # Choose the spin intertwiner using the actual alpha matrices.
    entries = sp.symbols("j0:16")
    j = sp.Matrix(4,4, entries)
    conditions = [w*j-j*w.T for w in alphas+[k]]
    system = sp.Matrix([entry for m in conditions for entry in list(m)]).jacobian(entries)
    null = system.nullspace()
    assert len(null) == 1
    spin = null[0].reshape(4,4)
    assert spin.T == -spin
    form = tensor(spin, sp.I*y)
    assert form.T == form and form.det() != 0
    n, m = tensor(u*beta, eye(2)), tensor(v*beta, eye(2))
    assert n*form == form*n.T and m*form == form*m.T
    assert n.rank() == m.rank() == 4 and (n+m).rank() == 8

    def generators():
        for i in range(8):
            for j in range(i):
                a = sp.zeros(8)
                a[i,j], a[j,i] = 1, -1
                yield a*form.inv()

    # Each operation spans the image of a single commutator coefficient.
    def span(matrices):
        vectors = [b.expand().reshape(64, 1) for b in matrices]
        return [v.reshape(8,8) for v in sp.Matrix.hstack(*vectors).columnspace()]

    matrices = list(generators())
    middle = span(n*b*m for b in matrices)
    left = span(a*w for a in matrices for w in middle)
    whole = span(w*a for a in matrices for w in left)
    assert (len(middle), len(left), len(whole)) == (16,32,64)
    print("Paired forward coefficients, successive spans:", len(middle), len(left), len(whole))


if __name__ == "__main__":
    for d in (1, 2):
        for j in (2, 4, 6):
            print("rank", d, "power", j, reflected_moment(j,d))
    check_light_cones()
