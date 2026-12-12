"""Exact SU(2) bond with a continuously variable central electric term.

At zero net number the kinematic singlet space is the same on a tree.
Reconstruct it with unnormalized integer generators, then check the
characteristic polynomial at twice the exact one-pair minimum.
"""

import sympy as sp

from colour_bond import Bond


u, delta, x, energy = sp.symbols("u delta x energy")
cost = 1 + delta / 4


def integer_matrix(array):
    """Use only the integer CAR generators, not a floating null space."""
    rows = array.toarray().tolist()
    assert all(int(x) == x for row in rows for x in row)
    return sp.Matrix([[int(x) for x in row] for row in rows])


def traceless_casimir(bond, sites):
    def elementary(a, b):
        return integer_matrix(bond.generator([
            term for site in sites for term in [
                (1, 2*site+a, 2*site+b), (-1, 2*site+4+b, 2*site+4+a)]]))
    generators = [elementary(0, 0) - elementary(1, 1),
                  elementary(0, 1), elementary(1, 0)]
    h, plus, minus = generators
    return (h**2 + 2*(plus*minus + minus*plus)) / 3


def singlet_matrices(p):
    bond = Bond(2, p)
    global_square = traceless_casimir(bond, (0, 1))
    basis = sp.Matrix.hstack(*global_square.nullspace())
    left_inverse = (basis.T * basis).inv() * basis.T
    left = traceless_casimir(bond, (0,))
    charge = sp.diag(*[((s & 3).bit_count() - ((s >> 4) & 3).bit_count())**2
                       for s in bond.basis])
    hopping = integer_matrix(bond.hopping())
    result = []
    for a in (left, charge, hopping):
        small = left_inverse * a * basis
        assert basis * small == a * basis
        result.append(small)
    return result


def comparison(p):
    left, charge, hopping = singlet_matrices(p)
    h = left + delta*charge / 4 + u*hopping
    assert h.rows == {1: 4, 2: 10}[p]
    polynomial = h.charpoly(energy).as_expr()
    if p == 1:
        expected = energy*(energy-cost)*(energy*(energy-cost) - 4*u**2)
        assert sp.expand(polynomial - expected) == 0
        return

    # The odd occupation block has energy cost, and hopping interchanges
    # parities. The singular values on the even-to-odd block follow from
    # the full spectrum of hopping.
    assert hopping.eigenvals() == {-4: 1, -2: 2, 0: 4, 2: 2, 4: 1}
    odd = charge * (4*sp.eye(10) - charge) / 3
    assert odd**2 == odd and odd.trace() == 4 and odd * left == odd
    assert hopping * odd + odd * hopping == hopping
    assert (2*odd - sp.eye(10)).det() == 1
    assert not sp.Poly(polynomial, u).nth(1)
    value = sp.expand(polynomial.subs(energy, -x))
    assert sp.expand(value - value.subs(u, -u)) == 0
    value = sp.factor(value.subs(u**2, x*(x+2*cost)/16))
    positive = (x**3 * (delta+4*x+4) * (delta+6*x+4)
                * (2*delta**2+9*delta*x+8*delta+6*x**2+4*x) / 6144)
    criterion = 4*delta*(delta+4) - (3*delta**2 - 24*delta + 16)*x
    assert sp.cancel(value / (positive * criterion)) == 1
    print("Exact determinant sign factor", criterion)
    for t in (sp.Rational(1, 100), sp.Rational(1, 20), sp.Rational(1, 5)):
        # Rational bisection. Before squaring the root comparison both
        # sides are positive on [0, 2/3].
        lo, hi = sp.S.Zero, sp.Rational(2, 3)
        for _ in range(60):
            mid = (lo + hi) / 2
            d = 1+mid/4
            a = 3*mid**2 - 24*mid + 16
            assert a > 0
            if (4*mid*(mid+4)+a*d)**2 < a**2*(d**2+16*t**2):
                lo = mid
            else:
                hi = mid
        scale = 10**12
        print(f"t/F={t}   critical Delta/F  "
              f"[{int(sp.floor(lo*scale))/scale:.12f},"
              f"{int(sp.ceiling(hi*scale))/scale:.12f}]")


if __name__ == "__main__":
    comparison(1)
    comparison(2)
