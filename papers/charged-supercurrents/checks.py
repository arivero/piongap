"""Finite algebra in the chiral-flavour tests. Run with Python 3 and SymPy."""
from itertools import permutations, product
from math import prod
from fractions import Fraction as F
import sympy as sp


def five_pions():
    """Compute every cyclic trace and momentum sign for real 2 -> 3 scattering."""
    a = sp.sqrt(3)/3
    momenta = [(-1, 0, 0, -1), (-1, 0, 0, 1),
               (F(2, 3), F(2, 3), 0, 0), (F(2, 3), F(-1, 3), a, 0),
               (F(2, 3), F(-1, 3), -a, 0)]
    p = sp.Matrix(momenta)
    assert sp.ones(1, 5)*p == sp.zeros(1, 4)
    gram = p*sp.diag(1, -1, -1, -1)*p.T
    assert gram.diagonal() == sp.zeros(1, 5)
    eps = p[:4, :].det()
    assert abs(eps) == 4*sp.sqrt(3)/9
    fields = [sp.eye(5)[:, i]*sp.eye(5)[(i+1) % 5, :]/sp.sqrt(2) for i in range(5)]
    traces = []
    for order in permutations(range(5)):
        trace = sp.trace(prod((fields[i] for i in order), start=sp.eye(5)))
        if trace != 0:
            traces.append(trace*p.extract(order[1:], range(4)).det()/eps)
    assert len(traces) == 5
    assert sp.Rational(2, 15)*sum(traces) == 1/(6*sp.sqrt(2))
    print("Five-pion coefficient in Nc/(pi² F^5) units:", sp.Rational(2, 15)*sum(traces))


def index_and_dimension(dynkin):
    """Weyl dimensions and quadratic index relative to the fundamental of SU(n)."""
    n = len(dynkin)+1
    rows = [sum(dynkin[i:]) for i in range(n)]
    dim = prod(F(j-i+rows[i]-rows[j], j-i) for i in range(n) for j in range(i+1, n))
    casimir = (sum(r*(r+n-1-2*i) for i, r in enumerate(rows))-F(sum(rows)**2, n))/2
    return dim, 2*casimir*dim/(n*n-1)


def thermal():
    # Dimension increases with every Dynkin label. A label 4 in any one
    # position already gives more than the twenty remaining units.
    for i in range(4):
        assert index_and_dimension([4 if j == i else 0 for j in range(4)])[0] > 20
    reps = {tuple(map(int, (d, t))) for w in product(range(4), repeat=4)
            for d, t in [index_and_dimension(w)] if d <= 20}
    assert reps == {(1, 0), (5, 1), (10, 3), (15, 7)}
    best = [0]
    for budget in range(1, 21):
        best.append(max(best[budget-d]+t for d, t in reps if d <= budget))
    assert best[20] == 8
    for n in (5, 7):
        adj = n*n-1
        left = 9*F(5, 3)*n*n*adj
        right = n*(2*n+(best[20] if n == 5 else 0))
        assert left > right
        print("flavours, remaining a, lower 9 chi_B, upper n chi_F:",
              n, F(8*62+33*n, 360)-F(adj, 24), left, right)
    b = F(4, 6)+F(4, 3)
    iso = F(1, 6)+F(1, 3)
    assert 9*b/(4*iso) == 9
    print("free N=4 susceptibility ratio chi_B / chi_I:", b/iso)


def anomaly():
    """Check the p^6 cancellation, p^8 trace identity and spacelike extraction."""
    d = sp.diag(1, 4, 9)
    q, r = sp.diag(1, -1, 0), sp.diag(1, 1, -2)
    a = sp.diag(4, 1, -5)/3
    assert sp.trace(a*q*r) == 1
    assert sp.trace(q*r) == sp.trace(a*d*q*r) == 0
    assert sp.trace(a*d*d*q*r) == -4
    u, v, p, n = sp.symbols("u v P N")
    b = sp.diag(u, v, -u-v)
    # Test the matrix identity before tracing with any vector pair.
    lhs = 49*b
    rhs = (28*b*d-3*b*d**2 + sp.eye(3)*sp.trace(b*(d**2-14*d))
           + d*sp.trace(b*d))
    assert sp.simplify(lhs-rhs) == sp.zeros(3)
    for m in [p, n]:
        assert sp.cancel(2*(p+n)/(n-p)*(m/(m+p)-m/(m+n))) == 1
    assert [F(3, 2)/(1+x)-F(1, 2)/(1+F(x, 3)) for x in (1, 3)] == [F(3, 8), F(1, 8)]
    print("Flavour traces and spacelike kernel pass.")


if __name__ == "__main__":
    five_pions()
    thermal()
    anomaly()
