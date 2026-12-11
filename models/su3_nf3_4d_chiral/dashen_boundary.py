"""One-loop pole shifts on the CP-even boundary. Run with Python 3 and SymPy.

Squared masses are measured in units of X = M_pi+^2. The loop table
omits the common factor X^2/(16 pi^2 F0^2). Each column multiplies
log(M_b^2/mu^2) and already includes the internal squared mass.
"""
from sympy import I, Matrix, Rational as R, diag, factor, log, simplify, sqrt, symbols, trace, zeros


def pair(i, j):
    real, imag = zeros(3), zeros(3)
    real[i, j] = real[j, i] = 1
    imag[i, j], imag[j, i] = -I, I
    return real, imag


PAIRS = (pair(0, 1), pair(0, 2), pair(1, 2))


def mass(x, a):
    return factor(trace(x*a*a))


def tadpole(x, a, b):
    """External generator a, one real internal generator b, on shell."""
    ab, ba = a*b, b*a
    words = a*a*b*b + b*b*a*a + ab*ba + ba*ab + ab*ab + ba*ba
    kinetic = (mass(x, a) + mass(x, b))*trace((ab - ba)**2)
    return factor(-trace(x*words)/12 - kinetic/24)


def log_coeff(x, external, modes):
    return factor(sum(mass(x, b)*tadpole(x, external, b) for b in modes))


def check_isospin():
    # Separate test away from criticality. Compare Scherer (4.148)-(4.150)
    # for symbolic pion and kaon squared masses, grouping degenerate modes.
    p, k = symbols("p k", positive=True)
    h = (4*k-p)/3
    x = diag(p/2, p/2, k-p/2)
    pi0, eta = diag(1, -1, 0), diag(1, 1, -2)/sqrt(3)
    groups = (PAIRS[0]+(pi0,), PAIRS[1]+PAIRS[2], (eta,))
    known = ((p**2/2, 0, -p*h/6),
             (0, 0, k*h/3),
             (-p**2/2, k*(h+p/3), -2*h**2/3+p*h/6))
    for a, row in zip((pi0, PAIRS[1][0], eta), known):
        for group, target in zip(groups, row):
            assert factor(log_coeff(x, a, group)-target) == 0


def boundary():
    r = symbols("r", positive=True)
    c = 1+r+r**2
    x = diag(-r, 1+r, r*(1+r))
    light = diag(-1-r, r, 1)/sqrt(c)
    heavy = diag(r-1, r+2, -2*r-1)/sqrt(3*c)
    groups = PAIRS + ((light,), (heavy,))
    modes = [a for group in groups for a in group]
    for i, a in enumerate(modes):
        assert a.H == a and factor(trace(a)) == 0
        for j, b in enumerate(modes):
            assert simplify(trace(a*b)) == (2 if i == j else 0)
            assert simplify(trace(x*(a*b+b*a))/2 - (mass(x, a) if i == j else 0)) == 0
    external = [group[0] for group in groups]
    m = Matrix([mass(x, a) for a in external])
    assert m == Matrix([1, r**2, (r+1)**2, 0, 4*c/3]).applyfunc(factor)
    # Pole derivatives with respect to (u,d,s) by first-order perturbation.
    jac = Matrix([list((a*a).diagonal()) for a in external])
    fixed = [0, 1, 3]
    retune = jac[fixed, :].inv().applyfunc(factor)

    def remaining(raw):
        shift = -retune * raw[fixed, :]
        return (raw+jac*shift)[[2, 4], :].applyfunc(factor)

    # Strip the individual local coefficients including the sign of L5.
    v7 = Matrix([trace(x*a)**2 for a in external])
    v8 = Matrix([trace(x*a*x*a+x*x*a*a) for a in external])
    v5 = m.applyfunc(lambda y: y**2)
    z, n = remaining(v7)
    assert factor(z-9*r*(1+r)**2) == 0
    assert factor(n-R(2, 3)*(r+2)*(2*r+1)*(r*r+4*r+1)) == 0
    for v in (m, v8-v7, 3*v5-v7):
        assert remaining(v) == zeros(2, 1)
    ratio = factor(n/z)
    slope = factor(n/m[2] - z*m[4]/m[2]**2)
    assert factor(slope-2*(r-1)**2*(2*r**2-r+2)/(3*(r+1)**2)) == 0
    raw = Matrix([[log_coeff(x, a, group) for group in groups] for a in external])
    logs = remaining(raw)
    expected = Matrix([[1+r, r**3*(1+r), -(1+r)**4, 0, 0],
                       [2*(r+2)/3, 2*r**3*(2*r+1)/3, 0, 0, -16*c**2/9]])
    assert (logs-expected).applyfunc(factor) == zeros(2, 5)
    # d/d log(mu) of the local combination is -(2/3)/(16 pi^2).
    assert (logs*Matrix.ones(5, 1)+Matrix([z, n])/3).applyfunc(factor) == zeros(2, 1)
    coefficients = (logs[1, :] - ratio*logs[0, :]).applyfunc(factor)
    assert factor(sum(coefficients)) == 0
    star = 7+4*sqrt(3)
    assert simplify(slope.subs(r, star)-27*star/2) == 0
    assert simplify(ratio.subs(r, star)-R(11, 4)) == 0
    weights = [simplify((a/r**2).subs(r, star)) for a in coefficients]
    assert weights == [-152+263/sqrt(3), -152-263/sqrt(3), 704, 0, -400]
    value = sum(w*log(arg) for w, arg in zip(weights, [1/star, star, 16, 1, 20]))
    print("Z and N logarithms, columns X Y Z light N")
    print(logs)
    print("Local slope d(N/Z)/dc for X=1 =", slope)
    print("Weights in units of XY =", weights)
    print("16 pi^2 F0^2 (N - 11 Z/4 + 24 sqrt(XY)) / XY at NLO =", value.evalf(16))


if __name__ == "__main__":
    check_isospin()
    boundary()
