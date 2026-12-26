"""Numerical check of dashen_double_log.py. Requires NumPy and SciPy.

Vary the full Lagrangian along the gamma direction. Solve the nonlinear
tree constraints at every displacement. Evaluate the retuned common log
in a square-root chart with a determinant phase, then difference it.
"""
import numpy as np
from numpy import trace as tr
from scipy.linalg import eigh
from scipy.optimize import root

GAMMA = np.array([3/32, 3/16, 0, 1/8, 3/8, 11/144, 0, 5/48])
E = np.eye(3)
R = 7 + 4*np.sqrt(3)
START = np.array([-1, 1+1/R, 1+R])
PAIRS = []
for i, j in ((0, 1), (0, 2), (1, 2)):
    e = np.outer(E[i], E[j])
    PAIRS.append((e + e.T, 1j*(e.T - e)))
NEUTRALS = [np.diag([1., -1., 0.]), np.diag([1., 1., -2.])/np.sqrt(3)]


def potential(f, x, g, degree):
    """Homogeneous mass terms via U=exp(-i tr(arcsin f)/3)(sqrt(1-f²)+if)."""
    _, _, _, _, _, g6, g7, g8 = g
    f2 = f@f
    phase = tr(f2@f)/18
    u = [E, 1j*f, -f2/2, -1j*phase*E, phase*f - f2@f2/8]
    xu = [2*x@v for v in u]
    # tr(chi U + h.c.) is even, tr(chi U - h.c.) is odd.
    value = tr(xu[degree])/2
    for i in range(degree+1):
        a, b = xu[i], xu[degree-i]
        value += 4*(g6 if i % 2 == 0 else g7)*tr(a)*tr(b) + 2*g8*tr(a@b)
    return value.real


def kinetic(a, b, x, g, degree):
    """Coefficient of (partial a)² times b^degree, degree 0 or 2."""
    g4, g5 = g[3:5]
    u = [E, 1j*b, -b@b/2]
    du = [1j*a, -(a@b+b@a)/2, -1j*tr(a@b@b)*E/6]
    w = [sum(du[j].conj().T@du[i-j] for j in range(i+1)) for i in range(3)]
    c = [2*(x@v + v.conj().T@x) for v in u]
    value = tr(w[degree])/4
    for i in range(degree+1):
        value += g4*tr(w[i])*tr(c[degree-i]) + g5*tr(w[i]@c[degree-i])
    return value.real


def gradients(a, b, g):
    """Average over parallel and three perpendicular internal directions."""
    g1, g2, g3 = g[:3]

    def four(d):
        w = sum(v@v for v in d)
        return (g1*tr(w)**2 + g2*sum(tr(v@z)**2 for v in d for z in d)
                + g3*tr(w@w)).real

    parallel = (four([a+b]) + four([a-b]))/2
    return (parallel + 3*four([a, b]))/4 - four([a]) - four([b])


def tree(q, g):
    x = np.diag(q)

    def form(a):
        return np.array([-2*potential(a, x, g, 2), 2*kinetic(a, a, x, g, 0)])

    fields, poles = [], []
    for pair in PAIRS:
        mass, norm = form(pair[0])
        fields.append([v/np.sqrt(norm) for v in pair])
        poles.append(mass/norm)

    a, b = NEUTRALS
    aa, bb = form(a), form(b)
    ab = (form(a+b)-aa-bb)/2
    h, k = np.array([[aa, ab], [ab, bb]]).transpose(2, 0, 1)
    eigenvalues, vectors = eigh(h, k)
    for pole, (u, v) in zip(eigenvalues, vectors.T):
        poles.append(pole)
        fields.append([u*a + v*b])
    return np.array(poles), fields


def constrained(g, light):
    fixed = [0, 1, 3]
    target = np.array([1/R, R, light])

    def residual(q):
        return tree(q, g)[0][fixed] - target

    solution = root(residual, START, tol=1.e-12)
    q = solution.x
    assert np.max(np.abs(residual(q))) < 5.e-13
    x = np.diag(q)
    masses, fields = tree(q, g)
    direct = []
    for p, (a, *_) in zip(masses, fields):
        shift = 0.
        for m, group in zip(masses, fields):
            for b in group:
                v = ((potential(a+b, x, g, 4)+potential(a-b, x, g, 4))/2
                     - potential(a, x, g, 4) - potential(b, x, g, 4))
                h = p*kinetic(a, b, x, g, 2) + m*kinetic(b, a, x, g, 2)
                shift -= 2*m*(v + h + p*m*gradients(a, b, g))
        direct.append(shift)

    # At fixed normalized eigenvector v, dm_j = v^T(dM - m_j dK)v.
    # These forms are at most quadratic in q. A symmetric difference is exact.
    def inverse(y):
        return np.array([-2*(potential(a, y, g, 2) + p*kinetic(a, a, y, g, 0))
                         for p, (a, *_) in zip(masses, fields)])

    jac = np.array([(inverse(x+np.diag(d))-inverse(x-np.diag(d)))/2 for d in E]).T
    dq = np.linalg.solve(jac[fixed, :], -np.array(direct)[fixed])
    result = direct + jac@dq
    return result[4] - 11*result[2]/4


def double_log(direction, light=0.):
    def slope(h):
        return (constrained(h*direction, light)-constrained(-h*direction, light))/(2*h)

    # Two Richardson steps for a sixth-order central derivative.
    a, b, c = [slope(1.e-4/n) for n in (1, 2, 4)]
    return -(64*c-20*b+a)/180


if __name__ == '__main__':
    for rho in [1.e-4, 1.e-6, 1.e-8, 0.]:
        value = double_log(GAMMA, rho)
        print(f"Light squared mass {rho:.1e}   D = {value:.9f}")
    assert abs(value - 845/9) < 1.e-5
    # Test the individual mixed-log coefficients as well as their RG sum.
    j = np.array([-40*double_log(v/10) for v in np.eye(8)])
    print("Mixed logs", j)
    expected = [-7744, -19360, 1936, 0, -12480, -30976, 242688, 105856]
    assert np.max(np.abs(j-expected)) < .002
