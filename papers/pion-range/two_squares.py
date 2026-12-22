"""Checks for two-squares.md: the recursion between boxes on solvable models and its constants. Runs in under a second."""
import numpy as np


def omega(v, mu):
    """One-particle energies of the transfer matrix of a free lattice field on a period of v sites."""
    k = 2 * np.pi * np.arange(v) / v
    return 2 * np.arcsinh(np.sqrt(mu ** 2 + 4 * np.sin(k / 2) ** 2) / 2)


def log_z(u, v, mu, n):
    return -n * np.log(2 * np.sinh(u * omega(v, mu) / 2)).sum()


def weight(u, v, mu, n):
    """w(U, V) for n components."""
    return np.expm1(-n * np.log1p(-np.exp(-u * omega(v, mu))).sum())


def step(w):
    return np.expm1(4 * np.log1p(w)) ** 2


# Proposition 1, inequality (9) and the estimate of Q on a free field
tested = 0
for n in (1, 4):
    for mu in (0.02, 0.05, 0.1, 0.3, 1.0):
        for v in (4, 8, 16, 32, 64):
            w, w2 = weight(v, 2 * v, mu, n), weight(2 * v, 4 * v, mu, n)
            p = 2 * log_z(v, 2 * v, mu, n) - log_z(2 * v, 2 * v, mu, n)
            u = 2 * v
            q = 4 * log_z(u, u, mu, n) - log_z(2 * u, 2 * u, mu, n)
            assert np.isclose(log_z(v, 2 * v, mu, n), log_z(2 * v, v, mu, n), rtol=1e-9, atol=1e-9)
            assert w2 <= step(w) * (1 + 1e-9) and w <= np.expm1(p) + 1e-9
            assert -1e-7 <= q <= 4 * np.log1p(w ** 2) + 2 * np.log1p(w2) + 1e-7
            tested += 1
print("free field:", tested, "cases of the recursion, of (9) and of the bound on Q")

# Proposition 1 on the Ising model, exact transfer matrices for periods 2, 4, 8
for coupling in (0.1, 0.2, 0.3, 0.4):
    spectrum = {}
    for v in (2, 4, 8):
        s = 1 - 2 * ((np.arange(2 ** v)[:, None] >> np.arange(v)) & 1)
        row = (s * np.roll(s, -1, 1)).sum(1)
        spectrum[v] = np.linalg.eigvalsh(np.exp(coupling * (s @ s.T + (row[:, None] + row[None, :]) / 2)))
        assert spectrum[v].min() > 0
    assert np.isclose((spectrum[4] ** 2).sum(), (spectrum[2] ** 4).sum())   # equality of the two traces
    w = lambda u, v: ((spectrum[v] / spectrum[v].max()) ** u).sum() - 1
    assert w(4, 8) <= step(w(2, 4))
    print("Ising K = %.1f: W(2) = %.4f, W(4) = %.4f <= %.4f" % (coupling, w(2, 4), w(4, 8), step(w(2, 4))))

# constants of Proposition 2
grid = np.linspace(1e-9, 1 / 49, 2001)
assert np.all(step(grid) <= 18 * grid ** 2) and 4 / 324 + 2 / 18 < 1 / 8 and 18 / 49 < 1


# the free box of section 2 in the continuum
def p_free(x):
    e = np.exp(-np.sqrt(x ** 2 + (np.pi * np.arange(-4000, 4001)) ** 2))
    return (np.log1p(e) - np.log1p(-e)).sum()


for x in (6.0, 8.0, 12.0, 20.0, 40.0):
    w = np.expm1(4 * p_free(x))
    rate = np.log(1 / (18 * w)) / x
    print("m V = %4.1f: exp(4 P) - 1 = %.3e, gamma_0 / m = %.3f" % (x, w, rate))
