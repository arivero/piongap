"""Independent time-transfer checks of the one-pion gap on one and two sites.

These finite harmonic or quadrature checks are illustrations. The proofs
of the full-space identities in gap.md do not use truncation.
"""

import numpy as np
from scipy import linalg, special
from scipy.sparse import linalg as spl


def bounds(b, chi):
    x = b*chi
    lo = np.log1p(1/x)
    hi = 2*np.arctanh(.5/np.sqrt(x)) if x > .25 else np.inf
    return lo, hi


def single_site(b, h, cutoff):
    # The character expansion gives the zero-field eigenvalues and the
    # Gegenbauer recursion gives multiplication by the longitudinal spin.
    lam = special.ive(np.arange(1, cutoff+2), b)/special.ive(1, b)
    top = []
    for j in range(cutoff):
        m = np.arange(j, cutoff)
        off = .5*np.sqrt((m-j+1)*(m+j+2)/((m+1)*(m+2)))
        q = np.diag(off, 1) + np.diag(off, -1)
        w = linalg.expm((h/2)*q)
        values, vectors = linalg.eigh((w*lam[j:]) @ w)
        if j == 0:
            mag = vectors[:, -1] @ q @ vectors[:, -1]
            vac, singlet = values[-1], values[-2]
        else:
            top.append(values[-1])
    assert top[0] > max(top[1:])
    if h:
        assert top[0] > singlet
    else:
        np.testing.assert_allclose(top[0], singlet, rtol=1e-13)
    chi = mag/h if h else .25*(1+lam[1])/(1-lam[1])
    return np.array([np.log(vac/top[0]), np.log(vac/singlet), chi])


def rule(order):
    """S^3 via Chebyshev II, Legendre and equispaced azimuths."""
    x, w = special.roots_chebyu(order)
    y, v = special.roots_legendre(order)
    z = np.arange(2*order)*(np.pi/order)
    a, b, c = np.meshgrid(x, y, z, indexing='ij')
    q = np.sqrt(1-a*a)
    r = q*np.sqrt(1-b*b)
    nodes = np.stack((a, q*b, r*np.cos(c), r*np.sin(c)), axis=-1).reshape(-1,4)
    weights = (w[:, None, None]*v[None, :, None]*np.ones_like(z)).ravel()
    return nodes, weights / weights.sum()


def cylinder(b, h, coupling, order):
    nodes, w = rule(order)
    n = len(w)
    bond = nodes @ nodes.T
    sigma = nodes[:, 0]
    t = np.sqrt(np.outer(w, w))*np.exp(b*(bond-1))
    a = np.exp(.5*(coupling*(bond-1)+h*(sigma[:,None]+sigma[None,:]-2)))

    def step(v):
        return (a*(t @ (a*v.reshape(n,n)) @ t.T)).ravel()

    size = n*n
    seed = np.random.default_rng(763).normal(size=size)
    op = spl.LinearOperator((size, size), matvec=step, dtype=float)
    values, vectors = spl.eigsh(op, k=6, which="LA", v0=seed, tol=1e-12, ncv=26)
    psi = vectors[:, -1]
    normal = values[-1]
    mag = (psi**2) @ ((sigma[:,None]+sigma[None,:])/2).ravel()
    obs = nodes[:, 1]
    vec = psi*(obs[:,None]+obs[None,:]).ravel()
    vec -= psi*(psi@vec)

    def poisson(v):
        return v-step(v)/normal + psi*(psi@v)
    inv = spl.LinearOperator((size, size), matvec=poisson, dtype=float)
    z, flag = spl.cg(inv, vec, rtol=2e-12)
    assert flag == 0
    chi = vec @ (2*z-vec)/2
    cluster = np.log(normal/values[-4:-1])
    weight = np.sum((vectors[:, -4:-1].T @ vec)**2) / (vec @ vec)
    return np.array([cluster[-1], cluster[0], weight, chi, mag/h])


def main():
    for b in (.2, 1., 5., 25.):
        for h in (0., .05, .9, 3.):
            a = single_site(b, h, 28)
            u = single_site(b, h, 42)
            np.testing.assert_allclose(a, u, rtol=3e-10)
            lo, hi = bounds(b, u[2])
            assert lo < u[0] < hi and u[1] >= u[0]-1e-12
    print("16 one-site harmonic comparisons agree.")
    for b,h,j in ((.7,.3,1.), (1.35,.8,.65)):
        print(f"Two sites   b={b} h={h} J={j}")
        print("order    gap_1      gap_3    pion weight   chi(sum)    chi(Ward)")
        prev = None
        for n in (3, 4, 5, 6):
            row = cylinder(b,h,j,n)
            print(f"{n}     " + " ".join(f"{v:11.7f}" for v in row), flush=True)
            lo,hi = bounds(b,row[3])
            assert lo < row[0] < hi
            if n==6:
                assert row[2]>.9
                assert abs(row[3]-row[4]) < .00015
                assert abs(row[1]-row[0]) < .00015
                assert abs(row[0]-prev[0]) < .001
            prev = row


if __name__ == "__main__":
    main()
