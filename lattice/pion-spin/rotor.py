"""Continuum S^3 rotor at the same two finite-volume conditions as the tori.

Euclidean circumference one. Evaluate both transverse frequencies by a
thermal spectral sum and the longitudinal susceptibility by another
spectral sum. Only afterwards use the Ward identity as a check.
"""

from functools import lru_cache

import numpy as np
from scipy import linalg, optimize, special


@lru_cache(maxsize=8)
def radial(cutoff):
    x, w = special.roots_chebyu(cutoff+5)
    blocks = []
    for j in range(cutoff+1):
        degree = np.arange(j,cutoff+1)
        psi = np.array([special.eval_gegenbauer(k-j,j+1,x) for k in degree])
        psi *= (np.sqrt(1-x*x)**j * np.sqrt(w))[None,:]
        psi /= np.linalg.norm(psi,axis=1)[:,None]
        np.testing.assert_allclose(psi @ psi.T, np.eye(len(psi)), atol=3e-13)
        sigma = (psi*x) @ psi.T
        transverse = (None if not j else
                      (last*np.sqrt(1-x*x)) @ psi.T)
        blocks.append((degree*(degree+2)/2, sigma, transverse))
        last = psi
    return blocks


def thermal(energy1, energy2, freq=0):
    """Integral of exp[-(1-t)E1 - t E2] cos(2 pi freq t) for 0 <= t <= 1."""
    d = energy2[None,:]-energy1[:,None]
    p1, p2 = np.exp(-energy1[:,None]), np.exp(-energy2[None,:])
    if freq:
        return (p1-p2)*d/(d*d+(2*np.pi*freq)**2)
    return np.divide(p1-p2, d, out=(p1+p2)/2, where=abs(d)>1e-10)


def readout(inertia, source, cutoff):
    z, mag, long, trans, first = np.zeros(5)
    for j, (kin, sigma, p) in enumerate(radial(cutoff)):
        e, r = linalg.eigh(np.diag(kin/inertia)-source*sigma)
        if not j:
            ground, scalar = e[:2]
        if j==1:
            vector = e[0]
        if j>1:
            assert e[0] > vector
        e -= ground
        w = (2*j+1)*np.exp(-e)
        z += w.sum()
        a = r.T @ sigma @ r
        mag += w @ a.diagonal()
        long += (2*j+1)*np.sum(thermal(e,e)*a**2)
        if j:
            # Sum |<j-1,m|cos(theta)|j,m>|^2 over m gives j/3.
            # Both orientations contribute in the real cosine transform.
            intensity = 2*j/3*(last_r.T @ p @ r)**2
            trans += np.sum(thermal(last_e,e)*intensity)
            first += np.sum(thermal(last_e,e,1)*intensity)
        last_e, last_r = e, r
    m = mag/z
    return np.array([m, long/z-m*m, trans/z, first/z, vector-ground, scalar-ground])


def match(cutoff, z=2., y=4.):
    def residual(logx):
        i, u = np.exp(logx)
        m, _, chi, first = readout(i, u, cutoff)[:4]
        return [u*m-y, first/chi-z*z/(z*z+4*np.pi**2)]
    result = optimize.root(residual,np.log([1.5, 6.]),tol=1e-11)
    assert result.success and np.max(np.abs(result.fun))<1e-10
    i,u = np.exp(result.x)
    m, chi_l, chi_t, first, gap, scalar = readout(i, u, cutoff)
    np.testing.assert_allclose(u*chi_t,m,rtol=3e-11)
    r = chi_l/chi_t
    return np.array([i,u, m, chi_t, first, r, 3*z*(1-r)/y, gap, scalar])


if __name__ == "__main__":
    print("lmax      I           u           M          chi_T      "
          "G_1          R           g4          gap         scalar")
    values = []
    for lmax in (12,18,26):
        result = match(lmax)
        print(f"{lmax:2d}    "+"  ".join(f"{n:10.8f}" for n in result))
        values.append(result)
    np.testing.assert_allclose(values[-2],values[-1],rtol=2e-10)
    r = readout(2.,0.,18)
    np.testing.assert_allclose(r[1],r[2],rtol=1e-11)
    np.testing.assert_allclose(r[-2:],[.75,.75],rtol=1e-11)
