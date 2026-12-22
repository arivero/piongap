"""Numerical companions to the density-coverage note for the open-chain meson window.

1. One-pair reduction.  On a fixed mesh, the lowest neutral excitation energies of the full
   colour-singlet Hamiltonian are compared with the eigenvalues of its one-pair block
       (E_i - E_j) + g^2 C_F sum_k w_k [ (F_k S F_k)_{i'i} d_{j'j} - d_{i'i} (F_k S F_k)_{jj'}
                                          - 2 (F_k)_{i'i} (F_k)_{jj'} ],        S = sgn h_N,
   at fixed lambda = m g^2 L^3 and growing A = mL.  The multi-pair (Schur) correction and
   the vacuum shift are the difference.
2. Effective operator.  Galerkin eigenvalues nu_j(lambda) of
       -(1/2)(d_x^2 + d_y^2) + (lambda C_F/2)|x - y|   on (0,1)^2,
   particle Dirichlet at 0 and Neumann at 1, hole Neumann at 0 and Dirichlet at 1.
3. Limiting transition amplitudes T_k = (sqrt 3 pi k/2) int_0^1 sin(pi k z) psi(z,z) dz and
   their Gram spectrum on a nearly degenerate pair of levels.
4. Leading finite-mass shift of the one-pair block.  The level-independent term
   -C_F lambda/(pi A) is the two-dimensional mass renormalization m^2 -> m^2 - g^2 C_F/pi.
"""

import sys
from pathlib import Path

import numpy as np
from scipy import linalg
from scipy.sparse.linalg import eigsh

CHAIN = Path(__file__).resolve().parents[2] / "lattice" / "staggered-hadrons"
sys.path.insert(0, str(CHAIN))
from gauss_chain import build_sector

CF = 4/3


def pair_block(sites, mass, length, g2):
    """Ordered eigenvalues of the one-pair singlet block, relative to the subtracted sea."""
    a = length/sites
    x = np.arange(1, sites+1)
    energies, orbitals = linalg.eigh_tridiagonal(mass*(-1.0)**x, np.full(sites-1, 1/(2*a)))
    half = sites//2
    neg, pos = orbitals[:, :half], orbitals[:, half:]
    sign = (orbitals*np.sign(energies)) @ orbitals.T
    eye = np.eye(half)
    block = (np.einsum("ab,cd->acbd", np.diag(energies[half:]), eye)
             - np.einsum("ab,cd->acbd", eye, np.diag(energies[:half])))
    for k in range(1, sites):
        f = np.cos(np.pi*k*(x-0.5)/sites)
        weight = g2*CF*a/(4*sites*np.sin(np.pi*k/(2*sites))**2)
        fsf = (f[:, None]*sign)*f
        block += weight*(np.einsum("ab,cd->acbd", pos.T @ fsf @ pos, eye)
                         - np.einsum("ab,cd->acbd", eye, neg.T @ fsf @ neg)
                         - 2*np.einsum("ab,cd->acbd", (pos.T*f) @ pos, (neg.T*f) @ neg))
    return linalg.eigvalsh(block.reshape(half*half, half*half))


def full_excitations(sites, mass, length, g2, count):
    a = length/sites
    hamiltonian = build_sector(sites, sites//2).hamiltonian(mass, g2*a/2, 1/(2*a))
    values = np.sort(eigsh(hamiltonian, k=count+1, which="SA", tol=1e-12, ncv=40)[0])
    return values[1:]-values[0]


def effective(lam, size=14, nodes=220):
    """Galerkin matrix in phi_s(x) chi_t(y), s,t = 1/2, 3/2, ...; the potential by quadrature
    on the two triangles where |x-y| is smooth."""
    s = np.arange(size)+0.5
    u, wu = np.polynomial.legendre.leggauss(nodes)
    u, wu = (u+1)/2, wu/2
    v = np.zeros((size,)*4)
    for x, wx in zip(u, wu):
        phi = np.sqrt(2)*np.sin(np.pi*s*x)
        g = np.zeros((size, size))
        for y, wy, dist in ((x*u, x*wu, x*(1-u)), (x+(1-x)*u, (1-x)*wu, (1-x)*u)):
            chi = np.sqrt(2)*np.cos(np.pi*np.outer(y, s))
            g += np.einsum("u,ut,uv->tv", wy*dist, chi, chi)
        v += wx*np.einsum("a,b,tv->atbv", phi, phi, g)
    kinetic = (np.pi**2/2)*(s[:, None]**2+s[None, :]**2).ravel()
    values, vectors = linalg.eigh(np.diag(kinetic)+lam*CF/2*v.reshape(size**2, size**2))
    return s, values, vectors


def amplitudes(s, vector, modes):
    z, wz = np.polynomial.legendre.leggauss(400)
    z, wz = (z+1)/2, wz/2
    phi = np.sqrt(2)*np.sin(np.pi*np.outer(z, s))
    chi = np.sqrt(2)*np.cos(np.pi*np.outer(z, s))
    diagonal = np.einsum("za,zb,ab->z", phi, chi, vector.reshape(len(s), len(s)))
    k = np.arange(1, modes+1)
    return (np.sqrt(3)*np.pi*k/2)*(np.sin(np.pi*np.outer(k, z)) @ (wz*diagonal))


if __name__ == "__main__":
    np.set_printoptions(linewidth=150, suppress=True)
    length, sites = 8.0, 6
    print("1. Full neutral levels minus one-pair block, in units m L^2, six sites")
    for lam in (2.0, 20.0):
        previous = None
        for big_a in (8, 16, 32, 64, 128):
            mass = big_a/length
            g2 = lam/(mass*length**3)
            full = full_excitations(sites, mass, length, g2, 4)
            pair = pair_block(sites, mass, length, g2)[:4]
            difference = mass*length**2*(full-pair)
            ratio = "" if previous is None else f"  ratio to previous {previous[0]/difference[0]:.1f}"
            print(f"   lambda={lam:4.0f} A={big_a:4d}  {np.array2string(difference, precision=9)}{ratio}")
            previous = difference
        np.testing.assert_array_less(np.abs(difference), 1e-6)

    print("2. Effective eigenvalues nu_j(lambda), Galerkin 10^2 and 14^2 functions")
    spectra = {}
    for lam in (0.0, 2.0, 20.0):
        coarse = effective(lam, 10)[1][:6]
        s, fine, vectors = effective(lam, 14)
        np.testing.assert_allclose(coarse, fine[:6], atol=2e-5)
        spectra[lam] = (s, fine, vectors)
        print(f"   lambda={lam:4.0f}  {np.round(fine[:6], 5)}")
    exact = np.pi**2/2*np.array([0.5, 2.5, 2.5, 4.5, 6.5, 6.5])
    np.testing.assert_allclose(spectra[0.0][1][:6], exact, atol=1e-9)

    print("3. Limiting amplitudes T_k, k = 1..6, lowest four effective levels")
    for lam in (2.0, 20.0):
        s, values, vectors = spectra[lam]
        t = np.array([amplitudes(s, vectors[:, j], 6) for j in range(4)])
        print(f"   lambda={lam:4.0f}\n{np.round(t, 4)}")
        pair = linalg.svdvals(t[1:3])
        print(f"   least singular value on levels 2 and 3 together: {pair[-1]:.4f}")
    s, values, vectors = spectra[0.0]
    np.testing.assert_allclose(amplitudes(s, vectors[:, 0], 1)[0]**2, 3*np.pi**2/16, rtol=1e-9)

    print("4. Chain one-pair block at A=16, extrapolated in 1/N, minus nu_j(20)")
    lam, big_a = 20.0, 16
    mass = big_a/length
    meshes = (32, 64, 128)
    table = [mass*length**2*(pair_block(n, mass, length, lam/(mass*length**3))[:2]-2*mass)
             for n in meshes]
    h = [1/n for n in meshes]
    for level in range(1, len(meshes)):
        table = [(h[i]*table[i+1]-h[i+level]*table[i])/(h[i]-h[i+level])
                 for i in range(len(table)-1)]
    s, values, vectors = spectra[lam]
    shift = table[0]-values[:2]
    # Heavy-quark self-energy.  A quark at rest shifted by momentum pi k/L has weight
    # (1 - m/E)/4 on the negative band, and sum_k k^-2 (1 - A/sqrt(A^2 + pi^2 k^2))/4
    # = pi/(4A) - pi^2/(16 A^2) + ...  The particle and the hole each lose
    # 2 C_F (lambda/pi^2) times this sum: -C_F lambda/(pi A) at leading order, the
    # two-dimensional mass renormalization m^2 -> m^2 - g^2 C_F/pi.
    k = np.arange(1, 4_000_001)
    self_energy = np.sum((1-big_a/np.sqrt(big_a**2+(np.pi*k)**2))/(4.0*k*k))
    quartic = np.pi**4*(s[:, None]**4+s[None, :]**4).ravel()
    kinetic = (vectors[:, :2]**2).T @ quartic/(8*big_a**2)     # -<p^4>/(8 m^3) per particle
    print(f"   self-energy sum {self_energy:.6f};  pi/(4A) - pi^2/(16 A^2) = "
          f"{np.pi/(4*big_a)-np.pi**2/(16*big_a**2):.6f}")
    print(f"   measured shift            {np.round(shift, 4)}")
    print(f"   self-energy and p^4 terms {np.round(-4*CF*lam/np.pi**2*self_energy-kinetic, 4)}")
    print(f"   leading term -C_F lambda/(pi A) = {-CF*lam/(np.pi*big_a):.4f}")
