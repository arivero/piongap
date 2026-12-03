"""Reproduce the continuum slope enclosure and compare two finite-chain calculations."""

import sys
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy import linalg

CHAIN = Path(__file__).resolve().parents[2] / "lattice" / "staggered-hadrons"
sys.path.insert(0, str(CHAIN))
from gauss_chain import POPCOUNT, build_sector, digits


def continuum_slope():
    """Enclose the positive series by interval arithmetic and the analytic tail."""
    iv.dps = 35
    mass, length = 2, 8
    modes = 32768
    spacing = iv.pi / length
    first = spacing / 2
    energy = iv.sqrt(mass**2 + first**2)
    partial = iv.mpf(0)
    for k in range(1, modes + 1):
        lower = spacing * (2*k - 1) / 2
        upper = spacing * (2*k + 1) / 2
        e_lower = iv.sqrt(mass**2 + lower**2)
        e_upper = iv.sqrt(mass**2 + upper**2)
        velocity_jump = upper/e_upper - lower/e_lower
        term = (mass**2 * (1/e_lower + 1/e_upper) + first*velocity_jump) / (2*energy)
        if k == 1:
            term += mass**2 / (2*energy**2)
        partial += term / k**2

    next_lower = iv.mpf(modes) + iv.mpf(1)/2
    tail = mass**2 / (spacing * energy) * (1 + 1/(4*next_lower**2))
    tail /= (1 - iv.mpf(1)/(2*(modes+1))) * 2*modes**2
    scale = 4*length / (3*iv.pi**2)
    assert scale*partial > iv.mpf("2.1120262728")
    assert scale*(partial+tail) < iv.mpf("2.1120262755")
    print("Continuum, L=8 and m=2: 2.1120262728 < gap slope < 2.1120262755")


def orbital_values(sites, mass, length):
    """Gap, electric slope and on-site density residue from one-particle orbitals."""
    a = length / sites
    x = np.arange(1, sites + 1)
    energies, orbitals = linalg.eigh_tridiagonal(
        mass * (-1.0)**x, np.full(sites-1, 1/(2*a))
    )
    center = sites // 2
    u, v = orbitals[:, center], orbitals[:, center-1]
    k = np.arange(1, sites)
    cosines = np.cos(np.pi * np.outer((x-0.5)/sites, k))
    fu = cosines * u[:, None]
    fv = cosines * v[:, None]
    sign = np.sign(energies)
    difference = sign @ ((orbitals.T @ fu)**2 - (orbitals.T @ fv)**2)
    difference -= 2 * (u @ fu) * (v @ fv)
    coulomb = a / (4*sites*np.sin(np.pi*k/(2*sites))**2)
    slope = (4/3) * (coulomb @ difference)
    return np.array([energies[center] - energies[center-1], slope, 3*(u @ fv[:, 0])**2])


def singlet_values(sites, mass, length):
    """Independent free eigenvectors and electric derivative in the full neutral sector."""
    a = length / sites
    sector = build_sector(sites, sites//2)
    free = sector.hamiltonian(mass, 0, 1/(2*a))
    energies, states = linalg.eigh(free.toarray(), subset_by_index=[0, 1])
    vacuum, meson = states.T
    electric = (a/6) * sector.three_casimir
    slope = electric @ (meson**2 - vacuum**2)
    density = np.zeros(len(sector.codes))
    for x in range(sites):
        density += np.cos(np.pi*(x+0.5)/sites) * POPCOUNT[digits(sector.codes, sites, x)]
    return np.array([energies[1]-energies[0], slope, (density @ (meson*vacuum))**2])


if __name__ == "__main__":
    continuum_slope()
    print("sites   free gap       d(gap)/d(g^2)   first density residue")
    for sites in (2, 4, 6, 16, 64, 256):
        values = orbital_values(sites, 2, 8)
        if sites <= 6:
            np.testing.assert_allclose(singlet_values(sites, 2, 8), values, atol=3e-10, rtol=0)
        print(f"{sites:5d}   {values[0]:.10f}   {values[1]:.10f}   {values[2]:.10f}")
