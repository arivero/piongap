"""Rational bounds for the invisible first excitation of the open square.

The Fourier diagonalization is only an illustration. The strict bounds
use the entire rotor tail and the norm of the full hopping perturbation.
"""

from fractions import Fraction as F

import numpy as np


def bounds():
    b = F(1, 2)
    cut = F(27, 25)
    t = F(1, 16384)
    hop = 16 * 2 * 2 * t
    # Inertia at the cut, after eliminating Fourier grades zero and >=2.
    schur = 1 - cut + b**2 / (2 * cut) - b**2 / (4 * (4 - b - cut))
    assert schur > 0
    assert 2 * (3 - F(1, 2)) - b > cut  # matter complement
    lower_gap = 1 - b - 2 * hop
    separation = cut - 1 - 2 * hop
    assert lower_gap == F(63, 128)
    assert separation == F(231, 3200)
    # First estimate uses sqrt(3/8)>612/1000 and sqrt(2)<1415/1000.
    lo, hi = F(612, 1000), F(1415, 1000)
    assert lo**2 < F(3, 8) and hi**2 > 2
    sine_tail = (b / 2) / (4 - b - 1)
    amplitude = lo - F(1, 4) - hi * (
        sine_tail + hop / (1 - b - hop) + hop / (cut - 1 - hop)
    )
    assert amplitude > F(1, 8)
    print(f"Schur lower bound {schur}, hopping <= {hop}")
    print(f"gap >= {lower_gap}, next separation > {separation}")
    print(f"projected sine amplitude > {amplitude} > 1/8")


def rotor(modes):
    # Fourier basis exp(i n theta), ordered by n. No matter hopping here.
    n = np.arange(-modes, modes + 1)
    shift = np.eye(len(n), k=-1)
    h = np.diag(n**2) - (shift + shift.T) / 4
    sine = (shift - shift.T) / (2j)
    e, v = np.linalg.eigh(h)
    np.testing.assert_allclose(np.diag(v[:, :3].T @ v[::-1, :3]), [1, -1, 1],
                               atol=1e-12)
    return np.r_[e[:3], abs(v[:, 1] @ sine @ v[:, 0])]


if __name__ == "__main__":
    bounds()
    result = rotor(18)
    np.testing.assert_allclose(result, rotor(9), rtol=0, atol=1e-12)
    print("Zero-hopping illustration (three energies, sine amplitude)")
    print(result)
