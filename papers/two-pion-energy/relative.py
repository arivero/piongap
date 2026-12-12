"""Two-particle coefficients, contact roots and a 3D return-probability bound.

Lengths are in lattice sites. A negative channel parameter is an
eigenchannel of SU(2), never a colour count.
"""

from fractions import Fraction as F
from math import comb, exp, pi

import numpy as np
from scipy import integrate, optimize, sparse, special


def momenta(length, d):
    k = 4 * np.sin(np.pi * np.arange(length) / length)**2
    energy = k
    for _ in range(1, d):
        energy = np.add.outer(energy, k)
    return energy.ravel()


def coefficient(length, d, channel):
    """Solve the scalar resolvent equation including the zero momentum."""
    z = 2*d
    dispersion = momenta(length, d)
    def equation(x):
        return (np.mean(1 / (dispersion - x))
                + (channel-1)/(z-x) - channel/(2*z-x))
    if channel == -2:
        lo, hi = -4*z, -1e-14/length**d
    else:
        lo, hi = 1e-14/length**d, min(z, np.min(dispersion[1:]))*(1-1e-9)
    return optimize.brentq(equation, lo, hi, xtol=1e-20)


def direct_matrix(length, d, channel):
    """Assemble the position-space operator, without using the resolvent."""
    size = length**d
    sites = np.arange(size).reshape((length,)*d)
    shifts = np.concatenate([np.roll(sites, step, axis).ravel()
                             for axis in range(d) for step in (1, -1)])
    adj = sparse.csr_matrix((np.ones(len(shifts)),
                             (np.tile(sites.ravel(), 2*d), shifts)), shape=(size, size))
    scale = np.ones(size)
    scale[0] = np.sqrt(1 - 1/channel)
    scale = sparse.diags(scale)
    nn = adj.getrow(0).toarray().ravel()
    matrix = 2*d*sparse.eye(size) - scale @ adj @ scale + sparse.diags(nn / channel)
    if channel == 1:
        matrix = matrix.tocsr()[1:, 1:]
    return matrix


def infinite_green(d, binding):
    # Schwinger parameter, with the exponential of 2*d absorbed into i0e.
    return integrate.quad(lambda u: exp(-binding*u)*special.i0e(2*u)**d,
                          0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=500)[0]


def check_3d_returns():
    def probability(n):
        return F(comb(2*n, n) * sum(comb(n, a)**2 * comb(2*(n-a), n-a)
                                    for a in range(n+1)), 6**(2*n))
    partial = sum(probability(n) for n in range(17))
    assert partial < F(3, 2)
    # Integral Gaussian tail <= (sqrt(3 pi)/4)^3 for N=16.
    assert (3*F(22, 7)/16)**3 < F(1, 4)
    print(f"3D return sum through 32 steps {float(partial):.10f}, tail < 1/2")


def error_bound(d, t_over_f):
    # Sum an exact rational majorant by a geometric comparison from n=4.
    z = 2*d
    rho = 16*z*t_over_f
    first = rho**4 * 9**d * (8 + 6*4 + 6)
    ratio = rho**2 * F(13, 9)**d * F(9, 4)
    assert ratio < 1
    return first / (1 - ratio) / (8 * t_over_f**2)


def main():
    check_3d_returns()
    for d in (1, 2, 3):
        for length in (4, 6, 8):
            for channel in (1, 2, 3, 4, -2):
                direct = direct_matrix(length, d, channel)
                eig = sparse.linalg.eigsh(direct, k=1, which="SA", tol=1e-13,
                                          v0=np.ones(direct.shape[0]),
                                          return_eigenvectors=False)[0]
                root = coefficient(length, d, channel)
                assert abs(eig-root) < 1e-11
                if d == 1 and channel == 1:
                    assert abs(root - 4*np.sin(pi/(2*(length-1)))**2) < 1e-12
        print(f"d={d}  eps(t/F=1e-7) <= {float(error_bound(d, F(1, 10**7))):.8g}")
        print("       L     c=1        c=2        c=3        SU(2) attractive")
        for length in (4, 8, 16, 32):
            results = [coefficient(length, d, c) for c in (1, 2, 3, -2)]
            print(f"    {length:4d}   " + "  ".join(f"{r:10.7f}" for r in results))
        if d < 3:
            z = 2*d
            def function(binding):
                return infinite_green(d, binding) - 3/(z+binding) + 2/(2*z+binding)
            binding = optimize.brentq(function, 1e-4, 2, xtol=1e-13)
            print(f"Infinite d={d} attractive binding coefficient {binding:.12g}")
        else:
            g = infinite_green(d, 0)
            print(f"3D infinite lattice Green function {g:.12g}")
            for c in (1, 2, 3, -2):
                print(f"   channel {c}   lim V lambda = {1/(g+(c/2-1)/6):.10f}")


if __name__ == "__main__":
    main()
