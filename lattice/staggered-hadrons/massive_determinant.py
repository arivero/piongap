#!/usr/bin/env python3
"""Free open-chain determinant strengths, using the *bare signed* sine labels.

N is even, M=N+1, mu=mL/pi. The finite formulas are exact algebra evaluated
in binary64. A sparse CAR calculation checks them without convolutions.
The last table uses logarithmic extrapolation, not additional lattice solves.
"""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from math import fsum, log, pi, sin, sqrt

import numpy as np
from scipy.signal import fftconvolve


@dataclass(frozen=True)
class Strengths:
    vacuum_3: float    # squared norm of D_{3/2} |vac>
    vacuum_5: float    # squared norm of D_{5/2} |vac>
    forward: float     # squared norm of D_{1/2} |M>
    reverse: float     # squared norm of D_{1/2}^dagger |B>
    pair: float        # signed <B|D_{1/2}|M>
    vacuum: float      # signed <vac|D_{1/2}^dagger|B>

    @property
    def fraction(self):
        return 2*self.pair**2/(self.forward+self.reverse)


def shifted_dot(a, v, shift):
    """Sum a[i] v[i+shift], extending by zero on both sides."""
    first = max(0, -shift)
    last = min(len(a), len(v)-shift)
    if last <= first:
        return 0.
    return float(np.sum(a[first:last]*v[first+shift:last+shift]))


def triple_terms(a, b, low, doubled_modes):
    """Coefficients of the cube of sum_s (a_s x^s+b_s x^-s).

    s=low+1/2+i; a=U²=1-b, b=V². Only the decaying b needs an FFT.
    The positive-positive convolution uses an exact triangular count
    and a prefix sum, avoiding an O(N²) background in a cubic FFT.
    """
    n = len(a)
    if not n:
        return [0.]*len(doubled_modes)
    bb = fftconvolve(b, b)
    prefix = np.cumsum(b)
    aa = bb.copy()
    aa[:n] += np.arange(1, n+1)-2*prefix
    aa[n:] += np.arange(n-1, 0, -1)-2*(prefix[-1]-prefix[:-1])

    def coefficient(r2):
        def same_sign(x, xx, mode):
            j = (mode-3)//2-3*low
            if j < 0:
                return 0.
            return sum(x[i]*xx[j-i] for i in range(max(0, j-2*n+2), min(n, j+1)))

        pure = same_sign(a, aa, r2)+same_sign(b, bb, -r2)
        one_flip = shifted_dot(b, aa, (r2-1)//2-low)
        two_flips = shifted_dot(a, bb, (-r2-1)//2-low)
        return float(pure + 3*(one_flip+two_flips))

    return [coefficient(r2) for r2 in doubled_modes]


def strengths(nsites, mu):
    if nsites <= 0 or nsites % 2 or mu < 0:
        raise ValueError("use positive even N and nonnegative mL/pi")
    s = np.arange(nsites//2, dtype=float)+.5
    p = (nsites/pi)*np.sin(pi*s/(nsites+1))
    e = np.hypot(mu, p)
    b = mu**2/(2*e*(e+p))  # V² without subtracting nearly equal energies
    a = 1-b
    c3, c5 = triple_terms(a, b, 0, (3, 5))
    beta = 2*np.sum(a*b)
    vac3 = c3 + 3*(a[1] if len(a) > 1 else 0)*beta
    vac5 = c5 + 3*(a[2] if len(a) > 2 else 0)*beta

    # Delete the first shell in all the remaining convolutions. Restore
    # its contributions explicitly, including coherent refilling of a hole.
    u, v = a[0], b[0]
    ap, bp = (a[1], b[1]) if len(a) > 1 else (0., 0.)
    high_p, high_m = triple_terms(a[1:], b[1:], 1, (1, -1))
    beta_h = 2*np.sum(a[1:]*b[1:])
    alpha_p = 2*np.sum(a[2:]*b[1:-1])
    alpha_m = 2*np.sum(a[1:-1]*b[2:])
    pair = -sqrt(3*u)*(u-2*v)
    vacuum = -3*u*sqrt(v)
    forward = (pair**2 + (v*v+4*u*v)*ap + 2*(2*u+v)*beta_h
               + (2*v+u)*alpha_p + high_p)
    reverse = 3 + 3*bp + 3*(2*beta_h + alpha_m) + high_m
    return Strengths(*map(float, (vac3, vac5, forward, reverse, pair, vacuum)))


def oracle(nsites, mu):
    """Independent small-mesh CAR evaluation in the free excitation basis.

    Return the amplitudes and the discrete spectra (energy in units pi/L,
    squared matrix element). Equal-energy occupations are listed separately.
    """
    shells = range(nsites//2)
    modes, energies = {}, []
    for i in shells:
        p = (nsites/pi)*sin(pi*(i+.5)/(nsites+1))
        eig, vec = np.linalg.eigh([[p, -mu], [-mu, -p]])
        vec[:, 0] *= 1 if vec[1, 0] >= 0 else -1
        vec[:, 1] *= 1 if vec[0, 1] >= 0 else -1
        for sign, row in ((1, 0), (-1, 1)):
            modes[sign*(2*i+1)] = i, vec[row, 1], vec[row, 0]
        energies.extend([eig[1]]*6)

    def act(state, mode, colour, adjoint):
        # c_s^dagger = P_s a^dagger + H_s b. Bits 6i..6i+2 are
        # particles and 6i+3..6i+5 holes, in increasing colour order.
        i, particle, hole = modes[mode]
        out = defaultdict(float)
        for mask, coeff in state.items():
            for offset, weight, create in ((0, particle, not adjoint), (3, hole, adjoint)):
                bit = 1 << (6*i+offset+colour)
                if bool(mask & bit) == create or weight == 0:
                    continue
                sign = -1 if (mask & (bit-1)).bit_count() % 2 else 1
                out[mask ^ bit] += sign*coeff*weight
        return out

    def image(state, r2, adjoint=False):
        result = defaultdict(float)
        for s in modes:
            for t in modes:
                u = r2-s-t
                if u not in modes:
                    continue
                term = state
                for colour in ((0, 1, 2) if adjoint else (2, 1, 0)):
                    term = act(term, (s, t, u)[colour], colour, adjoint)
                for mask, coeff in term.items():
                    result[mask] += coeff
        return result

    omega = {0: 1.}
    meson = {(1 << i) | (1 << (3+i)): 1/sqrt(3) for i in range(3)}
    baryon = {7: 1.}
    forward, reverse = image(meson, 1), image(baryon, 1, True)
    np.testing.assert_allclose(forward.get(7, 0),
                               sum(reverse.get(i, 0)*v for i, v in meson.items()), atol=1e-14)
    spectra = []
    for state in (image(omega, 3), image(omega, 5), forward, reverse):
        spectra.append(sorted((fsum(e for i, e in enumerate(energies) if mask >> i & 1), amp**2)
                              for mask, amp in state.items() if amp))
    totals = [fsum(v for _, v in spectrum) for spectrum in spectra]
    return Strengths(*totals, forward.get(7, 0.), reverse.get(0, 0.)), spectra


def check():
    worst = 0.
    for nsites in (2, 4, 6, 10, 16):
        zero = sqrt(8)*nsites/pi*sin(pi/(2*(nsites+1)))
        assert abs(strengths(nsites, zero).pair) < 2e-15
        for mu in (0., .25, .5, zero, 3.):
            a = np.array(list(vars(strengths(nsites, mu)).values()))
            b = np.array(list(vars(oracle(nsites, mu)[0]).values()))
            worst = max(worst, np.max(abs(a-b)))
            np.testing.assert_allclose(a, b, rtol=2e-13, atol=2e-14)
    print(f"CAR oracle, 25 mesh/mass pairs: max absolute discrepancy {worst:.3g}")
    print(f"N=16 zero at mu={sqrt(8)*16/pi*sin(pi/34):.12g}, limiting zero sqrt(2)")


def subleading():
    """Coefficients of mu² after removing (3/4) mu² log M, as mu -> 0."""
    d = pi**2/8-1
    mesh = np.euler_gamma + 1 + log(4/pi)
    return .75*mesh + np.array([-3+10.5*(d+1), -19/3+13.5*(d+1),
                                -18.5+5.5*d, -1.5+10.5*d])


def extrapolate(reference, log_m, mu):
    """Leading-log continuation at the same mu. This is not a mesh solve."""
    a = strengths(reference, mu)
    shift = .75*mu**2*(log_m-log(reference+1))
    return Strengths(a.vacuum_3+shift, a.vacuum_5+shift,
                     a.forward+shift, a.reverse+shift, a.pair, a.vacuum)


def report(powers, log_mesh, reference):
    print("Floating point. N even, M=N+1, mu=mL/pi. Signed amplitudes in last two columns.")
    print("First four responses are squared norms; fraction = 2 pair²/(forward + reverse).")
    print("N or log M     mu       vac3       vac5      forward    reverse   fraction    pair        vac")

    def row(label, mu, a):
        print(f"{label:>9} {mu:10.6f} {a.vacuum_3:10.6f} {a.vacuum_5:10.6f} "
              f"{a.forward:10.6f} {a.reverse:10.6f} {a.fraction:11.8f} "
              f"{a.pair:11.7f} {a.vacuum:11.7f}")

    for fixed in (.25, .5, None):
        print("Finite meshes:", "c=4" if fixed is None else f"fixed mu={fixed}")
        prev = None
        for power in powers:
            nsites = 2**power
            mu = fixed if fixed is not None else sqrt(4/log(nsites+1))
            a = strengths(nsites, mu)
            row(str(nsites), mu, a)
            if prev is not None and fixed is not None:
                n0, a0 = prev
                slopes = (np.array(list(vars(a).values())[:4])-np.array(list(vars(a0).values())[:4]))
                slopes /= log((nsites+1)/(n0+1))
            prev = nsites, a
        if fixed is not None and len(powers) >= 2:
            print("Last slopes per log M", slopes, "limit", .75*fixed**2)
    if log_mesh:
        print(f"Estimates only, c=4, log M in first column. Matched reference N={reference}.")
        for size in log_mesh:
            mu = sqrt(4/size)
            row(str(size), mu, extrapolate(reference, size, mu))
        print("c=4 limits: 4, 6, 6, 6, 1/2, -sqrt(3), 0.")
    k = subleading()
    probe, mu = 2**15, .001
    exact = strengths(probe, mu)
    coefficients = ((np.array(list(vars(exact).values())[:4])-[1, 3, 3, 3])/mu**2
                    - .75*log(probe+1))
    np.testing.assert_allclose(coefficients, k, atol=.002, rtol=0)
    print(f"After log subtraction, mu={mu}, N={probe}: {coefficients}; limits {k}.")
    print(f"c=4 asymptotic fraction 1/2 - {2*(7+sum(k[2:])/12):.12g}/log M + O(1/log² M).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers", nargs="+", type=int, default=[6, 10, 14, 18, 20],
                        help="mesh sizes N=2^power")
    parser.add_argument("--logs", nargs="*", type=float, default=[100, 1000, 10000],
                        help="log M for extrapolation only; empty to skip")
    parser.add_argument("--reference", type=int, default=65536, help="N for logarithmic continuation")
    parser.add_argument("--oracle-only", action="store_true")
    args = parser.parse_args()
    check()
    if not args.oracle_only:
        report(args.powers, args.logs, args.reference)
