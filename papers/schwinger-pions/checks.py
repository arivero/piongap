"""Independent spectral, normalization and four-point tests for the interval.

Run python3 checks.py. Requires NumPy and mpmath.
The mode sums are numerical diagnostics. The proofs use analytic kernels.
"""

from itertools import product

import mpmath as mp
import numpy as np


def levels(modes, cutoff):
    """Count Fock states strictly below the cutoff by oscillator parity."""
    # No rounding or binning of coincident energies.
    states = [(0.0, 0)]
    for frequency in modes:
        if frequency >= cutoff:
            break
        states = [(energy + n * frequency, parity ^ (n % 2))
                  for energy, parity in states
                  for n in range(int((cutoff - energy) / frequency) + 1)
                  if energy + n * frequency < cutoff]
    return states


def interval_counts():
    # L=pi, M=3.2 and h=0, including all integral windings.
    eta = np.hypot(np.arange(1, 21), 3.2)
    for cut in (3.3, 3.4, 6.7, 6.8):
        light = [e + r**2 for e, _ in levels(range(1, 21), cut)
                 for r in range(-4, 5) if e + r**2 < cut]
        joint = [(u + e, p) for u in light for e, p in levels(eta, cut)
                 if u + e < cut]
        even = sum(p == 0 for _, p in joint)
        print(f"E < {cut}   light {len(light):3d}   even {even:3d}   full {len(joint):3d}")
        assert (len(light) == len(joint)) == (cut <= eta[0])
        assert (len(light) == even) == (cut <= 2 * eta[0])
        if cut == 3.3:
            assert len(light) == 1 + 3 + 4 + 7  # grades 0 through 3


def normalization():
    # At the midpoint only odd modes contribute. The absolute truncation
    # error in log Z is bounded by the integrated 1/n^3 tail.
    length, heavy, light = 42.0, 1.7, 0.8
    n_max = 2_000_000
    n = np.arange(1, n_max, 2, dtype=float)
    k = n * np.pi / length
    log_z = -np.log(length)
    for mass in (heavy, light):
        # Rationalized difference avoids subtracting two nearly equal modes.
        omega = np.hypot(k, mass)
        log_z += np.pi / length * np.sum(mass**2 / (k * omega * (k + omega)))
    tail = (heavy**2 + light**2) * (length / np.pi)**2 / (4 * n_max**2)
    limit = np.exp(float(mp.euler)) * np.sqrt(heavy * light) / np.pi
    print(f"Z_L {np.exp(log_z):.11f}   Z_bulk {limit:.11f}   log tail < {tail:.3g}")
    assert abs(log_z - np.log(limit)) < tail + 1e-12


def commutator():
    # Smooth the two boundary fields by total imaginary time epsilon.
    # Extrapolate the dimensionless response [K(t),K(0)]/i to zero.
    length, mass, time = 3.5, 1.7, 1.2
    k = np.arange(1, 200_001) * (np.pi / length)
    omega = np.hypot(k, mass)
    weight = -2 * k**2 / (length * omega) * np.sin(omega * time)
    eps = 0.02 * 0.5**np.arange(6)
    values = np.array([np.sum(weight * np.exp(-h * omega)) for h in eps])
    extrap = np.polynomial.polynomial.polyfit(eps, values, len(eps) - 1)[0]
    target = float(mass * mp.besselj(1, mass * time) / time)
    print(f"Boundary commutator {extrap:.9f}   image formula {target:.9f}")
    assert abs(extrap - target) < 1e-7


def vertex_average(points, mass, sine):
    """Full charge enumeration, including all 16 choices at four points."""
    count = len(points)
    pairs = {}
    for i, point in enumerate(points):
        for j in range(i):
            distance = abs(point - points[j])
            pairs[i, j] = mp.besselk(0, mass * distance) if mass else -mp.log(distance)
    total = mp.mpf(0)
    for signs in product([-1, 1], repeat=count):
        if not mass and sum(signs):
            continue
        factor = mp.fprod(signs) * (-1)**(count // 2) if sine else 1
        total += factor * mp.exp(-mp.fsum(signs[i] * signs[j] * c
                                         for (i, j), c in pairs.items()))
    return total / 2**count


def pair_ratio(separation, time, heavy, light):
    xy = [mp.mpc(x, t) for t in (0, time) for x in (0, separation)]
    ratio = mp.mpf(1)
    for mass, sine in ((heavy, False), (light, True)):
        ratio *= vertex_average(xy, mass, sine) / vertex_average(xy[:2], mass, sine)**2
    return ratio - 1


def channel_excess(a, t, mass, sine):
    if not mass:
        return a**4 / (t**2 * (a**2 + t**2))
    x, y, z = [mp.besselk(0, mass * r) for r in (a, t, mp.sqrt(a*a + t*t))]
    variance = (mp.exp(-2*x) * mp.sinh(y+z)**2
                + mp.exp(2*x) * mp.sinh(y-z)**2) / 2
    return variance / (mp.sinh(x) if sine else mp.cosh(x))**2


def pair_tests():
    with mp.workdps(55):
        a = mp.mpf(1)
        for t in (4, 8, 16, 32):
            pair = pair_ratio(a, t, 0, 1)
            tail = a**4 / (t**2 * (a**2 + t**2))
            print(f"T = {t:2d}   pair {mp.nstr(pair, 13):>19}   "
                  f"ratio to massless term {mp.nstr(pair / tail, 15)}")
            correction = channel_excess(a, t, 1, True)
            assert abs(pair - tail - (1 + tail) * correction) < mp.mpf('1e-50')
            assert 0 < pair / tail - 1
        assert abs(pair / tail - 1) < mp.mpf('1e-20')
        # Compare with a gapped but lighter singlet in the same normalization.
        for mass in (mp.mpf('0.4'), mp.mpf(1)):
            ratios = [pair_ratio(a, t, mass, 1) for t in (20, 30)]
            for t, ratio in zip((20, 30), ratios):
                direct = ((1 + channel_excess(a, t, mass, False)) *
                          (1 + channel_excess(a, t, 1, True)) - 1)
                assert abs(direct - ratio) < mp.mpf('1e-50')
            rate = -mp.log(ratios[1] / ratios[0]) / 10
            print(f"M = {mass}   pair effective rate {mp.nstr(rate, 10)}")
            assert 2 * mass < rate < 2 * mass + mp.mpf('0.08')


if __name__ == "__main__":
    interval_counts()
    normalization()
    commutator()
    pair_tests()
