"""Finite matrices for density-only access to the neutral charge tower.

Angles are in radians. The support is [theta-delta, theta+delta] clipped
to [0, pi]. Thus delta is the full angular length at theta=0 and the
half-length for an interior interval. The centre may instead be 'wall',
'centre' or 'third' for exact multiples 0, pi/2 or pi/3, respectively.

    coverage('centre', '0.01', J=3)             # all grades 1 through 3
    coverage_blocks('wall', '0.25', J=3)        # minima at lengths 1, 2, 3
    gram('third', '0.1', J=4)                  # one-particle matrix

Only mpmath is required. The construction is exact in terms of finite
polynomial moments and one elliptic ratio. The numerical values use
high precision, without interval certification. For demanding cases
compare two precisions and supply exact centres or decimal strings.
Matrix sizes grow with the number of partitions, so use modest grades.
"""

import argparse
from functools import lru_cache
import math

import mpmath as mp


def _canonical(angle):
    """Recognize standard positions before increasing the working precision."""
    if isinstance(angle, str):
        return angle
    for name, divisor in [('centre', 2), ('third', 3), ('right', 1)]:
        if angle == mp.pi/divisor or (
                isinstance(angle, float) and angle == math.pi/divisor):
            return name
    return angle


def _radians(angle):
    if isinstance(angle, str):
        known = {'wall': 0, 'centre': mp.pi/2, 'third': mp.pi/3, 'right': +mp.pi}
        if angle in known:
            return mp.mpf(known[angle])
    return mp.mpf(angle)


def _affine_series(c, d, J, second):
    """T_n(c+d v) in U_j(v), or U_n(c+d v) in T_j(v) if second."""
    scale = 2 if second else 1
    series = [[mp.mpf(1)], [scale*c, scale*d if second else d/2]]
    for n in range(2, J+1):
        row = [mp.mpf(0)]*(n+1)
        for j, value in enumerate(series[-1]):
            row[j] += 2*c*value
            row[j+1] += d*value
            if j:
                row[j-1] += d*value
            elif second:  # 2 v T_0 = 2 T_1, whereas 2 v U_0 = U_1.
                row[1] += d*value
        for j, value in enumerate(series[-2]):
            row[j] -= value
        series.append(row)
    return series


def _matrix(a, b, J):
    if a == -1 and b == 1:
        return mp.eye(J)
    c, d = (b+a)/2, (b-a)/2
    g = 1-c*c
    if a != -1 and b != 1:
        scale = (1-a)*(1+b)
        parameter = 4*d/scale
        if parameter < mp.mpf('0.9'):
            ratio = mp.ellipe(parameter)/mp.ellipk(parameter)
        else:
            # Carlson forms avoid forming 1 - k^2 by cancellation.
            mc = (1+a)*(1-b)/scale
            ratio = 2*mp.elliprg(0, mc, 1)/mp.elliprf(0, mc, 1)
        g -= scale*ratio
    t = _affine_series(c, d, J, False)
    u = _affine_series(c, d, J-1, True)

    def mixed(m, n):
        # Arcsine average of U_(m-1)(x) h_n(x), using <T_j^2>=1/2 for j>0.
        return n*d*mp.fsum(x*y for x, y in zip(u[m-1][1:], t[n]))/2

    values = [u[n-1][0]*g/2-mixed(n, 1) for n in range(1, J+1)]
    matrix = mp.matrix(J)
    for m in range(1, J+1):
        for n in range(1, m+1):
            entry = 2*(u[m-1][0]*values[n-1]-mixed(m, n))/mp.sqrt(m*n)
            matrix[m-1, n-1] = matrix[n-1, m-1] = entry
    return matrix


def _partitions(budget, length, lower=1):
    """Nondecreasing positive tuples of given length with sum <= budget."""
    if not length:
        yield ()
        return
    for k in range(lower, budget//length+1):
        for tail in _partitions(budget-k, length-1, k):
            yield (k,)+tail


def _blocks(G):
    @lru_cache(maxsize=None)
    def element(a, b):
        # First-row expansion of a permanent divided by occupation factorials.
        if not a:
            return mp.mpf(1)
        left = a.count(a[0])
        return mp.fsum(mp.sqrt(mp.mpf(b.count(k))/left)*G[a[0]-1, k-1]*
                       element(a[1:], b[:j]+b[j+1:])
                       for j, k in enumerate(b) if not j or b[j-1] != k)

    J = G.rows
    values = []
    for length in range(1, J+1):
        labels = list(_partitions(J, length))
        size = len(labels)
        H = mp.matrix(size)
        for i, a in enumerate(labels):
            for j in range(i+1):
                H[i, j] = H[j, i] = element(a, labels[j])
        minimum = mp.eigsy(H, eigvals_only=True)[0] if size > 1 else H[0, 0]
        if minimum <= 0:
            raise ArithmeticError('positive eigenvalue unresolved, increase dps')
        values.append(minimum)
    return tuple(values)


def _evaluate(theta, delta, J, dps, fock):
    if not isinstance(J, int) or J < 1 or not isinstance(dps, int) or dps < 1:
        raise ValueError('J and dps must be positive integers')
    theta, delta = _canonical(theta), _canonical(delta)
    with mp.workdps(dps+12):
        width = _radians(delta)
        if not mp.isfinite(width) or width <= 0:
            raise ValueError('delta must be positive and finite')
        # Both the moment differences and the smallest eigenvalue can
        # lose many digits at small widths. Keep guard digits for both.
        lost = max(0, int(mp.ceil(-mp.log10(width))))
    with mp.workdps(dps+16+4*J*(1+lost)):
        centre, width = _radians(theta), _radians(delta)
        if not 0 <= centre <= mp.pi:
            raise ValueError('theta must lie in [0, pi]')
        lo, hi = max(0, centre-width), min(+mp.pi, centre+width)
        if centre == mp.pi/2 and width < mp.pi/2:
            b = mp.sin(width)
            a = -b  # Preserve the exact even/odd decomposition.
        else:
            a = mp.mpf(-1) if hi == mp.pi else mp.cos(hi)
            b = mp.mpf(1) if lo == 0 else mp.cos(lo)
        if a >= b:
            raise ArithmeticError('interval endpoints unresolved, increase dps')
        G = _matrix(a, b, J)
        return _blocks(G) if fock else G


def gram(theta, delta, J=3, *, dps=80):
    """Return the one-particle Gram matrix for the first J charge modes."""
    return _evaluate(theta, delta, J, dps, False)


def coverage_blocks(theta, delta, J=3, *, dps=80):
    """Minimum squared projection per oscillator count, in order 1 through J."""
    return _evaluate(theta, delta, J, dps, True)


def coverage(theta, delta, J=3, *, dps=80):
    """Worst squared projection for all nonvacuum tower grades <= J."""
    return min(coverage_blocks(theta, delta, J, dps=dps))


def projection(shape, delta, J=3, *, dps=80):
    """Named-position spelling of gram()."""
    return gram(shape, delta, J, dps=dps)


def beta(shape, delta, J=3, *, dps=80):
    """Named-position spelling of coverage()."""
    return coverage(shape, delta, J, dps=dps)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--grade', type=int, default=3)
    parser.add_argument('--dps', type=int, default=80)
    parser.add_argument('--delta', nargs='+', default=['0.5', '0.125', '0.03125'])
    args = parser.parse_args()
    print(f'Grades 1 to {args.grade}. Widths in radians. q counts oscillators.')
    print(' position       delta        beta_J           worst q')
    for shape in ('wall', 'centre', 'third'):
        for width in args.delta:
            parts = coverage_blocks(shape, width, args.grade, dps=args.dps)
            print(f'{shape:>9} {width:>11} {mp.nstr(min(parts), 12):>20} {parts.index(min(parts))+1:>7}')
