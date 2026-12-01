"""Gauge-invariant quark bilinears, their products and determinant baryon insertions."""

import numpy as np

from gauss_chain import POPCOUNT, digits


def bilinear(sector, x, y, vector):
    """Apply E_xy = sum_c c†_xc c_yc, using the U(N) commutation relations."""
    if x == y:
        occ = POPCOUNT[digits(sector.codes, sector.sites, x)]
        return occ * vector if vector.ndim == 1 else occ[:, None] * vector
    step = 1 if y > x else -1
    z = x + step
    edge = sector.left_hops[min(x, z)]
    if step < 0:
        edge = edge.T
    if z == y:
        return edge @ vector
    return edge @ bilinear(sector, z, y, vector) - bilinear(sector, z, y, edge @ vector)


def baryon(source, target, x, vector):
    """Create or annihilate all three colours at x. The last-site insertion has phase +1."""
    adding = target.k == source.k + 1
    if not adding and target.k != source.k - 1:
        raise ValueError("the determinant insertion changes baryon number by one")
    offset = 7 << (3 * (source.sites - 1 - x))
    digit = digits(source.codes, source.sites, x)
    src = np.flatnonzero(digit == (0 if adding else 7))
    codes = source.codes[src]
    dst = np.searchsorted(target.codes, codes + (offset if adding else -offset))
    right = np.zeros(len(codes), dtype=np.int16)
    for y in range(x+1, source.sites):
        right += POPCOUNT[digits(codes, source.sites, y)]
    result = np.zeros(len(target.codes))
    result[dst] = np.where(right % 2, -1., 1.) * vector[src]
    return result


def meson_vectors(sector, vacuum, wide, max_distance=None):
    sites = sector.sites
    if max_distance is None:
        max_distance = 5 if wide else 1
    nearest = [(j, j+1) if j % 2 else (j+1, j) for j in range(sites-1)]
    columns = [bilinear(sector, odd, even, vacuum) for odd, even in nearest]
    for odd in range(1, sites, 2):
        for even in range(0, sites, 2):
            if 1 < abs(odd-even) <= max_distance:
                columns.append(bilinear(sector, odd, even, vacuum))
    if wide:
        for i, (odd, even) in enumerate(nearest):
            for j in range(i+1):
                columns.append(bilinear(sector, odd, even, columns[j]))
    vectors = np.column_stack(columns)
    del columns
    for column in vectors.T:
        column -= vacuum * (vacuum @ column)
    return vectors


def charged_vectors(neutral, charged, vacuum, wide):
    adding = charged.baryon == 1
    columns = []
    for x in range(1 if adding else 0, neutral.sites, 2):
        local = baryon(neutral, charged, x, vacuum)
        columns.append(local)
        if wide:
            for y in (x-2, x+2):
                if 0 <= y < neutral.sites:
                    u, v = (y, x) if adding else (x, y)
                    columns.append(bilinear(charged, u, v, local))
    return np.column_stack(columns)
