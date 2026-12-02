"""Source-free, open SU(3) staggered chain in exact colour-singlet sectors."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import prod, sqrt

import numpy as np
from scipy import sparse


POPCOUNT = np.array([i.bit_count() for i in range(8)], dtype=np.int16)
BITS = np.array([[(i >> c) & 1 for c in range(3)] for i in range(8)], dtype=np.int16)


def dimension(sites, k):
    """Weyl dimension of the U(sites) rectangle with k rows of length 3."""
    return int(prod(Fraction(j - i + 3, j - i) for i in range(k) for j in range(k, sites)))


def patterns(sites, k):
    """A digit at one site records which of three tableau columns acquire a box."""
    if sites % 2 or not (2 <= sites <= 10 and 0 <= k <= sites):
        raise ValueError("the numerical implementation supports even site counts from 2 to 10")
    if k == 0:
        return np.zeros(1, dtype=np.int64)
    columns = list(combinations(range(sites), k))
    filled = np.asarray(columns, dtype=np.int16)
    words = np.array([sum(1 << (3 * (sites - 1 - s)) for s in col) for col in columns],
                     dtype=np.int64)
    followers = [np.flatnonzero((filled >= col).all(axis=1)) for col in filled]
    blocks = [words[i] + 2 * words[j] + 4 * words[followers[j]]
              for i in range(len(words)) for j in followers[i]]
    codes = np.sort(np.concatenate(blocks))
    if len(codes) != dimension(sites, k):
        raise ArithmeticError("tableau count does not equal the Weyl dimension")
    return codes


def digits(codes, sites, x):
    return ((codes >> (3 * (sites - 1 - x))) & 7).astype(np.int16)


def row_lengths(heights, length):
    return [sum(h > i for h in heights) for i in range(length)]


@lru_cache(maxsize=None)
def raising_square(cut, before, first, second, column):
    """Numerator and denominator of the squared orthonormal Gelfand–Tsetlin coefficient."""
    middle = tuple(h + ((first >> c) & 1) for c, h in enumerate(before))
    after = tuple(h + ((second >> c) & 1) for c, h in enumerate(middle))
    if first & (1 << column) or not second & (1 << column):
        return 0, 1
    if column and middle[column] == middle[column - 1]:
        return 0, 1
    i = middle[column]
    if i >= cut:
        return 0, 1
    below, current, above = [tuple(v - j for j, v in enumerate(row_lengths(h, n)))
                             for h, n in [(before, cut-1), (middle, cut), (after, cut+1)]]
    level = current[i]
    num = -prod(v - level for v in above) * prod(v - level - 1 for v in below)
    den = prod((v - level) * (v - level - 1) for j, v in enumerate(current) if j != i)
    if den == 0 or num * den <= 0:
        raise ArithmeticError("invalid admissible raising coefficient")
    return abs(num), abs(den)


@lru_cache(maxsize=None)
def raising_weight(cut, before, first, second, column):
    num, den = raising_square(cut, before, first, second, column)
    return sqrt(num / den)


@dataclass
class Sector:
    sites: int
    k: int
    codes: np.ndarray
    defects: np.ndarray
    three_casimir: np.ndarray
    left_hops: list

    @property
    def baryon(self):
        return self.k - self.sites // 2

    def hamiltonian(self, mass, electric, hopping):
        left = sum(self.left_hops, sparse.csr_matrix((len(self.codes),) * 2))
        return sparse.diags(mass * self.defects + (electric / 3) * self.three_casimir,
                            format="csr") + hopping * (left + left.T)


def build_sector(sites, k, hopping_weight=raising_weight):
    codes = patterns(sites, k)
    dim = len(codes)
    radix = k + 1
    heights = np.zeros((dim, 3), dtype=np.int16)
    defects = np.zeros(dim, dtype=np.int16)
    three_casimir = np.zeros(dim, dtype=np.int32)
    left_hops = []
    for x in range(sites):
        first = digits(codes, sites, x)
        defects += 3 - POPCOUNT[first] if x % 2 == 0 else POPCOUNT[first]
        if x < sites - 1:
            second = digits(codes, sites, x+1)
            packed = ((heights[:, 0].astype(np.int32) * radix + heights[:, 1]) * radix
                      + heights[:, 2]) * 64 + 8 * first + second
            unique, inverse = np.unique(packed, return_inverse=True)
            strengths = np.zeros((len(unique), 3))
            for entry, key in enumerate(unique.tolist()):
                key, second_digit = divmod(key, 8)
                key, first_digit = divmod(key, 8)
                key, h2 = divmod(key, radix)
                h0, h1 = divmod(key, radix)
                before = (h0, h1, h2)
                for c in range(3):
                    strengths[entry, c] = hopping_weight(x+1, before, first_digit, second_digit, c)
            rows, cols, values = [], [], []
            for c in range(3):
                weight = strengths[:, c][inverse]
                src = np.flatnonzero(weight).astype(np.int32)
                step = (1 << c) * 7 * (1 << (3 * (sites-x-2)))
                dest = np.searchsorted(codes, codes[src] + step).astype(np.int32)
                if not np.array_equal(codes[dest], codes[src] + step):
                    raise ArithmeticError("raising left the sector")
                rows.append(dest)
                cols.append(src)
                values.append(weight[src])
            left_hops.append(sparse.csr_matrix((np.concatenate(values),
                                                (np.concatenate(rows), np.concatenate(cols))),
                                               shape=(dim, dim)))
        heights += BITS[first]
        p, q = heights[:, 0] - heights[:, 1], heights[:, 1] - heights[:, 2]
        three_casimir += p*p + p*q + q*q + 3*p + 3*q
    return Sector(sites, k, codes, defects, three_casimir, left_hops)


def free_floor(sites, baryon, staggered_mass, hopping):
    """Exact minimum of staggered_mass * defects + hopping, with the electric term removed."""
    momenta = np.arange(1, sites//2+1) * np.pi / (sites+1)
    positive = np.sqrt(staggered_mass**2 + (2*hopping*np.cos(momenta))**2)
    neutral = 3 * (sites//2 * staggered_mass - positive.sum())
    return neutral + 3 * positive[::-1][:abs(baryon)].sum()
