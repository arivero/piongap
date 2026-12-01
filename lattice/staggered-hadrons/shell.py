"""Low electric/mass configurations and every state reachable from them by one hop."""

from functools import lru_cache
from math import isqrt, sqrt

import numpy as np
from scipy import sparse

from gauss_chain import raising_square


INCREMENTS = [tuple((digit >> c) & 1 for c in range(3)) for digit in range(8)]


@lru_cache(maxsize=None)
def next_shapes(heights):
    choices = []
    for digit, bits in enumerate(INCREMENTS):
        a, b, c = (i+j for i, j in zip(heights, bits))
        if a >= b >= c:
            p, q = a-b, b-c
            choices.append((digit, (a, b, c), p*p+p*q+q*q+3*p+3*q))
    return choices


def low_patterns(sites, k, cap):
    """Enumerate all paths with 3*H0 <= cap at m=2, K=1, with exact integer pruning."""
    codes, energy = [], []
    def visit(x, heights, cost, code):
        left = sites-x
        if heights[0] > k or k-heights[2] > left:
            return
        even_left = left//2  # sites is even. For odd x the last extra site is odd.
        if cost + 6*abs(3*k - sum(heights) - 3*even_left) > cap:
            return
        if x == sites:
            codes.append(code)
            energy.append(cost)
            return
        for digit, after, casimir in next_shapes(heights):
            defects = digit.bit_count() if x % 2 else 3-digit.bit_count()
            next_cost = cost + 6*defects + casimir
            if next_cost <= cap:
                visit(x+1, after, next_cost, 8*code+digit)
    visit(0, (0, 0, 0), 0, 0)
    return codes, energy


@lru_cache(maxsize=None)
def local_moves(cut, before, first, second, fixed_scale):
    moves = []
    def append(bit, first_digit, second_digit, column):
        num, den = raising_square(cut, before, first_digit, second_digit, column)
        if num:
            weight = (sqrt(num/den) if fixed_scale is None else
                      isqrt((num*fixed_scale**2)//(16*den)))
            moves.append((bit, weight))
    for c in range(3):
        bit = 1 << c
        if not first & bit and second & bit:
            append(bit, first, second, c)
        elif first & bit and not second & bit:
            lower = first-bit
            heights = tuple(h+i for h, i in zip(before, INCREMENTS[lower]))
            if heights[0] >= heights[1] >= heights[2]:
                append(-bit, lower, second+bit, c)
    return moves


def core_blocks(sites, baryon, cap, fixed_scale=None):
    codes, diagonal = low_patterns(sites, sites//2+baryon, cap)
    index = {code: j for j, code in enumerate(codes)}
    outside = {}
    ar, ac, av, br, bc, bv = [], [], [], [], [], []
    for j, code in enumerate(codes):
        heights = (0, 0, 0)
        for x in range(sites-1):
            shift = 3*(sites-x-2)
            second = (code >> shift) & 7
            first = (code >> (shift+3)) & 7
            for delta, strength in local_moves(x+1, heights, first, second, fixed_scale):
                other = code + (7*delta << shift)
                if other in index:
                    if j < index[other]:
                        ar.append(index[other])
                        ac.append(j)
                        av.append(strength)
                else:
                    br.append(outside.setdefault(other, len(outside)))
                    bc.append(j)
                    bv.append(strength)
            heights = tuple(h+i for h, i in zip(heights, INCREMENTS[first]))
    size = len(codes)
    dtype = float if fixed_scale is None else np.int64
    left = sparse.csr_matrix((av, (ar, ac)), shape=(size, size), dtype=dtype)
    coupling = sparse.csr_matrix((bv, (br, bc)), shape=(len(outside), size), dtype=dtype)
    energy = np.asarray(diagonal, dtype=np.int64)
    energy = energy/3 if fixed_scale is None else (fixed_scale*energy)//3
    return energy, left + left.T, coupling


def exterior_floor(sites, baryon, cap, hopping):
    """Diagonal comparison with the free staggered sea, using concavity of sqrt."""
    cutoff = (cap+1)/3
    bounds = []
    for j in range(101):
        eta = j/100
        u = 2*eta
        floor = (3*sites/2)*(u-sqrt(u*u + 2*hopping**2*(sites-1)/sites)) + 3*abs(baryon)*u
        bounds.append((1-eta)*cutoff + floor)
    return max(bounds)
