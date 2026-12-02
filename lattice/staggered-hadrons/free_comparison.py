"""Upper neutral band count via a 37-dimensional free-fermion comparison at twelve sites."""

import argparse
import json
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy import linalg
from scipy.sparse.linalg import eigsh
from sympy import Matrix

from twelve_site_count import GRID, core


MU = Fraction(943, 250)
SWITCH = Fraction(3504, 1000)
DELTA = MU - SWITCH
SITES = 12
HALF = 6
# Each matrix entry has the absolute allowance established in the paper.
ENTRY_ERROR = Fraction(1, 10**6)


def tight_vacuum():
    matrix, eps = core(210)
    _, v = eigsh(matrix / GRID, k=1, which="SA", v0=np.ones(matrix.shape[0]), tol=1e-9)
    x = np.rint(v[:, 0] * 2**18).astype(np.int64)
    norm = int(np.sum(x*x))
    if (int(abs(matrix).sum(axis=1).max()) + eps) * norm >= 2**63:
        raise ArithmeticError("vacuum witness exceeds the integer range")
    upper = Fraction(int(x @ (matrix @ x)) + eps * norm, GRID * norm)
    if upper + Fraction(37, 5) >= SWITCH:
        raise ArithmeticError("the comparison threshold needs a tighter vacuum")
    return upper


def midpoint(interval):
    value = float(interval.a)
    if not abs(interval - iv.mpf(value)) < iv.mpf(2)**-46:
        raise ArithmeticError("one-body interval too wide")
    return value


def free_data():
    iv.dps = 45
    orbitals = np.zeros((SITES, SITES))
    energies = []
    for j in range(1, HALF + 1):
        theta = j * iv.pi / 13
        k = iv.mpf(3) / 2 * iv.cos(theta)
        e = iv.sqrt(4 + k*k)
        energies.append(e)
        c = iv.sqrt((e + 2)/(2*e))
        s = k/(2*e*c)
        for x in range(SITES):
            wave = 2/iv.sqrt(13) * iv.sin((x + 1)*theta)
            orbitals[x, j-1] = midpoint(wave * (c if x % 2 == 0 else -s))
            orbitals[x, HALF+j-1] = midpoint(wave * (s if x % 2 == 0 else c))
    sea = 36 - 3*sum(energies)
    mu = iv.mpf(MU.numerator) / MU.denominator
    if not sea + 4*energies[-1] > mu:
        raise ArithmeticError("free two-pair floor is below the switch")
    one_pair = [sea + h + p for h in energies for p in energies]
    diagonal = [midpoint(1/(mu-e)) for e in [sea, *one_pair]]
    occ = np.array(list(combinations(range(SITES), HALF)))
    basis = [list(range(HALF))]
    for hole, part in product(range(HALF), repeat=2):
        cols = list(range(HALF))
        cols[hole] = HALF+part
        basis.append(cols)
    # Laplace recurrence; each determinant is a sum of 6! signed sixfold products.
    blocks = orbitals[occ][:,:,basis].transpose(0, 2, 1, 3)
    minors = {(): np.ones(blocks.shape[:2])}
    for size in range(1, HALF+1):
        level = {}
        for combo in combinations(range(HALF), size):
            value = np.zeros(blocks.shape[:2])
            for k, col in enumerate(combo):
                term = blocks[:,:,size-1,col] * minors[combo[:k]+combo[k+1:]]
                value += term if (size-1-k) % 2 == 0 else -term
            level[combo] = value
        minors = level
    return occ, minors[tuple(range(HALF))], np.array(diagonal)


def singlets(data, i, j, k):
    sea, ex = data[:,0], data[:,1:]
    rows = np.empty((len(j), 37))
    rows[:,0] = sea[i] * sea[j] * sea[k]
    rows[:,1:] = (sea[i]*sea[j,None]*ex[k] + sea[i]*sea[k,None]*ex[j]
                  + (sea[j]*sea[k])[:,None]*ex[i]) / np.sqrt(3.)
    return rows


def cartan_loss(occ, data, first_limit, second_limit):
    # The loss from the constant 1/delta is positive. Each unordered triple is
    # either included with its exact colour multiplicity or contributes zero.
    order = np.argsort(-abs(data[:,0]), kind="stable")
    data = data[order]
    counts = np.cumsum(np.eye(SITES,dtype=np.int64)[occ[order]].sum(axis=1),axis=1)[:,:-1]
    js, ks = np.triu_indices(len(occ))
    loss = np.zeros((37,37))
    for i in range(first_limit):
        mask = (js >= i) & (js < second_limit)
        j, k = js[mask], ks[mask]
        rows = singlets(data, i, j, k)
        square = ((counts[i]-counts[j])**2 + (counts[i]-counts[k])**2
                  + (counts[j]-counts[k])**2).sum(axis=1)
        # 4 times the sum of the two squared Cartan charges, multiplied by K=1/3.
        weight = float(1/DELTA) - 1/(float(DELTA) + (2./9)*square)
        mult = np.where(j == k, np.where(i == j, 1, 3), np.where(i == j, 3, 6))
        loss += rows.T @ ((weight*mult)[:,None]*rows)
    return loss


def colour_block(sites, occupancies, index, data):
    static = set(range(0,SITES,2)) - set(sites)
    choices = [list(combinations(range(3), n)) for n in occupancies]
    codes, rows = [], []
    for pattern in product(*choices):
        sets = [sorted(static | {site for site, colours in zip(sites, pattern) if c in colours})
                for c in range(3)]
        if any(len(z) != HALF for z in sets):
            continue
        codes.append(sum(1 << (SITES*c+x) for c in range(3) for x in sets[c]))
        i,j,k = [index[tuple(z)] for z in sets]
        rows.append(singlets(data, i, np.array([j]), np.array([k]))[0])

    dim = len(codes)
    e18 = np.zeros((dim,dim), dtype=np.int64)
    cart18 = np.zeros(dim, dtype=np.int64)
    for cut, length in zip(sites[:-1], np.diff(sites)):
        counts = np.array([[(code >> (SITES*c) & (2**(cut+1)-1)).bit_count()
                            for c in range(3)] for code in codes])
        square = 3*(counts**2).sum(axis=1) - counts.sum(axis=1)**2
        e18 += np.diag(length*square)
        cart18 += length*4*square
        for c,d in permutations(range(3),2):
            moves = {}
            for j, code in enumerate(codes):
                for site in sites:
                    if site > cut:
                        break
                    ci, di = 1 << (SITES*c+site), 1 << (SITES*d+site)
                    if not (code & di) or code & ci:
                        continue
                    between = (max(ci,di)-1) ^ (2*min(ci,di)-1)
                    key = code ^ ci ^ di
                    moves.setdefault(key, np.zeros(dim, dtype=np.int64))[j] = (-1)**((code & between).bit_count())
            if moves:
                block = np.array(list(moves.values()))
                e18 += 3*length*(block.T @ block)
    # Invert the small Casimir block exactly over Q before rounding its entries.
    den = 18 * DELTA.denominator
    mat = DELTA.denominator*e18 + 18*DELTA.numerator*np.eye(dim,dtype=np.int64)
    inverse = np.array(den * Matrix(mat).inv(), dtype=float)
    diagonal = 1/(float(DELTA) + cart18 / 18.)
    f = np.array(rows)
    return f.T @ (diagonal[:,None]*f - inverse @ f)


def certify():
    ground = tight_vacuum()
    occ, data, diagonal = free_data()
    first_limit, second_limit = 120, 240
    loss = cartan_loss(occ, data, first_limit, second_limit)
    index = {tuple(z): j for j,z in enumerate(occ)}
    correction = np.zeros_like(loss)
    for holes in combinations(range(0,SITES,2),2):
        for parts in combinations(range(1,SITES,2),2):
            sites = sorted(holes + parts)
            occupations = [2 if x in holes else 1 for x in sites]
            correction += colour_block(sites, occupations, index, data)
    comparison = np.diag(diagonal - float(1/DELTA)) + loss + correction
    comparison = (comparison + comparison.T)/2
    _, vec = linalg.eigh(comparison)
    grid = 2**36
    units = np.rint(comparison * grid).astype(np.int64).astype(object)
    # Weyl bound for 37 by 37 entry errors and final quantization.
    radius = 37 * (int(ENTRY_ERROR*grid)+2)
    units -= radius * np.eye(37, dtype=np.int64).astype(object)
    x = np.rint(vec[:,-9:] * 2**16).astype(np.int64).astype(object)
    gram = x.T @ units @ x
    margin = min(row[i]-sum(abs(v) for j,v in enumerate(row) if j!=i) for i,row in enumerate(gram))
    if margin <= 0:
        raise ArithmeticError("nine positive directions could not be certified")
    return {"sites": 12, "cell_length": 8, "sector": "B=0", "excitation_cutoff": "37/5",
            "vacuum_upper": str(ground), "absolute_switch": str(SWITCH), "free_floor_switch": str(MU),
            "free_low_dimension": 37, "first_colour_limit": first_limit, "second_colour_limit": second_limit,
            "third_colour_limit": len(occ), "exact_colour_blocks": 225, "entry_allowance": str(ENTRY_ERROR),
            "positive_directions": 9, "integer_diagonal_dominance_margin": int(margin),
            "neutral_excitation_count_upper": 27}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(certify(), indent=2)+"\n")
