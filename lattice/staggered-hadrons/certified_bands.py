"""Verify all-sector spectral counts against a Schur bound using dyadic integer witnesses."""

import argparse
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from gauss_chain import dimension
from shell import core_blocks


GRID = 2**20
VECTOR_GRID = 2**25
SWITCH = F(11)
HEAT_GRID = 2**256


def exterior(sites, b, cap):
    results = []
    for j in range(33):
        eta = F(j, 32)
        u = 2*eta
        square = u*u+F(sites-1, 8*sites)
        scale = 10**8
        root_above = F(1+isqrt(square.numerator*scale**2//square.denominator), scale)
        floor = F(3*sites, 2)*(u-root_above)+3*abs(b)*u
        results.append((1-eta)*F(cap+1, 3)+floor)
    return F(int(1000*max(results)), 1000)


def max_norm(matrix):
    """Upper bound on the spectral norm by the larger absolute row or column sum."""
    whole = abs(matrix)
    largest = max(np.asarray(whole.sum(axis=axis)).max(initial=0) for axis in (0, 1))
    if largest >= 2**52:
        raise ArithmeticError("the absolute integer sums exceed the verification range")
    return int(largest)


def degree(matrix):
    return max(int(np.diff(matrix.tocsr().indptr).max(initial=0)),
               int(np.diff(matrix.tocsc().indptr).max(initial=0)))


def verify_eigenvalues(integer_matrix, entry_error):
    """The candidate vectors are rounded to integers. Their Gram and residual products are exact."""
    values, vectors = linalg.eigh(integer_matrix.toarray()/GRID, driver="evd")
    x = np.rint(vectors*VECTOR_GRID)
    lam = np.rint(values*GRID).astype(np.int64)
    # Nonnegative sums below 2^52 are exact on binary64 in this calculation.
    # Cauchy then bounds every partial sum of every column Gram product.
    column_squares = np.einsum("ij,ij->j", x, x)
    if max(column_squares) >= 2**52:
        raise ArithmeticError("insufficient exact integer range for the Gram witness")
    gram = x.T @ x
    gram.flat[::len(lam)+1] -= VECTOR_GRID**2
    gram_error = F(max_norm(gram), VECTOR_GRID**2)
    if gram_error >= 1:
        raise ArithmeticError("the dyadic eigenvector witness is singular")
    h_norm = max_norm(integer_matrix)
    lambda_norm = int(abs(lam).max())
    if (h_norm+lambda_norm)*int(np.abs(x).max()) >= 2**52:
        raise ArithmeticError("insufficient exact integer range for the residual witness")
    residual = integer_matrix @ x - x*lam
    residual_error = F(max_norm(residual), GRID*VECTOR_GRID)
    # For the polar isometry U, ||X-U|| <= ||X*X-I|| for normalized X.
    radius = entry_error+residual_error+F(h_norm+lambda_norm, GRID)*gram_error
    mid = [F(int(value), GRID) for value in lam]
    return [v-radius for v in mid], [v+radius for v in mid], radius


def bounds(sites, b, cap, switch, target):
    diagonal, left_right, coupling = core_blocks(sites, b, cap, fixed_scale=GRID)
    a = left_right+sparse.diags(diagonal, dtype=np.int64, format="csr")
    a_error = F(1+degree(left_right), GRID)
    _, upper, upper_error = verify_eigenvalues(a, a_error)
    if switch is None:
        switch = F(-((-1000*upper[0])//1), 1000)+target+F(1, 20)
    beta = exterior(sites, b, cap)
    gap = beta-switch
    if gap <= 0:
        raise ValueError("the chosen core cannot control the desired energy window")
    coupling_norm = max_norm(coupling)
    if coupling_norm**2 >= 2**62:
        raise ArithmeticError("insufficient integer range for the shell square")
    star = (coupling.T @ coupling).tocsr()
    if int(star.data.max(initial=0))*gap.denominator >= 2**62:
        raise ArithmeticError("insufficient integer range for the Schur division")
    error_b = F(degree(coupling), GRID)
    schur_error = a_error+F(degree(star), GRID)+(2*F(coupling_norm, GRID)+error_b)*error_b/gap
    star.data = (star.data*gap.denominator)//(GRID*gap.numerator)
    lower, _, lower_error = verify_eigenvalues(a-star, schur_error)
    return [min(switch, x) for x in lower], upper, {
        "core_states": len(diagonal), "one_hop_exterior_states": coupling.shape[0],
        "exterior_floor": float(beta), "exterior_floor_milli": int(1000*beta),
        "lower_matrix_radius": float(lower_error),
        "upper_matrix_radius": float(upper_error)}, switch


def outward(value, up, digits=6):
    scale = 10**digits
    integer = -((-value*scale)//1) if up else (value*scale)//1
    return float(F(integer, scale))


def exp_minus(x, up):
    """Outward dyadic numerator for exp(-x), from elementary binomial inequalities."""
    if not 0 <= x < 2**32:
        raise ArithmeticError("the heat exponent is outside the verified interval")
    y = x/2**32
    initial = F(1, 1+y) if up else 1-y
    value = -((-HEAT_GRID*initial)//1) if up else (HEAT_GRID*initial)//1
    for _ in range(32):
        square = value*value
        value = -((-square)//HEAT_GRID) if up else square//HEAT_GRID
    return value


def heat_interval(sites, blocks, ground_lo, ground_hi, time):
    low, high = 0, 0
    for b, (energies_lo, energies_hi, report) in enumerate(blocks):
        mult = 1 if b == 0 else 2
        start = int(b == 0)
        low += mult*sum(exp_minus(time*(e-ground_lo), False) for e in energies_hi[start:])
        high += mult*sum(exp_minus(time*(e-ground_hi), True) for e in energies_lo[start:])
        outside = dimension(sites, sites//2+b)-len(energies_lo)
        beta = F(report["exterior_floor_milli"], 1000)
        high += mult*outside*exp_minus(time*(beta-ground_hi), True)
    for b in range(2, sites//2+1):
        lower = 6*b-F(3*(sites-1), 64)
        high += 2*dimension(sites, sites//2+b)*exp_minus(time*(lower-ground_hi), True)
    # Each endpoint is an exact dyadic number with the common denominator 2^256.
    return {"time": time, "lower_numerator": str(low), "upper_numerator": str(high)}


def run(sites, cap, charged_cap=None, relative_switch=False, narrow=False, heat=False):
    charged_cap = cap if charged_cap is None else charged_cap
    cutoffs = (F(37, 5),) if narrow else (F(37, 5), SWITCH)
    target = max(cutoffs)
    neutral = bounds(sites, 0, cap, None if relative_switch else target, target)
    switch = neutral[-1]
    blocks = [neutral[:3], bounds(sites, 1, charged_cap, switch, target)[:3]]
    lo, hi, _ = blocks[0]
    ground_lo, ground_hi = lo[0], hi[0]
    other_charges = 12-F(3*(sites-1), 64)
    if other_charges <= ground_hi+target:
        raise ArithmeticError("a higher-charge sector still enters the requested count")
    data = {"sites": sites, "bare_energy_cap": str(F(cap, 3)),
            "charged_bare_energy_cap": str(F(charged_cap, 3)),
            "schur_energy": float(switch),
            "physical_dimension": sum(dimension(sites, k) for k in range(sites+1)),
            "vacuum": [outward(ground_lo, False), outward(ground_hi, True)],
            "abs_B_at_least_two_floor": float(other_charges),
            "matrix_bounds": [row[2] for row in blocks], "bands": []}
    first_lo = min(lo[1], blocks[1][0][0], other_charges)
    first_hi = min(hi[1], blocks[1][1][0])
    data["global_gap"] = [outward(first_lo-ground_hi, False), outward(first_hi-ground_lo, True)]
    if heat:
        data["excited_heat_dyadic_256"] = [heat_interval(sites, blocks, ground_lo, ground_hi, s) for s in (2, 4, 6)]
    for cutoff in cutoffs:
        upper_edge, lower_edge = [], [other_charges]
        counts = []
        for b, (low, high, _) in enumerate(blocks):
            n_min = sum(e < ground_lo+cutoff for e in high)
            n_max = sum(e <= ground_hi+cutoff for e in low)
            if n_min != n_max:
                raise ArithmeticError(f"window {cutoff} in B={b} is undecided: {n_min}..{n_max}")
            counts.append(n_min-int(b == 0))
            if n_min:
                upper_edge.append(high[n_min-1])
            if n_min < len(low):
                lower_edge.append(low[n_min])
            else:
                lower_edge.append(switch)
        data["bands"].append({"cutoff": float(cutoff), "neutral": counts[0],
                              "per_abs_one_sign": counts[1], "total_excited": counts[0]+2*counts[1],
                              "last_low_at_most": outward(max(upper_edge)-ground_lo, True),
                              "next_at_least": outward(min(lower_edge)-ground_hi, False)})
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", default=[2, 4, 6, 8, 10, 12])
    parser.add_argument("--cap", type=int, default=54, help="three times the retained bare energy")
    parser.add_argument("--charged-cap", type=int, help="use a larger core in the charged sector")
    parser.add_argument("--relative-switch", action="store_true", help="use the vacuum enclosure to tighten the Schur comparison")
    parser.add_argument("--narrow", action="store_true", help="verify only the one-meson and local-baryon band")
    parser.add_argument("--heat", action="store_true", help="also bound the vacuum-subtracted physical heat trace")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = []
    for n in args.sites:
        results.append(run(n, args.cap, args.charged_cap, args.relative_switch, args.narrow, args.heat))
        args.output.write_text(json.dumps(results, indent=2)+"\n")
