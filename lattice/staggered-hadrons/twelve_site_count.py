"""Enclose the neutral count at N=12, L=8 and excitation cutoff 37/5 by min–max."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from shell import INCREMENTS, local_moves, next_shapes


GRID = 2**16
VECTOR_GRID = 2**16
SITES = 12
HALF = SITES // 2
CORE_CAP = 179  # Nine times the diagonal mass plus electric energy.
CUTOFF = Fraction(37, 5)


def core_patterns(cap=CORE_CAP):
    """Sorted interlacing paths with 9 H_diag = 18 defects + 3 sum C2 <= cap."""
    codes = []
    units = []

    def visit(x, heights, code, cost):
        left = SITES - x
        sea_occupancy_left = 3 * (left // 2)
        minimum_defects = abs(3 * HALF - sum(heights) - sea_occupancy_left)
        if heights[0] > HALF or HALF - heights[2] > left or cost + 18 * minimum_defects > cap:
            return
        if not left:
            codes.append(code)
            units.append(cost)
            return
        for digit, after, casimir in next_shapes(heights):
            defects = digit.bit_count() if x % 2 else 3 - digit.bit_count()
            visit(x + 1, after, 8 * code + digit, cost + 18 * defects + casimir)

    visit(0, (0, 0, 0), 0, 0)
    return codes, units


def core(cap=CORE_CAP):
    codes, units = core_patterns(cap)
    index = {code: j for j, code in enumerate(codes)}
    rows, cols, values = [], [], []
    for j, code in enumerate(codes):
        heights = (0, 0, 0)
        for x in range(SITES - 1):
            shift = 3 * (SITES - x - 2)
            first, second = (code >> (shift + 3)) & 7, (code >> shift) & 7
            # local_moves rounds (fixed_scale/4)*sqrt(num/den) down using isqrt.
            for delta, strength in local_moves(x + 1, heights, first, second, 3 * GRID):
                if delta > 0:
                    i = index.get(code + (7 * delta << shift))
                    if i is not None:
                        rows.append(i)
                        cols.append(j)
                        values.append(strength)
            heights = tuple(h + inc for h, inc in zip(heights, INCREMENTS[first]))
    left = sparse.csr_matrix((values, (rows, cols)), shape=(len(codes),) * 2, dtype=np.int64)
    diagonal = sparse.diags(np.array(units, dtype=np.int64) * GRID // 9,
                            format="csr", dtype=np.int64)
    hopping = left + left.T
    error_units = 1 + int(np.diff(hopping.indptr).max())
    return hopping + diagonal, error_units


def certify():
    matrix, error_units = core()
    rng = np.random.default_rng(42)
    _, vectors = eigsh(matrix / GRID, k=28, ncv=62, which="SA", tol=1e-10,
                       v0=rng.standard_normal(matrix.shape[0]))
    x = np.rint(vectors * VECTOR_GRID).astype(np.int64)
    # Check every integer dot product against the signed int64 limit.
    limit = 2**63 - 1
    largest = int(np.abs(x).max())
    if x.shape[0] * largest**2 > limit:
        raise ArithmeticError("column norm may overflow")
    max_sqnorm = int(np.sum(x * x, axis=0).max())
    norm_units = int(abs(matrix).sum(axis=1).max())
    if norm_units * largest > limit or (4 * GRID + norm_units + error_units) * max_sqnorm > limit:
        raise ArithmeticError("matrix product may overflow")

    # The compressed Hamiltonian is bounded above by (matrix + error_units I)/GRID.
    # A positive Gershgorin lower bound for X*(target - H)X proves full rank
    # and a strict variational upper bound for every eigenvalue in the trial span.
    gram = x.T @ x
    energy = x.T @ (matrix @ x)
    target_units = (2825 * GRID) // 1000
    defect = (target_units - error_units) * gram - energy
    # Sum small rows in Python, so the Gershgorin test itself has unrestricted range.
    diagonal_margins = [int(row[i]) - sum(abs(int(v)) for j, v in enumerate(row) if j != i)
                        for i, row in enumerate(defect)]
    if min(diagonal_margins) <= 0:
        raise ArithmeticError("upper witness for neutral level 27 is inconclusive")
    ground_upper = Fraction(int(energy[0, 0]), int(gram[0, 0]) * GRID) + Fraction(error_units, GRID)

    # Concavity, sum cos^2(j pi/13) = 11/4 over j=1..6.
    # E_free >= 18*(2-sqrt(161/32)); check the rational bound by squaring.
    ground_lower = Fraction(-438, 100)
    if (2 - ground_lower / 18)**2 <= Fraction(161, 32):
        raise ArithmeticError("free-ground lower bound failed")
    if Fraction(target_units, GRID) - ground_lower >= CUTOFF:
        raise ArithmeticError("level 27 is not strictly inside the vacuum-subtracted band")
    # At most 6*6 singlets with one particle-hole pair. The two-pair free floor is 8.
    if ground_upper + CUTOFF >= ground_lower + 8:
        raise ArithmeticError("the two-pair comparison leaves extra states")
    return {
        "sites": SITES, "cell_length": 8, "mass": 2, "electric": "1/3", "hopping": "3/4",
        "sector": "B=0", "excitation_cutoff": str(CUTOFF),
        "diagonal_cap": str(Fraction(CORE_CAP, 9)), "core_dimension": matrix.shape[0],
        "trial_dimension": x.shape[1], "hamiltonian_grid": GRID, "vector_grid": VECTOR_GRID,
        "hamiltonian_rounding_radius": str(Fraction(error_units, GRID)),
        "smallest_integer_gershgorin_margin": min(diagonal_margins),
        "lambda_27_upper": str(Fraction(target_units, GRID)),
        "vacuum_lower": str(ground_lower), "vacuum_trial_upper": str(ground_upper),
        "neutral_excitation_count_bounds": [27, 36],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(certify(), indent=2) + "\n")
