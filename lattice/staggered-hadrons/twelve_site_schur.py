"""Upper bound the neutral count at twelve sites by two Schur comparisons."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from refinement_count import GRID, CUTOFF, schur_inertia
from twelve_site_angles import core_hamiltonian
from twelve_site_count import certify as variational_count, core_patterns


CAP = 270  # Retain exactly the configurations with 9 H_diag <= 270.
SHIFT = Fraction(225, 64)
FAR_FLOOR = 12


def lower_matrix():
    # Keep (1-eta) H_diag outside the core and bound the remaining free sea.
    # Dropping the remaining nonnegative electric term and using concavity
    # gives C >= (1-eta)(cap+1)/9 + 18 (2 eta - sqrt(4 eta^2 + 33/32)).
    eta = Fraction(1, 12)
    root_bound = 2*eta + ((1-eta)*Fraction(CAP+1, 9) - FAR_FLOOR)/18
    if root_bound <= 0 or root_bound**2 <= 4*eta**2 + Fraction(33, 32):
        raise ArithmeticError("far exterior floor is too large")

    codes, units = map(np.asarray, core_patterns(CAP))
    h, coupling = core_hamiltonian(codes, units, grid=GRID)
    h.setdiag(0)
    h.eliminate_zeros()
    rounding = 1 + int(np.diff(h.indptr).max())
    # Change the sign of all hops by staggered occupation parity. A scalar
    # row-sum allowance then gives a matrix lower bound for the core.
    h.data *= -1
    h.setdiag(units*GRID//9 - rounding)

    # In absolute value each B_ij is at most the rounded-up value. By the
    # quadratic row-sum inequality B'B <= diag(U'(U 1)) for U >= |B|.
    coupling.data += 1
    max_row = int(coupling.sum(axis=1).max())
    max_col = int(coupling.sum(axis=0).max())
    gap_units = (FAR_FLOOR-SHIFT)*GRID
    if gap_units.denominator != 1 or max_row*max_col+gap_units >= 2**62:
        raise ArithmeticError("integer exterior penalty exceeds verification range")
    gap_units = int(gap_units)
    row_sums = np.asarray(coupling.sum(axis=1)).ravel()
    penalty = (coupling.T@row_sums + gap_units-1)//gap_units
    h.setdiag(h.diagonal()-penalty)
    return h, units, coupling.shape[0]


def certify():
    witness = variational_count()
    vacuum_upper = Fraction(witness["vacuum_trial_upper"])
    if vacuum_upper + CUTOFF >= SHIFT:
        raise ArithmeticError("comparison shift does not cover the physical window")
    h, units, one_hop_dimension = lower_matrix()
    core = units <= 82
    # The second Schur comparison uses the entire middle shell.
    shell = np.ones(np.count_nonzero(~core), dtype=bool)
    count, detail = schur_inertia(h, int(SHIFT*GRID), Fraction(0), core, shell)
    lower = witness["neutral_excitation_count_bounds"][0]
    if count-1 != lower:
        raise ArithmeticError(f"unresolved neutral excitation count {lower}..{count-1}")
    return {"sites": 12, "cell_length": 8, "cutoff": str(CUTOFF),
            "neutral_excited_count": lower, "absolute_comparison_shift": str(SHIFT),
            "vacuum_variational_upper": str(vacuum_upper), "diagonal_cap": str(Fraction(CAP, 9)),
            "outer_core_size": len(units), "one_hop_exterior_size": one_hop_dimension,
            "far_exterior_floor": FAR_FLOOR, **detail}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(certify(), indent=2)+"\n")
