"""Two-stage certified bands on the fixed-coupling chain (m=2, K=1, |t|=1/4).

The one-stage certificate in certified_bands.py compares a dense core with a global floor
on everything else.  Its Schur term loses accuracy with the volume and returns "undecided"
at 26 sites.  Here the same integer verifiers are combined in two stages, as in
twelve_site_schur.py, and every large object stays sparse.

Work in the basis where conjugation by the parity of the odd-sublattice occupation makes
all hopping entries nonpositive.  R is the retained set 3 H0 <= cap, B its one-hop coupling
to the discarded paths and FAR the floor of H on the discarded paths (certified_bands.exterior).

(L) Lower matrix.  For every threshold z' <= z < FAR,
        N_neg(H - z') <= N_neg(M(z) - z'),
    M(z) = H_R - rounding - diag(U'(U 1))/(FAR - z), with U >= |B| entrywise.
    This is the Schur complement on the discarded paths, (C - z')^{-1} <= 1/(FAR - z), and
    the row-sum inequality B'B <= diag(U'(U 1)).
(P) Collatz–Wielandt.  A symmetric matrix with nonpositive off-diagonal entries and an
    integer vector q > 0 satisfy lambda_min >= min_i (M q)_i / q_i.  The retained matrix is
    reducible, so q is proposed from (M - z0)^{-1} 1 and the ratios are evaluated exactly.
(V) Variational.  For integer columns X supported on R and an operator upper bound A of the
    compression of H, an exact LDL test of tau X'X - X'A X > 0 proves lambda_n(H) < tau.
(I) Inertia of M(z) - z by refinement_count.schur_inertia.

Floating point proposes vectors.  Every inequality is checked in integers or rationals.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, eigsh

import certified_bands as cb
from certified_bands import GRID
from refinement_count import schur_inertia
from shell import core_blocks
from twelve_site_frame import checked, positive


CUTOFF = F(37, 5)
XGRID = 2**24
LIMB = 17
# Three times the bare energy of the Schur coordinates: vacuum and one-link mesons (16),
# three-link mesons (24), local and nearest split baryons (26).
ONE_LINK, THREE_LINK, SPLIT_BARYON = 16, 24, 26


def dyadic(value, up, bits):
    scaled = value*2**bits
    n = -((-scaled.numerator)//scaled.denominator) if up else scaled.numerator//scaled.denominator
    return F(n, 2**bits)


@lru_cache(maxsize=None)
def blocks(sites, baryon, cap):
    energy, hops, coupling = core_blocks(sites, baryon, cap, fixed_scale=GRID)
    hops = hops.tocsr().astype(np.int64)
    upper = coupling.tocsr().astype(np.int64)
    checked((hops.data > 0).all() and (upper.data > 0).all(), "positive hopping entries")
    upper.data += 1                       # entrywise upper bound of |B| on the grid
    rows = np.asarray(upper.sum(axis=1)).ravel().astype(np.int64)
    checked(int(rows.max())*int(upper.sum(axis=0).max()) < 2**61, "exterior penalty range")
    far = cb.exterior(sites, baryon, cap)
    far = F((far.numerator*64)//far.denominator, 64)
    degree = int(np.diff(hops.indptr).max())
    return energy.astype(np.int64), hops, degree, far, upper.T @ rows


def lower_matrix(sites, baryon, cap, shift):
    """Statement (L).  The grid loses at most 1 + degree units on the diagonal."""
    energy, hops, degree, far, weight = blocks(sites, baryon, cap)
    gap = (far-shift)*GRID
    checked(gap > 0 and gap.denominator == 1, "the far floor does not clear the threshold")
    penalty = (weight + int(gap) - 1)//int(gap)
    diagonal = energy - (1+degree) - penalty
    return (sparse.diags(diagonal, format="csr", dtype=np.int64) - hops).tocsr(), energy


def low_modes(matrix, k):
    size = matrix.shape[0]
    start = np.abs(np.random.default_rng(7).standard_normal(size))
    values, vectors = eigsh(matrix.astype(float)/GRID, k=k, which="SA", tol=1e-13,
                            ncv=min(size-1, max(4*k, 40)), v0=start)
    order = np.argsort(values)
    return values[order], vectors[:, order]


def exact_products(x, y):
    """Exact X'Y for |X| < 2^25 and arbitrary int64 Y, by 17-bit limbs of Y."""
    checked(int(abs(x).max()) < 2**25, "trial vector grid")
    column_mass = float(np.abs(x).sum(axis=0).max())
    total = np.zeros((x.shape[1], y.shape[1]), dtype=object)
    rest = y.copy()
    for k in range(4):
        limb = rest & (2**LIMB-1) if k < 3 else rest
        rest = rest >> LIMB
        checked(column_mass*max(int(abs(limb).max()), 1) < 2**62, "limb product range")
        total += (x.T @ limb).astype(object)*2**(LIMB*k)
    return total


def perron_floor(matrix, value, vector, eps=2.0**-17):
    """Statement (P), in grid units."""
    a = matrix.astype(float)/GRID
    size = a.shape[0]
    v = np.abs(vector)/np.linalg.norm(vector)
    z0 = value-eps
    ones = np.ones(size)
    c = float(v @ ones)

    def deflated(x):
        x = x - v*(v @ x)
        y = a @ x - z0*x
        return y - v*(v @ y)

    u, info = cg(LinearOperator((size, size), matvec=deflated), ones - c*v,
                 rtol=1e-13, maxiter=5000)
    checked(info == 0, "comparison solve")
    w = (c/eps)*v + u
    checked(w.min() > 0, "strictly positive comparison vector")
    q = np.maximum(1, np.rint(w*(2.0**52/w.max()))).astype(np.int64)
    hi, lo = q >> 27, q & (2**27-1)
    bound = int(abs(matrix).sum(axis=1).max())
    checked(bound*max(int(hi.max()), int(lo.max())) < 2**62, "comparison product range")
    mq = (matrix @ hi).astype(object)*2**27 + (matrix @ lo).astype(object)
    return F(int(((mq*2**20)//q.astype(object)).min()), 2**20)


def sector_floor(sites, baryon, cap, threshold):
    """Lower bound for the lowest level of a sector, from (L) at `threshold` and (P)."""
    m, _ = lower_matrix(sites, baryon, cap, threshold)
    value, vector = low_modes(m, 1)
    return min(perron_floor(m, float(value[0]), vector[:, 0])/GRID, threshold)


def vacuum_upper(sites, cap):
    """Rayleigh quotient of q >= 0.  Entrywise, q'Hq <= q'(diagonal + 1 - hops) q."""
    energy, hops, _, _, _ = blocks(sites, 0, cap)
    a = (sparse.diags(energy+1, format="csr", dtype=np.int64) - hops).tocsr()
    _, vector = low_modes(a, 1)
    q = np.rint(np.abs(vector[:, [0]])*XGRID).astype(np.int64)
    checked(int(abs(a).sum(axis=1).max())*int(q.max()) < 2**62, "vacuum product range")
    return F(int(exact_products(q, a @ q)[0, 0]), int(exact_products(q, q)[0, 0])*GRID)


def trial_forms(sites, baryon, cap, columns):
    """Ritz proposals with their exact Gram and energy forms, for statement (V)."""
    energy, hops, degree, _, _ = blocks(sites, baryon, cap)
    a = (sparse.diags(energy+1+degree, format="csr", dtype=np.int64) - hops).tocsr()
    values, vectors = low_modes(a, columns)
    x = np.rint(vectors*XGRID).astype(np.int64)
    checked(int(abs(a).sum(axis=1).max())*int(abs(x).max()) < 2**62, "trial product range")
    return values, exact_products(x, x), exact_products(x, a @ x)


def levels_below(forms, tau, n):
    """Statement (V): the n-th level of the sector lies strictly below tau."""
    _, gram, energy = forms
    g = np.array([[F(int(v)) for v in row[:n]] for row in gram[:n]], dtype=object)
    e = np.array([[F(int(v), GRID) for v in row[:n]] for row in energy[:n]], dtype=object)
    positive(tau*g - (e+e.T)/2)


def count_below(sites, baryon, cap, shift, inner):
    """Statements (L) and (I): at most this many levels of the sector lie below shift."""
    m, energy = lower_matrix(sites, baryon, cap, shift)
    core = energy <= (inner*GRID)//3
    shell = np.ones(np.count_nonzero(~core), dtype=bool)
    return schur_inertia(m, int(shift*GRID), F(0), core, shell)


def run(sites, cap):
    start = time.time()
    half = sites//2
    neutral = trial_forms(sites, 0, cap, sites+1)
    e0_hi = dyadic(vacuum_upper(sites, cap), True, 20)
    e0_lo = dyadic(sector_floor(sites, 0, cap, F(0)), False, 20)
    checked(e0_lo <= e0_hi < 0, "vacuum enclosure")

    # The vacuum and N-1 one-link mesons lie in the window. No further neutral level does.
    levels_below(neutral, e0_lo+CUTOFF, sites)
    shift = dyadic(e0_hi+CUTOFF, True, 6)
    count, window = count_below(sites, 0, cap, shift, THREE_LINK)
    checked(count == sites, f"neutral window is undecided: {sites}..{count}")

    # First neutral excitation: (V) with two columns from above, one negative direction below.
    e1_hi = dyadic(F(float(neutral[0][1])).limit_denominator(2**40)+F(1, 2**14), True, 14)
    levels_below(neutral, e1_hi, 2)
    z, e1_lo, first = e1_hi, None, None
    for _ in range(8):
        m, _ = lower_matrix(sites, 0, cap, z)
        ritz, _ = low_modes(m, 2)
        proposal = dyadic(F(float(ritz[1])).limit_denominator(2**40)-F(1, 2**11), False, 11)
        z = min(z-F(1, 2**11), proposal)
        try:
            one, first = count_below(sites, 0, cap, z, ONE_LINK)
        except ArithmeticError:
            continue
        if one == 1:
            e1_lo = z
            break
    checked(e1_lo is not None, "the first neutral excitation is not enclosed")

    # Baryon number one. The opposite charge has the same spectrum.
    charged = trial_forms(sites, 1, cap, half+1)
    levels_below(charged, e0_lo+CUTOFF, half)
    count, baryons = count_below(sites, 1, cap, shift, SPLIT_BARYON)
    checked(count == half, f"baryon window is undecided: {half}..{count}")
    b_lo = dyadic(sector_floor(sites, 1, cap, shift), False, 20)
    b_hi = dyadic(F(int(charged[2][0, 0]), int(charged[1][0, 0])*GRID), True, 20)

    other = 12-F(3*(sites-1), 64)
    checked(other > e0_hi+CUTOFF, "a higher-charge sector enters the window")
    gap_lo = min(e1_lo, b_lo, other)-e0_hi
    gap_hi = min(e1_hi, b_hi)-e0_lo
    retained = [int(blocks(sites, b, cap)[0].shape[0]) for b in (0, 1)]
    far = [str(blocks(sites, b, cap)[3]) for b in (0, 1)]
    blocks.cache_clear()
    return {"sites": sites, "retained_bare_energy_cap": str(F(cap, 3)),
            "retained_states": retained, "far_floor": far,
            "vacuum": [cb.outward(e0_lo, False), cb.outward(e0_hi, True)],
            "window_shift": str(shift),
            "bands": [{"cutoff": float(CUTOFF), "neutral": sites-1, "per_abs_one_sign": half,
                       "total_excited": sites-1+2*half}],
            "first_neutral_absolute": [float(e1_lo), float(e1_hi)],
            "first_baryon_absolute": [cb.outward(b_lo, False), cb.outward(b_hi, True)],
            "abs_B_at_least_two_floor": float(other),
            "global_gap": [cb.outward(gap_lo, False), cb.outward(gap_hi, True)],
            "neutral_window_inertia": window, "first_neutral_inertia": first,
            "baryon_window_inertia": baryons, "seconds": round(time.time()-start, 1)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sites", type=int, nargs="+", default=[24, 26, 28, 32])
    parser.add_argument("--cap", type=int, default=64,
                        help="three times the retained bare energy; raise it with the volume")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    environment = {"python": platform.python_version(), "numpy": np.__version__,
                   "scipy": scipy.__version__}
    rows = []
    for n in args.sites:
        rows.append(run(n, args.cap))
        args.output.write_text(json.dumps({"environment": environment, "rows": rows},
                                          indent=2)+"\n")
        row = rows[-1]
        print(f"{n} sites: {row['bands'][0]['total_excited']} excitations below 7.4, "
              f"gap in {row['global_gap']}, {row['seconds']} s", flush=True)
