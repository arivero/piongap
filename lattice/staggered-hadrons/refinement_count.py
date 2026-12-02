"""Independent verified neutral counts at L=8, m=2, g=1 and cutoff 37/5.

The Schur matrix is small. A localized solve proposes its value, and integer
residuals control the omitted coordinates, including every state in the sector.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import cg, eigsh

from certified_bands import GRID, outward, verify_eigenvalues
from gauss_chain import build_sector, raising_square


YG = 2**25
CUTOFF = F(37, 5)


def sqrt_upper(q):
    """A rational upper bound on the nonnegative square root."""
    return F(isqrt((q.numerator << 72)//q.denominator) + 1, 2**36)


def square_sum(x):
    """Sum exact integer squares in batches small enough to preclude int64 overflow."""
    top = int(abs(x).max(initial=0))
    if top >= 2**31:
        raise ArithmeticError("the vector needs a coarser scale for the squared norm")
    size = max(1, 2**61//max(1, top**2))
    total = 0
    for i in range(0, len(x), size):
        block = x[i:i + size]
        total += int(block @ block)
    return total


def norm_square_up(x):
    # Round magnitudes up before accumulation. Exact zero entries stay zero.
    unit = 2**18
    return F(square_sum((abs(x)+unit-1)//unit)*unit**2, (GRID*YG)**2)


def matrix(n):
    @lru_cache(maxsize=None)
    def weight(cut, before, first, second, col):
        num, den = raising_square(cut, before, first, second, col)
        units = isqrt(num * (n * GRID)**2 // (256 * den))
        if units >= 2**52:
            raise ArithmeticError("hopping weight exceeds the exact builder range")
        return units

    sector = build_sector(n, n//2, weight)
    diagonal = (2*GRID*sector.defects.astype(np.int64)
                + (4*GRID*sector.three_casimir.astype(np.int64))//(3*n))
    left = sum((h.astype(np.int64) for h in sector.left_hops),
               sparse.csr_matrix((len(diagonal),)*2, dtype=np.int64))
    # Multiplication by (-1)^(occupation on the odd sublattice) flips every hop.
    mat = sparse.diags(diagonal, format="csr", dtype=np.int64) - (left+left.T)
    error = F(int(np.diff(mat.indptr).max())+1, GRID)
    return mat, diagonal, error


def vacuum(h, n, entry_norm):
    dim = h.shape[0]
    v, x = eigsh(h.astype(float)/GRID, k=1, which="SA", v0=np.ones(dim), tol=2e-10)
    energy = int(np.rint(v[0]*GRID))
    q = np.rint(x[:, 0]*YG).astype(np.int64)
    row_bound = int(abs(h).sum(axis=1).max())
    if (row_bound+abs(energy))*int(abs(q).max()) >= 2**62:
        raise ArithmeticError("integer vacuum residual exceeds verification range")
    residual = h@q-energy*q
    radius = sqrt_upper(norm_square_up(residual)/F(square_sum(q), YG**2)) + entry_norm
    center = F(energy, GRID)
    # Dropping the nonnegative electric term, the second singlet is at least
    # one particle-hole pair above the free sea. sqrt(4+p^2) <= 2+p^2/4.
    second_floor = 4-F(3*(n-1)*n*n, 4*256)
    if center+radius >= second_floor:
        raise ArithmeticError("vacuum eigenvalue index is undecided")
    return center, radius


def exterior_floor(c, shift):
    """Check Cw >= (shift + delta)w for an explicit strictly positive integer w."""
    diagonal = c.diagonal()
    hopping = sparse.diags(diagonal, format="csr", dtype=np.int64)-c
    row_bound = int(abs(c).sum(axis=1).max())
    d = (diagonal-shift)/GRID
    if d.min() <= 0:
        raise ArithmeticError("the core cutoff is too small")
    transfer = hopping.astype(float)/GRID
    w = np.ones(len(d))
    for j in range(181):
        if j % 4 == 0:
            q = np.maximum(1, np.rint(w*(2**25/w.max()))).astype(np.int64)
            if (row_bound+abs(shift))*int(q.max()) >= 2**62:
                raise ArithmeticError("integer comparison vector exceeds verification range")
            diff = c@q-shift*q
            # Diagonal similarity by q and the row-sum bound imply C >= shift+gap.
            for power in range(5):
                gap = GRID//2**(power+1)
                if np.all(diff >= gap*q):
                    return F(gap, GRID), j
        w = (1 + transfer@w)/d
    raise ArithmeticError("no positive comparison vector for the exterior was found")


def schur_inertia(h, center, drift, core, shell):
    """Count negative eigenvalues of H_grid-z uniformly over |z-center/GRID| <= drift.

    core selects the Schur coordinates. shell selects the retained coordinates
    within the exterior for proposing the solve. Every exterior row enters
    the residual bound, including those outside shell.
    """
    outside = ~core
    a = h[core][:, core].toarray()
    b = -h[outside][:, core]
    c = h[outside][:, outside]
    if not outside.any():
        raise ValueError("the method requires an exterior")
    gap, steps = exterior_floor(c, center)
    if drift >= gap:
        raise ArithmeticError("vacuum error exhausted the exterior gap")
    cshift = c-sparse.eye(c.shape[0],format="csr",dtype=np.int64)*center
    work = cshift[shell][:, shell].astype(float)/GRID
    bwork = b[shell]
    max_coupling = int(b.data.max(initial=0))
    from_shell = cshift[:, shell].tocsr()
    from_shell.eliminate_zeros()
    rows = np.diff(from_shell.indptr) != 0
    rows |= np.diff(b.indptr) != 0
    in_shell = shell[rows]
    from_shell = from_shell[rows]
    rhs = b[rows].tocsc()
    diag_pre = sparse.diags(1/work.diagonal())
    initial = np.zeros_like(a)
    err_in = F(0)
    err_all = F(0)
    ysq = 0
    scale = int(abs(cshift).sum(axis=1).max())
    scale_b = int(b.sum(axis=0).max())
    for i in range(len(a)):
        v = bwork[:, [i]].toarray().ravel()/GRID
        y, info = cg(work, v, M=diag_pre, rtol=2e-8, maxiter=500)
        if info:
            raise ArithmeticError("localized solve did not converge")
        q = np.rint(y*YG).astype(np.int64)
        max_q = int(abs(q).max(initial=0))
        if max_q*max(scale,scale_b)+max_coupling*YG >= 2**62:
            raise ArithmeticError("integer Schur witness exceeds verification range")
        r = from_shell@q-YG*rhs[:, [i]].toarray().ravel()
        err_all += norm_square_up(r)
        err_in += norm_square_up(r[in_shell])
        ysq += square_sum(q)
        initial[:, i] = bwork.T@q
    # Write R=B-(C-z)Y. Exact identity:
    # B' inv(C-z) B = B'Y + Y'R + R' inv(C-z) R.
    # Y vanishes outside the localized shell. For z within drift of center,
    # R changes by at most drift*||Y||. All norms below are upper bounds.
    ynorm = sqrt_upper(F(ysq, YG**2))
    inorm = sqrt_upper(err_in) + drift*ynorm
    rnorm = sqrt_upper(err_all) + drift*ynorm
    margin = ynorm*inorm + drift
    schur = a - np.diag(np.full(len(a), center, dtype=np.int64))
    # Exact floor of the symmetrized proposal on the dyadic grid.
    schur -= (initial+initial.T)//(2*YG)
    lo, hi, _ = verify_eigenvalues(sparse.csr_matrix(schur), F(len(a), GRID))
    low = [v-margin-rnorm**2/(gap-drift) for v in lo]
    high = [v+margin for v in hi]
    count = sum(v<0 for v in high)
    undecided = sum(v<=0 for v in low)-count
    if undecided or not 0 < count < len(low):
        raise ArithmeticError(f"negative count {count}, unresolved {undecided}, "
                              f"residual={float(rnorm):g}, gap={float(gap):g}")
    return count, {"core_size": len(a), "localized_exterior_size": int(shell.sum()),
            "exterior_gap_lower": float(gap), "comparison_iterations": steps,
            "schur_last_negative_upper": outward(high[count-1],True),
            "schur_first_positive_lower": outward(low[count],False)}


def solve(n):
    h, diagonal, h_error = matrix(n)
    e, e_error = vacuum(h, n, h_error)
    center = int(round((e+CUTOFF)*GRID))
    # Account for the exact threshold, the vacuum enclosure and replacing H by H_grid.
    drift = abs(e+CUTOFF-F(center, GRID))+e_error+h_error
    core = diagonal <= 9*GRID + GRID//9
    shell = diagonal[~core] <= 36*GRID
    count, detail = schur_inertia(h, center, drift, core, shell)
    return {"sites": n, "neutral_dimension": h.shape[0], "neutral_excited_count": count-1,
            "vacuum_interval": [outward(e-e_error, False), outward(e+e_error, True)], **detail}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sites", nargs="+", type=int, default=[4, 6, 8, 10], choices=[4, 6, 8, 10])
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    rows = []
    for n in args.sites:
        rows.append(solve(n))
        args.output.write_text(json.dumps(rows, indent=2)+"\n")
