"""Dyadic enclosures of the first two levels in the B=0,1 light open chains.

Floating point proposes witnesses only. All acceptance tests use integers
or fractions. Set OPENBLAS_NUM_THREADS=1 for the sparse solves.

The default scan uses L=8,12 at each N and adds L=N for a fixed-spacing
comparison. B0 and B1 are absolute energies with the Gauss-chain mass
offset included. Gaps subtract the lowest B0 level in the same box.
Higher charges are checked above both target energies in every box.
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

from gauss_chain import build_sector, raising_square
from refinement_count import sqrt_upper

G = 2**27  # energy grid
Q = 2**28  # vector grid
LIMIT = 2**62
MASSES = (F(1, 10), F(1, 20), F(1, 40))


def matrix(n, length, baryon):
    @lru_cache(maxsize=None)
    def weight(*args):
        num, den = raising_square(*args)
        value = isqrt(num*(n*G)**2 // (den*(2*length)**2))
        if (num and value == 0) or value > 2**40:
            raise ArithmeticError("hopping outside exact builder range")
        return value

    s = build_sector(n, n//2 + baryon, weight)
    d = s.three_casimir.astype(np.int64)*length*G//(6*n)
    left = sum((h.astype(np.int64) for h in s.left_hops),
               sparse.csr_matrix((len(d),)*2, dtype=np.int64))
    # A sign on odd-sublattice occupation makes all hops nonpositive.
    h = sparse.diags(d, format="csr", dtype=np.int64) - (left + left.T)
    # Each off-diagonal loses <1 grid unit. Two terms in the diagonal.
    error = F(int(np.diff(h.indptr).max())+2, G)
    return h, s.defects.astype(np.int64), error


def maxabs(x):
    return int(np.abs(x).max(initial=0))


def rows(h):
    return int(abs(h).sum(axis=1).max())


def guard(bound):
    if bound >= LIMIT:
        raise ArithmeticError("insufficient integer headroom")


def square_up(x):
    """Upper bound on a sum of squares. Round magnitudes up in a safe grid."""
    scale = 1 << max(0, maxabs(x).bit_length() + (x.size.bit_length()+1)//2 - 30)
    y = (abs(x) + scale-1)//scale
    guard(y.size*maxabs(y)**2)
    return int(y @ y)*scale**2


def witness(vector):
    scale = abs(vector).max()
    if not 1e-12 < scale < 2:
        raise ArithmeticError("invalid spectral vector")
    return np.rint(vector*(Q/scale)).astype(np.int64)


def residual_interval(h, value, vector, error):
    center = round(value*G)
    x = witness(vector)
    guard((rows(h)+abs(center))*maxabs(x))
    r = h@x - center*x
    # Lower bound ||x|| via downward rounding.
    y = abs(x)//2**10
    guard(len(y)*maxabs(y)**2)
    radius = sqrt_upper(F(square_up(r), int(y@y)*2**20*G**2)) + error
    return F(center, G)-radius, F(center, G)+radius


def inverse_proposal(h):
    a = h.astype(float)/G
    pre = sparse.diags(1/a.diagonal())

    def solve(rhs):
        v, info = cg(a, rhs, M=pre, rtol=1e-10, maxiter=800)
        if info:
            raise ArithmeticError("CG proposal failed")
        if not np.all(np.isfinite(v)) or abs(v).max() > 2**30:
            raise ArithmeticError("invalid solve proposal")
        return np.rint(v*Q).astype(np.int64)
    return solve


def reduce_tail(h, keep):
    """Eliminate the large tail with a diagonal upper bound on its response."""
    a = h[keep][:, keep]
    if keep.all():
        return a
    c, b = h[~keep][:, ~keep], -h[~keep][:, keep]
    rhs = np.asarray(b.sum(axis=1)).ravel()
    v = inverse_proposal(c)(rhs/G+1e-6)
    guard(rows(c)*maxabs(v) + Q*maxabs(rhs))
    guard(rows(b.T)*maxabs(v))
    # C v > B 1 >= 0 implies positive definiteness and inverse positivity.
    if v.min() <= 0 or np.any(c@v <= Q*rhs):
        raise ArithmeticError("tail comparison failed")
    # B' C^-1 B is nonnegative, bounded above as a form by diag(B'v).
    a.setdiag(a.diagonal()-(b.T@v+Q-1)//Q)
    return a


def positive_subspace(s, margin):
    """Certify positivity beyond two dimensions via a rounded congruence."""
    _, u = np.linalg.eigh(s/G)
    unit = 2**23
    if not abs(u).max() < 2:
        raise ArithmeticError("invalid congruence proposal")
    x = np.rint(unit*u[:, 2:]).astype(np.int64)
    col = int(abs(x).sum(axis=0).max())
    guard(rows(s)*maxabs(x))
    y = (s@x)//unit
    guard(col*maxabs(y))
    z = x.T@y
    diagonal = z.diagonal().copy()
    np.fill_diagonal(z, 0)
    guard(maxabs(diagonal)+len(z)*maxabs(z))
    # Every entry of X' S X (X=x/unit, S=s/G) differs from z/(G*unit)
    # by at most col/(G*unit), by the floor in y.
    low = int((diagonal-abs(z).sum(axis=1)).min()) - len(z)*col
    # The Schur margin has already been subtracted from s.
    if low <= 0:
        raise ArithmeticError(f"positive subspace unresolved ({low/(G*unit):g}, "
                              f"Schur error {float(margin):g})")
    return F(low, G*unit)


def index_bound(h, core):
    """Show at most two nonpositive eigenvalues of the reduced matrix."""
    a = h[core][:, core].toarray()
    b, c = -h[~core][:, core].tocsc(), h[~core][:, ~core]
    delta = G//256
    shifted = c.copy()
    shifted.setdiag(c.diagonal()-delta)
    w = inverse_proposal(shifted)(np.full(c.shape[0], .001))
    guard(rows(shifted)*maxabs(w))
    if w.min() <= 0 or np.any(shifted@w <= 0):
        raise ArithmeticError("inner comparison failed")
    # For R=CY-B one has B' C^-1 B = B'Y - Y'R + R' C^-1 R.
    solve = inverse_proposal(c)
    cnorm, bnorm, peak = rows(c), rows(b.T), maxabs(b.data)
    r2, y2 = 0, 0
    proposal = np.empty_like(a)
    for i in range(len(a)):
        rhs = b[:, [i]].toarray().ravel()
        y = solve(rhs/G)
        guard(cnorm*maxabs(y)+peak*Q)
        guard(bnorm*maxabs(y))
        r2 += square_up(c@y-Q*rhs)
        y2 += square_up(y)
        proposal[:, i] = b.T@y
    rnorm = sqrt_upper(F(r2, (G*Q)**2))
    margin = sqrt_upper(F(y2, Q**2))*rnorm + rnorm**2*F(G, delta) + F(len(a), G)
    s = a - (proposal+proposal.T)//(2*Q)
    padding = -((-margin*G)//1)
    guard(rows(s)+padding)
    s[np.diag_indices(len(a))] -= padding
    return positive_subspace(s, margin)


def certify(h, error, n):
    """Prove existence by disjoint residual intervals and ordering by inertia."""
    e, u = eigsh(h.astype(float)/G, k=3, which="SA", tol=1e-10,
                 v0=np.random.default_rng(42).standard_normal(h.shape[0]))
    intervals = [residual_interval(h, e[i], u[:, i], error) for i in (0, 1)]
    cut = round(G*(e[1]+min(.005, (e[2]-e[1])/4)))
    guard(rows(h)+abs(cut))
    floor = F(cut, G)-error
    if not intervals[0][1] < intervals[1][0] < intervals[1][1] < floor:
        raise ArithmeticError("candidate intervals overlap or exceed cutoff")
    h.setdiag(h.diagonal()-cut)
    importance = np.sum(u[:, :2]**2, axis=1)
    rank = np.argsort(-importance).argsort()
    keep = rank < {6: 1000, 8: 25000, 10: 27000}[n]
    core = rank[keep] < {6: 24, 8: 100, 10: 300}[n]
    index_bound(reduce_tail(h, keep), core)
    return intervals, floor


def difference(a, b):
    return a[0]-b[1], a[1]-b[0]


def ratio(a, b):
    if min(a[0], b[0]) <= 0:
        raise ArithmeticError("nonpositive ratio input")
    return a[0]/b[1], a[1]/b[0]


def log_bounds(x):
    # log(x) = 2 atanh(z), truncated with a geometric tail bound.
    z = (x-1)/(x+1)
    if not 0 <= z <= F(1, 2):
        raise ArithmeticError("unexpected logarithm range")
    partial = sum(2*z**k/k for k in range(1, 41, 2))
    return partial, partial + 2*z**41/(41*(1-z*z))


def slope(larger, smaller):
    lo, hi = ratio(larger, smaller)
    return ratio((log_bounds(lo)[0], log_bounds(hi)[1]), log_bounds(F(2)))


def decimal(interval):
    lo, hi = interval
    scale = 10**8
    return [int((lo*scale)//1)/scale, -int((-hi*scale)//1)/scale]


def higher_charges(n, length, results):
    """Prove |B|>=2 lies above both target levels. Reflection with
    particle-hole conjugation gives identical energies for opposite B.
    """
    for baryon in range(2, n//2+1):
        base, defects, error = matrix(n, length, baryon)
        for data, m in zip(results, MASSES):
            # Use the decimal endpoints printed in the certificate.
            target = F(str(max(data["B0"][1][1], data["B1"][0][1])))
            h = base.copy()
            shift = -((-target-error)*G//1)
            h.setdiag(base.diagonal()+defects*(m.numerator*G)//m.denominator-shift)
            w = inverse_proposal(h)(np.full(h.shape[0], .001))
            guard(rows(h)*maxabs(w))
            if w.min() <= 0 or np.any(h@w <= 0):
                raise ArithmeticError(f"unresolved higher charge B={baryon}")


def run(n, length):
    energies = []
    for baryon in (0, 1):
        base, defects, error = matrix(n, length, baryon)
        sector = []
        for m in MASSES:
            h = base.copy()
            h.setdiag(base.diagonal()+defects*(m.numerator*G)//m.denominator)
            sector.append(certify(h, error, n))
        energies.append(sector)
    results, previous = [], {}
    for m, (neutral, nfloor), (charged, bfloor) in zip(MASSES, *energies):
        gaps = {"neutral": difference(neutral[1], neutral[0]),
                "baryon": difference(charged[0], neutral[0])}
        data = {"mass": float(m), "B0": list(map(decimal, neutral)),
                "B1": list(map(decimal, charged)),
                "third_level_floors": [decimal((v, v))[0] for v in (nfloor, bfloor)],
                "gaps": {key: decimal(gap) for key, gap in gaps.items()},
                "ratio": decimal(ratio(gaps["neutral"], gaps["baryon"]))}
        if previous:
            data["log2_slopes_from_double_mass"] = {
                key: decimal(slope(previous[key], gap)) for key, gap in gaps.items()}
        previous = gaps
        results.append(data)
    higher_charges(n, length, results)
    return {"sites": n, "length": length, "results": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", choices=(6, 8, 10), default=[6, 8, 10])
    parser.add_argument("--lengths", type=int, nargs="+", choices=(6, 8, 10, 12),
                        help="request fixed lengths instead of the default L=8,12,N")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows_out = []
    for sites in args.sites:
        for length in args.lengths or sorted({sites, 8, 12}):
            rows_out.append(run(sites, length))
            args.output.write_text(json.dumps(rows_out, indent=2)+"\n")
