"""Certify six-site source angles and absolute strengths on every hopping in [0, 3/8]."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, isqrt, lcm, prod
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lattice' / 'staggered-hadrons'))
from gauss_chain import build_sector, raising_square
from refinement_count import GRID, schur_inertia
from twelve_site_frame import checked, positive, rational
from verify import exact_action

ROOT_GRID = 2**49
MODE_GRID = 2**50
SOURCE_GRID = 2**32
FORM_GRID = 2**30
NODE_GRID = 4096
NODES = (0, 25, 100, 223, 391, 600, 844, 1118, 1415, 1728, 2048,
         2368, 2681, 2978, 3252, 3496, 3705, 3873, 3996, 4071, 4096)
ANGLE_TARGETS = ((F(995, 1000), 8), (F(986, 1000), 3))
STRENGTH_LOWER = F(923, 1000)
STRENGTH_UPPER = F(1001, 1000)
FORM_SIZES = (8, 3, 3, 3)
NODE_ERROR = F(1, 10000)
AFFINE_ERROR = F(12, 100000)
ENDPOINT_FLOOR = F(14, 10000)
INTERPOLATION_ERROR = F(14, 10**6)


def sqrt_upper(q):
    """Use a fine outward grid for the small-hop vacuum residual."""
    return F(isqrt((q.numerator << 144) // q.denominator) + 1, 2**72)


def build_model():
    @lru_cache(maxsize=None)
    def lower_root(cut, before, first, second, col):
        num, den = raising_square(cut, before, first, second, col)
        q = isqrt(num * ROOT_GRID**2 // den)
        checked(q < 2**52, 'exact root entry storage')
        return q

    sector = build_sector(6, 3, lower_root)
    left = [edge.astype(np.int64) for edge in sector.left_hops]
    roots = sum(left, sparse.csr_matrix((980, 980), dtype=np.int64))
    diagonal = 18 * sector.defects.astype(np.int64) + 2 * sector.three_casimir.astype(np.int64)
    sea = int(np.argmin(diagonal))
    checked(diagonal[sea] == 0 and np.count_nonzero(diagonal == 0) == 1, 'unique static vacuum')
    return left, roots + roots.T, diagonal, sea


def check_gaps(left, diagonal):
    """Four absolute inertia barriers at each of 25 real hoppings."""
    roots = sum(left, sparse.csr_matrix((980, 980), dtype=np.int64))
    rounded_diagonal = (diagonal * GRID) // 9
    core = rounded_diagonal <= 91 * GRID // 10
    exterior = np.ones(np.count_nonzero(~core), dtype=bool)
    drift_in_hopping = F(15, 128)
    barriers = ((F(101, 20) - drift_in_hopping, 6), (F(123, 20) + drift_in_hopping, 6),
                (F(34, 5) - drift_in_hopping, 9), (F(79, 10) + drift_in_hopping, 9))
    for step in range(25):
        rounded = roots.copy()
        checked(int(rounded.data.max()) * step < 2**62, 'Schur hopping grid range')
        rounded.data = (rounded.data * step) // (64 * (ROOT_GRID // GRID))
        h = sparse.diags(rounded_diagonal, dtype=np.int64, format='csr') - (rounded + rounded.T)
        for energy, rank in barriers:
            center = round(energy * GRID)
            drift = abs(energy - F(center, GRID)) + F(62, GRID)
            count, detail = schur_inertia(h, center, drift, core, exterior)
            checked(count == rank and detail['schur_last_negative_upper'] < 0
                    and detail['schur_first_positive_lower'] > 0, 'spectral gap on the path')


def bernstein(roots, a, b):
    """Bernstein coefficients of the product of |x-root| on a root-free interval."""
    coefficients = [1]
    for root in roots:
        left, right = abs(a - root), abs(b - root)
        coefficients = [u * left + v * right
                        for u, v in zip(coefficients + [0], [0] + coefficients)]
    return [F(entry, comb(len(roots), j)) for j, entry in enumerate(coefficients)]


def check_interpolation_constants():
    # Projection contours around the vacuum and the two cumulative spectral sets.
    checked(F(3, 2) / (F(3, 2) - F(15, 16)) < 3, 'vacuum projector on the larger disk')
    resolvent_gap = F(11, 20) - F(15, 32)
    cumulative_norm = (F(147, 20) + F(28, 5)) / resolvent_gap
    raw_column = 36                         # (1+||P0||) ||F|| ||P0||
    long_column = (F(44, 9)**2 * 256 + F(14, 5)) * raw_column
    frame_square = 5 * raw_column**2 + 3 * long_column**2
    checked((cumulative_norm + 4) * frame_square < 3 * 10**13, 'holomorphic angle forms')
    checked(frame_square + 9 * STRENGTH_UPPER < 3 * 10**13, 'holomorphic strength forms')

    degree = len(NODES) - 1
    lebesgue, omega = F(0), F(0)
    for a, b in zip(NODES, NODES[1:]):
        total = [F(0)] * (degree + 1)
        for i, node in enumerate(NODES):
            others = NODES[:i] + NODES[i + 1:]
            denominator = prod(abs(node - k) for k in others)
            total = [x + y / denominator for x, y in zip(total, bernstein(others, a, b))]
        lebesgue = max(lebesgue, max(total))
        omega = max(omega, max(bernstein(NODES, a, b)) / NODE_GRID**(degree + 1))
    checked(lebesgue < 3, 'Lebesgue constant')
    checked(3 * 10**13 * F(1, 2)**(degree + 1) * omega < INTERPOLATION_ERROR,
            'uniform interpolation remainder')


def mode_witnesses(t, roots, diagonal):
    h = sparse.diags(diagonal / 9, format='csr') + float(t) * (roots.astype(float) / ROOT_GRID)
    energy, vec = eigsh(h, k=10, ncv=32, which='SA', tol=1e-14,
                       v0=np.random.default_rng(411).standard_normal(len(diagonal)))
    x = np.rint(vec[:, :9] * MODE_GRID).astype(np.int64).astype(object)
    lam = np.rint(energy[:9] * ROOT_GRID).astype(np.int64).astype(object)
    denominator = 9 * t.denominator * ROOT_GRID * MODE_GRID
    residual = (t.denominator * ROOT_GRID * diagonal.astype(object)[:, None] * x
                + 9 * t.numerator * exact_action(roots, x) - 9 * t.denominator * x * lam[None, :])
    gx = rational(x.T @ x, MODE_GRID**2)
    gram_error = max(sum(abs(row)) for row in gx - np.eye(9, dtype=int))
    checked(gram_error < F(1, 10**10), 'witness Gram')
    rh = [sqrt_upper(F(int(v @ v), denominator**2)) + 30 * t * F(1001, 1000) / ROOT_GRID
          for v in residual.T]
    centers = [F(int(k), ROOT_GRID) for k in lam]
    checked(F(-3, 5) < centers[0] < F(1, 10) and all(4 < e < F(501, 100) for e in centers[1:6])
            and all(F(625, 100) < e < F(34, 5) for e in centers[6:]), 'witness locations')
    # Ground and grouped excited witnesses are >3 and >1, respectively, from their
    # complementary spectra. With equal ranks this bounds ||P-XX*|| via the Gram.
    ground_error = abs(gx[0, 0] - 1) + F(1001, 1000) * rh[0] / 3
    group_error = gram_error + 4 * max(rh)
    return x, ground_error, group_error


def source_witnesses(t, left, x, sea, ground_error):
    vacuum = x[:, [0]]
    forward, reverse = [], []
    for i, edge in enumerate(left):
        f = edge.T if i % 2 == 0 else edge
        forward.append(exact_action(f, vacuum)[:, 0])
        reverse.append(exact_action(f.T, vacuum)[:, 0])
    c = F(-4, 5)
    kappa = (F(44, 9) / t)**2
    scale = lcm(c.denominator, kappa.denominator)
    raw = [scale * col for col in forward]
    for i in (1, 2, 3):
        raw.append(-int(scale * kappa) * reverse[i] + int(scale * c) * forward[i]
                   - scale * (forward[i - 1] + forward[i + 1]))
    raw = np.column_stack(raw)
    # Keep both occurrences of xx* in (1-xx*) A xx* sea. The physical band and
    # trial span are unaffected by the common sea amplitude on the real axis.
    num = (MODE_GRID**2 * raw - vacuum @ (vacuum.T @ raw)) * int(vacuum[sea, 0])
    den = scale * ROOT_GRID * MODE_GRID**4
    z = ((2 * num * SOURCE_GRID + den) // (2 * den)).astype(np.int64).astype(object)
    root_error = 3 * (2 * ground_error + (1 + ground_error) / ROOT_GRID)
    error = root_error * (3 + 2 * (kappa + abs(c) + 2)) + F(90, 2 * SOURCE_GRID)
    return z, error


def form_grid(matrix):
    return np.array([[round(value * FORM_GRID) for value in row] for row in matrix], dtype=np.int64)


def forms_at_node(t, model):
    if not t:
        strengths = (1 - STRENGTH_LOWER, STRENGTH_UPPER - 1)
        return ([form_grid(3 * (1-q) * np.eye(n, dtype=int)) for q, n in ANGLE_TARGETS]
                + [form_grid(3 * s * np.eye(3, dtype=int)) for s in strengths])
    left, roots, diagonal, sea = model
    x, ground_error, group_error = mode_witnesses(t, roots, diagonal)
    z, error = source_witnesses(t, left, x, sea, ground_error)
    gz = rational(z.T @ z, SOURCE_GRID**2)
    positive(4 * np.eye(8, dtype=int) - gz)
    angle_error = (4 + error) * error + 4 * group_error + F(8, 2 * FORM_GRID)
    checked(angle_error < NODE_ERROR, f'angle form error at {t}')
    result = []
    for q, n in ANGLE_TARGETS:
        mix = rational(x[:, -n:].T @ z[:, -n:], MODE_GRID * SOURCE_GRID)
        result.append(form_grid(mix.T @ mix - q * gz[-n:, -n:]))
    sea_weight = F(int(x[sea, 0])**2, MODE_GRID**2)
    corr = np.diag(gz.diagonal()[-3:])
    eye = np.eye(3, dtype=int)
    strength_error = (4 + error) * error + 3 * STRENGTH_UPPER * ground_error + F(1, 2 * FORM_GRID)
    checked(strength_error < NODE_ERROR, f'strength form error at {t}')
    result.append(form_grid(corr - 3 * STRENGTH_LOWER * sea_weight * eye))
    result.append(form_grid(3 * STRENGTH_UPPER * sea_weight * eye - corr))
    return result


def main():
    model = build_model()
    check_gaps(model[0], model[2])
    check_interpolation_constants()

    @lru_cache(maxsize=None)
    def witness(t):
        return forms_at_node(t, model)

    panels = [(F(2*i-1, 128), F(2*i+1, 128)) for i in range(24)]
    panels.append((F(47, 128), F(3, 8)))
    for a, b in panels:
        # Odd-site parity makes each quadratic form even in t on the first panel.
        left, right = witness(abs(a)), witness(abs(b))
        for matrices in (left, right):
            for m, n in zip(matrices, FORM_SIZES):
                positive(rational(m, FORM_GRID) - ENDPOINT_FLOOR * np.eye(n, dtype=int))
        for j in NODES:
            vals = witness(abs(a + (b-a)*j/NODE_GRID))
            for val, first, last, n in zip(vals, left, right, FORM_SIZES):
                # Promote grid integers before interpolation arithmetic. Factors,
                # rational pivots and every subsequent comparison are exact.
                num = (NODE_GRID * val.astype(object) - (NODE_GRID-j) * first.astype(object)
                       - j * last.astype(object))
                change = rational(num, NODE_GRID * FORM_GRID)
                margin = AFFINE_ERROR * np.eye(n, dtype=int)
                positive(margin - change)
                positive(margin + change)
    floor = ENDPOINT_FLOOR - 3 * (AFFINE_ERROR + NODE_ERROR) - INTERPOLATION_ERROR
    checked(floor == F(726, 10**6) and witness.cache_info().currsize == 491, 'final margin and coverage')
    print('491 distinct hopping nodes. Uniform positive matrix floor > 0.000726.')
    print('Seven-point-four neutral band: squared projection > 0.995. Upper triplet: > 0.986.')
    print('All three normalized equal-time strengths lie strictly between 0.923 and 1.001.')


if __name__ == '__main__':
    main()
