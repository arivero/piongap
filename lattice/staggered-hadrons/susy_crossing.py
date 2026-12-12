"""Two-sided energy defects of odd maps at existing neutral/baryon crossings.

Run with OPENBLAS_NUM_THREADS=1 python3 susy_crossing.py. Energies are in
chain units, g=1. The source spaces and the mass brackets are fixed before
optimizing. Each box and crossing gets its own best coefficients.
"""
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize

from gauss_chain import build_sector
from large_probes import low_modes
from probes import baryon, bilinear


def trial_columns(neutral, charged, meson, baryon_state):
    """First the local determinants, then all oriented nearest splits."""
    def insert(v, x):
        return baryon(neutral, charged, x, v)

    def remove(v, x):
        return baryon(charged, neutral, x, v)

    columns = []
    for x in range(neutral.sites):
        columns.append((insert(meson, x), remove(baryon_state, x)))
    for x in range(neutral.sites):
        for y in (x-1, x+1):
            if 0 <= y < neutral.sites:
                # [E_yx, D_x^dagger] and its adjoint, using both sectors.
                f = (bilinear(charged, y, x, insert(meson, x))
                     - insert(bilinear(neutral, y, x, meson), x))
                b = (remove(bilinear(charged, x, y, baryon_state), x)
                     - bilinear(neutral, x, y, remove(baryon_state, x)))
                columns.append((f, b))
    forward, reverse = [np.column_stack(v) for v in zip(*columns)]
    np.testing.assert_allclose(baryon_state @ forward, meson @ reverse, atol=1e-12, rtol=0)
    return forward, reverse


def optimum(f, b, charged_h, neutral_h, meson_e, baryon_e, meson, baryon_state):
    """Minimize the joint residual relative to the joint image norm."""
    z = np.vstack((f, b))
    u, s, vt = linalg.svd(z, full_matrices=False)
    if s[-1] < s[0]*1.e-10:
        raise ArithmeticError("source images ill-conditioned, recheck numerical rank")
    # Work in the orthonormal image frame. No spectral truncation of H.
    cut = f.shape[0]
    defect = np.vstack((charged_h @ u[:cut] - meson_e*u[:cut],
                        neutral_h @ u[cut:] - baryon_e*u[cut:]))
    _, singular, directions = linalg.svd(defect, full_matrices=False)
    vector = u @ directions[-1]
    coefficients = vt.T @ (directions[-1]/s)
    np.testing.assert_allclose(z @ coefficients, vector, atol=2.e-10, rtol=0)
    delta = singular[-1]
    pole = (abs(baryon_state @ vector[:cut])**2 + abs(meson @ vector[cut:])**2)
    # Independent generalized eigenvalue calculation in original coordinates.
    direct = np.vstack((charged_h @ f - meson_e*f, neutral_h @ b - baryon_e*b))
    eigen = linalg.eigvalsh(direct.T @ direct, z.T @ z)[0]
    np.testing.assert_allclose(eigen, delta**2, atol=1.e-9, rtol=1.e-8)
    # The same matrix element appears in each direction. The unit vector
    # below is the normalized, phase-matched pole pair in the stacked frame.
    target = np.concatenate((baryon_state, meson))/np.sqrt(2)
    projections = directions @ (u.T @ target)
    best_share = np.dot(projections, projections)
    np.testing.assert_allclose(pole, projections[-1]**2, atol=1e-12, rtol=0)
    if pole > best_share+1e-11 or best_share > 1+1e-11:
        raise ArithmeticError("pole fraction outside the image bound")
    if len(s)==1:  # Exact pole projector, including zero energy defect.
        return delta, pole, best_share, delta
    if singular[-1] < singular[0]*1.e-10 or best_share < 1.e-14:
        raise ArithmeticError("degenerate constrained residual")
    per_pole = 1/linalg.norm(projections/singular)
    # Construct the optimizer at unit pole amplitude and verify its residual.
    optimal = directions.T @ (projections*(per_pole/singular)**2)
    np.testing.assert_allclose([target @ (u @ optimal),linalg.norm(defect @ optimal)],
                               [1.,per_pole],atol=2e-10,rtol=0)
    return delta, pole, best_share, per_pole


def check_fock(m, results):
    """Repeat N=4, L=8 in site-major colour Fock space at the same mass."""
    from fock_oracle import Fock
    from scipy import sparse
    neutral, charged = Fock(4, 2), Fock(4, 3)

    def spectrum(s):
        defects = [sum(3-n if x%2 == 0 else n for x,n in enumerate(
            ((code >> (3*i)) & 7).bit_count() for i in range(4))) for code in s.codes]
        # The oracle uses electric coefficient 1, hopping 1/4 and mass 2.
        h = s.hamiltonian + sparse.diags((m-2)*np.array(defects))
        physical = (s.embedding.T @ h @ s.embedding).toarray()
        e,v = linalg.eigh(physical)
        return physical,e,v

    hn,en,vn = spectrum(neutral)
    hc,ec,vc = spectrum(charged)
    meson, pole = vn[:,1], vc[:,0]
    operators = []
    for x in range(4):
        mask = 7 << (3*x)
        create = np.zeros((len(charged.codes),len(neutral.codes)))
        for j, code in enumerate(neutral.codes):
            if not code & mask:
                create[charged.index[code | mask],j] = (-1)**(code & ((1 << (3*x))-1)).bit_count()
        operators.append(create)
    for x in range(4):
        for y in (x-1,x+1):
            if 0 <= y < 4:
                operators.append(charged.bilinear(y,x) @ operators[x]
                                 - operators[x] @ neutral.bilinear(y,x))
    ops = [charged.embedding.T @ op @ neutral.embedding for op in operators]
    f = np.column_stack([op @ meson for op in ops])
    b = np.column_stack([op.T @ pole for op in ops])
    args = hc,hn,en[1],ec[0],meson,pole
    near = optimum(f[:,:4], b[:,:4], *args)
    wide = optimum(f,b,*args)
    np.testing.assert_allclose([en[1]-en[0], near[0], *wide], results, atol=1e-9, rtol=0)


def measure(n, length, bracket):
    a = length/n
    neutral = build_sector(n, n//2)
    charged = build_sector(n, n//2+1)

    def states(m):
        for sector in (neutral, charged):
            h = sector.hamiltonian(m, a/2, 1/(2*a))
            e, v = low_modes(h, 3)
            yield h, e, v

    def difference(m):
        (_, e, _), (_, b, _) = states(m)
        return b[0]-e[1]

    m = optimize.brentq(difference, *bracket, xtol=2.e-14)
    (hn, en, vn), (hc, ec, vc) = states(m)
    gap = en[1]-en[0]
    sep = min(gap, en[2]-en[1], ec[1]-ec[0])
    residual = max(linalg.norm(h @ v - v*e) for h,e,v in [(hn,en,vn),(hc,ec,vc)])
    if max(abs(en[1]-ec[0]), residual) > 1.e-10 or sep <= 1.e-8:
        raise ArithmeticError("crossing energy or isolation unresolved")
    meson, baryon_state = vn[:, 1], vc[:, 0]
    f, b = trial_columns(neutral, charged, meson, baryon_state)
    args = hc, hn, en[1], ec[0], meson, baryon_state
    near = optimum(f[:, :n], b[:, :n], *args)
    wide = optimum(f, b, *args)
    # Nonlocal pole projector saturates the crossing energy difference.
    ideal = optimum(baryon_state[:, None], meson[:, None], *args)
    if ideal[0] > 1.e-10 or ideal[1] < 1-1.e-10 or wide[0] > near[0]+1.e-10:
        raise ArithmeticError("failed projector or nested-space control")
    if n==4 and length==8:
        check_fock(m, [gap, near[0], *wide])
    return m, gap, near[0], *wide, wide[3]/gap


if __name__ == "__main__":
    rows = json.loads(Path(__file__).with_name("results").joinpath("crossings-small.json").read_text())
    print(" N  L       mass         gap       local    extended   pair_share   max_share    per_pole   per_pole/gap")
    for item in rows:
        n, length = item["sites"], item["cell_length"]
        if n in (4, 6):
            for bracket in item["brackets"]:
                values = measure(n, length, bracket)
                print(f"{n:2d} {length:2.0f}", *(f"{v:11.7f}" for v in values))
