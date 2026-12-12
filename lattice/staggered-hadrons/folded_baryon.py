"""Finite singlet checks of the folded chiral baryon at m=0 and L=8.

At g=1 the first two energy intervals in each sector are verified. Weights,
RMS and Euclidean defects are numerical diagnostics. All four source
columns are fixed before diagonalizing. The reported ordered shares test
the first or second B=1 level irrespective of its distance to the target.

Run with OPENBLAS_NUM_THREADS=1 python3 folded_baryon.py --output results/folded-baryon.json
"""
import argparse
import json
from pathlib import Path
from fractions import Fraction as F

import numpy as np
from scipy.sparse import eye, diags
from scipy.sparse.linalg import expm_multiply

from gauss_chain import build_sector, digits, POPCOUNT
import light_chain as lc
from large_probes import low_modes
from probes import baryon

MODES = (1.5, 2.5)


def sine_basis(n):
    x = np.arange(1, n+1)
    s = x-(n+1)/2
    phi = np.sqrt(2/(n+1))*np.sin(np.pi*np.outer(x, (n+1)/2-s)/(n+1))
    return s, phi


def site_weights(n):
    s, phi = sine_basis(n)
    first, second = phi[:, n//2:n//2+2].T
    f = np.column_stack((first**3, first**2*second))
    w = f/np.sum(f**2, axis=0)
    # Wick determinant of three independent colours in the free sea.
    positive = phi[:, s > 0]
    gram = (positive@positive.T)**3
    return w, np.diag(w.T@gram@w)


def generators(sector):
    # A two-site real rotation acts on each colour with infinitesimal
    # eigenvalues 0,+i,-i. Their sum has only the seven possible eigenvalues
    # i*k, -3 <= k <= 3, also after restriction to the singlet space.
    return [(e-e.T).astype(complex).tocsr() for e in sector.left_hops]


def rotate(k, theta, vector):
    m = np.arange(-3, 4)
    coeff = np.linalg.solve(np.vander(1j*m, increasing=True), np.exp(1j*m*theta))
    if abs(coeff.imag).max() > 2e-13:
        raise ArithmeticError("rotation interpolation failed")
    out = coeff[-1].real*vector
    for a in coeff[-2::-1].real:
        out = k@out + a*vector
    return out


def site_phases(sector):
    # Every even-numbered site in the paper (odd in Python) carries i.
    count = sum(POPCOUNT[digits(sector.codes, sector.sites, x)]
                for x in range(1, sector.sites, 2))
    return np.array([1., 1j, -1., -1j])[count % 4]


def determinant(source, target, kin, kout, f, vector):
    """Create three colours in the same real unit orbital via Givens rotations."""
    lengths = np.sqrt(np.cumsum(f**2))
    lengths[0] = f[0]
    angles = np.arctan2(lengths[:-1], f[1:])
    v = vector
    for k, theta in zip(kin, angles):
        v = rotate(k, -theta, v)
    v = (baryon(source, target, source.sites-1, v.real)
         + 1j*baryon(source, target, source.sites-1, v.imag))
    for k, theta in zip(kout[::-1], angles[::-1]):
        v = rotate(k, theta, v)
    return v


def folded(source, target, vac):
    n = source.sites
    s, phi = sine_basis(n)
    kin, kout = generators(source), generators(target)
    vin = site_phases(source).conj()*vac
    pout = site_phases(target)
    images = np.zeros((len(pout), 2))
    # D(v(theta)) with v = sum_s exp(i*s*theta) phi_s / sqrt(n).
    # D is cubic. The Fourier frequencies after multiplying by exp(-i*r*theta)
    # are integers of absolute value <= 3(n-1)/2 + 5/2, below 'points'.
    points = 3*n//2 + 2
    for j in range(points//2+1):
        angle = 2*np.pi*j/points
        f = phi@np.exp(1j*s*angle)/np.sqrt(n)
        f[1::2] *= -1j
        if abs(f.imag).max() > 1e-13 or abs(np.linalg.norm(f.real)-1) > 1e-13:
            raise ArithmeticError("unexpected orbital phases")
        b = pout*determinant(source, target, kin, kout, f.real, vin)
        # Angles +/- theta contribute conjugates, including the half-integer phase.
        weight = (1 if j == 0 or 2*j == points else 2)*n**1.5/points
        for i, r in enumerate(MODES):
            images[:, i] += weight*(b*np.exp(-1j*angle*r)).real
    return images


def ordered_levels(n, length):
    """Integer residuals, plus an independent index bound in each sector."""
    levels = {}
    floors = []
    for b in (0, 1):
        h, _, error = lc.matrix(n, length, b)
        if n == 4:
            # At four sites the full sector is small enough for a direct
            # positive-subspace certificate, without any Schur step.
            e, v = np.linalg.eigh(h.toarray()/lc.G)
            bands = [lc.residual_interval(h, e[i], v[:, i], error) for i in (0, 1)]
            cut = round(lc.G*(e[1]+e[2])/2)
            floor = F(cut, lc.G)-error
            if not bands[0][1] < bands[1][0] < bands[1][1] < floor:
                raise ArithmeticError("overlapping energy intervals")
            lc.guard(lc.rows(h)+abs(cut))
            h.setdiag(h.diagonal()-cut)
            lc.positive_subspace(h.toarray(), F(0))
        else:
            bands, floor = lc.certify(h, error, n)
        levels['B'+str(b)] = list(map(lc.decimal, bands))
        floors.append(lc.decimal((floor, floor))[0])
    levels['third_level_floors'] = floors
    return levels


def check_fock(vectors, weights):
    """Independent four-site interacting check in site-major colour Fock space."""
    from fock_oracle import Fock

    def solve(k):
        sector = Fock(4, k)
        # The oracle has K=1,t=1/4 (as here) and m=2. Remove only the mass.
        defect = [sum(3-n if x%2 == 0 else n for x, n in enumerate(
            ((code >> (3*i)) & 7).bit_count() for i in range(4))) for code in sector.codes]
        h = sector.hamiltonian - diags(2*np.array(defect))
        _, v = np.linalg.eigh((sector.embedding.T@h@sector.embedding).toarray())
        return sector, sector.embedding@v

    neutral, vn = solve(2)
    charged, vb = solve(3)
    s, phi = sine_basis(4)
    freq = s[:, None, None]+s[None, :, None]+s[None, None, :]
    kernels = np.stack([np.einsum('ia,jb,kc,abc->ijk', phi, phi, phi, freq == r)
                        for r in MODES], axis=-1)
    w, _ = site_weights(4)
    y = np.zeros((len(charged.codes), 4))
    for j, code in enumerate(neutral.codes):
        for x, z, t in np.ndindex(4, 4, 4):
            new, sign = code, 1
            for i in (3*t+2, 3*z+1, 3*x):
                if new & (1 << i):
                    break
                sign *= (-1)**(new & ((1 << i)-1)).bit_count()
                new |= 1 << i
            else:
                value = sign*vn[j, 0]
                out = y[charged.index[new]]
                out[:2] += value*kernels[x, z, t]
                if x == z == t:
                    out[2:] += value*w[x]
    np.testing.assert_allclose(y.T@y, vectors.T@vectors, atol=1e-10, rtol=0)
    np.testing.assert_allclose((vb[:, :3].T@y)**2, weights, atol=1e-10, rtol=0)


def measure(s, t, length, g):
    n = s.sites
    def solve(sector, count):
        h = sector.hamiltonian(0., g**2*length/(2*n), n/(2*length))
        e, v = low_modes(h, count)
        residual = max(np.linalg.norm(h@x-w*x) for x,w in zip(v.T,e))
        if residual > 1e-9:
            raise ArithmeticError("Ritz residual too large")
        return h, e, v, residual
    _, en, vn, rn = solve(s, 1)
    h, eb, vb, rb = solve(t, 3)
    vac = vn[:, 0]
    gaps = (eb-en[0])*(length/np.pi)
    w, wick = site_weights(n)
    site = np.column_stack([baryon(s, t, x, vac) for x in range(n)])@w
    chiral = folded(s, t, vac)
    vectors = np.hstack((chiral, site))
    norms = np.sum(vectors**2, axis=0)
    weights = (vb.T@vectors)**2
    if g == 0:
        p = n/np.pi*np.sin(np.pi*np.asarray([.5, 1.5])/(n+1))
        np.testing.assert_allclose(gaps[:2], [3*p[0], 2*p[0]+p[1]], atol=2e-10, rtol=0)
        np.testing.assert_allclose(norms, [1., 3., *wick], atol=2e-10, rtol=0)
        np.testing.assert_allclose(weights[:2,:], np.tile(np.diag([1.,3.]),2), atol=2e-10, rtol=0)
    if np.max(weights.sum(axis=0)-norms) > 1e-9:
        raise ArithmeticError("excess spectral weight")
    x = (h-eye(h.shape[0],format='csr')*en[0])*(length/np.pi)
    rms = np.linalg.norm(x@vectors-vectors*np.tile(MODES, 2), axis=0)/np.sqrt(norms)
    damped = expm_multiply(-x, vectors)
    defect = np.linalg.norm(damped*np.exp(np.tile(MODES, 2))-vectors, axis=0)/np.sqrt(norms)
    data = dict(sites=n, length=length, g=g, max_residual=max(rn,rb),
                gaps_pi_units=gaps.tolist())
    if g == 1:
        levels = ordered_levels(n, length)
        for tag, values in [('B0', en), ('B1', eb[:2])]:
            for (lo, hi), value in zip(levels[tag], values):
                if not lo < value < hi:
                    raise ArithmeticError("Ritz value outside ordered band")
        data['ordered_energy_bounds'] = levels
        if n == 4:
            check_fock(vectors, weights)
    for i, tag in enumerate(['folded_3_2','folded_5_2','site_3_2','site_5_2']):
        data[tag] = dict(norm2=norms[i], weights=weights[:, i].tolist(),
                         ordered_share=weights[i%2,i]/norms[i], rms_pi_units=rms[i],
                         euclidean_defect=defect[i])
    return data


def run(sites, length):
    s, t = build_sector(sites, sites//2), build_sector(sites, sites//2+1)
    for g in (0, 1):
        yield measure(s, t, length, g)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sites', type=int, nargs='+', choices=(4,6,8,10), default=[4,6,8,10])
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    rows = []
    for n in args.sites:
        for entry in run(n, 8):
            rows.append(entry)
            args.output.write_text(json.dumps(rows, indent=2)+'\n')
