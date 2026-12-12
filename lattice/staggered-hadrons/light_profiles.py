"""Certified excess densities and end/interior residues for light_chain.py.

First reproduce results/light-chain.json. In this directory run
OPENBLAS_NUM_THREADS=1 python3 light_profiles.py > results/light-profiles.json
"""
from fractions import Fraction as F
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse.linalg import eigsh

from gauss_chain import digits, patterns, POPCOUNT
from light_chain import G, Q, decimal, guard, matrix, maxabs, residual_interval, witness
from probes import baryon
from refinement_count import sqrt_upper


def dot(x, y):
    """Exact inner product by splitting into high and low integer parts."""
    base = 2**20
    guard(len(x)*max(base, maxabs(x)//base+1)*max(base, maxabs(y)//base+1))
    xh, xl = np.divmod(x, base)
    yh, yl = np.divmod(y, base)
    return int(xh @ yh)*base**2 + (int(xh @ yl)+int(xl @ yh))*base + int(xl @ yl)


def vectors(n, length, b, points):
    base, defects, error = matrix(n, length, b)
    phase = 1-2*(((defects + 3*b)//2) % 2)
    result = []
    for p in points:
        m = p['mass']
        h = base.copy()
        h.setdiag(base.diagonal()+defects*(m.numerator*G)//m.denominator)
        values, modes = eigsh(h.astype(float)/G, k=2, which="SA", tol=1e-10,
                              v0=np.random.default_rng(411).standard_normal(len(defects)))
        bands = p['B'+str(b)]
        floor = p['third_level_floors'][b]
        rows = []
        for i in range(1+b):
            center = F(round(values[i]*G), G)
            sep = (bands[1][0]-center if i == 0 else
                   min(center-bands[0][1], floor-center))
            v = modes[:, i]
            _, hi = residual_interval(h, values[i], v, error)
            if not 0 < hi-center < sep:
                raise ArithmeticError("unresolved direction")
            # Undo the sublattice sign for the physical determinant operator.
            x = phase * witness(v)
            rows.append((x, dot(x, x), (hi-center)/sep))
        result.append(rows)
    return result


def enclose(value, radius, probability=False):
    a, b = value-radius, value+radius
    if probability:
        a, b = max(0, a), min(1, b)
    return decimal((a, b))


def occupations(s, state):
    x, norm, _ = state
    return [F(dot(x, POPCOUNT[digits(s.codes, s.sites, j)]*x), 3*norm)
            for j in range(s.sites)]


def measure(s, t, vacuum, states):
    cells = s.sites//2
    v, nv, dv = vacuum
    sea = occupations(s, vacuum)
    profiles = []
    for state in states:
        excess = [u-w for u, w in zip(occupations(t, state), sea)]
        if sum(excess) != 1:
            raise ArithmeticError("charge sum rule failed")
        radius = dv+state[2]
        profiles.append(dict(site=[enclose(z, radius) for z in excess],
                             cell=[enclose(a+b, 2*radius)
                                   for a, b in zip(excess[::2], excess[1::2])]))
    # Integer envelopes, staggered phase and fermion parity to the right.
    # probes.baryon copies signed integers <= Q through binary64 exactly.
    local = np.column_stack([(-1)**j*baryon(s, t, 2*j+1, v).astype(np.int64)
                             for j in range(cells)])
    weights = np.eye(cells, dtype=np.int64)
    interior = {3: [0, 1, 0], 4: [0, 1, 1, 0], 5: [0, 70, 99, 70, 0]}[cells]
    sources = {}
    for name, f in [('end', weights[-1]), ('centre', weights[(cells-1)//2]),
                    ('interior', np.array(interior, dtype=np.int64))]:
        guard(Q*int(abs(f).sum()))
        w = local @ f
        nw = dot(w, w)
        intensity = F(nw, nv*int(f @ f))
        if not 0 < intensity <= 1:
            raise ArithmeticError("check determinant norm")
        # sin-angle bound after applying a contraction to the vacuum ray.
        image_error = sqrt_upper(2*dv**2/intensity)
        if image_error >= 1:
            raise ArithmeticError("source could vanish")
        shares, residues = [], []
        for x, nx, dx in states:
            share = F(dot(x, w)**2, nx*nw)
            shares.append(enclose(share, dx+image_error, True))
            residues.append(enclose(share*intensity, dx+dv, True))
        sources[name] = dict(weights=f.tolist(), norm_squared=enclose(intensity, dv, True),
                             fractions=shares, residues=residues)
    return dict(profiles=profiles, sources=sources)


def scan():
    data = Path(__file__).with_name('results') / 'light-chain.json'
    for group in json.loads(data.read_text(), parse_float=F):
        n, length, points = group['sites'], group['length'], group['results']
        neutral, charged = [vectors(n, length, b, points) for b in (0, 1)]
        s, t = [SimpleNamespace(sites=n, k=k, codes=patterns(n, k))
                for k in (n//2, n//2+1)]
        for p, (vacuum,), states in zip(points, neutral, charged):
            yield dict(sites=n, length=length, mass=float(p['mass']),
                       **measure(s, t, vacuum, states))


if __name__ == "__main__":
    print(json.dumps(list(scan()), indent=2))
