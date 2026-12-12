"""Follow neutral/charged crossing pairs to equal quark-mass response.

Run OPENBLAS_NUM_THREADS=1 python3 tangent_crossing.py from this directory.
The ten-site solve is optional and slower. No eigenvector files are written.
"""
import argparse
from dataclasses import dataclass
import json

import numpy as np
from scipy import optimize, linalg

from gauss_chain import build_sector
from large_probes import low_modes
from susy_crossing import optimum, trial_columns


@dataclass
class Levels:
    h: object
    energy: np.ndarray
    vector: np.ndarray
    mass: np.ndarray
    length: np.ndarray


def spectrum(sector, m, length, count):
    a = length / sector.sites
    h = sector.hamiltonian(m, a/2, 1/(2*a))
    e, v = low_modes(h, count)
    err = linalg.norm(h @ v - v*e)
    if err > 2.e-10 or min(np.diff(e[:count])) < 1.e-7:
        raise ArithmeticError("unresolved eigenpair or neighbouring level")
    dm = (v*v).T @ sector.defects
    el = (v*v).T @ sector.three_casimir * a/6
    # H = m D + E + T, where E scales as L and T as 1/L.
    dlogl = 2*el + m*dm - e
    return Levels(h, e, v, dm, dlogl)


def solve(n, verbose=False):
    neutral = build_sector(n, n//2)
    charged = build_sector(n, n//2+1)
    cache = {}

    def levels(m, length):
        return spectrum(neutral, m, length, 3), spectrum(charged, m, length, 2)

    def difference(m, length):
        if (m, length) not in cache:
            a, b = levels(m, length)
            obs = np.array([b.energy[0]-a.energy[1], b.mass[0]-a.mass[1],
                            b.length[0]-a.length[1]])
            cache[m, length] = obs
            if verbose:
                print(n, m, length, "difference, derivatives", obs, flush=True)
        return cache[m, length]

    # Starting points specify which local root to examine. No uniqueness
    # outside this neighbourhood or rigorous eigencount is assumed.
    seed = {4:(.2963, 4.4585), 6:(.2271, 6.5366), 8:(.1734, 8.6534),
            10:(.135, 10.77)}[n]
    eq = lambda z: difference(*np.exp(z))[:2]
    answer = optimize.root(eq, np.log(seed), tol=2.e-9)
    m, length = np.exp(answer.x)
    base, slope, dl = difference(m, length)
    if max(abs(base), abs(slope)) > 2.e-8 or dl >= 0:
        raise ArithmeticError("tangency check failed")

    # Independent energy differences and derivatives of the same states.
    h = .001
    low = difference(m*np.exp(-h), length)
    high = difference(m*np.exp(h), length)
    k = (high[0]+low[0]-2*base)/h**2
    k2 = (m*np.exp(h)*high[1]-m*np.exp(-h)*low[1])/(2*h)
    np.testing.assert_allclose(k, k2, rtol=2.e-5, atol=1e-7)
    if k <= 0:
        raise ArithmeticError("not a minimum along the mass direction")

    # Check opening of two crossing brackets on increasing log length.
    opening = np.sqrt(-2*dl/k)
    step = 1.e-4
    deeper = length*np.exp(step)
    inside = difference(m, deeper)[0]
    np.testing.assert_allclose(inside/step, dl, rtol=.003)
    outside = [difference(m*np.exp(s*2*opening*np.sqrt(step)), deeper)[0]
               for s in (-1, 1)]
    if not inside < 0 < min(outside):
        raise ArithmeticError("the two predicted brackets did not open")
    a, b = levels(m, length)
    gap = a.energy[1]-a.energy[0]
    sep = min(gap, a.energy[2]-a.energy[1], b.energy[1]-b.energy[0])
    response = m*(a.mass[1]-a.mass[0])/gap
    meson, baryon = a.vector[:, 1], b.vector[:, 0]
    f, g = trial_columns(neutral, charged, meson, baryon)
    delta, share, max_share, eta = optimum(
        f, g, b.h, a.h, a.energy[1], b.energy[0], meson, baryon)
    return dict(sites=n, mass=float(m), length=float(length), spacing=float(length/n),
                gap=float(gap), separation=float(sep), residual=float(base),
                mass_slope_difference=float(slope), common_log_slope=float(response),
                length_slope_difference=float(dl), log_mass_curvature=float(k),
                curvature_from_slopes=float(k2), opening=float(opening),
                left=float(outside[0]), middle=float(inside), right=float(outside[1]),
                defect=float(delta), pair_share=float(share), best_share=float(max_share),
                per_pole=float(eta), relative_cost=float(eta/gap))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sites", type=int, nargs="+", choices=(4, 6, 8, 10), default=[4, 6, 8])
    p.add_argument("--verbose", action="store_true")
    args = p.parse_args()
    for sites in args.sites:
        print(json.dumps(solve(sites, args.verbose), sort_keys=True), flush=True)
