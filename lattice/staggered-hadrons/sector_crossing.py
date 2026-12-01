"""Mass brackets for a crossing of the lowest meson and charged-baryon levels."""

import argparse
import gc
import json
from pathlib import Path

import numpy as np
from scipy import sparse

from gauss_chain import build_sector, free_floor
from large_probes import low_modes


def fixed_matrix(sites, b, spacing):
    s = build_sector(sites, sites//2+b)
    return s.hamiltonian(0., spacing/2, 1/(2*spacing)), s.defects


def levels(operator, mass, count):
    base, defects = operator
    h = base+sparse.diags(mass*defects)
    e, v = low_modes(h, count)
    residual = max(np.linalg.norm(h @ u - a*u) for a, u in zip(e, v.T))
    return e[:count], residual


def run(sites, length, precision):
    spacing = length/sites
    neutral = fixed_matrix(sites, 0, spacing)
    charged = fixed_matrix(sites, 1, spacing)
    cache = {}
    def measure(mass):
        if mass not in cache:
            e, r = levels(neutral, mass, 3)
            b, t = levels(charged, mass, 2)
            cache[mass] = {"mass": mass, "vacuum": float(e[0]),
                           "neutral": float(e[1]-e[0]), "charged": float(b[0]-e[0]),
                           "difference": float(b[0]-e[1]), "max_residual": float(max(r, t))}
        return cache[mass]
    scout = [0., .125, .25, .5, 1., 1.5, 2., 3., 4.]
    scan = [measure(mass) for mass in scout]
    brackets = []
    for left, right in zip(scan, scan[1:]):
        lo, hi = left["mass"], right["mass"]
        if left["difference"]*right["difference"] >= 0:
            continue
        while hi-lo > precision:
            mid = (lo+hi)/2
            if measure(mid)["difference"]*measure(lo)["difference"] <= 0:
                hi = mid
            else:
                lo = mid
        brackets.append((lo, hi))
    checks = []
    for lo, hi in brackets:
        for mass in (lo, hi):
            row = measure(mass)
            onset = min(row["neutral"], row["charged"])
            for b in range(2, sites//2+1):
                floor = float(free_floor(sites, b, mass, 1/(2*spacing)) - row["vacuum"])
                if floor > onset:
                    checks.append({"mass": mass, "all_abs_B_at_least": b, "analytic_free_floor": floor})
                    break
                block = fixed_matrix(sites, b, spacing)
                e, err = levels(block, mass, 1)
                checks.append({"mass": mass, "baryon": b, "minimum": float(e[0]-row["vacuum"]),
                               "residual": float(err)})
                del block
    return {"sites": sites, "cell_length": length, "brackets": brackets, "scan": scan,
            "endpoints": [measure(m) for bracket in brackets for m in bracket],
            "higher_charge_checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", required=True, choices=(4, 6, 8, 10))
    parser.add_argument("--lengths", type=float, nargs="+", default=[8., 12.])
    parser.add_argument("--precision", type=float, default=.0005)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = []
    for n in args.sites:
        for length in args.lengths:
            result.append(run(n, length, args.precision))
            args.output.write_text(json.dumps(result, indent=2)+"\n")
            gc.collect()
