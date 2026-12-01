"""Full-spectrum probe and thermal tests, for the even chains of up to six sites."""

import argparse
import json

import numpy as np
from scipy import linalg
from scipy.optimize import brentq

from gauss_chain import build_sector
from probes import charged_vectors, meson_vectors


def frame_and_missing(energy, modes, columns, ground, cutoff, tau, remove_vacuum):
    """Represent the evolved trial span as a graph over the full low band."""
    relative = energy - ground
    active = np.arange(len(energy)) >= int(remove_vacuum)
    window = active & (relative < cutoff)
    high = active & ~window
    if columns is None:
        missing = np.ones(len(energy))
        frame = 0. if window.any() else 1.
        ncol = 0
    else:
        ncol = columns.shape[1]
        if window.sum() != ncol:
            raise ArithmeticError("the selected operator family and low band have different ranks")
        low_rows = modes[:, window].T @ columns
        high_rows = modes[:, high].T @ columns
        graph = linalg.solve(low_rows.T, high_rows.T).T
        graph *= np.exp(-tau * (relative[high, None] - relative[None, window]))
        cross = graph.T @ graph
        gram = np.eye(ncol) + cross
        frame = float(1 / linalg.eigvalsh(gram)[-1])
        missing = np.zeros(len(energy))
        missing[window] = linalg.solve(gram, cross, assume_a="pos").diagonal()
        missing[high] = 1 - np.sum(graph * linalg.solve(gram, graph.T, assume_a="pos").T, axis=1)
    return ncol, int(window.sum()), frame, relative[active], missing[active]


def minimum_scaled_heat(energy, missing, cutoff):
    shifts = cutoff - energy
    def values(s):
        return np.exp(s*shifts) * missing
    def derivative(s):
        return shifts @ values(s)
    if derivative(0) >= 0:
        time = 0.
    else:
        upper = 1.
        while derivative(upper) < 0:
            upper *= 2
        time = brentq(derivative, 0., upper)
    return {"time": time, "minimum": float(values(time).sum())}


def run(sites, mass=2., electric=1., hopping=.25):
    if sites > 6:
        raise ValueError("the full closed-trace benchmark uses at most six sites")
    neutral = build_sector(sites, sites//2)
    by_charge = {}
    for b in range(-sites//2, sites//2+1):
        sector = neutral if b == 0 else build_sector(sites, sites//2+b)
        hamiltonian = sector.hamiltonian(mass, electric, hopping).toarray()
        energy, modes = linalg.eigh(hamiltonian)
        by_charge[b] = sector, energy, modes
    vacuum = by_charge[0][2][:, 0]
    ground = by_charge[0][1][0]
    if any(row[1][0] <= ground for b, row in by_charge.items() if b):
        raise ArithmeticError("neutral ground assumption fails")
    delays = (0., .25, .5, 1., 2., 3., 4., 5., 6.)
    data = {"sites": sites, "mass": mass, "electric": electric, "hopping": hopping,
            "dimension": sum(len(e) for _, e, _ in by_charge.values()), "ground": float(ground),
            "neutral_gap": float(by_charge[0][1][1] - ground),
            "charged_gap": float(by_charge[1][1][0] - ground),
            "sea_fidelity": float(vacuum[neutral.defects == 0][0]**2), "bands": []}
    for wide, cutoff in ((False, 7.4), (True, 11.)):
        rows = []
        trial = {}
        for b, (sector, _, _) in by_charge.items():
            if b == 0:
                trial[b] = meson_vectors(neutral, vacuum, wide)
            elif abs(b) == 1:
                trial[b] = charged_vectors(neutral, sector, vacuum, wide)
            else:
                trial[b] = None
        for tau in delays:
            checks = [frame_and_missing(e, v, trial[b], ground, cutoff, tau, b == 0)
                      for b, (_, e, v) in by_charge.items()]
            energies = np.concatenate([r[3] for r in checks])
            missing = np.concatenate([r[4] for r in checks])
            rows.append({"tau": tau, "frame": min(row[2] for row in checks),
                         "scaled_missing_at_twice_tau": float(
                             np.exp(2*tau*(cutoff-energies)) @ missing),
                         "optimized_closed_trace": minimum_scaled_heat(energies, missing, cutoff)})
        lows = [e[e-ground < cutoff][-1]-ground for _, e, _ in by_charge.values()
                if (e-ground < cutoff).any()]
        highs = [e[e-ground >= cutoff][0]-ground for _, e, _ in by_charge.values()
                 if (e-ground >= cutoff).any()]
        data["bands"].append({"cutoff": cutoff, "trials": sum(row[0] for row in checks),
                              "states": sum(row[1] for row in checks),
                              "edge_below": float(max(lows)), "edge_above": float(min(highs)),
                              "thermal": rows})
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", default=[2, 4, 6])
    args = parser.parse_args()
    print(json.dumps([run(sites) for sites in args.sites], indent=2))
