"""Sparse, full-singlet low spectra and unfiltered hadron angles on eight and ten sites."""

import argparse
import gc
import json
from pathlib import Path

import numpy as np
from scipy import linalg
from scipy.sparse.linalg import eigsh

from gauss_chain import build_sector, dimension
from probes import charged_vectors, meson_vectors


def low_modes(hamiltonian, count):
    n = hamiltonian.shape[0]
    if n <= count+3:
        return linalg.eigh(hamiltonian.toarray())
    return eigsh(hamiltonian, k=count, ncv=min(n, count+max(16, count//2)), which="SA",
                 v0=np.random.default_rng(411).standard_normal(n), tol=2.e-13)


def angles(energy, modes, columns, ground, cutoff, neutral):
    window = (energy < ground+cutoff)
    if neutral:
        window[0] = False
    gram = columns.T @ columns
    low = modes[:, int(neutral):int(neutral)+int(window.sum())].T @ columns
    if low.shape[0] != columns.shape[1]:
        raise ArithmeticError("the low multiplicity disagrees with the source count")
    weights = linalg.eigvalsh(low.T @ low, gram)
    return {"occupied": int(window.sum()), "frame": float(weights[0]),
            "last_low": float((energy[window]-ground)[-1]),
            "first_high": float(energy[energy >= ground+cutoff][0]-ground),
            "smallest_gram": float(linalg.eigvalsh(gram)[0])}


def run(sites, path):
    mass, electric, hopping = 2., 1., .25
    neutral = build_sector(sites, sites//2)
    data = {"sites": sites, "mass": mass, "electric": electric, "hopping": hopping,
            "dimension": sum(dimension(sites, k) for k in range(sites+1)), "sectors": {}}
    for charge in (0, 1, 2):
        sector = neutral if charge == 0 else build_sector(sites, sites//2+charge)
        if charge == 0:
            count = 1+sum(max(0, sites-d) for d in (1, 3, 5))+sites*(sites-1)//2+8
        elif charge == 1:
            count = 3*sites//2+8
        else:
            count = 4
        hamiltonian = sector.hamiltonian(mass, electric, hopping)
        energy, modes = low_modes(hamiltonian, count)
        residual = max(np.linalg.norm(hamiltonian @ u - e*u) for e, u in zip(energy, modes.T))
        del hamiltonian
        if charge == 0:
            ground = float(energy[0])
            vacuum = modes[:, 0].copy()
            data["ground"] = ground
            data["sea_fidelity"] = float(vacuum[neutral.defects == 0][0]**2)
        row = {"dimension": len(sector.codes), "max_residual": float(residual),
               "energies_above_vacuum": (energy-ground).tolist(), "bands": {}}
        if charge <= 1:
            for wide, cutoff in ((False, 7.4), (True, 11.)):
                cols = (meson_vectors(neutral, vacuum, wide) if charge == 0
                        else charged_vectors(neutral, sector, vacuum, wide))
                row["bands"][str(cutoff)] = angles(energy, modes, cols, ground, cutoff, charge == 0)
                del cols
        data["sectors"][str(charge)] = row
        if path:
            path.write_text(json.dumps(data, indent=2)+"\n")
        del sector, modes, energy
        gc.collect()
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, required=True, choices=(6, 8, 10))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = run(args.sites, args.output)
    if not args.output:
        print(json.dumps(data, indent=2))
