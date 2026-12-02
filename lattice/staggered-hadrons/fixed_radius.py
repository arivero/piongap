"""Neutral one-string coverage at fixed L=8 and m=2 for both endpoint orientations."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from gauss_chain import build_sector
from large_probes import low_modes
from probes import bilinear


def coverage(band, sources):
    """Principal angle after orthonormalizing the raw vacuum-subtracted columns."""
    trial = np.column_stack(sources)
    q, r = linalg.qr(trial, mode="economic", overwrite_a=True)
    u, s, _ = linalg.svd(r, full_matrices=False)
    rank = int(np.count_nonzero(s > s[0] * max(r.shape) * np.finfo(float).eps))
    if rank < band.shape[1]:
        least = 0.
    else:
        overlaps = (band.T @ q) @ u[:, :rank]
        least = float(linalg.svdvals(overlaps)[-1]**2)
    return {"columns": len(sources), "rank": rank, "smallest_raw_singular_value": float(s[-1]),
            "largest_raw_singular_value": float(s[0]), "least_squared_projection": least}


def run(n, radii=(3, 4)):
    length, cutoff = 8, 7.4
    a = length / n
    sector = build_sector(n, n // 2)
    h = sector.hamiltonian(2., a/2, 1/(2*a))
    wanted = min(3*n, len(sector.codes))
    while True:
        energies, modes = low_modes(h, wanted)
        if energies[-1] > energies[0] + cutoff:
            break
        if wanted == len(sector.codes):
            raise ValueError("the spectrum does not bracket the energy window")
        wanted = min(wanted + n, len(sector.codes))
    end = int(np.searchsorted(energies, energies[0] + cutoff))
    residual = max(np.linalg.norm(h @ v - e*v) for e, v in zip(energies, modes.T))
    vacuum = modes[:, 0]
    band = modes[:, 1:end]
    rows = []
    forward, reverse = [], []
    previous = 0
    for radius in radii:
        for odd in range(1, n, 2):
            for even in range(0, n, 2):
                distance = abs(odd-even)
                if previous*n < length*distance <= radius*n:
                    for x, y, columns in ((odd, even, forward), (even, odd, reverse)):
                        v = bilinear(sector, x, y, vacuum)
                        columns.append(v - vacuum * (vacuum @ v))
        rows.append({"radius_cap": radius,
                     "largest_bond_distance": max(d for d in range(1, n, 2) if length*d <= radius*n),
                     "forward": coverage(band, forward), "both": coverage(band, forward + reverse)})
        previous = radius
    return {"sites": n, "length": length, "cutoff": cutoff, "mass": 2, "spacing": a,
            "neutral_dimension": len(sector.codes), "band_dimension_measured": end-1,
            "ground_energy": float(energies[0]), "last_in_band": float(energies[end-1]-energies[0]),
            "first_above_band": float(energies[end]-energies[0]), "largest_residual": float(residual),
            "radii": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", choices=(4, 6, 8, 10), default=[4, 6, 8, 10])
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    rows = []
    for sites in args.sites:
        rows.append(run(sites))
        args.output.write_text(json.dumps(rows, indent=2) + "\n")
