"""Approach fixed physical cell lengths with isotropic hopping, fixed m=2 and g=1."""

import argparse
import gc
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse

from gauss_chain import build_sector, digits, free_floor
from large_probes import low_modes
from probes import charged_vectors, meson_vectors


def parity_modes(sector, hamiltonian, guess):
    """Neutral particle-hole reflection reverses and complements the three-bit site digits."""
    image = np.zeros_like(sector.codes)
    for x in reversed(range(sector.sites)):
        image = 8*image+7-digits(sector.codes, sector.sites, x)
    perm = np.searchsorted(sector.codes, image)
    if not np.array_equal(sector.codes[perm], image):
        raise ArithmeticError("reflection did not preserve the neutral basis")
    all_idx = np.arange(len(perm), dtype=np.int32)
    difference = hamiltonian-hamiltonian[perm][:, perm]
    if np.max(abs(difference.data), initial=0.) > 1.e-13:
        raise ArithmeticError("particle-hole reflection did not commute with the Hamiltonian")
    del difference
    pair = all_idx[all_idx < perm]
    fixed = all_idx[all_idx == perm]
    answers = []
    residual = 0.
    for sign in (1, -1):
        row = np.r_[pair, perm[pair]]
        col = np.tile(np.arange(len(pair)), 2)
        val = np.r_[np.ones(len(pair)), np.full(len(pair), sign)]/np.sqrt(2)
        width = len(pair)
        if sign == 1:
            row, col, val = np.r_[row, fixed], np.r_[col, width+np.arange(len(fixed))], np.r_[val, np.ones(len(fixed))]
            width += len(fixed)
        embed = sparse.csr_matrix((val, (row, col)), shape=(len(perm), width))
        block = (embed.T @ hamiltonian @ embed).tocsr()
        count = guess
        while True:
            energy, modes = low_modes(block, count)
            if sign == 1:
                # The Perron ground has positive reflection parity in this convention.
                ground = energy[0]
            if energy[-1] > ground+11:
                break
            count += 16
            del modes
        residual = max(residual, max(np.linalg.norm(block @ v - e*v) for e, v in zip(energy, modes.T)))
        answers.append((embed, energy, modes))
    energies = np.r_[answers[0][1], answers[1][1]]
    order = np.argsort(energies)
    energies = energies[order]
    original_width = len(answers[0][1])
    wide_count = sum(max(0, sector.sites-d) for d in (1, 3, 5))+sector.sites*(sector.sites-1)//2
    stop = np.searchsorted(energies, ground+11.)
    if stop-1 > wide_count:
        stop = np.searchsorted(energies, ground+7.4)
    vectors = np.empty((len(perm), stop), order="F")
    for j, index in enumerate(order[:stop]):
        branch = int(index >= original_width)
        embed, _, modes = answers[branch]
        vectors[:, j] = embed @ modes[:, index - branch*original_width]
    return energies, vectors, residual


def diagnose(sector, modes, energy, vacuum, neutral, ground, cutoff, wide, max_distance=None):
    start = int(sector.baryon == 0)
    stop = np.searchsorted(energy, ground+cutoff)
    count = int(stop-start)
    if abs(sector.baryon) == 1:
        columns = charged_vectors(neutral, sector, vacuum, wide)
    elif sector.baryon == 0:
        columns = meson_vectors(neutral, vacuum, wide, max_distance=max_distance)
    else:
        return {"states": count, "trials": 0, "frame": 0. if count else 1.}
    ntrial = columns.shape[1]
    if count > ntrial:
        frame = 0.
    elif count == 0:
        frame = 1.
    else:
        inner = modes[:, start:stop].T @ columns
        image = linalg.solve(columns.T @ columns, inner.T, assume_a="pos")
        frame = float(max(0., linalg.eigvalsh(inner @ image)[0]))
    return {"states": count, "trials": ntrial, "frame": frame}


def run(sites, length):
    spacing = length/sites
    mass, electric, hopping = 2., spacing/2, 1/(2*spacing)
    neutral = build_sector(sites, sites//2)
    rows = []
    for b in range(sites//2+1):
        floor = float(free_floor(sites, b, mass, hopping))
        if b and floor >= ground+11:
            rows.append({"baryon": b, "free_floor_relative": floor-ground})
            break
        sector = neutral if b == 0 else build_sector(sites, sites//2+b)
        hamiltonian = sector.hamiltonian(mass, electric, hopping)
        if b == 0:
            count = 1+sum(max(0, sites-d) for d in (1, 3, 5))+sites*(sites-1)//2+8
        else:
            count = 3*sites//2+10
        if sites == 10 and b == 0:
            e, v, residual = parity_modes(sector, hamiltonian, 90 if length <= 8 else 58)
        else:
            while True:
                e, v = low_modes(hamiltonian, min(count, len(sector.codes)))
                if e[-1] > (e[0] if b == 0 else ground)+11 or len(e) == len(sector.codes):
                    break
                count += 16
                del e, v
            residual = max(np.linalg.norm(hamiltonian @ u - a*u) for a, u in zip(e, v.T))
        if b == 0:
            ground = float(e[0])
        del hamiltonian
        if b == 0:
            vacuum = v[:, 0].copy()
            fidelity = float(vacuum[neutral.defects == 0][0]**2)
        result = {str(cut): diagnose(sector, v, e, vacuum, neutral, ground, cut, wide)
                  for cut, wide in ((7.4, False), (11., True))}
        row = {"baryon": b, "first_excitation": float(e[int(b == 0)]-ground),
               "bands": result, "max_residual": float(residual)}
        if b == 0:
            row["neutral_7.4_one_string"] = {
                str(distance): diagnose(sector, v, e, vacuum, neutral, ground, 7.4, False, distance)
                for distance in (3, 5, 7) if distance < sites}
        rows.append(row)
        del sector, e, v
        gc.collect()
    return {"sites": sites, "cell_length": length, "spacing": spacing, "vacuum": ground,
            "bare_sea_fidelity": fidelity, "sectors": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", default=[4, 6, 8, 10])
    parser.add_argument("--lengths", type=float, nargs="+", default=[8., 12.])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = []
    for n in args.sites:
        for length in args.lengths:
            result.append(run(n, length))
            args.output.write_text(json.dumps(result, indent=2)+"\n")
