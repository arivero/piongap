"""One-string principal angles for nested twelve-site Galerkin approximations."""

import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh

from gauss_chain import digits, BITS
from shell import local_moves
from twelve_site_count import core_patterns


@lru_cache(maxsize=None)
def move_table(n, edge, sign, fixed_scale=None):
    """Table indexed by prefix heights and the two local tableau digits."""
    radix = n//2 + 1
    dtype = float if fixed_scale is None else np.int64
    table = np.zeros((radix**3 * 64, 3), dtype=dtype)
    for a in range(min(radix, edge+1)):
        for b in range(a+1):
            for c in range(b+1):
                prefix = ((a*radix+b)*radix+c)*64
                for d in range(8):
                    mid = np.array([a, b, c]) + BITS[d]
                    if np.any(np.diff(mid) > 0) or mid[0] >= radix:
                        continue
                    for e in range(8):
                        after = mid + BITS[e]
                        if np.any(np.diff(after) > 0) or after[0] >= radix:
                            continue
                        for change, coeff in local_moves(edge+1, (a, b, c), d, e, fixed_scale):
                            if change * sign > 0:
                                if fixed_scale is not None and coeff == 0:
                                    raise ValueError("fixed_scale is too coarse to retain an edge")
                                table[prefix + 8*d + e, abs(change).bit_length()-1] = coeff
    return table


def edges(n, edge, sign, codes, fixed_scale=None):
    """Integer mode returns floor(fixed_scale/4 times each admissible weight)."""
    radix = n//2 + 1
    heights = np.zeros((len(codes), 3), dtype=np.int16)
    for x in range(edge):
        heights += BITS[digits(codes, n, x)]
    keys = ((heights[:, 0].astype(np.int32)*radix + heights[:, 1])*radix + heights[:, 2])*64
    keys += 8*digits(codes, n, edge) + digits(codes, n, edge+1)
    weights = move_table(n, edge, sign, fixed_scale)[keys]
    delta = sign * 7 * (1 << (3*(n-edge-2)))
    for c in range(3):
        which = np.flatnonzero(weights[:, c])
        yield which, codes[which] + delta*(1 << c), weights[which, c]


def combine(codes, values):
    codes = np.concatenate(codes)
    values = np.concatenate(values)
    if not len(codes):
        return codes, values
    idx = np.argsort(codes, kind="stable")
    codes = codes[idx]
    starts = np.r_[0, 1 + np.flatnonzero(codes[1:] != codes[:-1])]
    values = np.add.reduceat(values[idx], starts)
    return codes[starts], values


def apply_string(n, x, y, vector, grid=None):
    """Act in the full singlet representation, including every intermediate path."""
    if abs(x-y) == 1:
        codes, values = vector
        destinations, amplitudes = [], []
        scale = None if grid is None else 4*grid
        for src, dst, weight in edges(n, min(x,y), 1 if x < y else -1, codes, scale):
            if grid is not None:
                weight = weight / grid
            destinations.append(dst)
            amplitudes.append(weight*values[src])
        return combine(destinations, amplitudes)
    z = (x+y)//2
    ab = apply_string(n, x, z, apply_string(n, z, y, vector, grid), grid)
    ba = apply_string(n, z, y, apply_string(n, x, z, vector, grid), grid)
    return combine((ab[0], ba[0]), (ab[1], -ba[1]))


def core_hamiltonian(codes, diagonal, grid=None):
    """Build the core and its entire one-hop exterior coupling."""
    n = 12
    dtype = float if grid is None else np.int64
    fixed_scale = None if grid is None else 3*grid
    h = sparse.csr_matrix((len(codes), len(codes)), dtype=dtype)
    outside_codes, outside_src, outside_values = [], [], []
    for edge in range(n-1):
        for sign in (-1, 1):
            for src, dst, values in edges(n, edge, sign, codes, fixed_scale):
                if grid is None:
                    values = .75*values
                idx = np.searchsorted(codes, dst)
                inside = (idx < len(codes)) & (codes[np.minimum(idx, len(codes)-1)] == dst)
                if sign == 1:
                    h += sparse.csr_matrix((values[inside], (idx[inside], src[inside])), shape=h.shape)
                outside_codes.append(dst[~inside])
                outside_src.append(src[~inside])
                outside_values.append(values[~inside])
    shell, row = np.unique(np.concatenate(outside_codes), return_inverse=True)
    coupling = sparse.csr_matrix((np.concatenate(outside_values), (row, np.concatenate(outside_src))),
                                 shape=(len(shell), len(codes)))
    energies = diagonal/9 if grid is None else (diagonal*grid)//9
    return h + h.T + sparse.diags(energies, dtype=dtype), coupling


def measure(codes, modes, images, column_selection):
    """TSQR of zero-extended, vacuum-subtracted sources, including exterior rows."""
    source_codes = np.unique(np.concatenate([codes] + [image[0] for image in images]))
    rows = np.searchsorted(source_codes, codes)
    columns = []
    for dest, values in images:
        idx = np.searchsorted(source_codes, dest)
        columns.append(sparse.csc_matrix((values, idx, [0, len(idx)]), shape=(len(source_codes),1)))
    sources = sparse.hstack(columns, format="csr")
    vacuum = modes[:, 0]
    vacuum_overlap = vacuum @ sources[rows]
    inner = modes[:, 1:].T @ sources[rows]
    inner -= np.outer(modes[:, 1:].T @ vacuum, vacuum_overlap)
    extended_ground = np.zeros(len(source_codes))
    extended_ground[rows] = vacuum
    r = np.empty((0, len(images)))
    for j in range(0, len(source_codes), 4096):
        sl = slice(j, j+4096)
        chunk = sources[sl].toarray() - extended_ground[sl, None]*vacuum_overlap
        r = linalg.qr(np.vstack((r, chunk)), mode="r")[0][:len(images)]
    result = []
    for (radius, bidirectional), selected in column_selection.items():
        small = r[:, selected]
        _, sigma, vt = linalg.svd(small, full_matrices=False)
        rank = int(sum(sigma > sigma[0]*max(small.shape)*np.finfo(float).eps))
        overlaps = (inner[:, selected] @ vt[:rank].T)/sigma[:rank]
        least = float(linalg.svdvals(overlaps)[-1]**2) if rank >= inner.shape[0] else 0.
        result.append({"radius": radius, "both_orientations": bidirectional, "columns": len(selected),
                       "rank": rank, "smallest_raw_singular_value": float(sigma[-1]),
                       "least_squared_projection": least})
    return result


def run(cap):
    codes, diagonal = core_patterns(cap)
    codes, diagonal = np.asarray(codes, dtype=np.int64), np.asarray(diagonal)
    h, coupling = core_hamiltonian(codes, diagonal)
    energies, vectors = eigsh(h, k=32, ncv=72, which="SA", tol=1e-11,
                              v0=np.random.default_rng(42).standard_normal(len(codes)))
    cutoff = energies[0] + 7.4
    if energies[-1] <= cutoff:
        raise ArithmeticError("the computed spectrum does not bracket the band")
    end = int(np.searchsorted(energies, cutoff))
    residuals = [float(np.hypot(np.linalg.norm(h @ v - e*v), np.linalg.norm(coupling @ v)))
                 for e, v in zip(energies[:end+1], vectors.T[:end+1])]
    del h, coupling
    labels, images = [], []
    for odd in range(1, 12, 2):
        for even in range(0, 12, 2):
            distance = abs(odd-even)
            if distance <= 5:
                for reverse, (x, y) in enumerate(((odd, even), (even, odd))):
                    labels.append((distance, reverse))
                    images.append(apply_string(12, x, y, (codes, vectors[:, 0])))
    selection = {(r, bidirectional): [i for i, (d, rev) in enumerate(labels)
                                      if 2*d <= 3*r and (not rev or bidirectional)]
                 for r in (3,4) for bidirectional in (False, True)}
    angles = measure(codes, vectors[:, :end], images, selection)
    return {"nine_times_diagonal_cap": cap, "core_dimension": len(codes),
            "band_dimension_in_core": end-1, "ground_energy": float(energies[0]),
            "last_in_band_above_ground": float(energies[end-1]-energies[0]),
            "first_above_band_above_ground": float(energies[end]-energies[0]),
            "vacuum_residual": residuals[0], "max_excited_band_residual": max(residuals[1:end]),
            "first_excluded_mode_residual": residuals[end],
            "angles": angles}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--caps", type=int, nargs="+", default=[160,185,210,230,250])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for cap in args.caps:
        rows.append(run(cap))
        args.output.write_text(json.dumps(rows, indent=2)+"\n")
