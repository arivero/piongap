"""Replay the SU(2) hopping proposal and measure separated pion pairs.

Each file covers an ordered range in one archived chain. Every regenerated
field is matched against the stored measurements before using its weight.
Python 3, NumPy, SciPy and threadpoolctl. See fiveplet.md for the geometry.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from io import BytesIO
import json
from pathlib import Path
import sys
import tarfile
import time

import numpy as np
from scipy.linalg.lapack import dgetrf, dgetri, dgetri_lwork
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "lattice" / "determinant-test"
sys.path.insert(0, str(SOURCE))
import wilson  # noqa: E402

MASS = 0.15
TILT = 0.5
BETA = 1.6
BURN = 300
SWEEPS = 8
LABELS = ["internal", "product", "vertical", "crossed", "loop1234", "loop1243",
          "loop1324", "single_vertical", "single_crossed"]


def data_sources():
    runs = json.loads((SOURCE / "results.json").read_text())["results"]
    return {entry["name"]: entry["n"] for run in runs if "-hop0.5" in run["geometry"]
            for entry in run["chains"]}


def load_saved(name):
    with tarfile.open(SOURCE / "measurements.tar.gz") as archive:
        source = archive.extractfile(name + "/batch-00000000.npz")
        with np.load(BytesIO(source.read())) as arrays:
            return dict(arrays)


def spin_basis():
    """Takagi change of basis of the antiunitary involution, site by site."""
    gamma = wilson.gamma_matrices()
    epsilon = np.array([[0, 1], [-1, 0]])
    a = np.kron(gamma[0] @ gamma[2], epsilon)
    g5 = np.kron(np.linalg.multi_dot(list(gamma)), np.eye(2))
    real_structure = a @ g5
    basis = (np.eye(8) + real_structure + 1j*(np.eye(8)-real_structure))/2
    assert np.array_equal(basis @ basis.T, real_structure)
    assert np.array_equal(basis.conj().T @ basis, np.eye(8))
    assert np.array_equal(basis.conj().T @ g5 @ basis, g5)
    return a, g5, basis


class Solver:
    def __init__(self, period):
        self.period = period
        _, self.forward, self.backward = wilson.geometry(3, period)
        self.volume = len(self.forward)
        self.n = 8 * self.volume
        _, g5, basis = spin_basis()
        self.g5 = np.diag(g5).real
        self.lwork = int(dgetri_lwork(self.n)[0])
        blocks = np.array([[[basis.conj().T @ np.kron(np.eye(4) + sign*gamma, u)
                             @ basis for u in wilson.matrices(np.eye(4))]
                            for sign in (-1, 1)] for gamma in wilson.gamma_matrices()])
        assert np.max(abs(blocks.imag)) == 0
        self.blocks = -0.5 * blocks.real.reshape(4, 2, 4, 64)

    def real_dirac(self, q):
        v = self.volume
        matrix = np.zeros((v, 8, v, 8), order="C")
        sites = np.arange(v)
        matrix[sites, :, sites, :] = (4 + MASS) * np.eye(8)
        for mu in range(4):
            links = q[:, mu].copy()
            if mu == 0:
                links[-27:] *= -1
            targets = self.forward[:, mu]
            matrix[sites, :, targets, :] = (links @ self.blocks[mu, 0]).reshape(v, 8, 8)
            links[:, 1:] *= -1
            matrix[targets, :, sites, :] = (links @ self.blocks[mu, 1]).reshape(v, 8, 8)
        # Work with the transpose in Fortran order, then transpose back.
        return matrix.reshape(self.n, self.n)

    def solve(self, q):
        lu, pivot, info = dgetrf(self.real_dirac(q).T, overwrite_a=True)
        if info:
            raise ArithmeticError(f"real LU failed at pivot {info}")
        logweight = 2 * (np.sum(np.log(abs(lu.diagonal()))) - self.n*np.log(4 + MASS))
        inv, info = dgetri(lu, pivot, lwork=self.lwork, overwrite_lu=True)
        if info:
            raise ArithmeticError(f"real inverse failed at pivot {info}")
        g = inv.T.reshape(self.volume, 8, self.volume, 8)
        norms = np.einsum("iajb,iajb->ij", g, g)
        t = self.period
        slices = norms.reshape(t, 27, t, 27).sum(axis=(1, 3))
        times = np.arange(t)
        pion = np.array([slices[(times+lag) % t, times].sum()/self.volume
                         for lag in times])
        h = g.transpose(0, 2, 1, 3)
        return logweight, pion, h, norms

    def links(self, library, name, stop):
        _, seed, start = name.rsplit("-", 2)
        seed = int(seed[1:])
        update = wilson.update_function(library, self.forward, self.backward, BETA, MASS, TILT)
        q = wilson.haar(np.random.default_rng(wilson.seed_for(seed, 0)), (self.volume, 4))
        if start == "cold":
            q[:] = [1., 0., 0., 0.]
        else:
            assert start == "hot"
        update(q, BURN, wilson.seed_for(seed, 1))
        for index in range(stop):
            update(q, SWEEPS, wilson.seed_for(seed, 2 + index))
            yield q

    def pairs(self, g, norms):
        """One link in space for each pair, no coincident insertions."""
        volume, t = self.volume, self.period
        source = np.repeat(np.arange(volume), 3)
        partner = self.forward[:, 1:].ravel()
        internal = norms[source, partner]
        h12 = g[source, partner] * self.g5
        def loop(ab, bc, cd, da):
            return np.einsum("ijk,ikj->i", ab @ bc, cd @ da).mean()

        out = []
        for lag in range(1, t//2 + 1):
            third = (source + lag*27) % volume
            fourth = (partner + lag*27) % volume
            h13 = g[source, third] * self.g5
            h14 = g[source, fourth] * self.g5
            h23 = g[partner, third] * self.g5
            h24 = g[partner, fourth] * self.g5
            h34 = g[third, fourth] * self.g5
            h31, h41, h32, h42, h43 = [a.transpose(0, 2, 1)
                                         for a in (h13, h14, h23, h24, h34)]
            out.append([internal.mean(), (internal * norms[third, fourth]).mean(),
                        (norms[source, third] * norms[partner, fourth]).mean(),
                        (norms[source, fourth] * norms[partner, third]).mean(),
                        loop(h12, h23, h34, h41), loop(h12, h24, h43, h31),
                        loop(h13, h32, h24, h41), norms[source, third].mean(),
                        (norms[source, fourth]+norms[partner, third]).mean()/2])
        return np.array(out)


def replay(job):
    name, first, stop, library, path = job
    period = int(name[3])
    path = path / f"{name}.{first:05d}-{stop:05d}.npz"
    if path.exists():
        with np.load(path) as a:
            assert len(a["rows"]) == stop-first and list(a["labels"]) == LABELS
        return path.name, 0
    data = load_saved(name)
    solver = Solver(period)
    maxdiff = np.zeros(5)
    rows = []
    start = time.monotonic()
    with threadpool_limits(limits=1):
        for i, q in enumerate(solver.links(library, name, stop)):
            if i < first:
                continue
            u = wilson.matrices(q)
            plaq, glue, _ = wilson.gauge_data(u, solver.forward, period)
            proposal = TILT * wilson.hopping_action(u, solver.forward, plaq, MASS)
            logweight, pion, g, norms = solver.solve(q)
            diff = np.array([abs(plaq-data["plaquette"][i]),
                             np.max(abs(glue-data["glue"][i])),
                             abs(proposal-data["logproposal"][i]),
                             abs(logweight-data["logweight"][i]),
                             np.max(abs(pion-data["pion"][i]))])
            if not (diff < [2e-14, 2e-14, 2e-12, 1e-9, 2e-12]).all():
                raise RuntimeError(f"Archived chain mismatch {name} row {i}: {diff}")
            maxdiff = np.maximum(maxdiff, diff)
            rows.append(solver.pairs(g, norms))
    tmp = path.with_suffix(".partial.npz")
    np.savez_compressed(tmp, rows=rows, maxdiff=maxdiff, labels=LABELS)
    tmp.replace(path)
    return path.name, time.monotonic() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--chunk", type=int, default=256)
    parser.add_argument("--limit", type=int, help="first rows per chain, for a short replay")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    jobs = []
    for name, count in data_sources().items():
        if args.limit:
            count = min(count, args.limit)
        for i in range(0, count, args.chunk):
            jobs.append((name, i, min(i + args.chunk, count), args.library, args.out))
    jobs.sort(key=lambda job: job[1])
    start = time.monotonic()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, (name, seconds) in enumerate(pool.map(replay, jobs)):
            print(f"{i+1}/{len(jobs)} {name} {seconds:.1f}s"
                  f"  total elapsed {time.monotonic()-start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
