"""Signed five-point control on the first 256 fields per hopping chain.

The real number stored is Im <Phi1(x) Phi2(x+t) Phi3(x+xhat)
Phi4(x+yhat) Phi5(x+zhat)> in the specified real fiveplet convention.
Average over all origins. No coincidence or vacuum subtraction.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from pairs import Solver, data_sources, load_saved, wilson


def parity(order):
    inversions = sum(a > b for i, a in enumerate(order) for b in order[i+1:])
    return (-1)**inversions


def oriented(solver, g, reflection=False):
    first = np.arange(solver.volume)
    sites = [first, *solver.forward.T]
    if reflection:
        sites[4] = solver.backward[:, 3]
    blocks = {(i, j): g[x, y]*solver.g5 for i, x in enumerate(sites)
              for j, y in enumerate(sites) if i != j}
    trace = np.zeros(solver.volume)
    for i, j, k, l in permutations(range(1, 5)):
        product = blocks[0, i] @ blocks[i, j] @ blocks[j, k] @ blocks[k, l]
        trace += parity((i, j, k, l))*np.einsum("iab,iba->i", product, blocks[l, 0])
    return -trace / (2*np.sqrt(2))


def replay(job):
    name, library, out, count = job
    solver = Solver(int(name[3]))
    archive = load_saved(name)
    rows = []
    with threadpool_limits(limits=1):
        for i, q in enumerate(solver.links(library, name, count)):
            logw, pion, g, _ = solver.solve(q)
            assert abs(logw-archive["logweight"][i]) < 1e-9
            assert np.max(abs(pion-archive["pion"][i])) < 2e-12
            rows.append([oriented(solver, g, reversed_axis).mean()
                         for reversed_axis in (False, True)])
    dest = out / (name + ".orientation.npz")
    np.savez_compressed(dest, rows=np.array(rows))
    return dest.name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--count", type=int, default=256)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    jobs = [(name, args.library, args.out, args.count) for name in data_sources()]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, name in enumerate(pool.map(replay, jobs)):
            print(f"{i+1}/{len(jobs)} {name}", flush=True)


if __name__ == "__main__":
    main()
