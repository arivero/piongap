"""Generate the three fixed-volume ensembles, using the existing C++ meter."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay import compile_meter, sampling

COUNTS = {4: 12288, 6: 8192, 8: 6144}
BURN = 1024
CHAINS = 4
ARCHIVE = HERE/'refinement.npz'


def length(xi, chain):
    # The last trajectory stopped at the 5888-row flush before the planned 6144.
    return 5888 if (xi, chain) == (8, 3) else COUNTS[xi]


def arguments(xi, chain, path):
    beta, h = sampling(xi)
    seed = 261226700 + 100*xi + chain
    return [4, 4*xi, beta, h, seed, chain % 2, max(3, xi), BURN, length(xi, chain), path]


def read(directory, xi):
    def one(j):
        data = np.fromfile(directory/f'production-{xi}-{j}.bin', dtype=np.float64)
        data = data.reshape(length(xi, j), 12)
        assert np.isfinite(data).all() and np.max(data[:, 9]) < 1.e-8
        assert np.all(data[:, 2:8:2] >= data[:, 3:8:2])
        return data[:, [0,1,2,3,4,5,6,7,10,11]]
    return np.concatenate([one(j) for j in range(CHAINS)])


def pack(directory, out):
    series = {f'x{xi}': read(directory, xi) for xi in COUNTS}
    with out.open('xb') as data:
        np.savez_compressed(data, **series)


def simulate(out):
    if out.exists():
        raise FileExistsError(out)
    with tempfile.TemporaryDirectory() as work:
        area = Path(work)
        exe = compile_meter(area)

        def run(job):
            xi, n = job
            path = area/f'production-{xi}-{n}.bin'
            subprocess.run([exe, *map(str, arguments(xi, n, path))], check=True)
            print(f'Finished xi={xi}, chain={n}', flush=True)

        jobs = [(xi, n) for xi in COUNTS for n in range(CHAINS)]
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(run, jobs))
        pack(area, out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new observations file, e.g. replay.npz')
    simulate(parser.parse_args().output)
