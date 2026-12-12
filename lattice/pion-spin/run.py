"""Generate independent zero-field O(4) chains at the specified couplings.

Pilot runs are excluded. The six-component raw records are described in
spins.cpp. Use one fresh directory per build and run plan.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import time

# D, side, simulation coupling, Wolff flips, records per chain
PLAN = [
    (2,  8, 2.675,   3,  8192),
    (2, 12, 2.829,   3,  8192),
    (2, 16, 2.925,   3,  8192),
    (2, 24, 3.050,   3,  8192),
    (2, 32, 3.155,   3,  8192),
    (2, 48, 3.284,   3,  8192),
    (2, 64, 3.400,   3,  8192),
    (3,  6, 1.005,   4,  8192),
    (3,  8, .9793,   5,  8192),
    (3, 12, .9593,   7,  8192),
    (3, 16, .9532,  10,  8192),
    (3, 24, .9460,  15,  8192),
    (3, 32, .9421,  20,  8192),
    (4,  4, .6310,   7, 16384),
    (4,  6, .6140,  15, 16384),
    (4,  8, .6104,  26, 16384),
    (4, 12, .6086,  57, 16384),
    (4, 16, .60830,102, 12288),
    (4, 24, .60824,228,  8192),
    (4, 32, .60822,405,  4096),
    (4, 48, .60831,910,  4096),
]
CHAINS, BURN = 4, 512
# The two largest planar lattices have additional overlapping histograms.
BRACKETS = {(2, 48): (3.234, 3.334), (2, 64): (3.350, 3.450)}


def couplings(item):
    return (item[2], *BRACKETS.get(item[:2], ()))


def key(d, length):
    return f"D{d}L{length}"


def seed(d, length, chain, group=0):
    return 741000000 + group*1000000 + d*100000 + length*100 + chain


def path(directory, d, length, chain, group=0):
    suffix = f"-b{group}" if group else ""
    return directory / f"{key(d, length)}{suffix}-c{chain}.bin"


def sample(directory, executable, item, chain, group=0):
    d, length, _, flips, count = item
    beta = couplings(item)[group]
    target = path(directory, d, length, chain, group)
    if target.exists():
        if target.stat().st_size != count*48:
            raise ValueError(f"Wrong size {target}")
        return target.name, 0.
    temp = target.with_suffix(".partial")
    args = (d, length, beta, seed(d, length, chain, group), chain % 2, flips, 1, BURN, count)
    start = time.monotonic()
    subprocess.run([executable, *map(str, args), temp], check=True)
    assert temp.stat().st_size == count*48
    temp.replace(target)
    return target.name, time.monotonic()-start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--program", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    args.directory.mkdir(exist_ok=True, parents=True)
    # Start the largest cases early and keep smaller results flowing.
    jobs = [(item, i, b) for item in PLAN for i in range(CHAINS)
            for b in range(len(couplings(item)))]
    jobs.sort(key=lambda t: t[0][1]**t[0][0]*t[0][-1], reverse=True)
    jobs = jobs[:4] + jobs[4:][::-1]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(sample, args.directory, args.program.resolve(), item, i, b)
                   for item, i, b in jobs]
        for j, future in enumerate(as_completed(futures)):
            name, elapsed = future.result()
            print(f"{j+1}/{len(jobs)} {name} {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
