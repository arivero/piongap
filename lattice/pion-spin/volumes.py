"""Positive-field runs across physical volume and lattice spacing.

Each z=2 simulation is an independent check on the primary Wolff data.
The other runs move towards the bulk conditions at F^2/m^(D-2)=4/2^D.
Use a fresh output directory for each run plan and executable.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import time

# D, z, xi_T, simulation beta, simulation h, number of records per chain
PLAN = [
    (2,2, 8, 2.921, .02983, 8192),
    (2,4, 4, 2.413, .1038, 8192),
    (2,4, 6, 2.554, .0483, 8192),
    (2,4, 8, 2.650, .0281, 8192),
    (2,4,12, 2.786, .0131, 8192),
    (2,6, 4, 2.410, .1031, 8192),
    (2,6, 6, 2.550, .0480, 8192),
    (2,6, 8, 2.646, .0279, 8192),
    (2,6,12, 2.783, .0130, 8192),
    (3,2, 4, .9793, .02328, 8192),
    (3,4, 3, .9540, .0460, 8192),
    (3,4, 4, .9493, .02237, 8192),
    (3,4, 6, .9437, .00815, 8192),
    (3,4, 8, .9410, .00399, 8192),
    (3,6, 3, .9528, .0460, 8192),
    (3,6, 4, .9482, .02232, 8192),
    (3,6, 6, .9430, .00813, 8192),
    (3,6, 8, .9402, .00399, 8192),
    (4,2, 4, .6102, .00626, 8192),
    (4,4, 2, .6090, .04965, 8192),
    (4,4, 3, .6054, .01459, 8192),
    (4,4, 4, .6057, .00621, 8192),
    (4,4, 6, .6064, .001842, 8192),
    (4,4, 8, .6071, .000776, 4096),
    (4,6, 2, .6079, .04960, 8192),
    (4,6, 3, .6051, .01458, 8192),
    (4,6, 4, .6055, .00619, 8192),
    (4,6, 6, .60635, .001835, 4096),
]
CHAINS, BURN = 4, 512
# Additional ensembles at the same field where a single histogram
# did not bracket both tuning equations. Equal counts in every group.
BRACKETS = {(4,6,6): (.60695,)}


def couplings(item):
    return (item[3], *BRACKETS.get(item[:3], ()))


def key(d,z,xi,*_):
    return f"D{d}Z{z}X{xi}"


def seed(item,chain,group=0):
    d,z,xi = item[:3]
    return 563000000+1000000*group+100000*d+1000*z+10*xi+chain


def path(directory,item,chain,group=0):
    suffix = f"-b{group}" if group else ""
    return directory/f"{key(*item)}{suffix}-c{chain}.bin"


def run(directory,exe,item,chain,group=0):
    d,z,xi,beta,h,count = item
    beta = couplings(item)[group]
    target = path(directory,item,chain,group)
    if target.exists():
        if target.stat().st_size != count*80:
            raise ValueError(f"Wrong size {target}")
        return target.name, 0.
    temp = target.with_suffix(".partial")
    args = d, z*xi, beta, h, seed(item,chain,group), chain%2, max(3,xi), BURN, count
    start = time.monotonic()
    subprocess.run([exe,*map(str,args),temp],check=True)
    assert temp.stat().st_size==count*80
    temp.replace(target)
    return target.name, time.monotonic()-start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--program",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    jobs = [(item,j,k) for item in PLAN for j in range(CHAINS)
            for k in range(len(couplings(item)))]
    assert len({seed(*job) for job in jobs})==len(jobs)
    jobs.sort(key=lambda t:(t[0][1]*t[0][2])**t[0][0]*t[0][-1])
    # Obtain early checks on small boxes before the expensive chains.
    first = [job for job in jobs if (job[0][1]*job[0][2])**job[0][0] <= 18000]
    last = [job for job in jobs if job not in first]
    with ThreadPoolExecutor(args.workers) as pool:
        futures = [pool.submit(run,args.directory,args.program.resolve(),*job)
                   for job in [*first,*reversed(last)]]
        for j,future in enumerate(as_completed(futures)):
            name,elapsed=future.result()
            print(f"{j+1}/{len(jobs)} {name} {elapsed:.2f} s",flush=True)


if __name__=="__main__":
    main()
