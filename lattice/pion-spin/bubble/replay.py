"""Small nearest-neighbour runs measuring the *whole* bubble sum.

Use OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B replay.py --run
to generate the 4D runs (C++17); default mode reads the packed observations.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy import optimize, special

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))
from volume_fit import angular_weight, blocked, fit, DATA, PLAN, key

# Archive fits are used only to centre a new single-histogram run.
# z=4, xi=2,3,4 on independent seeds. Alternate hot and cold starts.
COUNTS = {2:8192, 3:4096, 4:2048}
BURN = 512
CHAINS = 4
ARCHIVE = HERE/'contact.npz'


def compile_meter(directory):
    """Reuse the existing sampler, changing the observation function only."""
    s = (BASE/'source.cpp').read_text()
    assert s.count('std::array<double,10>') == 2 and s.count('record[9]=error;') == 1
    s = s.replace('std::array<double,10>', 'std::array<double,12>')
    s = s.replace('record[9]=error;', '''record[9]=error;
        for(int i=0;i<volume;++i) {
            double u=product(state[i],total);
            record[10]+=u*u;
            for(int j=0;j<D;++j)
                record[11]+=u*product(state[neighbours[i][2*j]],total);
        }
        record[10]/=volume*s2;
        record[11]/=volume*s2*D;''')
    source = directory/'meter.cpp'
    source.write_text(s)
    exe = directory/'meter'
    subprocess.run(['g++','-O3','-std=c++17','-o',str(exe),str(source)],check=True)
    return exe


def sampling(xi):
    row = json.loads((BASE/'volume-results.json').read_text())['measurements'][f'D4Z4X{xi}']
    return row['central'][:2]


def generate():
    data = {}
    with tempfile.TemporaryDirectory() as work:
        area = Path(work)
        exe = compile_meter(area)
        def run(job):
            xi, n = job
            beta,h = sampling(xi)
            path = area/f'{xi}-{n}.bin'
            args = [4,4*xi,beta,h,260124300+10*xi+n,n%2,max(3,xi),BURN,COUNTS[xi],path]
            subprocess.run([exe,*map(str,args)],check=True)
            a = np.fromfile(path,dtype=np.float64).reshape(COUNTS[xi],12)
            assert np.max(a[:,9]) < 1.e-8 and np.all(np.isfinite(a))
            print(f'Finished xi={xi}, chain={n}',flush=True)
            # Store sufficient statistics for both contact and nearest-neighbour tests.
            return a[:,[0,1,2,3,10,11]]
        with ThreadPoolExecutor(max_workers=2) as pool:
            for xi in COUNTS:
                data[f'x{xi}'] = np.stack(list(pool.map(run,[(xi,n) for n in range(CHAINS)])))
    np.savez_compressed(ARCHIVE,**data)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',action='store_true')
    if parser.parse_args().run:
        generate()
