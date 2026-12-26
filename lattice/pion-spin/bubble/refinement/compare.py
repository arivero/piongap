"""Matched finite-torus comparison. Refit both couplings on every replica."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2
from sample import ARCHIVE, CHAINS, COUNTS, length, sampling
from analyse import angular_weight, bubbles, contact

NAMES = ['beta','h','D','Q0/M2','J','J_nz','J_e','eff','betaZ','1/g4',
         'E2','E3','s1','s2','s3','J_e-J','J_e/J','(J_e-J)D']
INDEX = {name: j for j, name in enumerate(NAMES)}
BLOCKS = [128, 256, 512]


def matched(chains, xi, sums):
    v = chains.reshape(-1, 10)
    fitted = contact(v[:, [0,1,2,3,8,9]], xi, sums)
    beta, h, d, _, j, _, edge, _ = fitted
    # Conditional higher Fourier moments, using the same two fitted couplings.
    beta0, h0 = sampling(xi)
    energy, radius = v[:, :2].T
    logw, a = angular_weight(h*radius)
    logw += (beta-beta0)*(energy-energy.mean()) - angular_weight(h0*radius)[0]
    w = np.exp(logw-logw.max())
    w /= w.sum()
    p0 = w@(a*radius**2)
    np.testing.assert_allclose(h*h*p0, 64., rtol=2.e-8)
    total = v[:, 2:8:2]
    parallel = v[:, 3:8:2]
    long = parallel + a[:,None]*(total-4*parallel)
    A = (w@(total-long))/(3*p0)
    B = (w@long)/p0
    x = (2*xi*np.sin(np.pi*np.arange(1,4)/(4*xi)))**2
    excess = A-1/(1+x)
    assert abs(excess[0]) < 1.e-8
    slope = (1/B-1/(1-d))/x
    beta_z = beta*p0/((4*xi)**4*xi**2)
    return np.r_[fitted, beta_z, 1/(12*d), excess[1:], slope,
                 edge-j, edge/j, (edge-j)*d]


def summarize(chains, xi, quick):
    sizes = [length(xi,j) for j in range(CHAINS)]
    assert chains.shape == (sum(sizes), 10)
    streams = np.split(chains, np.cumsum(sizes)[:-1])
    sums = bubbles(4*xi, xi)

    def estimate(a):
        return matched(a, xi, sums)

    val = estimate(chains)
    diff = estimate(np.concatenate(streams[::2]))-estimate(np.concatenate(streams[1::2]))
    print(f'xi={xi} S={sums[0]:.7f} Sedge={sums[1]:.7f}', flush=True)
    print('value:', val, '\nhot minus cold:', diff, flush=True)
    ans = dict(value=val.tolist(), hot_minus_cold=diff.tolist(), se={})
    if not quick:
        for b in BLOCKS:
            # For the 512 sensitivity only, retain full blocks within each chain.
            pieces = np.concatenate([a[:len(a)//b*b] for a in streams]).reshape(-1,b,10)
            jack = np.stack([estimate(np.delete(pieces,i,axis=0)) for i in range(len(pieces))])
            err = jack.std(axis=0)*np.sqrt(len(pieces)-1)
            ans['se'][b] = err.tolist()
            print(f'block {b} SE:', err, flush=True)
    return ans


def compare(results, block):
    ans = {}
    for name in ['J','J_e','J_nz','J_e-J','J_e/J','(J_e-J)D','betaZ','1/g4']:
        j = INDEX[name]
        y = np.array([a['value'][j] for a in results.values()])
        e = np.array([a['se'][block][j] for a in results.values()])
        w = e**-2
        common = (w@y)/w.sum()
        se = 1/np.sqrt(w.sum())
        stat = w@((y-common)**2)
        p = chi2.sf(stat,len(y)-1)
        slope = (y[-1]-y[0])/np.log(2)
        err = np.hypot(e[-1],e[0])/np.log(2)
        ans[name] = dict(common=common, error=se, chisq=stat, p=p, slope=slope, slope_se=err)
        print(f'{name:10s} {common:.6f} +- {se:.6f} chisq {stat:.3f} p {p:.4g} '
              f'step {slope:+.6f} +- {err:.6f}')
    return ans


def run(data, quick):
    with np.load(data) as f:
        results = {xi: summarize(f[f'x{xi}'],xi,quick) for xi in COUNTS}
    tests = {}
    if not quick:
        for b in BLOCKS:
            print(f'Block {b}')
            tests[b] = compare(results,b)
    return dict(columns=NAMES, geometries=results, comparisons=tests)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true', help='central fits and split by initial state only')
    parser.add_argument('--data', type=Path, default=ARCHIVE)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    np.set_printoptions(precision=7, suppress=True)
    result = run(args.data,args.quick)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+'\n')
