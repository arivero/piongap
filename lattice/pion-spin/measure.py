"""Step scaling from rotationally averaged O(4) spin measurements.

Input columns in the packed file are the centred bond sum E, |S|, the
mean lowest nonzero Fourier intensity and its projection onto S. E is
centred per geometry. No field was present in the simulation. The angular
integral, retuning and their joint derivatives are done here.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import ive

from run import PLAN, CHAINS, BURN, path, key, couplings

HERE = Path(__file__).resolve().parent
DATA = HERE / "spin-data.npz"
SUMMARY = HERE / "spin-results.json"
GOAL_Z = 2.
GOAL_Y = 4.
COLUMNS = ["beta", "field", "R", "g4", "inv_g4", "M", "Z", "longitudinal_ratio",
           "log_pressure_ratio"]
FIELD_RATIO = 1.15


def load_raw(directory, item):
    d, length, _, _, count = item
    chains = np.stack([np.fromfile(path(directory, d, length, j, b), dtype=np.float64)
                       .reshape(count, 6) for b in range(len(couplings(item)))
                       for j in range(CHAINS)])
    assert np.isfinite(chains).all() and chains[:, :, 5].max() < 1.e-8
    assert np.all(chains[:, :, 2] >= chains[:, :, 3])
    return chains


def pack(directory, file):
    measured = {}
    for item in PLAN:
        d, length = item[:2]
        raw = load_raw(directory, item)
        tag = key(d, length)
        # Relative precision is retained for every Fourier intensity.
        # Remove the extensive constant before casting the action.
        midpoint = np.mean(raw[:, :, 0])
        raw[:, :, 0] -= midpoint
        measured[tag] = raw[:, :, :4].astype(np.float32)
        measured[tag + "_meta"] = [midpoint, raw[:, :, 4].mean(), raw[:, :, 5].max()]
    np.savez_compressed(file, **measured)


def histogram(e, beta):
    """Relative log partition sums for equal samples at all given betas.

    The action is centred. Return also the influence of estimating the
    log partition sums and the derivatives of the log target weights.
    """
    count = len(beta)
    if count == 1:
        return np.zeros_like(e), None, None
    logz = np.zeros(count)
    ratios = np.exp(e[:, None]*beta)
    for _ in range(24):
        density = ratios * np.exp(-logz)
        denominator = density.mean(axis=1)
        r = (density[:, 1:] / denominator[:, None])
        values = r.mean(axis=0)
        derivative = -np.diag(values) + r.T @ r / (count*len(e))
        update = np.linalg.solve(derivative, values-1)
        if np.max(abs(update)) < 1.e-11:
            break
        logz[1:] -= update
    else:
        raise ValueError("Histogram iteration did not converge")
    influence = -(r-values) @ np.linalg.inv(derivative).T
    return np.log(denominator), influence, r/count


def evaluate(inputs, params, z, y, k):
    e, s, v, q, log_den = inputs
    db, field = params
    x = s*field
    b1 = ive(1, x)
    a = ive(2, x)/(x*b1)
    logweight = np.log(2*b1/x)+x+db*e-log_den
    wt = np.exp(logweight-logweight.max())
    wt /= wt.mean()
    # a = I_2(x)/(x I_1(x)). The longitudinal angular second
    # moment is 1-3a and each transverse one is a.
    t = v - 4*q
    p0 = a*s**2
    p1 = (v - q - a*t)/3
    r1 = q + a*t
    target = z*z/(k*k+z*z)
    values = np.column_stack((x*x*a - y, p1 - target*p0, x*x, r1))
    mean = wt @ values / len(s)
    centred = values - mean
    # Jacobian in (scaled inverse coupling increment, scaled field).
    jac = np.empty((values.shape[1], 2))
    jac[:, 0] = (wt*e) @ centred / len(s)
    jac[:, 1] = (wt*s*x*a) @ centred / len(s)
    da = s*(1-4*a-x*x*a*a)/x
    derivatives = np.column_stack((s*x*(1-2*a-x*x*a*a),
                                   -(t/3+target*s*s)*da, 2*x*s, t*da))
    jac[:, 1] += wt @ derivatives / len(s)
    return mean, jac, wt, centred


def fit(rows, item, z=GOAL_Z, y=GOAL_Y):
    d, length, beta = item[:3]
    volume = length**d
    k = 2*length*np.sin(np.pi/length)
    e, s, v, q = rows.reshape(-1, 4).T
    e_scale, s_scale = np.std(e), np.mean(s)
    e = (e-e.mean())/e_scale
    den, dlogz, slopes = histogram(e, (np.array(couplings(item))-beta)*e_scale)
    inputs = (e, s/s_scale, v/(s_scale*s_scale), q/(s_scale*s_scale), den)
    params = np.array([0., np.sqrt(y*(4+y))])
    for step in range(20):
        mean, jac, wt, centred = evaluate(inputs, params, z, y, k)
        step_size = np.linalg.solve(jac[:2], mean[:2])
        if np.max(abs(step_size)) < 1.e-11:
            break
        params -= step_size / max(1., abs(step_size[0])/.4, abs(step_size[1])/.7)
        assert params[1] > 0
    else:
        raise ValueError(f"Tuning did not converge {item}, {mean[:2]}, {params}")
    # Linearized influence includes both tuning equations. The response
    # uses their exact target values at the fitted point.
    response = wt[:, None]*centred
    if slopes is not None:
        response += dlogz @ (slopes.T @ response / len(e))
    p_if = -response[:, :2] @ np.linalg.inv(jac[:2]).T
    obs_if = response[:, 2:] + p_if @ jac[2:].T
    r = mean[2]/y-3-y
    dr = obs_if[:, 0]/y
    g4 = 3*z**d*(1-r)/y
    dg4 = -3*z**d*dr/y
    field = params[1]/s_scale
    dh = p_if[:, 1]/s_scale
    magnet = y/(volume*field)
    zfactor = y/(volume*field**2)*(z/length)**2
    ratio = r*y/(params[1]**2*mean[3])
    assert ratio > 1 and r > 0 and g4 > 0, (item, mean, params)
    mlong = k/z/np.sqrt(ratio-1)
    dlong = (-.5*mlong*ratio/(ratio-1) *
             (dr/r - 2*dh/field - obs_if[:, 1]/mean[3]))
    # Free energy change for a 15% stronger external field. The derivative
    # includes both fitted parameters and the multi-histogram offsets.
    hi = params.copy()
    hi[1] *= FIELD_RATIO
    xlo, xhi = params[1]*inputs[1], hi[1]*inputs[1]
    ratio_w = np.exp(xhi-xlo)*ive(1,xhi)/(FIELD_RATIO*ive(1,xlo))
    high_w = wt*ratio_w
    cost = np.log(high_w.mean())
    high_w /= high_w.mean()
    dw = high_w-wt
    dc = (dw + p_if[:,0]*np.mean(dw*e)
          + p_if[:,1]*np.mean(inputs[1]*(high_w*FIELD_RATIO*ive(2,xhi)/ive(1,xhi)
                                         - wt*ive(2,xlo)/ive(1,xlo))))
    if slopes is not None:
        dc += dlogz @ (slopes.T @ dw / len(e))
    central = np.array([beta+params[0]/e_scale, field, r, g4, 1/g4, magnet, zfactor, mlong, cost])
    influence = np.column_stack((p_if[:, 0]/e_scale, dh, dr, dg4, -dg4/g4**2,
                                 -magnet*dh/field, -2*zfactor*dh/field, dlong, dc))
    assert np.isfinite(central).all() and np.isfinite(influence).all()
    return central, influence.reshape(*rows.shape[:2], -1), wt, params


def blocked(influence, block):
    chains, n, terms = influence.shape
    assert n % block == 0
    chunks = influence.reshape(chains//CHAINS, CHAINS*(n//block), block, terms).mean(axis=2)
    # Simulation couplings are fixed strata. Do not count differences of
    # their population means as fluctuations of the global estimate.
    return np.sqrt(np.var(chunks, axis=1, ddof=1).sum(axis=0)/chunks.shape[1])/len(chunks)


def integrated_time(series):
    """Variance factor with initial monotonized positive pair sums."""
    n = len(series)
    fft = np.fft.rfft(series-series.mean(), n=2*n)
    raw = np.fft.irfft(abs(fft)**2, n=2*n)[:n//2]/np.arange(n,n-n//2,-1)
    autocorr = raw/raw[0]
    pairs = np.minimum.accumulate(autocorr.reshape(-1,2).sum(axis=1))
    return max(1., 2*np.maximum(pairs,0).sum()-1.)


def analyze(rows, item, meta):
    d, length, beta, flips, n = item
    central, influence, wt, params = fit(rows, item)
    errors = {str(b): blocked(influence, b) for b in (32,64,128,256,512)}
    # Hot versus cold starts and full retuning after removing a chain.
    by_start = [fit(rows[i::2], item)[0] for i in range(2)]
    leave_one = np.stack([fit(np.delete(rows, np.arange(i, len(rows), CHAINS), 0), item)[0]
                          for i in range(CHAINS)])
    taus = [integrated_time(a[:, 2]) for a in influence]
    tau_beta = [integrated_time(a[:, 0]) for a in influence]
    checks = np.max(abs((by_start[0]-by_start[1])/(2*errors["128"])))
    print(f"D{d} L={length:2d} b={central[0]:.7f} db*sd={params[0]:7.3f} "
          f"h={central[1]:.6g} R={central[2]:.5f}({errors['128'][2]:.5f}) "
          f"g={central[3]:.5f} ml/mt={central[7]:.3f}  "
          f"eff={1/np.mean(wt**2):.3f} tau={max(taus):.1f} "
          f"start={checks:.1f}", flush=True)
    return dict(dimension=d, side=length, input_betas=list(couplings(item)), cluster_flips=flips,
                rows_per_chain=n, mean_bond_sum=meta[0], mean_flipped_volume=meta[1],
                spin_norm_error=meta[2], ess=float(wt.sum()**2 / np.dot(wt,wt)),
                max_weight_fraction=float(wt.max()/wt.sum()), tuning_shift_sd=params[0],
                tau_R=taus, tau_beta=tau_beta,
                central=central.tolist(), errors={k:v.tolist() for k,v in errors.items()},
                hot_cold=np.array(by_start).tolist(), omitted_chain=leave_one.tolist())


def report(data):
    summary = dict(chains=CHAINS, burn=BURN, z=GOAL_Z, y=GOAL_Y, field_ratio=FIELD_RATIO,
                   columns=COLUMNS, measurements={})
    with np.load(data) as f:
        for item in PLAN:
            name = key(*item[:2])
            raw = f[name].astype(float)
            assert raw.shape == (CHAINS*len(couplings(item)), item[-1], 4)
            summary["measurements"][name] = analyze(raw, item, f[name+"_meta"])
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", type=Path, help="directory of independent binary chains")
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.pack:
        pack(args.pack, args.data)
    results = report(args.data)
    if args.output:
        args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    else:
        expected = json.loads(SUMMARY.read_text())
        for name, row in results["measurements"].items():
            for field in ("central","hot_cold","omitted_chain","tau_R","tau_beta"):
                np.testing.assert_allclose(row[field],expected["measurements"][name][field],
                                           rtol=2e-8,atol=2e-12)
            for block,value in row["errors"].items():
                np.testing.assert_allclose(value,expected["measurements"][name]["errors"][block],
                                           rtol=2e-8,atol=2e-12)
        print("Published fits and sensitivity checks agree.")
