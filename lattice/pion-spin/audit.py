"""Independent weighted fits and differentiation of the sampling equations.

This reads the packed measurements. An optional path to the original
binary chains checks that packing the four columns leaves the estimates
unchanged to statistical precision.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy import optimize, special

from measure import DATA, FIELD_RATIO, GOAL_Y, GOAL_Z, blocked, fit, load_raw
from run import PLAN, couplings, key


def direct(rows, item, startup, perturb):
    """Solve simultaneously for histogram offsets, action and field.

    The fourth moment comes from I_3. The Bessel recursion which
    eliminates it in favour of a longitudinal response is not used.
    """
    d, length, base = item[:3]
    bonds, radius, total, projected = rows.reshape(-1,4).T
    e = bonds-bonds.mean()
    scale = np.std(e)
    x0 = radius.mean()
    shifts = np.asarray(couplings(item))-base
    nk = len(shifts)
    ratio = GOAL_Z**2/(GOAL_Z**2 + (2*length*np.sin(np.pi/length))**2)

    def evaluate(theta, stats=False):
        db, h = theta[0]/scale, theta[1]/x0
        ratio_matrix = np.exp(shifts[:,None]*e[None,:]-np.r_[0.,theta[2:]][:,None])
        denom = ratio_matrix.mean(axis=0)
        x = h*radius
        i1, i2, i3 = (special.iv(j,x) for j in (1,2,3))
        weights = perturb*np.exp(db*e)/denom*i1/x
        weights /= weights.sum()
        a = i2/(x*i1)
        m1 = weights @ (radius*i2/i1)
        m2 = weights @ (radius**2*a)
        qlong = a*total+(1-4*a)*projected
        first = weights @ (total-qlong)/3
        if not stats:
            return np.r_[h*m1-GOAL_Y,first/m2-ratio,
                         (ratio_matrix[1:] @ (perturb/denom))/len(x)-1]
        m4 = weights @ (3*radius**4*i3/(x*x*i1))
        long = weights @ ((1-3*a)*radius**2)-m1*m1
        g4 = GOAL_Z**d*(3-m4/m2**2)
        ml = 2*length*np.sin(np.pi/length)/(GOAL_Z*np.sqrt(long/(weights@qlong)-1))
        cost = np.log(weights @ (special.iv(1,FIELD_RATIO*x)/(FIELD_RATIO*i1)))
        return np.array([base+db,h,long/m2,g4,1/g4,m1/length**d,
                         (GOAL_Z/length)**2*m2/length**d,ml,cost])

    initial = np.r_[(startup[0]-base)*scale, startup[1]*x0, np.zeros(nk-1)]
    answer = optimize.root(evaluate,initial,tol=1.e-11)
    assert np.max(np.abs(evaluate(answer.x)))<2e-11
    return evaluate(answer.x,stats=True)


def audit(data, raw=None):
    with np.load(data) as f:
        for item in PLAN:
            name = key(*item[:2])
            if name not in f:
                raise KeyError(name)
            rows = f[name].astype(float)
            central, influence, _, _ = fit(rows,item)
            if raw:
                original = load_raw(raw,item)[:,:,:4]
                unrounded = fit(original,item)[0]
                error = np.max(np.abs(unrounded-central)/blocked(influence,128))
                print(f"{name} packing shift <= {error:.3g} SE")
                assert error < .001
            if name not in ("D2L64","D3L16","D4L24","D4L48"):
                continue
            # Tilt each stratum without changing its sample count.
            e,s,v,q = rows.reshape(-1,4).T
            for observable in (e,s,(v-q)):
                direction = np.tanh((observable-observable.mean())/observable.std())
                groups = direction.reshape(len(couplings(item)),-1)
                groups -= groups.mean(axis=1,keepdims=True)
                direction = groups.ravel()
                influence_d = direction @ influence.reshape(len(e),-1)/len(e)
                eps = .00012
                more, less = (direct(rows,item,central,1+sign*eps*direction)
                              for sign in (1,-1))
                derivative = (more-less)/(2*eps)
                np.testing.assert_allclose((more+less)/2,central,atol=1.e-9,rtol=2.e-8)
                np.testing.assert_allclose(derivative,influence_d,atol=8.e-9,rtol=2.e-5)
            print(name, "direct fourth moment, histogram and tuning derivatives agree",
                  flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--raw",type=Path)
    args = parser.parse_args()
    audit(args.data,args.raw)
