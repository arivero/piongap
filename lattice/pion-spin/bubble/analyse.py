"""Finite-volume spin diagnostics. No covariance or gap extrapolation."""
import argparse
import json
import numpy as np
from scipy import optimize
from replay import (BASE, ARCHIVE, COUNTS, DATA, PLAN, key, sampling,
                    fit, angular_weight, blocked)


def bubbles(length, xi):
    """S and the high-pass weight S' at the first positive lattice spacing."""
    q = 4*np.sin(np.pi*np.arange(length)/length)**2
    q2 = np.add.outer(q, q).reshape(-1)
    lam = np.add.outer(q2, q2)
    w = (1+xi**2*lam)**(-2)
    return w.sum(), (w*lam/8).sum()


def contact(rows, xi, sums):
    """Solve both matching conditions again on each delete-block sample."""
    l = 4*xi
    V = l**4
    Y = 64
    S, edge = sums
    target = 1/(1+(2*xi*np.sin(np.pi/l))**2)
    beta0, h0 = sampling(xi)
    energy, radius, total1, par1, par0, par_nn = rows.T
    assert np.all(par1 <= total1*(1+1e-12))
    assert np.all((0 <= par0) & (par0 <= 1))
    assert np.all(abs(par_nn) <= par0*(1+1e-12))
    logw0 = angular_weight(h0*radius)[0]
    sd = energy.std()
    centered = (energy-energy.mean())/sd

    def readings(u, result=False):
        h = h0*np.exp(u[1]/8)
        x = h*radius
        logw, a = angular_weight(x)
        logw += u[0]*centered-logw0
        w = np.exp(logw-logw.max())
        w /= w.sum()
        # Conditional on all rotational invariants the total orientation
        # has density proportional to exp(x cos theta) on the unit S^3.
        longitudinal1 = par1+a*(total1-4*par1)
        p0 = w@(a*radius**2)
        obs = np.array([w@(a*x*x)/Y-1, (w@(total1-longitudinal1))/(3*p0*target)-1])
        if not result:
            return obs
        assert np.max(abs(obs))<1e-8
        M = Y/(h*V)
        chi = p0/V
        R = (w@(radius**2)-3*p0-(M*V)**2)/p0
        deficit = 1-R
        q0 = (w@((1-4*a)*(4*par0-1)/3))
        q1 = (w@((1-4*a)*(4*par_nn-energy/(4*V))/3))
        zero_sum = (M*M-q0)*V/chi
        edge_sum = (q1-q0)*V/chi
        return np.array([beta0+u[0]/sd,h,deficit,q0/(M*M),zero_sum/(S*deficit),
                         (zero_sum-deficit)/((S-1)*deficit),edge_sum/(edge*deficit),
                         1/(len(w)*(w@w))])
    sol = optimize.root(readings, [0.,0.], tol=1e-10)
    return readings(sol.x,True)


def contact_summary(rows,xi,quick):
    sums = bubbles(4*xi,xi)
    def read(data):
        return contact(data.reshape(-1,6),xi,sums)
    v = read(rows)
    print(f'xi={xi} S={sums[0]:.7f} Sedge={sums[1]:.7f} central:',v)
    expected = {2:[.7292400,3.6853693,4.0438740,4.7259412],
                3:[.6717276,3.6946071,3.9942137,4.8361535],
                4:[.6387378,3.6707241,3.9375585,4.8992729]}
    np.testing.assert_allclose(v[[2,4,5,6]],expected[xi],rtol=0,atol=2e-6)
    if quick:
        return v
    for block in (128,256,512):
        chunks = rows.reshape(-1,block,6)
        jack = np.array([read(np.delete(chunks,i,axis=0)) for i in range(len(chunks))])
        err = jack.std(axis=0)*np.sqrt(len(chunks)-1)
        print(f'block {block:3d} jackknife SE:',err)
    print('hot minus cold:',read(rows[::2])-read(rows[1::2]))
    return v


def axis_ratios(v,mom):
    R = v[4]
    T = np.r_[1/(1+mom[0]),v[6:8]]
    L = R*v[8:11]
    return np.r_[(T-L)*(1+mom)**2/(1-R), (1/L-1/T)/(1/R-1)]


def axes(quick):
    archive = json.loads((BASE/'volume-results.json').read_text())['measurements']
    with np.load(DATA) as d:
        for item in PLAN:
            dim,z,xi = item[:3]
            if dim != 4:
                continue
            name = key(*item)
            mom = (2*xi*np.sin(np.pi*np.arange(1,4)/(z*xi)))**2
            saved = np.array(archive[name]['central'])
            if quick:
                print(name,axis_ratios(saved,mom))
                continue
            v,infl,*_ = fit(d[name].astype(float),item)
            np.testing.assert_allclose(v,saved,rtol=1.e-6,atol=2.e-8)
            f = axis_ratios(v,mom)
            derivative = np.array([axis_ratios(v+1j*1e-22*w,mom).imag*1e22 for w in np.eye(len(v))])
            err = blocked(infl@derivative,128)
            print(name,' '.join(f'{a:.3f}({b:.3f})' for a,b in zip(f,err)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true',help='central estimates only')
    args = parser.parse_args()
    np.set_printoptions(precision=7,suppress=True)
    axes(args.quick)
    with np.load(ARCHIVE) as samples:
        for k in COUNTS:
            contact_summary(samples[f'x{k}'],k,args.quick)
