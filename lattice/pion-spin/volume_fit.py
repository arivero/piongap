"""Independent finite-field comparison at z=2,4,6.

Rotationally condition every measurement. The simulation density of the
invariant observables includes W(h0 |S|), so a change of h requires the
ratio W(h |S|)/W(h0 |S|). Compare the first three Fourier frequencies
with the positive single-mass bound in the paper.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import optimize
from scipy.special import i0e, i1e, ive

from volumes import PLAN, BURN, CHAINS, couplings, key, path
from measure import blocked, histogram, integrated_time

HERE = Path(__file__).resolve().parent
DATA = HERE/"volume-data.npz"
SUMMARY = HERE/"volume-results.json"
COLUMNS = ["beta","h","M","Z","R","g4","rT2","rT3","rL1","rL2","rL3",
           "longitudinal_ratio","excessT2","excessT3","excessL2","excessL3"]


def angular_weight(x):
    b = i1e(x)
    a = (i0e(x)/b-2./x)/x
    small = x<.3
    if np.any(small):
        a[small] = ive(2,x[small])/(x[small]*b[small])
    return np.log(b/x)+x, a


def read(directory,item):
    a = np.stack([np.fromfile(path(directory,item,j,k),dtype=np.float64).reshape(item[-1],10)
                  for k in range(len(couplings(item))) for j in range(CHAINS)])
    assert np.isfinite(a).all() and np.max(a[:,:,9])<1.e-8
    assert (a[:,:,2:8:2] >= a[:,:,3:8:2]).all()
    assert (a[:,:,1] >= abs(a[:,:,8])).all()
    return a


def pack(directory,data):
    tables = {}
    for item in PLAN:
        name = key(*item)
        a = read(directory,item)
        mid = a[:,:,0].mean()
        a[:,:,0] -= mid
        tables[name] = a[:,:,:9].astype(np.float32)
        tables[name+"_meta"] = np.array([mid,a[:,:,9].max()])
    np.savez_compressed(data,**tables)


def channels(r,y,shape):
    """Response observables given weighted angular moments."""
    d,z,xi,db,field,k = shape
    length = z*xi
    # r contains mean x I2/I1, x^2, three transverse and three
    # longitudinal Fourier moments in units of h^2/Y, respectively.
    R = r[1]/y-y-3
    T = r[2:5]
    L = r[5:8]/R
    g4 = 3*z**d*(1-R)/y
    magnet = y/(field*length**d)
    wave = y/((field*xi)**2*length**d)
    ratio = k[0]/z/np.sqrt(1/L[0]-1)
    # A pure pole with the observed first Fourier ratio.
    pole_t = 1/(1+(k[1:]/z)**2)
    pole_l = 1/(1+(k[1:]/k[0])**2*(1/L[0]-1))
    return np.r_[db,field,magnet,wave,R,g4,T[1:],L,ratio,
                 T[1:]-pole_t, L[1:]-pole_l]


def fit(rows,item,uncertainties=True):
    d,z,xi,beta,h,_ = item
    y = 4.*(z/2.)**d
    length = z*xi
    k = 2*length*np.sin(np.pi*np.arange(1,4)/length)
    target = 1/(1+(k[0]/z)**2)
    a = rows.reshape(-1,rows.shape[-1])
    energy = a[:,0]
    sd = energy.std()
    energy = (energy-energy.mean())/sd
    logden,dlogz,slopes = histogram(energy,(np.asarray(couplings(item))-beta)*sd)
    s = a[:,1]
    fourier = a[:,2:8:2]
    q = a[:,3:8:2]
    x0 = h*s
    logw0 = angular_weight(x0)[0]

    def moments(parameters):
        b = beta+parameters[0]/sd
        f = h*np.exp(parameters[1]/np.sqrt(y))
        x = f*s
        log_weight,angular = angular_weight(x)
        logw = parameters[0]*energy+log_weight-logw0-logden
        w = np.exp(logw-logw.max())
        w /= w.mean()
        longitudinal = q + angular[:,None]*(fourier-4*q)
        transverse = (fourier-longitudinal)/3
        vec = np.column_stack((x*x*angular,x*x,transverse*(f*f/y),
                               longitudinal*(f*f/y)))
        mean = w @ vec/len(w)
        return mean, w, vec, b, f

    def residual(parameters):
        m = moments(parameters)[0]
        return m[[0,2]]/[y,target]-1.

    initial = np.array([(np.mean(couplings(item))-beta)*sd,0.])
    result = optimize.root(residual,initial,tol=1.e-10,options={"factor":.25})
    assert np.max(abs(result.fun))<1.e-9, (item,"tuning",result.fun,result.x)
    params = result.x
    mean, weights, vector, b, field = moments(params)
    shape = (d,z,xi,b,field,k)
    values = channels(mean,y,shape)
    assert np.isfinite(values).all() and 0<values[4]<1 and values[11]>1
    if not uncertainties:
        return values
    response = weights[:,None]*(vector-mean)
    if slopes is not None:
        response += dlogz @ (slopes.T @ response/len(energy))
    # Two-dimensional implicit derivative including orientation weights.
    step = 5.e-5
    dm = np.stack([(moments(params+v)[0]-moments(params-v)[0])/(2*step)
                   for v in step*np.eye(2)],axis=1)
    p_if = -response[:,[0,2]] @ np.linalg.inv(dm[[0,2]]).T
    r_if = response+p_if @ dm.T
    assert np.max(abs(r_if[:,[0,2]]))<1e-7
    # Propagate the implicit derivative by complex-step differentiation
    # on the explicit algebraic functions of beta, h and the moments.
    def eval_channels(t):
        values_ = t[:-2]
        return channels(values_,y,(d,z,xi,t[-2],t[-1],k))
    u = np.r_[mean,b,field]
    du = np.column_stack((r_if,p_if[:,0]/sd,p_if[:,1]*field/np.sqrt(y)))
    grad = np.stack([np.imag(eval_channels(u+1j*v*1.e-22))/1.e-22 for v in np.eye(len(u))])
    influence = (du@grad).reshape(*rows.shape[:2],-1)
    return values, influence, weights, params


def analyze(rows,item,meta):
    values,influence,w,params = fit(rows,item)
    errors = {str(b):blocked(influence,b) for b in (32,64,128,256,512)}
    start = np.array([fit(rows[i::2],item,False) for i in range(2)])
    drop = np.array([fit(np.delete(rows,np.arange(j,len(rows),CHAINS),axis=0),item,False)
                     for j in range(CHAINS)])
    taus = np.array([[integrated_time(a[:,k]) for k in (0,4,12)] for a in influence])
    # At the actual simulation field compare unrotated values of S_0
    # with the two conditional angular moments of that same variable.
    h = item[4]
    x = rows[:,:,1]*h
    a = ive(2,x)/(x*ive(1,x))
    v = h*rows[:,:,8]
    diff = np.stack((v-x*x*a, v*v-x*x*(1-3*a)),axis=-1)
    angular = diff.mean(axis=(0,1))/blocked(diff,128)
    se = errors["128"]
    ess = 1./np.mean(w*w)
    print(f"{key(*item):9} b={values[0]:.7f} h={values[1]:.6g} R={values[4]:.5f} "
          f"g={values[5]:.5f}({se[5]:.5f}) mL/mT={values[11]:.4f} "
          f"deltaT={values[12]:+.5f}({se[12]:.5f}) "
          f"ESS={ess:.3f} start={np.ptp(start[:,5])/(2*se[5]):.2f} "
          f"tau={taus[:,1].max():.1f} ang={max(abs(angular)):.2f}", flush=True)
    return dict(plan=item,input_betas=couplings(item),mean_bond_sum=meta[0],spin_norm_error=meta[1],
                central=values.tolist(),errors={k:v.tolist() for k,v in errors.items()},
                hot_cold=start.tolist(),omitted_chain=drop.tolist(),
                ess_fraction=ess,max_weight_fraction=w.max()/len(w),
                parameter_shift=params.tolist(),tau_beta_R_excessT2=taus.tolist(),
                angular_pulls=angular.tolist())


def report(data):
    summary = dict(chains=CHAINS,burn=BURN,columns=COLUMNS,measurements={})
    with np.load(data) as f:
        for item in PLAN:
            name = key(*item)
            rows = f[name].astype(float)
            assert rows.shape==(CHAINS*len(couplings(item)),item[-1],9)
            summary["measurements"][name] = analyze(rows,item,f[name+"_meta"])
    return summary


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--pack",type=Path)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    if args.pack:
        pack(args.pack,args.data)
    results = report(args.data)
    if args.output:
        args.output.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    else:
        expected = json.loads(SUMMARY.read_text())
        for name,row in results["measurements"].items():
            control = expected["measurements"][name]
            for k in row:
                if k!="errors":
                    np.testing.assert_allclose(row[k],control[k],rtol=3e-7,atol=2e-10)
            for k in row["errors"]:
                np.testing.assert_allclose(row["errors"][k],control["errors"][k],
                                           rtol=3e-7,atol=2e-10)
        print("Positive-field fits and sensitivity checks agree.")
