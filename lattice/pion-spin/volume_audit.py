"""Independent finite tests for the positive-source simulation and the fits.

Compare a one-dimensional ring at positive source to an S^3 transfer
calculation including the three nonzero Fourier readings. Independently
solve the weighted estimating equations on finite-source tori using
Bessel I3 for the fourth moment and compare influence derivatives.
"""

import argparse
from pathlib import Path
import tempfile
import subprocess
import numpy as np
from scipy import special, linalg, optimize

from rotor import radial
from volume_fit import fit, read, blocked, DATA, PLAN, key, couplings


def rotor_target(beta,h,length,cutoff):
    eigen = special.ive(np.arange(1,cutoff+2),beta)/special.ive(1,beta)
    numerator = np.zeros((2,length))
    z,mag = 0.,0.
    for j,(_,sigma,p) in enumerate(radial(cutoff)):
        e = linalg.expm((h/2)*sigma)
        q,r = linalg.eigh((e*eigen[j:]) @ e)
        s = r.T @ sigma @ r
        z += (2*j+1)*np.sum(q**length)
        mag += (2*j+1)*(q**length) @ s.diagonal()
        if j:
            w = j/3*(last_r.T @ p @ r)**2
        for t in range(length):
            numerator[0,t] += (2*j+1)*(q**t) @ (s*s) @ (q**(length-t))
            if j:
                numerator[1,t] += ((last_q**t) @ w @ (q**(length-t))+
                                    (last_q**(length-t)) @ w @ (q**t))
        last_q, last_r = q,r
    mag /= z
    obs = np.fft.rfft(numerator,axis=1).real[:,:4]/z
    obs[0,0] -= length*mag*mag
    np.testing.assert_allclose(obs[1,0]*h,mag,rtol=2.e-11)
    return np.r_[mag,obs.ravel()]


def rotor_reading(x,h,length):
    radius=x[:,1]
    u=h*radius
    a=special.iv(2,u)/(u*special.iv(1,u))
    mag=np.mean(u*radius*a)/length
    v,q=x[:,2:8:2],x[:,3:8:2]
    longitudinal=q+a[:,None]*(v-4*q)
    transverse=(v-longitudinal)/3
    return np.r_[mag,
                 np.mean(radius**2*(1-3*a))/length-length*mag**2,
                 np.mean(longitudinal,axis=0)/length,
                 np.mean(radius**2*a)/length,np.mean(transverse,axis=0)/length]


def rotor_check(exe):
    beta,h,length=4.,.18,12
    exact=rotor_target(beta,h,length,24)
    np.testing.assert_allclose(exact,rotor_target(beta,h,length,16),rtol=2.e-11)
    with tempfile.TemporaryDirectory() as td:
        target=Path(td)/"test.bin"
        subprocess.run([exe,"1",str(length),str(beta),str(h),"724053","0","4","512",
                        str(2**17),target],check=True)
        a=np.fromfile(target).reshape(-1,10)
    trial=rotor_reading(a,h,length)
    parts=np.array([rotor_reading(v,h,length) for v in a.reshape(-1,256,10)])
    se=parts.std(axis=0,ddof=1)/np.sqrt(len(parts))
    pull=(trial-exact)/se
    print("Source ring, magnetization, longitudinal and transverse frequencies 0 to 3")
    print("exact",exact)
    print("MC   ",trial)
    print("SE   ",se)
    print("pull ",pull)
    assert np.max(np.abs(pull))<5


def independent(a,item,start,tilt):
    d,z,xi,base,h0,_=item
    y=4*(z/2)**d
    l=z*xi
    energy,radius=a[:,:2].T
    e=energy-energy.mean()
    sd=e.std()
    rmean=radius.mean()
    betas=np.array(couplings(item))
    k=2*l*np.sin(np.pi*np.arange(1,4)/l)
    ref=z*z/(z*z+k*k)
    u0=h0*radius
    i0=special.iv(1,u0)
    def evaluate(theta,report=False):
        db,h=theta[0]/sd,theta[1]/rmean
        u=h*radius
        i1,i2,i3=[special.iv(n,u) for n in (1,2,3)]
        ratios=np.exp((betas-base)[:,None]*e[None,:]-np.r_[0.,theta[2:]][:,None])
        density=ratios.mean(axis=0)
        wt=np.exp(db*e)*tilt/density*(i1/i0)*(h0/h)
        wt/=wt.sum()
        m=wt@(radius*i2/i1)
        p0=wt@(radius**2*i2/(u*i1))
        v,q=a[:,2:8:2],a[:,3:8:2]
        long=wt @ ((i2/(u*i1))[:,None]*(v-4*q)+q)
        trans=(wt@v-long)/3
        if not report:
            return np.r_[m*h/y-1., trans[0]/p0-ref[0],
                         ratios[1:]@(tilt/density)/len(tilt)-1.]
        p4=wt@(3*radius**4*i3/(u*u*i1))
        chi=wt@(radius**2)-3*p0-m*m
        r=long/chi
        g=z**d*(3-p4/p0**2)
        return np.r_[base+db,h,m/l**d,p0/(l**d*xi**2),chi/p0,g,trans[1:]/p0,r,
                     k[0]/z/np.sqrt(1/r[0]-1),trans[1:]/p0-ref[1:],
                     r[1:]-1/(1+(k[1:]/k[0])**2*(1/r[0]-1))]
    initial=np.r_[(start[0]-base)*sd,start[1]*rmean,np.zeros(len(betas)-1)]
    answer=optimize.root(evaluate,initial,tol=5.e-13)
    assert np.max(np.abs(evaluate(answer.x)))<5.e-11
    return evaluate(answer.x,True)


def mode_tests(values,item):
    """The two Jensen gaps obey a further joint constraint."""
    _,z,xi = item[:3]
    length = z*xi
    k = 2*length*np.sin(np.pi*np.arange(1,4)/length)
    c,d = (k[1:]/k[0])**2
    out = []
    for r,a,b in ((1/(1+(k[0]/z)**2),values[12],values[13]),
                  (values[8],values[14],values[15])):
        ratio = (d*(d-1)/(d-(d-1)*r)**2)/(c*(c-1)/(c-(c-1)*r)**2)
        out.extend((b-ratio*c/d*a,ratio*a-b))
    return np.array(out)


def data_checks(data,raw):
    worst=0.
    lowest=0.
    with np.load(data) as f:
        for item in PLAN:
            name=key(*item)
            rows=f[name].astype(float)
            central,influence,_,_=fit(rows,item)
            grad = np.stack([np.imag(mode_tests(central+1j*v*1.e-22,item))/1.e-22
                             for v in np.eye(len(central))])
            err = blocked(influence@grad,128)
            test = mode_tests(central,item)
            lowest=min(lowest,np.min(test/err))
            if name=="D4Z2X4":
                print("D4 Z2 X4 joint mode margins",test,"errors",err)
            if raw:
                original=read(raw,item)
                orig=fit(original[:,:,:9],item,False)
                shift=np.max(np.abs(orig-central)/blocked(influence,128))
                worst=max(worst,shift)
            if name not in ("D2Z4X8","D3Z6X8","D4Z4X8","D4Z6X6"):
                continue
            a=rows.reshape(-1,9)
            base=independent(a,item,central,np.ones(len(a)))
            np.testing.assert_allclose(base,central,rtol=2.e-8,atol=6.e-10)
            for x in (a[:,0],a[:,1],a[:,4]-a[:,5]):
                v=np.tanh((x-x.mean())/x.std()).reshape(len(couplings(item)),-1)
                v=(v-v.mean(axis=1,keepdims=True)).ravel()
                step=.00032
                more,less=(independent(a,item,central,1+step*sign*v) for sign in (1,-1))
                slope=(more-less)/(2*step)
                calc=v @ influence.reshape(len(a),-1)/len(a)
                np.testing.assert_allclose(slope,calc,rtol=3.e-4,atol=5.e-7)
            print(name,"independent fourth moment and fit derivatives agree.",flush=True)
    print("Minimum empirical joint mode margin in standard errors",lowest)
    if raw:
        print("Maximum packing shift in standard errors",worst)
        assert worst<.001


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--program",type=Path)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--raw",type=Path)
    args=parser.parse_args()
    if args.program:
        rotor_check(args.program.resolve())
    data_checks(args.data,args.raw)
