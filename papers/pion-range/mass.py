"""Independent Gaussian importance sampling for the induced four-dimensional mass.

The microscopic quadratic coefficient m_a^2 and the field H are both zero.
Use a unit torus with B=sqrt(c_4), so the predicted mass is one. The
auxiliary Gaussian proposal is corrected by the full spin integral.
No Markov chain, ground-state fit or weak-field expansion enters the data.
"""

import argparse
from pathlib import Path
import numpy as np
from scipy import fft, integrate, special

HERE = Path(__file__).resolve().parent
DATA = HERE/"mass-samples.npz"
PLAN = [(8,4096),(12,4096),(16,4096),(24,2048),(32,1024)]
C4 = .1549333902310602
B = np.sqrt(C4)
D = 4


def gaussian_observables(l, n):
    rng = np.random.default_rng(34976100+l)
    b = B*l
    eig = (2*np.sin(np.pi*np.arange(l)/l))**2
    symbol = eig[:l//2+1]
    for _ in range(D-1):
        symbol = np.add.outer(eig,symbol)
    mu2 = 1/l**2
    multiplier = (symbol+mu2)**(-.5)
    angles = np.arange(1,D+1)
    first = np.eye(D,dtype=int)
    first = (slice(None), *first)
    output = np.empty((n,3))
    # With real iid Gaussian input, the Fourier readings before
    # multiplying by the propagator have exactly unit means.
    for i in range(n):
        seed = rng.standard_normal((4,)+(l,)*D)
        modes = fft.rfftn(seed,axes=angles,norm="ortho",workers=1)
        u0 = np.mean(abs(modes[:,0,0,0,0])**2)
        u1 = np.mean(abs(modes[first])**2)
        modes *= multiplier
        phi = fft.irfftn(modes,axes=angles,norm="ortho",workers=1,overwrite_x=True)
        s = np.einsum("i...,i...->...",phi,phi)
        r = np.sqrt(s/b)
        logw = (.5*(mu2-1/b)*s+np.log(special.i1e(2*r)/r)+2*r).sum()
        output[i] = logw,u0,u1
    return output


def estimate(l,a,control=True):
    b = B*l
    mu2 = 1/l**2
    lam = (2*np.sin(np.pi/l))**2
    w = np.exp(a[:,0]-a[:,0].max())
    w /= w.mean()
    c0,c1 = w@a[:,1:]/len(a)
    if control:
        c0,c1 = [c0,c1] - (a[:,1:].mean(axis=0)-1)
    zero = c0/mu2-b
    first = (1+b*lam)**2*c1/(lam+mu2)-b*(1+b*lam)
    m2 = l*np.sqrt(lam/(zero/first-1))
    return np.array([c0,c1,zero/l**2,m2,1./np.mean(w*w)])


def report(l,a):
    central = estimate(l,a)
    direct = estimate(l,a,False)
    chunks = np.array_split(a,32)
    leave_out = np.array([estimate(l,np.concatenate(chunks[:i]+chunks[i+1:]))
                          for i in range(len(chunks))])
    error = leave_out.std(axis=0)*np.sqrt(len(leave_out)-1)
    assert central[-1]>.6 and (central[:4]>0).all()
    print(f"L={l:2}  n={len(a):5}   aux0 aux1 spin_chi m2 ESS")
    print("  corrected",central)
    print("  errors   ",error)
    print("  direct   ",direct,flush=True)
    return central,error


def compare(samples):
    for l,n in PLAN:
        a = samples[str(l)]
        assert a.shape==(n,3) and np.isfinite(a).all()
        report(l,a)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate",action="store_true")
    parser.add_argument("--samples",type=Path,default=DATA)
    args = parser.parse_args()
    c4,e = integrate.quad(lambda t:special.i0e(2*t)**4,0,np.inf,epsabs=1e-14)
    assert abs(c4-C4)<1.e-12
    if args.generate:
        draws = {}
        for l,n in PLAN:
            a = gaussian_observables(l,n)
            report(l,a)
            draws[str(l)]=a
        np.savez_compressed(args.samples,**draws)
    else:
        with np.load(args.samples) as f:
            compare(f)
