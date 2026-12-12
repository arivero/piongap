"""Independent rotor and angular checks, including a separated Dirac test.

Uses the same C++ update on a one-dimensional ring. The reference
moments follow from S^3 harmonics, without a Monte Carlo update.
"""

import argparse
from itertools import permutations
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import integrate, linalg, special
import sympy as sp


def rotor(beta, length, cutoff, h):
    # S^3 harmonics of degree l have degeneracy (l+1)^2. Resolve
    # rotations of the three transverse directions with index j.
    lam = special.ive(np.arange(1, cutoff+2), beta) / special.ive(1, beta)
    value = 0.
    for j in range(cutoff+1):
        m = np.arange(j, cutoff)
        off = .5*np.sqrt((m-j+1)*(m+j+2)/((m+1)*(m+2)))
        q = np.diag(off, 1) + np.diag(off, -1)
        w = np.sqrt(lam[j:])
        take = w[:, None]*linalg.expm(h*q)*w
        value += (2*j+1)*np.trace(np.linalg.matrix_power(take, length))
    return np.log(value)


def exact(beta, length, cutoff, h):
    lam = special.ive(np.arange(1, cutoff+2), beta)/special.ive(1, beta)
    l = np.arange(1, cutoff+1)
    g = np.array([np.sum(l*(l+1)/2*(lam[:-1]**t * lam[1:]**(length-t)
                                     + lam[:-1]**(length-t) * lam[1:]**t))
                  for t in range(length)])
    g /= np.dot(np.arange(1,cutoff+2)**2, lam**length)
    assert abs(g[0]-1.) < 1e-12
    dh = .00055
    p, q, r, s, t = [rotor(beta, length, cutoff, h+i*dh) for i in range(-2, 3)]
    d1 = (p-8*q+8*s-t)/(12*dh)
    d2 = (-p+16*q-30*r+16*s-t)/(12*dh*dh)
    return np.array([g[1], g.sum(), np.fft.fft(g).real[1], d1/length, h*d2/d1])


def estimators(a, length, h):
    e, s, v = a[:, :3].T
    x = s*h
    w = special.iv(1,x)/x
    w /= w.sum()
    avg = w @ (s*special.iv(2,x)/special.iv(1,x))
    ratio = (w @ x**2)/(h*avg)-3-h*avg
    return np.array([e.mean(), np.mean(s*s), v.mean(), avg, ratio])/np.array(
        [length,length,length,length,1.])


def validate_rotor(executable):
    length, beta, h = 12, 4., .18
    target = exact(beta, length, 18, h)
    np.testing.assert_allclose(target, exact(beta, length, 28, h), rtol=2e-7)
    with tempfile.TemporaryDirectory() as root:
        path = Path(root) / "rotor"
        subprocess.run([executable, "1", str(length), str(beta), "3476123", "0",
                        "4", "1", "512", str(2**17), path], check=True)
        a = np.fromfile(path).reshape((-1, 6))
    estimate = estimators(a, length, h)
    blocks = [estimators(b, length, h) for b in a.reshape(-1, 256, 6)]
    se = np.std(blocks, axis=0, ddof=1)/np.sqrt(len(blocks))
    print("Rotor: bond, zero mode, lowest frequency, magnetization, susceptibility ratio")
    print("exact", target)
    print("MC   ", estimate)
    print("SE   ", se)
    print("pull ", (estimate-target)/se)
    assert np.max(abs(estimate-target)/se)<5


def angular():
    for x in (.05, 1., 5., 15., 30.):
        def integral(k):
            return integrate.quad(lambda u: np.exp(x*(np.cos(u)-1)) *
                                  np.cos(u)**k * np.sin(u)**2, 0, np.pi, epsabs=1e-14)[0]
        a = special.ive(2,x)/(x*special.ive(1,x))
        np.testing.assert_allclose([integral(1)/integral(0), integral(2)/integral(0)],
                                   [x*a, 1-3*a], rtol=1e-11)
        # Uniform distribution in the transverse two-sphere at fixed u.
        fourth = (integral(0)-2*integral(2)+integral(4))/(5*integral(0))
        np.testing.assert_allclose(fourth, 3*(1-4*a)/x**2, rtol=2e-10)
    print("Angular integrals through degree four agree.")


def alternating():
    # Direct four-vertex flavour traces in units 1/|S^3|=1.
    z = sp.Symbol("z", positive=True)
    x, y = sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,-sp.I],[sp.I,0]])
    t = sp.kronecker_product(y, sp.diag(1,-1))
    g5 = sp.kronecker_product(sp.diag(1,-1), sp.eye(2))
    p = [sp.kronecker_product(sp.I*g5, a/sp.sqrt(2)) for a in (x,y,x,y)]
    def cycle(indices):
        matrix = sp.eye(8)
        for k, i in enumerate(indices):
            j = indices[(k+1)%len(indices)]
            matrix *= p[i] * sp.kronecker_product(t/(i-j)**3,sp.eye(2))
        return -z*matrix.trace()
    one = sum(cycle([0,*order]) for order in permutations((1,2,3)))
    two = sum(cycle([0,i])*cycle([j,k]) for i,j,k in ((1,2,3),(2,1,3),(3,1,2)))
    result = sp.factor((one+two)/(4*z)**2)
    assert sp.expand(result) == sp.Rational(1,4096)-sp.Rational(23,1728)/z
    print("Alternating raw moment", result, "at three colours", result.subs(z,3))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--program", type=Path)
    args = parser.parse_args()
    angular()
    alternating()
    if args.program:
        validate_rotor(args.program.resolve())
