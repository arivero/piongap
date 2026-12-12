"""Radial quadrature for the spin-block limit and the sign-kernel test."""

import numpy as np
from scipy import integrate, special
import sympy as sp


def potential(x):
    # v(x) in the spin-block proof. Use the power series near zero.
    if x < .015:
        y=x*x
        return y*y*(1/24-y/144+y*y/720)
    return (.5*x*x-2*x)-np.log(special.i1e(2*x)/x)


def moments(k):
    root=k**.25
    def integral(p):
        return integrate.quad(lambda r:r**(p+3)*np.exp(-k*potential(r/root)),
                              0, np.inf,epsrel=3e-12,epsabs=1e-12,limit=250)[0]
    z=integral(0)
    # Remove the independent Gaussian of variance 1/sqrt(k) from
    # the auxiliary variable. c=1, so lambda=1/24.
    variance=1/np.sqrt(k)
    second=integral(2)/z - 4*variance
    fourth=integral(4)/z - 12*variance*second - 24*variance**2
    return np.array([second,fourth])


def two():
    # k=2, with relative cosine u. |S|^2=4(1+u).
    def integral(p):
        return integrate.quad(lambda x:
            (4*(1+np.cos(x))/np.sqrt(2))**p*np.exp(2*np.cos(x))*np.sin(x)**2,
            0,np.pi,epsabs=1e-12,epsrel=1e-13)[0]
    return np.array([integral(1),integral(2)])/integral(0)


def characters():
    # Check the two parity classes and the field-induced connectivity
    # on paths. A single positive field already suffices with all edges.
    for n in range(1,9):
        edges=[3<<j for j in range(n-1)]
        for field in (False,True):
            moves=edges+([1] if field else [])
            reach={0}
            for toggle in moves:
                reach.update({x^toggle for x in reach})
            assert reach=={x for x in range(2**n) if field or x.bit_count()%2==0}
    x,y=sp.symbols("x y",positive=True)
    # Mixed logarithmic derivative of the angular eigenvalue ratio.
    result=sp.diff(sp.log(sp.tanh(x*y)),x,y)
    assert sp.simplify(sp.limit(result/y,y,0)+4*x/3)==0
    print("Sign character connectivity and failure of factorization agree.")


if __name__=="__main__":
    ref=np.array([np.sqrt(6*np.pi),24.])
    for n in (1,2,4,16,64,256,1024,4096,65536):
        row=moments(n)
        if n==1:
            np.testing.assert_allclose(row,[4.,16.],rtol=2e-10)
        if n==2:
            np.testing.assert_allclose(row,two(),rtol=2e-10)
        print(f"{n:6}  {row[0]:.8f}  {row[1]:.8f}")
    np.testing.assert_allclose(row,ref,rtol=3e-3)
    print("Limiting second and fourth moments",ref)
    characters()
