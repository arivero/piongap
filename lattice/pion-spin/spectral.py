"""Finite-scale example for the spectral crossing test in four dimensions."""

from fractions import Fraction as Q
from itertools import permutations
import mpmath as mp
import numpy as np
from scipy import integrate, special

iv = mp.iv
iv.dps = 28


def bessel1(x, steps=4096):
    """Enclose K_1(x) for x>=1 using monotone rectangle sums."""
    # cosh(t) exp(-x cosh(t)) decreases for t>0. For t>4 put
    # y=cosh(t) and bound y/sqrt(y^2-1) by coth(4).
    h = iv.mpf(4)/steps
    def ch(t):
        return (iv.exp(t)+iv.exp(-t))/2
    def fun(t):
        c = ch(t)
        return c*iv.exp(-x*c)
    mid = sum(fun(j*h) for j in range(1,steps))
    tail = ch(4)/iv.sqrt(ch(4)**2-1)*iv.exp(-x*ch(4))/x
    return iv.mpf([((mid+fun(4))*h).a,((mid+fun(0))*h+tail).b])


def bound():
    # r=1, s1=1, s2=2, U=100 and q=chi_L=5/8
    forward = (5/(64*iv.pi**2))*(3*iv.log(3)/2-2*iv.log(2))
    def kernel(s):
        return iv.sqrt(s)*bessel1(iv.sqrt(s))/(4*iv.pi**2)
    minimum = (kernel(1)-kernel(2)-100*kernel(100))*5/8
    print("Maximum coordinate difference for the three poles",forward)
    print("Lower bound assuming no crossing up to 100",minimum)
    assert forward.b < iv.mpf(".0021") < minimum.a
    assert minimum.a > iv.mpf(".00219")


def example():
    s = np.array([1.,2.,3.])
    mu = np.array([5/8,-5/4,5/8])
    assert mu.sum()==0 and mu@s==0
    assert Q(5,8)*(1+Q(1,3))==Q(5,6)
    assert Q(5,8)*(1+Q(1,9))==Q(5,6)**2
    assert Q(5,4)/2/Q(5,6)==Q(3,4)
    for r in np.geomspace(.01,5,num=18):
        raw = mu @ (np.sqrt(s)*special.k1(r*np.sqrt(s)))/(4*np.pi**2*r)
        def integrand(t):
            return 5/8*np.exp(-t-r*r/(4*t))*(-np.expm1(-t))**2/(4*np.pi*t)**2
        diff = integrate.quad(integrand,0,np.inf,epsabs=2.e-13)[0]
        np.testing.assert_allclose(raw,diff,rtol=2.e-8,atol=5.e-13)
        assert 0<raw<.0021
    print("Signed cumulative weights cross and the position difference stays positive.")


def dirac_shape(d,z,u):
    """Direct sum of the six directed free cycles on the four time points."""
    n = d-1
    spin = 2**((d+1)//2)
    points = [0,u,1,1+u]
    matrices = (np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]))
    # A cycle of four sigma/sqrt(2) flavour matrices has denominator 4.
    raw = Q(z*spin)**2
    for suffix in permutations([1,2,3]):
        seq = (0,*suffix)
        amplitude, flavour = Q(1), np.eye(2)
        for i,j in zip(seq,seq[1:]+seq[:1]):
            dt = points[i]-points[j]
            amplitude *= Q(1 if dt>0 else -1)/abs(dt)**n
            flavour = flavour @ matrices[i%2]
        raw -= z*spin*amplitude*Q(int(flavour.trace().real),4)
    norm = Q(z*spin)**2/u**(4*n)
    prediction = u**(4*n)-u**(2*n)/(z*spin)*(1+(1+u**(2*n))/(1-u*u)**n)
    assert raw/norm==prediction
    return prediction


def shape_checks():
    assert dirac_shape(4,3,Q(1,2)) == Q(-1391,331776)
    for d in range(2,11):
        for z in (1,2,3,7,100):
            assert dirac_shape(d,z,Q(1,2*z+1))<0
    print("All directed four-point cycles agree for 45 dimension and colour settings.")


if __name__=="__main__":
    example()
    bound()
    shape_checks()
