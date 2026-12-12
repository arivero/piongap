"""Point-splitting consistency checks. No stochastic sampling."""

from itertools import combinations
from collections import Counter

import numpy as np
from scipy import integrate, special
import sympy as sp


def contractions():
    legs = ("x1","x2","y1","y2")
    counts = Counter()
    for j in range(1,5):
        for chosen in combinations(legs,j):
            a = sum(v[0]=="x" for v in chosen)
            b = j-a
            if a and b:
                counts[a,b]+=1
    assert counts=={(1,1):4,(1,2):2,(2,1):2,(2,2):1}
    h,s,lam,p2 = sp.symbols("H s g P")
    raw = h*s-lam*(s*s+p2)**2
    i11,i12,i22 = sp.symbols("I11 I12 I22")
    integrals = {2:i11,3:i12,4:i22}
    cross = sp.expand(sum(c*integrals[a+b]*s**(4-a-b)*sp.diff(raw,s,a+b)
                       for (a,b),c in counts.items()))
    target = -lam*(48*i11*s**4+16*i11*s**2*p2+96*i12*s**2+24*i22)
    assert sp.expand(cross-target)==0
    print("Joint-Wick subtraction polynomial",cross)
    # Wick exponential with unit displacement of s by t.
    a,b,c = sp.symbols("a b C")
    product = sp.exp(a*b*c).series(a,0,3).removeO()*sp.exp(a*s+b*s)
    poly = sp.diff(product,a,2,b,2).subs({a:0,b:0})
    assert sp.expand(poly-2*c**2-4*c*s*s-s**4)==0
    fields = sp.symbols("x:4")
    pion = fields[1]
    cubic = pion*sum(z*z for z in fields)
    one = sp.diff(cubic,pion)
    assert sp.expand(one-sum(z*z for z in fields)-2*pion**2)==0
    # Full cross-contraction of two copies of the Wick cubic.
    from math import prod, factorial
    coefficient = sum(v*v*prod(factorial(i) for i in degree)
                      for degree,v in sp.Poly(cubic,*fields).terms())
    assert 16*coefficient==192
    lap = sum(sp.diff(cubic,t,2) for t in fields)
    assert sp.expand(lap/2-6*pion)==0
    print("Pion cubic contraction, coupling and Wick-mass coefficients agree.")


def cov(r):
    return special.k0(r)/(2*np.pi)


def radial(r):
    # Unit mass. Use the angular average of the Green kernel. For
    # r<t this is I_0(r) K_0(t)/(2 pi), and conversely when r>t.
    def delta(t):
        return special.i0(min(r,t))*cov(max(r,t))-cov(t)
    def split(j):
        return sum(integrate.quad(lambda u:2*np.pi*u*cov(u)**j*delta(u),
                                  left,right,epsabs=1.e-14,limit=300)[0]
                   for left,right in ((0.,r),(r,35.)))
    # An independent evaluation of I_11 is obtained by differentiating
    # the free propagator with respect to the squared mass.
    a = split(1)
    exact = (r*special.k1(r)-1)/(4*np.pi)
    np.testing.assert_allclose(a,exact,rtol=1.e-8,atol=5.e-13)
    # I_22 via the squared difference. Integrate with a cusp at |w|=r.
    # This numerical check uses integration nodes away from the contact.
    def square(t):
        centre=cov(t)**2
        def angle(u):
            x=np.sqrt((t-r)**2+4*t*r*np.sin(.5*u)**2)
            return (cov(x)**2-centre)**2
        return -t*integrate.quad(angle,0,np.pi,epsabs=1.e-10,limit=160)[0]
    b=split(2)
    c=sum(integrate.quad(square,i,j,limit=160,epsabs=3.e-10)[0]
          for i,j in ((0.,r),(r,1.),(1.,25.)))
    assert a<0 and b<0 and c<0
    return a,b,c


def shifted_free(r,mean=.25):
    # The free test starts with W_2 supplied. It cannot implement (5).
    # Pair (17) with one centred spectator and divide by H C(x-z).
    delta = special.iv(0,r)-1 if r>.01 else sum(
        (r*r/4)**k/special.factorial(k)**2 for k in range(1,9))
    return 2.-delta*(4+2*mean**2/cov(r))/(r*r)


if __name__=="__main__":
    contractions()
    print("r and I11 I12 I22 at unit mass")
    for r in (.4,.2,.1,.05):
        print(f"{r:5.2f}",np.array(radial(r)))
    values = np.array([shifted_free(10.**(-k)) for k in (1,2,4,8,16,32)])
    print("shifted free matrix element divided by H C",values)
    assert np.all(np.diff(values)>0) and .997<values[-1]<1.
