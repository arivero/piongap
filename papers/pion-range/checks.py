"""Independent finite tests for compact spins with a resolvent bond kernel."""

from itertools import product
import math
import numpy as np
from scipy import integrate, special
import sympy as sp


def series():
    r,c = sp.symbols("r c",positive=True)
    haar = sum(r**(2*k)/sp.factorial(k)/sp.factorial(k+1) for k in range(5))
    v = sp.series(r*r/2-sp.log(haar),r,0,9)
    assert sp.series(v,r,0,8).removeO().expand()==r**4/24-r**6/144
    print("Bessel potential",v)
    # Wick ordering and the two derivative coefficients.
    x=sp.symbols("x:4",real=True)
    sq=sum(t*t for t in x)
    lap=lambda f: sum(sp.diff(f,t,2) for t in x)
    wick=sp.expand(sq**2-c*lap(sq**2)/2+c*c*lap(lap(sq**2))/8)
    assert sp.expand(wick-(sq**2-12*c*sq+24*c*c))==0
    def gaussian(f):
        ans=0
        for powers,coeff in sp.Poly(f,*x).terms():
            if any(k%2 for k in powers):
                continue
            ans+=coeff*sp.prod(sp.factorial2(k-1)*c**(k//2) for k in powers)
        return sp.expand(ans)
    assert gaussian(wick)==0 and gaussian(wick**2)==192*c**4
    first,second=[gaussian(sp.diff(p,x[0],x[0])) for p in (sq**2/24,-sq**3/144)]
    assert first==c and second==-2*c*c
    print("Fourth-chaos norm squared",gaussian(wick**2),
          "mass coefficients",first,second)
    n=sp.Symbol("N",positive=True)
    moment=sum((n*r*r/4)**k/(sp.rf(n/2,k)*sp.factorial(k)) for k in range(4))
    quartic=sp.series(r*r/2-sp.log(moment),r,0,6).removeO().expand().coeff(r,4)
    assert sp.simplify(4*(n+2)*quartic)==1
    print("Spin-length-normalized quartic",sp.factor(quartic))
    # Keep a formal logarithmic coefficient and check the transformation
    # back to the original spin susceptibility and second-moment mass.
    h,B,p,log=sp.symbols("h B p log",positive=True)
    sigma=1-2*B*h-log*h*h
    def spin(omega):
        return (1+B*h*omega)**2/(omega+sigma)-B*h*(1+B*h*omega)
    zero=spin(0)
    mass2=sp.cancel(p/(zero/spin(p)-1))
    z=sp.series(zero,h,0,3).removeO().expand()
    m=sp.series(mass2,h,0,3).removeO().expand()
    assert z.coeff(h,1)==B and z.coeff(log,1)==h**2
    assert sp.simplify(m.coeff(h,1)-B*(p-1))==0 and m.coeff(log,1)==-h**2
    print("Spin susceptibility and squared-mass corrections agree.")


def w(z):
    return 2*special.ive(1,z)/z


def dimer(b,q,n):
    # Two sites with a single bond. The spin answer follows from
    # the density of their relative angle. In the Gaussian route
    # integrate the two radii and perform only the angles analytically.
    j=np.linalg.inv(q*np.eye(2)+b*np.array([[1.,-1.],[-1.,1.]]))
    field=4*j[0,1]
    corr=special.ive(2,field)/special.ive(1,field)
    spin=b*np.array([[1.,corr],[corr,1.]])
    target=b*j+j @ spin @ j
    r,wt=special.roots_legendre(n)
    r=9*(r+1)
    x=r[:,None]
    y=r[None,:]
    u=b*x*y
    z=-(b+q)*(x*x+y*y)/2+2*(x+y)+u
    factors=wt*r**3*w(2*r)
    weights=np.outer(factors,factors)*np.exp(z-z.max())*w(u)
    weights/=weights.sum()
    radial=(weights*x*x).sum()
    dot=(weights*x*y*special.ive(2,u)/special.ive(1,u)).sum()
    actual=b/4*np.array([[radial,dot],[dot,radial]])
    return np.max(abs(actual-target))


def lattice_constant(d):
    # The change of variable t=(s/(1-s))^2 makes the tail regular.
    def density(s):
        t=(s/(1-s))**2
        return special.i0e(2*t)**d*2*s/(1-s)**3
    return integrate.quad(density,0.,1.,epsabs=5.e-14,epsrel=5.e-14)[0]


def cube(d,r,b):
    # Sine harmonics of the 2r-1 Dirichlet cube at its centre.
    # Integrate the product of one-dimensional heat kernels.
    eig=(2*np.sin(np.pi*(np.arange(r)+.5)/(2*r)))**2
    def density(t):
        return np.mean(np.exp(-t*eig))**d*np.exp(-2*t/b)
    bound=40/(d*eig[0]+2/b)
    cuts=np.r_[0., 2.**np.arange(0,np.log2(bound)),bound]
    diag=sum(integrate.quad(density,i,j,epsabs=2.e-14)[0] for i,j in zip(cuts[:-1],cuts[1:]))
    if r<=3:
        # Direct inversion of the lattice Dirichlet operator.
        l=2*r-1
        sites=np.arange(l**d).reshape((l,)*d)
        a=np.eye(l**d)*(2*d+2/b)
        for k in range(d):
            adjacent=np.moveaxis(sites,k,0)
            a[adjacent[:-1],adjacent[1:]]=-1
            a[adjacent[1:],adjacent[:-1]]=-1
        centre=a.shape[0]//2
        np.testing.assert_allclose(np.linalg.solve(a,np.eye(len(a))[centre])[centre],diag,rtol=1.e-11)
    return diag


if __name__=="__main__":
    series()
    diffs=[dimer(b,q,220) for b,q in product((.5,1.7,6.),(.8,1.,1.3))]
    print("Nine exact-spin versus auxiliary two-site covariances, maximum residual",max(diffs))
    assert max(diffs)<2.e-10
    for d in (3,4):
        cd=lattice_constant(d)
        print(f"D={d} c={cd:.14f} sqrt(c)={math.sqrt(cd):.12f}")
        previous=0.
        for r in (2,3,8,16,32,64,128):
            v=cube(d,r,r*r)
            assert previous<v<cd
            print(f"   R={r:3} diagonal={v:.9f} difference={cd-v:.9f}")
            previous=v
