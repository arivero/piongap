"""Independent finite tests of the Wilson gap criteria. Python, NumPy, SciPy."""

from itertools import product
import numpy as np
from scipy import linalg, special
from scipy.sparse.linalg import svds


def shifted_inverse():
    """Test (8), (11) in the linear sector of a Gaussian chain."""
    l = 80
    unit = np.eye(l)
    grad = np.roll(unit,1,axis=0)-unit
    # Inhomogeneous bonds and a small pinning at one site.
    weight = 1.+.26*np.cos(2*np.pi*np.arange(l)/l)
    b = (grad.T*weight)@grad+np.diag(np.r_[.15,np.zeros(l-1)])
    values,v = linalg.eigh(b)
    rate = .06
    J = 2*weight.max()
    alpha = np.arccosh(1+rate/(2*J))
    norm = np.sum(v**2/values,axis=1)
    slow = np.sum((v[:,values<rate]**2)/values[values<rate],axis=1)
    for r in range(1,l//2+1):
        a = v[0]*v[r]/values
        exact = a.sum()
        assert abs(exact)<=4*np.exp(-alpha*r/2)*np.sqrt(norm[0]*norm[r])+np.sqrt(slow[0]*slow[r])
        k = int(alpha*r/(2*np.log(2)))
        resolvent = linalg.inv(b+rate*unit)
        step = resolvent.copy()
        acc = 0.
        for j in range(k):
            assert abs(step[0,r]) <= 2**(j+1)*np.exp(-alpha*r)*np.sqrt(norm[0]*norm[r])
            acc += step[0,r]
            step = rate*step@resolvent
        acc += a @ (rate/(rate+values))**k
        np.testing.assert_allclose(acc,exact,rtol=3.e-12)
    print("Shifted resolvent, all 40 separations on a Gaussian ring: pass")


def gaussian():
    for m,h in product((.15,1.,2.8),(.2,1.3,3.)):
        size=42
        s=np.roll(np.eye(size),1,axis=0)
        c=linalg.inv(2*np.cosh(m*h)*np.eye(size)-s-s.T)
        e=c[::2,::2]
        cross=c[::2,1::2]
        spectrum=linalg.svdvals(linalg.solve(e,cross,assume_a="pos"))
        q=1/np.cosh(m*h)
        np.testing.assert_allclose(spectrum[0],q,rtol=2.e-12)
        rate=np.arccosh(1/spectrum[0])/h
        np.testing.assert_allclose(rate,m,rtol=3.e-11)
        # Equation (23) before the conditioning cones meet.
        step=cross @ linalg.inv(e) @ cross.T @ linalg.inv(e)
        for k in range(1,8):
            polynomial=np.polynomial.Chebyshev.basis(k,domain=[0,q*q])
            coeff=polynomial.convert(kind=np.polynomial.Polynomial).coef/polynomial(1.)
            poly=sum(v*np.linalg.matrix_power(step,j) for j,v in enumerate(coeff))
            assert abs((poly@e)[0,9]-e[0,9])<2.e-7*e[0,0]
            assert linalg.norm(poly,2)<=1/np.cosh(2*k*m*h)+5.e-7
        x=np.exp(-m*h)
        plus=1-x*x
        minus=(1-x)**3/(1+x)
        np.testing.assert_allclose(minus/plus,np.tanh(m*h/2)**2)
    print("Gaussian alternating grids, nine mass-step combinations: pass")


def projective(p):
    pts = np.array([(1,i,j) for i in range(p) for j in range(p)] +
                   [(0,1,i) for i in range(p)]+[(0,0,1)])
    n=len(pts)
    b=((pts @ pts.T)%p==0).astype(float)
    np.testing.assert_array_equal(b@b,np.ones((n,n))+p*np.eye(n))
    k=(1-1/p)*(b+2*np.sqrt(p)*np.eye(n))/(p+1+2*np.sqrt(p))+1/(p*n)
    eig=linalg.eigvalsh(k)
    assert eig[0]>0 and abs(eig[-1]-1)<1.e-11
    np.testing.assert_allclose(eig[-2],(1-1/p)*3*np.sqrt(p)/(p+1+2*np.sqrt(p)))
    f=(np.arange(n)<n//2).astype(float)
    f-=f.mean()
    # Direct optimal prediction of one central reading by its neighbours.
    prob=k@k
    predictor=((k*f)@k)/prob
    ratio=(predictor**2*prob).sum()/(f@f)
    return eig[-2],ratio


def su2(dt,nodes,spacing=0.):
    """Three even and three odd slices. g^2 L_s=8/3, hence exact gap one."""
    n = np.arange(1,80)
    if spacing:
        beta=1.5/spacing**2  # L_s=1
        values=(special.ive(n,beta)/special.ive(1,beta))**round(dt/spacing**2)
    else:
        values=np.exp(-dt*(n*n-1)/3.)
    epsilon=np.sum(n[1:]**2*values[1:])
    assert 2*epsilon<1
    bound=np.arccosh(1/(2*epsilon))/dt
    exact=-np.log(values[1])/dt
    x,w=special.roots_chebyu(nodes)
    w *= 2/np.pi
    theta=np.arccos(x)
    char=np.sin(n[:,None]*theta)/np.sin(theta)
    kernel=(char.T*values)@char
    assert np.min(kernel)>=1-epsilon-1.e-10 and np.max(kernel)<=1+epsilon+1.e-10
    seq=np.indices((nodes,)*3).reshape(3,-1)
    prob=w[seq].prod(axis=0)
    joint=np.outer(prob,prob)
    for j in range(3):
        for i in (j,(j+1)%3):
            joint *= kernel[seq[i][:,None],seq[j][None,:]]
    a,b=joint.sum(axis=1),joint.sum(axis=0)
    conditional=joint/np.sqrt(np.outer(a,b))
    # Remove the constant state in the full centred norm check.
    conditional-=np.sqrt(np.outer(a,b))/a.sum()
    q=svds(conditional,k=1,return_singular_vectors=False,
           v0=np.random.default_rng(977).normal(size=len(a)),tol=1.e-12)[0]
    assert q<2*epsilon and bound<exact
    return np.array([exact,epsilon,q,bound])


def clamped_doubling():
    for delta in (.25,1.):
        # A gapped measure, and a tiny atom below the trial threshold.
        for t in (1,10,80,160,320):
            def ratio(gap,weight):
                def f(s):
                    return np.exp(-delta*s)+((1-weight)*np.exp(-1.25*s)+
                                              weight*np.exp(-gap*s))/(1+s)
                return (f(2*t)/f(t))/f(t)
            assert ratio(1.,.05)<=1+1/(1+2*t)
            if t==320:
                assert ratio(.01,1.e-9)>=(1+t)**2/(4*(1+2*t))
    print("Threshold test and suppressed light level: pass")


if __name__=="__main__":
    clamped_doubling()
    shifted_inverse()
    gaussian()
    for p in (5,11,23):
        print(f"Projective p={p} transfer eigenvalue, explained fraction:",projective(p))
    print("SU(2) h, exact mass, epsilon, predicted norm on centred functions, lower bound")
    for h in (3.,4.,6.,10.):
        a=su2(h,7)
        b=su2(h,9)
        np.testing.assert_allclose(a,b,rtol=3.e-8)
        print(h,b)
    for m in (8,16,32,64):
        print(f"SU(2) Wilson circle at spacing 1/{m}, h=4",su2(4.,7,1./m))
