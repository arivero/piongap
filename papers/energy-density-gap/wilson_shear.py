"""Infinite-volume free Wilson-fermion pion pair. Python 3, NumPy.

Compute the registered Gram entries directly, with no continuum kernel in
the integration. Use one thread for a full reproducible set of readings.
"""
from functools import lru_cache
from math import pi
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss

NC = 3
I = np.eye(2)
O = np.zeros_like(I)
pauli = [np.array(x,dtype=complex) for x in
         [[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]]
gamma = np.array([np.block([[O,I],[I,O]])]+
                 [np.block([[O,1j*s],[-1j*s,O]]) for s in pauli])
vertex = 1j * np.linalg.multi_dot(list(gamma))


@lru_cache(None)
def rule(order):
    x,w = leggauss(order)
    return (x+1)/2,w/2


@lru_cache(None)
def coefficients(t, ns, order):
    """Scalar, longitudinal gamma and three transverse gamma coefficients.

    t>0 is the absolute separation on the axis integrated by residues.
    In each of three octant sectors v/t is the largest transverse momentum.
    The two other components are multiples between 0 and 1 of that one.
    """
    u,w = rule(order)
    other = np.stack(np.broadcast_arrays(u[:,None],u[None,:]))
    pair_w = w[:,None]*w[None,:]
    total = np.zeros(5)
    ends = sorted({min(x,pi*t) for x in (0,1,4,12,32,72,160,320,640,pi*t)})
    for low,high in zip(ends,ends[1:]):
        for v,dv in zip(low+(high-low)*u,(high-low)*w):
            a = v/t
            mom = np.concatenate((np.full((1,order,order),a),a*other))
            s = np.sin(mom)
            b = 2*np.sum(np.sin(mom/2)**2,axis=0)
            a0 = 1+b
            coshm1 = (b*b+np.sum(s*s,axis=0))/(2*a0)
            energy = 2*np.arcsinh(np.sqrt(coshm1/2))
            sine = np.sinh(energy)
            measure = pair_w * (v*v*dv/(pi*t)**3) * np.exp(-t*energy)/(2*a0*sine)
            for main in range(3):
                axes = [main,(main+1)%3,(main+2)%3]
                phases = np.array([ns[j] for j in axes])[:,None,None]*mom
                cs = np.cos(phases)
                ss = np.sin(phases)
                ev = measure * cs[0]*cs[1]*cs[2]
                total[0] += np.sum(ev*(b-coshm1))
                total[1] += np.sum(ev*sine)
                for j,axis in enumerate(axes):
                    if ns[axis]:
                        total[2+axis] += np.sum(measure*s[j]*ss[j]*cs[(j+1)%3]*cs[(j+2)%3])
    return total


@lru_cache(None)
def line(x, order):
    axes = sorted(range(4),key=lambda j:-abs(x[j]))
    d = [abs(x[j]) for j in axes]
    assert d[0] > 0
    z = coefficients(d[0],tuple(d[1:]),order)
    mat = z[0]*np.eye(4,dtype=complex)
    for k,j in enumerate(axes):
        mat += z[1+k]*np.sign(x[j])*gamma[j]
    return vertex @ mat


def loop(points, order):
    result = np.eye(4,dtype=complex)
    for a,b in zip(points,points[1:]+points[:1]):
        result = result @ line(tuple(a-b),order)
    # One Grassmann loop, one colour trace.
    return -NC*np.trace(result).real


def pair(n, sign, t):
    assert n%2==0
    shift = np.array([t,0,0,0])
    x = np.array([0,n//2,sign*n//2,0])
    return shift+x,shift-x


def gram(R,n,m,order):
    value = 0.
    for sign in (-1,1):
        a,b = pair(n,sign,R)
        for side in (-1,1):
            c,d = pair(m,side,0)
            for i,j in [(a,b),(b,a)]:
                for k,l in [(c,d),(d,c)]:
                    # Subtract the within-pair vacuum product exactly.
                    hist = (loop([i,l],order)*loop([k,j],order)
                            +loop([i,j,k,l],order)+loop([i,l,k,j],order))
                    value += sign*side*hist/4
    for radius in (n,m):
        x,y = pair(radius,1,0)
        value *= -NC/(pi**2*(2*radius**2)**2*loop([x,y],order))
    return value * (pi**4*R**8)/(2*NC)


def row(R,order):
    p,q,r = R//4,R//8,R//16
    a,b,c,d,e = [gram(R,n,m,order) for n,m in
                  [(p,p),(p,q),(q,q),(q,r),(r,r)]]
    return np.array([a,b,c,a-2*b+c,c,d,e,c-2*d+e])


def show(tag, vals):
    print(f"{tag:>11}",*(f"{x:.11f}" for x in vals),flush=True)


def series(order, sizes):
    print(f"order {order}     G11 G12 G22 gap12    G22 G23 G33 gap23",flush=True)
    data = {}
    for R in sizes:
        if R % 32:
            raise ValueError("use separations divisible by 32")
        data[R] = row(R,order)
        show(str(R),data[R])
    for R in sizes:
        if 2*R in data and 4*R in data:
            # Interpolate to zero using spacing-squared knots 1,1/4,1/16.
            show(f"from {R}",(data[R]-20*data[2*R]+64*data[4*R])/45)


if __name__=="__main__":
    series(int(sys.argv[1]) if len(sys.argv)>1 else 24,
           list(map(int,sys.argv[2:])) or [32,64,128,256,512])
