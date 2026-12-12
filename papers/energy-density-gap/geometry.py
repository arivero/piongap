"""Verify the strict causal-ball construction and draw the support lemma."""

from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from matplotlib import use
use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy import integrate, special

HERE = Path(__file__).resolve().parent


def geometry():
    d0,d1,d2,w,m2,m1,m,p = map(Q,("0.42","0.48","0.55","1","2.3","2.5","2.65","1.5"))
    assert d0<d1<d2<w<m2/2<m1/2<m/2
    assert (p+w-d2)**2>p*p+w*w
    print("Cauchy ball radius",w,"upper margin",m2-2*w,
          "lower squared-distance margin",(p+w-d2)**2-p*p-w*w)
    # A geometric family approaching the strict threshold from above.
    for j in range(1,35):
        q = Q(1,2**j)
        d2,w,m2=1+q,1+2*q,2+5*q
        p=w*w/(2*(w-d2))+1
        assert p+w-d2>0 and (p+w-d2)**2>p*p+w*w and m2-w>w
    return .42,.48,.55,1.,2.3,2.5,2.65,1.5


def check_energy():
    # The k^4 factor gives 2 pi int_m^infty (E^2-m^2)^(5/2) exp(-tE)dE.
    # Check against spatial momentum integration including 1/(2E).
    for m in (0.,.5,2.):
        old=np.inf
        for t in (.25,1.,2.,4.,8.):
            a=2*np.pi*integrate.quad(lambda k:k**6*np.exp(-t*np.hypot(m,k))/np.hypot(m,k),
                                    0,np.inf,epsabs=1.e-14)[0]
            b=2*np.pi*integrate.quad(lambda e:(e*e-m*m)**2.5*np.exp(-t*e),
                                    m,np.inf,epsabs=1.e-14)[0]
            np.testing.assert_allclose(a,b,rtol=4.e-10)
            assert t**6*a < old*(1+1e-10)
            old=t**6*a
            if m==0:
                np.testing.assert_allclose(t**6*a,240*np.pi,rtol=3e-13)
    # Free massive scalar stress. The coefficient disappears at zero
    # total momentum but is nonzero arbitrarily near threshold.
    for p in (1.,.1,.01,.001):
        e2=1+p*p
        assert abs(1-e2+p*p)<1.e-15
        np.testing.assert_allclose(1-e2-p*p,-2*p*p,atol=5.e-16)
    print("Shell change of variables, massless coefficient, monotonicity and two-particle check passed.")


def draw(params):
    _,d1,d2,w,m2,m1,_,p=params
    plt.rcParams.update({"font.size":11,"axes.edgecolor":"#b3bfc9",
                         "axes.labelcolor":"#233547","text.color":"#233547",
                         "ytick.color":"#33495a","xtick.color":"#33495a"})
    navy="#233547"
    teal="#006563"
    gold="#bf561a"
    fig,(left,right)=plt.subplots(1,2,figsize=(11,4.7),layout="constrained")
    k=np.linspace(-2.2,2.2,700)
    left.fill_between(k,-2.05,d1-abs(k),color="#ebdddb")
    left.fill_between(k,d1-abs(k),m1,color="#e1f3f2")
    left.fill_between(k,m1,3.3,color="#ebdddb")
    left.plot(k,d1-abs(k),color=navy,lw=1.45)
    left.axhline(m1,color=navy,lw=1.45)
    left.axhline(w,color="#667884",lw=1,ls="--")
    left.text(-2.04,w+.08,r"$W$",color=navy)
    left.text(0,2.8,"Positive-energy contribution",ha="center",fontsize=10)
    left.text(0,-1.47,"Backward support",ha="center",fontsize=10)
    left.text(0,1.32,"Zero data",ha="center",color=teal,weight="bold",fontsize=10)
    for sign,label in [(-1,r"$A_-$"),(1,r"$A_+$")]:
        left.plot([sign*p,0],[d2-p,m2],color=teal,lw=2.1,marker="o",ms=5)
        left.text(sign*(p+.18),d2-p+.09,label,color=teal,ha="center")
    left.text(.16,m2-.02,r"$B_*$",color=teal)
    left.scatter(0,0,s=38,marker="D",color=gold,zorder=4)
    left.text(.15,-.15,"Origin",color=gold,fontsize=10)
    left.set(xlabel=r"Momentum along $\mathbf{e}$",ylabel=r"Energy $w$",
             xlim=(-2.1,2.1),ylim=(-1.89,3.19),xticks=[],yticks=[])
    left.set_title("1   Two timelike segments at $s=0$",loc="left",weight="bold",pad=10)
    right.axhline(0,color="#b3bfc9",lw=.8)
    right.axvline(0,color="#b3bfc9",lw=.8)
    right.set(xlim=(-2.1,2.1),ylim=(-1.63,1.63),xlabel=r"Momentum along $\mathbf{e}$",
              ylabel=r"Auxiliary coordinate $s$",xticks=[],yticks=[])
    right.set_aspect("equal",adjustable="box")
    for sign,label in [(-1,r"$A_-$"),(1,r"$A_+$")]:
        right.add_patch(Circle((sign*p,0),p+w-d2,fc="#1e968b20",ec=teal,lw=1.4))
        right.scatter(sign*p,0,s=20,color=teal)
        right.text(sign*p,.14,label,color=teal,ha="center")
    right.add_patch(Circle((0,0),m2-w,fill=False,ec=navy,ls="--",lw=1.5))
    right.add_patch(Circle((0,0),w,fc="#feeedeb0",ec=gold,lw=2.1))
    right.text(0,.14,"Required",weight="bold",color=gold,ha="center")
    right.text(0,-.17,"Cauchy ball",weight="bold",color=gold,ha="center")
    right.text(.22,1.36,r"Past of $B_*$",fontsize=9.5)
    right.set_title(r"2   Coverage at $w=W$",loc="left",weight="bold",pad=10)
    fig.savefig(HERE/"support.png",dpi=195,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    params=geometry()
    check_energy()
    draw(params)
