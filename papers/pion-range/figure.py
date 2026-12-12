"""Plot measured mass and susceptibility against the induced-mass trajectory."""

from pathlib import Path
import numpy as np
from scipy import optimize, special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from mass import B, DATA, PLAN, report

HERE = Path(__file__).resolve().parent


def gaussian_curvature(l):
    # Evaluate the mean Hessian in a trial Gaussian of squared mass u.
    # Integrate the four-dimensional chi radius via generalized Laguerre.
    b = l*B
    energy = (2*np.sin(np.pi*np.arange(l)/l))**2
    pair = np.add.outer(energy,energy).ravel()
    symbol = np.add.outer(pair,pair)
    t,w = special.roots_genlaguerre(48,1)

    def defect(u):
        variance = np.mean(1/(u+symbol))
        h = 2*np.sqrt(2*t*variance/b)
        return u-w@(special.ive(2,h)/special.ive(1,h))**2/b
    u = optimize.brentq(defect, .05/l**2,4./l**2,xtol=1.e-14)
    zero = 1/u-b
    k = energy[1]
    first = (1+b*k)**2/(u+k)-b*(1+b*k)
    return np.array([zero/l**2, l*np.sqrt(k/(zero/first-1))])


def asymptotic(l):
    log = np.log(l)/(8*np.pi**2*B**2*l**2)
    return np.array([1+B/l+log,1+(4*np.pi**2-1)*B/(2*l)-.5*log])


def main():
    readouts=[]
    with np.load(DATA) as samples:
        for l,n in PLAN:
            centre,err = report(l,samples[str(l)])
            trial = gaussian_curvature(l)
            print("  one trial Gaussian",trial,"asymptotic terms",asymptotic(l))
            readouts.append((l,centre[2:4],err[2:4],trial))
    sizes,y,s,t = map(np.array,zip(*readouts))
    plt.rcParams.update({"font.size":11,"axes.edgecolor":"#b3bfc9",
                         "axes.labelcolor":"#233547","text.color":"#233547",
                         "ytick.color":"#33495a","xtick.color":"#33495a",
                         "axes.spines.right":False,"axes.spines.top":False})
    fig,axes = plt.subplots(1,2,figsize=(10.5,4.),layout="constrained")
    u=np.linspace(0,1.05/sizes.min(),300)
    expansion=asymptotic(1/np.maximum(u,1.e-14))
    for j,ax in enumerate(axes):
        ax.grid(axis="y",color="#d9e2e8",lw=.8)
        ax.axhline(1.,ls=":",color="#596e7c",lw=1.35)
        ax.plot(u,expansion[j],color="#77529a",ls="--",lw=1.45,label="Terms through the log")
        ax.plot(1/sizes,t[:,j],marker="s",ms=6.5,color="#c26818",mfc="white",
                lw=1.45,label="Trial Gaussian",zorder=3)
        ax.errorbar(1/sizes,y[:,j],yerr=s[:,j],marker="o",ms=4.3,color="#00757d",
                    lw=0.,elinewidth=1.6,capsize=3.5,label="Spin integral",zorder=4)
        ax.scatter([0],[1],color="#203950",marker="D",s=27,zorder=3)
        ax.set_xlim(-.004,.132)
        ax.set_xticks(np.r_[0,1/sizes[::-1]],["0"]+[rf"$\frac{{1}}{{{l}}}$" for l in sizes[::-1]])
        ax.tick_params(length=2.5,pad=4)
        ax.set_xlabel(r"Spacing $a$ on a unit torus")
        ax.set_title(("Transverse susceptibility" if j==0 else "Second-moment mass"),
                     loc="left",weight="bold",fontsize=12,pad=10)
        ax.set_ylabel([r"$a^2\chi_X$",r"$m_{2,X}$"][j])
    axes[1].legend(frameon=False,loc="upper left",fontsize=9.6)
    fig.savefig(HERE/"mass.png",dpi=200,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
