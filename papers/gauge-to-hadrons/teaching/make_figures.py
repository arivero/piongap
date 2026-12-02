"""Generate the figures in the A4 edition, in vector PDF and preview PNG."""
from pathlib import Path
from math import factorial
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent / "figures"
out.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9.2,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "axes.edgecolor": "#566269", "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 7.7, "legend.frameon": False, "pdf.fonttype": 42,
    "mathtext.fontset": "dejavusans", "savefig.facecolor": "white",
})
ink, teal, rust, grey = "#172e39", "#087775", "#aa4729", "#6b7781"

def finish(fig, name):
    fig.savefig(out / (name + ".pdf"), metadata={"Creator": "Matplotlib", "CreationDate": None})
    fig.savefig(out / (name + ".png"), dpi=190)
    plt.close(fig)

def grid(ax):
    ax.grid(axis="y", color="#dce2e4", linewidth=.52)
    ax.set_axisbelow(True)
    ax.tick_params(length=3, width=.6)

def spectral():
    fig,ax=plt.subplots(figsize=(6.15,1.98))
    fig.subplots_adjust(left=.215,right=.96,bottom=.28,top=.88)
    for y in (0,1):
        ax.plot([.7,3.55],[y,y],color="#bdc7ca",lw=.8)
        ax.fill_between([2,3.53],y-.09,y+.09,facecolor="#cee4e1",edgecolor=teal,lw=.7)
        ax.plot([1,1],[y-.14,y+.14],color=ink,lw=2.5)
    ax.plot([2.6,2.6],[-.17,.17],color=rust,lw=2.5)
    ax.annotate(r"extra $X$ shell",xy=(2.6,.16),xytext=(2.83,.47),fontsize=8,
                ha="center",color=rust,arrowprops={"arrowstyle":"-","lw":.7,"color":rust})
    ax.text(2.78,1.17,"multiparticle continuum",ha="center",color=teal,fontsize=8)
    ax.set(yticks=[0,1],yticklabels=["Full product theory",r"$m$-particle states"],
           xticks=[1,1.5,2,2.5,3,3.5],xlim=(.68,3.56),ylim=(-.24,1.41),
           xlabel=r"Invariant mass in units of $m$")
    ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    finish(fig,"spectral-coverage")

def polarization():
    fig,axs=plt.subplots(1,2,figsize=(6.15,2.48))
    fig.subplots_adjust(left=.093,right=.982,bottom=.24,top=.85,wspace=.39)
    u=1-np.linspace(1,0,290)**2
    def real(z):
        if z==1: return 8/(9*np.pi)
        return 2/np.pi*quad(lambda t: -t*(1-t)*np.log1p(-4*z*t*(1-t)),0,1,
                            points=[.5],epsabs=2e-11)[0]
    ax=axs[0]
    ax.plot(u,[real(z) for z in u],color=ink,lw=1.9,label="One-loop integral",zorder=4)
    for nmax,color,ls in ((1,grey,":"),(4,rust,"--"),(16,teal,"-.")):
        terms=sum((factorial(n+1)**2/(n*factorial(2*n+3)))*(4*u)**n for n in range(1,nmax+1))
        ax.plot(u,2/np.pi*terms,lw=1.4,color=color,ls=ls,label=f"Order {nmax}")
    ax.set(xlim=(0,1.01),ylim=(0,.30),title="Below pair production",
           ylabel=r"$\mathrm{Re}\,\widehat{\Pi}/\alpha$",xlabel=r"$s/(4m_e^2)$")
    ax.legend(loc="upper left",handlelength=2.2); grid(ax)
    z=np.r_[np.linspace(0,1,100,endpoint=False),1+np.linspace(0,1,300)**2]
    im=np.zeros_like(z); sel=z>1
    im[sel]=(1+1/(2*z[sel]))*np.sqrt(1-1/z[sel])/3
    ax=axs[1]; ax.plot(z,im,color=rust,lw=2)
    ax.axvline(1,color=grey,ls=":",lw=1)
    ax.set(xlim=(0,2),ylim=(0,.32),title="Across the cut",
           ylabel=r"$\mathrm{Im}\,\widehat{\Pi}/\alpha$",xlabel=r"$s/(4m_e^2)$")
    grid(ax)
    finish(fig,"electron-threshold")

def screening():
    fig,ax=plt.subplots(figsize=(6.15,2.32))
    fig.subplots_adjust(left=.11,right=.965,bottom=.26,top=.94)
    x=np.linspace(0,4.0,300)
    ax.plot(x,x,color=ink,ls="--",lw=1.7,label="Maxwell field without dynamical charges")
    ax.plot(x,-np.expm1(-x),color=teal,lw=2.1,label="Massless one-flavour Schwinger model")
    ax.axhline(1,ls=":",color=grey,lw=.9)
    ax.set(xlim=(0,4),ylim=(0,4.05),xlabel=r"Probe separation $m_\gamma R$",
           ylabel=r"Static energy $2m_\gamma V/q_{\rm ext}^2$")
    ax.legend(loc="upper left");grid(ax);finish(fig,"screening")

def mixing():
    fig,axs=plt.subplots(1,2,figsize=(6.15,2.42))
    fig.subplots_adjust(left=.089,right=.98,bottom=.24,top=.83,wspace=.4)
    x=np.linspace(-4,4,300); half=np.sqrt(1+(x/2)**2)
    ax=axs[0]
    for sgn in (1,-1): ax.plot(x,sgn*x/2,color=grey,ls=":",lw=.9)
    ax.plot(x,half,color=ink,lw=1.8);ax.plot(x,-half,color=teal,lw=1.8)
    ax.set(xlabel=r"Detuning $\delta/\kappa$",ylabel=r"$(E-\bar E)/\kappa$",
           title="Energy eigenvalues",xlim=(-4,4),ylim=(-2.5,2.5));grid(ax)
    ax=axs[1];w=(1-x/np.sqrt(x*x+4))/2
    ax.plot(x,w,color=teal,lw=1.9,label=r"Weight of $|1\rangle$")
    ax.plot(x,1-w,color=rust,lw=1.5,ls="--",label=r"Weight of $|2\rangle$")
    ax.set(xlabel=r"Detuning $\delta/\kappa$",ylabel="Probability",
           title="Lower eigenstate",xlim=(-4,4),ylim=(0,1));ax.legend(loc="upper center",fontsize=7.1);grid(ax)
    finish(fig,"two-state-mixing")

def pion_force():
    fig,ax=plt.subplots(figsize=(6.15,2.33))
    fig.subplots_adjust(left=.11,right=.97,bottom=.26,top=.94)
    x=np.linspace(.25,5.5,350);central=x*x*np.exp(-x);tensor=(x*x+3*x+3)*np.exp(-x)
    ax.plot(x,tensor,color=ink,lw=1.9,label=r"Tensor: $(x^2+3x+3)e^{-x}$")
    ax.plot(x,central,color=teal,lw=1.9,ls="--",label=r"Spin–spin: $x^2 e^{-x}$")
    ax.set(xlim=(.25,5.5),ylim=(0,3.12),xlabel=r"Separation $x=m_\pi r$",
           ylabel=r"Reduced radial profile");ax.legend(loc="upper right");grid(ax)
    finish(fig,"pion-force")

if __name__=="__main__":
    spectral()
    polarization()
    screening()
    mixing()
    pion_force()
