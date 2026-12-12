"""Physical-volume comparisons and momentum inequalities at fixed matched readings."""

import argparse
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def read(summary,d,z,xi,column="g4",block=128):
    name=f"D{d}Z{z}X{xi}"
    j=summary["columns"].index(column)
    item=summary["measurements"][name]
    return np.array([item["central"][j],item["errors"][str(block)][j]])


def diagnose(summary,reference):
    all_rows=summary["measurements"]
    total,eff,maxwt,max_tau,hotcold,max_ang=[],[],[],[],[],[]
    for name,row in all_rows.items():
        d,z,xi,beta,h,n=row["plan"]
        total.append(n*len(row["input_betas"])*summary["chains"])
        eff.append(row["ess_fraction"])
        maxwt.append(row["max_weight_fraction"])
        max_tau.append(np.max(row["tau_beta_R_excessT2"],axis=0))
        hotcold.append(np.ptp(np.array(row["hot_cold"])[:,5])/(2*row["errors"]["128"][5]))
        max_ang.append(max(abs(a) for a in row["angular_pulls"]))
        g,se=read(summary,d,z,xi)
        if z==2:
            control=reference["measurements"][f"D{d}L{z*xi}"]
            c,s=(control["central"][3],control["errors"]["128"][3])
            print(f"{name} independent g4 {g:.6f} ({se:.6f}) "
                  f"cluster {c:.6f} ({s:.6f}) pull {(g-c)/np.hypot(s,se):+.3f}")
        assert np.isclose(g,3*2**d/4*(1-row["central"][4]))
        assert 0<eff[-1]<=1.00001
        for obs in ("excessT2","excessT3","excessL2","excessL3"):
            val,sd=read(summary,d,z,xi,obs)
            assert val > -4*sd
    print("records",sum(total),"ESS range",min(eff),max(eff),
          "max fraction",max(maxwt),"max R time",np.max(max_tau,axis=0)[1],
          "max hot/cold g4",max(hotcold),"max angular pull",max(max_ang))
    for z in (4,6):
        for d in (2,3,4):
            sizes=[r["plan"][2] for r in all_rows.values() if r["plan"][:2]==[d,z]]
            for a,b in [(min(sizes),max(sizes)),(max(sizes)//2,max(sizes))]:
                ga,sa=read(summary,d,z,a)
                gb,sb=read(summary,d,z,b)
                print(f"D{d} z={z} xi={a:2}->{b:2}  dg4={gb-ga:+.7f} +- {np.hypot(sa,sb):.7f}"
                      f"  slope={(1/gb-1/ga)/np.log(b/a):+.7f} "
                      f"+- {np.hypot(sa/ga**2,sb/gb**2)/np.log(b/a):.7f}")
    for d,xi in ((2,8),(3,4),(4,6)):
        a,sa=read(summary,d,4,xi)
        b,sb=read(summary,d,6,xi)
        print(f"D{d} xi={xi} change from z=4 to z=6 {b-a:.6f} +- {np.hypot(sa,sb):.6f}")
    for name in ("D4Z4X8","D4Z6X6"):
        row=all_rows[name]
        print(name,"block errors",np.array([v[5] for v in row["errors"].values()]),
              "drop index",np.array(row["omitted_chain"])[:,5])
    for d,xi in ((2,8),(3,4),(4,4)):
        print(f"D{d} z=2 and 4 xi={xi}")
        for z in (2,4):
            for obs in ("excessT2","excessL2"):
                print(z,obs,read(summary,d,z,xi,obs))


def plot(summary,output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, ScalarFormatter, NullLocator

    plt.rcParams.update({"font.size":10.5, "axes.edgecolor":"#b3bfc9",
                         "axes.labelcolor":"#233547","text.color":"#233547",
                         "ytick.color":"#33495a","xtick.color":"#33495a",
                         "axes.spines.right":False,"axes.spines.top":False})
    colors=("#255a86","#ae5018")
    fig,axes=plt.subplots(2,2,figsize=(10,6.65),layout="constrained")
    for d,ax in enumerate(axes.flat[:3],start=2):
        ax.set_xscale("log",base=2)
        for j,z in enumerate((4,6)):
            sizes=np.array([r["plan"][2] for r in summary["measurements"].values()
                            if r["plan"][:2]==[d,z]])
            val,err=np.array([read(summary,d,z,n) for n in sizes]).T
            ax.errorbar(sizes*2.**(.022*(2*j-1)),val,yerr=err,
                        fmt=["o-","s--"][j],color=colors[j],mfc=["white",colors[j]][j],
                        label=fr"$m_2\ell={z}$",ms=5,lw=1.2,mew=1.3,capsize=3)
            if j==0:
                ax.xaxis.set_major_locator(FixedLocator(sizes))
                ax.xaxis.set_minor_locator(NullLocator())
                ax.xaxis.set_major_formatter(ScalarFormatter())
                ax.set_xlim(sizes[0]/1.1,sizes[-1]*1.12)
        ax.set_ylabel(r"$g_4$")
        ax.set_title(f"{d}D   Four-pion coupling",weight="bold",loc="left",pad=10,fontsize=12)
        ax.set_xlabel(r"Correlation length $\xi_T$ in lattice units")
        if d==2:
            ax.legend(frameon=False,ncol=2,loc="center right",fontsize=9.4)
    ax=axes[1,1]
    obs="excessL2"
    for j,d in enumerate((2,3,4)):
        sizes=np.array([r["plan"][2] for r in summary["measurements"].values()
                        if r["plan"][:2]==[d,4]])
        val,err=np.array([read(summary,d,4,n,obs) for n in sizes]).T
        ax.errorbar(sizes+j*.075,val,yerr=err,fmt=["o-","s--","D-"][j],
                    color=["#257958","#5463a6","#b34920"][j],ms=4.5,
                    lw=1.25,capsize=3,label=f"{d}D")
    ax.axhline(0,color="#364554",lw=1,ls=":")
    ax.legend(frameon=False,ncol=1,loc="center right",fontsize=9.5)
    ax.set_xlabel(r"Correlation length $\xi_T$ in lattice units")
    ax.set_ylabel("Measured ratio minus one-pole ratio")
    ax.set_title(r"Longitudinal second mode, $m_2\ell=4$",loc="left",
                 weight="bold",fontsize=12,pad=10)
    ax.set_xticks([2,3,4,6,8,12])
    for ax in axes.flat:
        ax.tick_params(length=2.5,pad=4)
        ax.grid(axis="y",color="#dce4e8",lw=.8)
        ax.set_axisbelow(True)
    fig.savefig(output,dpi=205,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=HERE/"volume-results.json")
    parser.add_argument("--cluster",type=Path,default=HERE/"spin-results.json")
    parser.add_argument("--figure",type=Path)
    args=parser.parse_args()
    summary=json.loads(args.data.read_text())
    diagnose(summary,json.loads(args.cluster.read_text()))
    if args.figure:
        plot(summary,args.figure)
