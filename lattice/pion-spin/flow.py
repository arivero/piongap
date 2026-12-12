"""Step comparisons, precision diagnostics and figures for the matched tori."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import integrate

HERE = Path(__file__).resolve().parent
SLOPE = 1/(4*np.pi**2)


def spherical(d,length,z=2.):
    """Finite lattice sum (17) as a one-dimensional proper-time integral."""
    energy = (2*length*np.sin(np.pi*np.arange(length)/length)/z)**2
    # Integrate t exp[-(1+E)t] to obtain 1/(1+E)^2.
    # Split into dyadic ranges to resolve the neighbourhood of t=0.
    def density(t):
        return t*np.exp(-t)*np.exp(-t*energy).sum()**d
    scales = np.r_[0., 2.**np.arange(-6-int(2*np.log2(length)),7)]
    value = sum(integrate.quad(density,l,r,epsabs=1e-12)[0]
                for l,r in zip(scales[:-1],scales[1:]))
    if length <= 8:
        e = energy
        for _ in range(d-1):
            e = np.add.outer(e,energy)
        np.testing.assert_allclose(value, ((1+e)**-2).sum(), rtol=2e-12)
    return value


def lookup(summary,d,length,column="g4",block=128):
    item = summary["measurements"][f"D{d}L{length}"]
    j = summary["columns"].index(column)
    return np.array([item["central"][j],item["errors"][str(block)][j]])


def comparison(summary):
    forecast = json.loads((HERE/"prediction.json").read_text())
    assert summary["y"] == forecast["matched_quantities"]["h_M_V"]
    assert summary["z"] == forecast["matched_quantities"]["m2_times_L"]
    ref = forecast["reference"]
    target = forecast["target"]
    l1,l2 = ref["side"],target["side"]
    g1,s1 = lookup(summary,4,l1)
    g2,s2 = lookup(summary,4,l2)
    pred = 1/(1/g1 + SLOPE*np.log(l2/l1))
    sp = s1*(pred/g1)**2
    # The forecast printed six decimals for the propagated reference
    # uncertainty and seven for the coupling and other errors.
    assert round(sp,6)==target["reference_standard_error"]
    assert [round(v,7) for v in (g1,s1,pred,g1)] == [
        ref["g4"],ref["standard_error"],target["predicted_g4"],
        target["constant_coupling_g4"]]
    print("Registered step, with independent block-128 errors")
    for title,mean,se in (("constant",g1,s1),("logarithmic",pred,sp)):
        error = np.hypot(s2,se)
        print(f"{title} prediction {mean:.7f} ({se:.7f}), "
              f"measurement {g2:.7f} ({s2:.7f}), "
              f"difference {g2-mean:+.7f} ({error:.7f}), pull {(g2-mean)/error:+.4f}")
    print("4D inverse-coupling slope, expected if weak scalar flow",SLOPE)
    for a,b in ((4,8),(6,12),(8,16),(12,24),(16,32),(8,32),(24,48)):
        x,s = lookup(summary,4,a,"inv_g4")
        y,t = lookup(summary,4,b,"inv_g4")
        print(f"L={a:2} to {b:2} slope {(y-x)/np.log(b/a):.8f} "
              f"+- {np.hypot(s,t)/np.log(b/a):.8f}")
    for d, (a,b) in enumerate(((32,64),(16,32),(24,48)),start=2):
        x,s = lookup(summary,d,a)
        y,t = lookup(summary,d,b)
        print(f"D={d} L={a:2} to {b:2} g4 change {y-x:+.8f} +- {np.hypot(s,t):.8f}")
    print("48^4 block sensitivity for measured g4, logarithmic and constant pulls")
    for block in (32,64,128,256,512):
        s1 = lookup(summary,4,l1,block=block)[1]
        s2 = lookup(summary,4,l2,block=block)[1]
        print(f"{block:3d} {s2:.7f} {(g2-pred)/np.hypot(s2,s1*(pred/g1)**2):+.4f}"
              f" {(g2-g1)/np.hypot(s2,s1):+.4f}")


def diagnostics(summary):
    print("geometry   beta     field       R    g4   se(g4)   mL/mT   "
          "beta*Z    cost      se(cost)   ess frac  maxwt    tauR  taub   start   leave")
    measurements = summary["measurements"]
    flipped = []
    max_norm = []
    counts = []
    for name,row in measurements.items():
        b,h,r,g,inv,mag,zt,long,cost = row["central"]
        err = row["errors"]["128"]
        start = np.ptp(np.array(row["hot_cold"])[:,3])/2/err[3]
        leave = np.max(np.abs(np.array(row["omitted_chain"])[:,3]-g))/err[3]
        count = row["rows_per_chain"]*len(row["input_betas"])*summary["chains"]
        counts.append(count)
        flipped.append(row["mean_flipped_volume"])
        max_norm.append(row["spin_norm_error"])
        ess = row["ess"]/count
        assert .6 < cost < .645 and 0 < r < 1 and 0 < ess <= 1
        np.testing.assert_allclose(g*inv,1.)
        np.testing.assert_allclose(mag**2*row["side"]**(row["dimension"]-2)/zt,1.)
        print(f"{name:6}  {b:.7f} {h:10.4e} {r:.5f} {g:.5f} {err[3]:.5f} "
              f"{long:.5f} {b*zt:.5f} {cost:.6f} {err[-1]:.6f} {ess:.4f} "
              f"{row['max_weight_fraction']:.6f} {max(row['tau_R']):.2f} "
              f"{max(row['tau_beta']):.2f} {start:.2f} {leave:.2f}")
    print("record count",sum(counts),"mean flipped volumes range",min(flipped),max(flipped),
          "max spin norm error",max(max_norm))
    if "D4L48" in measurements:
        last = measurements["D4L48"]
        print("48^4 hot/cold",np.array(last["hot_cold"])[:,3])
        print("48^4 omit chain",np.array(last["omitted_chain"])[:,3])
        comparison(summary)
    print("2D leading zero-field mass formula evaluated at the positive-field matched beta")
    for name,row in measurements.items():
        if row["dimension"]==2:
            length = row["side"]
            b,se = lookup(summary,2,length,"beta")
            value = 32*np.exp(np.pi/4-.5-np.pi*b)*np.sqrt(b)*length
            print(f"L={length} leading L*m0 {value:.7f} +- {value*(np.pi-.5/b)*se:.7f}")
    print("S_D(L,2) and N*g4 at N=infinity with y=1")
    for d in (1,2,3,4):
        for l in (8,16,32,64,128,256):
            s = spherical(d,l)
            print(f"{d} {l:3} {s:11.8f} {6*2**d/(s+2):11.8f}")


def plot(summary,output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, ScalarFormatter, NullLocator

    plt.rcParams.update({"font.size":10.5, "axes.edgecolor":"#b3bfc9",
                         "axes.labelcolor":"#233547","text.color":"#233547",
                         "ytick.color":"#33495a","xtick.color":"#33495a",
                         "axes.spines.right":False,"axes.spines.top":False})
    colors = ("#257958","#5463a6","#b34920","#203950")
    fig,axes = plt.subplots(2,2,figsize=(10,6.65),layout="constrained")
    for j,(ax,d) in enumerate(zip(axes.flat,(2,3,4,4))):
        inv = j==3
        sizes = np.array([item["side"] for item in summary["measurements"].values()
                          if item["dimension"]==d])
        col = "inv_g4" if inv else "g4"
        central,err = np.array([lookup(summary,d,l,col) for l in sizes]).T
        before = (sizes<48) if d==4 else np.ones(len(sizes),bool)
        ax.set_xscale("log",base=2)
        ax.xaxis.set_major_locator(FixedLocator(sizes))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.grid(axis="y",color="#dde4e8",lw=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=2.5,pad=4)
        ax.set_xlim(sizes[0]/1.22,max(sizes)*1.17)
        if not inv:
            ax.plot(sizes[before],central[before],lw=1.,color=colors[j],alpha=.6)
        ax.errorbar(sizes[before], central[before], yerr=err[before],
                    fmt="o",ms=5.2,elinewidth=1.5,capsize=3,color=colors[j],zorder=4)
        ax.set_ylabel(r"$1/g_4$" if inv else r"$g_4$")
        if d==4:
            ax.set_xlabel(r"Lattice side $L$   (fixed physical size)")
            if not before.all():
                ax.errorbar([48],central[~before],yerr=err[~before],
                            fmt="D",mfc="white",mec=colors[j],mew=1.5,elinewidth=1.5,
                            color=colors[j],capsize=3.5,zorder=5)
        if inv:
            x = np.geomspace(4,48,num=200)
            y0,sy = lookup(summary,4,24,col)
            y = y0+SLOPE*np.log(x/24)
            ax.fill_between(x,y-sy,y+sy,color="#d59e38",alpha=.17,linewidth=0)
            ax.plot(x,y,color="#aa6a07",ls="-",lw=1.65,label="Leading logarithm")
            ax.plot([24,48],[y0,y0],color="#7b577e",ls="--",lw=1.65,label="Constant from 24")
            ax.legend(frameon=False,loc="upper left",fontsize=9)
        ax.set_title(("4D   Inverse coupling" if inv else f"{d}D   Four-pion coupling"),
                     loc="left",weight="bold",fontsize=12,pad=9)
    fig.savefig(output,dpi=205,bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=HERE/"spin-results.json")
    parser.add_argument("--figure",type=Path)
    args = parser.parse_args()
    summary = json.loads(args.data.read_text())
    diagnostics(summary)
    if args.figure:
        plot(summary,args.figure)
