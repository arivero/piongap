"""Draw the exact thresholds and vacuum-subtracted pair correlator."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import k0


def excess(t, m, sine):
    if not m:
        return 1 / (t*t*(1+t*t))
    x, y, z = k0(m), k0(m*t), k0(m*np.hypot(t, 1))
    value = (np.exp(-2*x)*np.sinh(y+z)**2 + np.exp(2*x)*np.sinh(y-z)**2) / 2
    return value / (np.sinh(x) if sine else np.cosh(x))**2


def main():
    ink, sea, clay, violet = "#162c39", "#006e70", "#b7471c", "#5348a0"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "axes.edgecolor": ink, "xtick.color": ink, "ytick.color": ink})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.95), layout="constrained",
                              gridspec_kw={"wspace": 0.09})
    r = np.linspace(0., 3., 301)
    a.axvspan(0, 1, color="#e6f4f3")
    a.plot(r, r, color=clay, lw=2.1, ls=(0, (4, 2)))
    a.plot(r, np.minimum(r, 2), color=violet, lw=2.1)
    a.plot(r, np.minimum(r, 1), color=sea, lw=2.6)
    a.text(1.65, 2.70, "Single density", color=clay, fontsize=9, weight="bold")
    a.text(2.0, 1.72, "Pion histories", color=violet, fontsize=9, weight="bold")
    a.text(2.04, .74, "Full spectrum", color=sea, fontsize=9, weight="bold")
    a.text(.49, 2.3, "All three\nagree", color=ink, ha="center", fontsize=9)
    a.set(xlim=(0, 3), ylim=(0, 3.1), xlabel=r"Relative mass  $\mu/M$",
          ylabel=r"Energy threshold in units of $M$")
    a.set_title("Which gap is measured?", loc="left", weight="bold", fontsize=11)
    t = np.linspace(1., 15., 280)
    rs = excess(t, 1., True)
    for m, colour, ls in [(0, sea, "-"), (.3, violet, "--"), (1., clay, "-.")]:
        rc = excess(t, m, False)
        b.semilogy(t, t**4 * (rs + rc + rs*rc), label=rf"$M/\mu={m:g}$",
                   color=colour, lw=2, ls=ls)
    b.set(xlim=(1, 15), ylim=(1e-6, 6), xlabel=r"Euclidean time  $\mu T$",
          ylabel=r"Scaled pair excess  $(\mu T)^4\,\mathcal{R}_a(T)$")
    b.legend(loc="lower left", frameon=False, handlelength=2.6, fontsize=9)
    b.set_title(r"Two pions separated by $1/\mu$", loc="left", weight="bold", fontsize=11)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(which="major", length=3)
        ax.tick_params(which="minor", length=0)
        ax.grid(axis="y", color="#dce4e6", lw=.6)
    fig.savefig(Path(__file__).with_name("thresholds.png"), dpi=190)


if __name__ == "__main__":
    main()
