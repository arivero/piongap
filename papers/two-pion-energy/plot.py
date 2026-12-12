"""Plot the exact single-bond crossing and leading SU(2) finite-size shift."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from relative import coefficient, infinite_green


def critical(u):
    def criterion(delta):
        d = 1 + delta / 4
        x = 16*u**2 / (np.hypot(d, 4*u) + d)
        return 4*delta*(delta + 4) - x*(3*delta**2 - 24*delta + 16)
    return brentq(criterion, 0, 2/3)


def main():
    ink, sea, clay, violet = "#162c39", "#006e70", "#b7471c", "#5348a0"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "axes.edgecolor": ink, "xtick.color": ink, "ytick.color": ink})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.95), layout="constrained",
                              gridspec_kw={"wspace": 0.09})
    u = np.linspace(0, .35, 241)
    y = np.array([critical(t) for t in u])
    a.fill_between(u, 0, y, color="#fbe8dc")
    a.fill_between(u, y, .42, color="#dcf1ef")
    a.plot(u, y, color=ink, lw=2)
    a.plot(u, 8*u*u, color=ink, lw=1.2, ls=(0, (3, 3)))
    a.text(.045, .302, "Repulsion", color=sea, weight="bold")
    a.text(.222, .056, "Attraction", color=clay, weight="bold")
    a.text(.155, .36, r"$8(t/F)^2$", fontsize=10)
    a.text(.243, .19, "Exact crossing", rotation=24, fontsize=9)
    a.set(xlim=(0, .35), ylim=(0, .42), xlabel=r"Hopping  $|t|/F$",
          ylabel=r"Central electric cost  $\Delta/F$")
    a.set_title("One bond at fixed occupation", loc="left", weight="bold", fontsize=11)
    side = np.array([4, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64])
    for d, col, mark in [(1, sea, "o"), (2, violet, "s"), (3, clay, "^")]:
        values = [-coefficient(int(n), d, -2) for n in side]
        b.loglog(side, values, color=col, marker=mark, ms=4, lw=1.7)
        if d < 3:
            z = 2*d
            binding = brentq(lambda q: infinite_green(d, q) - 3/(z+q) + 2/(2*z+q),
                             1e-4, 2)
            b.hlines(binding, 4, 64, color=col, ls=":", lw=1, zorder=-1)
            b.text(21, 1.25*binding, f"{d}D   {binding:.5f}", color=col, weight="bold",
                   fontsize=9)
    b.text(15, .0046, r"3D   falls as $L^{-3}$", color=clay, weight="bold", fontsize=9)
    b.set(xlim=(3.6, 73), ylim=(2e-5, .99), xlabel=r"Periodic side  $L$ (sites)",
          ylabel=r"Leading binding  $-\delta E/(2J)$")
    b.set_xticks([4, 8, 16, 32, 64], ["4", "8", "16", "32", "64"])
    b.tick_params(which="minor", length=0, labelbottom=False)
    b.grid(axis="y", color="#dce4e6", lw=.6)
    b.set_title("Two colours at weak hopping", loc="left", weight="bold", fontsize=11)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(which="major", length=3)
    fig.savefig(Path(__file__).with_name("crossing-and-binding.png"), dpi=190)


if __name__ == "__main__":
    main()
