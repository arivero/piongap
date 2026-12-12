"""The fixed-geometry calculation and a separate conditional limit."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from shear import fraction


def main():
    ink, sea, clay, violet = "#162c39", "#006e70", "#b7471c", "#5348a0"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "axes.edgecolor": ink, "xtick.color": ink, "ytick.color": ink})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained",
                              gridspec_kw={"wspace": 0.06}, sharey=True)
    h = np.linspace(0, 1, 240)
    p = 9/17
    a.fill_between(h, p, 1, color="#f0f3f5")
    a.plot(h, fraction(h), lw=2.4, color=sea)
    a.text(.23, .79, "Independent glue   8/17", color=ink, fontsize=10)
    a.text(.03, p-.092, "Quark limit   9/17", color=sea, weight="bold")
    a.text(.03, .065, r"First $R\to0$, then $h\to 0$", color=ink, fontsize=9)
    a.set(xlim=(0, 1), ylim=(0, 1.04), xlabel=r"Pair size / time separation   $h=s/R$",
          ylabel="Squared overlap with total shear")
    a.set_title("Fixed geometry in the UV limit", loc="left", weight="bold", fontsize=11)
    k = np.linspace(1, 8, 200)
    q = 9/(9+8*k**(-136/63))
    b.plot(k, q, lw=2.3, color=violet)
    b.scatter([1], [p], s=33, color="white", edgecolor=violet, zorder=3)
    b.text(3, .816, "Conditional mixing", weight="bold", color=violet)
    b.text(3, .725, r"$s\Lambda=(R\Lambda)^\kappa$,  $\kappa>1$", color=ink)
    b.text(1.3, .065, "Requires control as the two pions coalesce", color=ink, fontsize=9)
    b.set(xlim=(1, 8), xlabel=r"Ratio of ultraviolet logarithms   $\kappa$")
    b.set_title("Two scales in the same limit", loc="left", weight="bold", fontsize=11)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.axhline(p, color=clay, ls="--", lw=.9)
        ax.tick_params(which="major", length=3)
        ax.grid(axis="y", color="#dce4e6", lw=.6)
    fig.savefig(Path(__file__).with_name("shear.png"), dpi=190)


if __name__ == "__main__":
    main()
