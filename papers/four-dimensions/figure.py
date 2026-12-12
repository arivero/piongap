"""Two distinct ways that a fourth spacetime direction changes the tests."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from binding import heat_radius
from spacing import continuum, lattice, measured


def main():
    ink, sea, clay, violet = "#162c39", "#006e70", "#b7471c", "#5348a0"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "axes.edgecolor": ink, "xtick.color": ink, "ytick.color": ink})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained",
                              gridspec_kw={"wspace": 0.1})
    n = np.array([1, 2, 4, 8, 12, 16, 24, 32, 48, 64])
    for mass, colour, marker in [(0, clay, "o"), (.1, sea, "s"), (1, violet, "^")]:
        values = [measured(*lattice(k, mass, 72)[:4]) for k in n]
        a.loglog(n, values, lw=1.5, color=colour, marker=marker, markersize=4.5,
                 label=rf"$mr={mass:g}$")
        if mass:
            a.hlines(continuum(mass), 11, 72, lw=1.1, color=colour, ls=":")
    a.loglog(n[3:], 9 / (64.*n[3:]**3), color=ink, ls=(0, (2, 2)), lw=1.3)
    a.text(18, 8e-5, r"$9/(64 n^3)$", color=clay, fontsize=9)
    a.set_xticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
    a.set(xlim=(.86, 74), ylim=(2e-7, 1.7e-2), xlabel=r"Steps per fixed leg  $n=r/a$",
          ylabel=r"Normalized orientation  $R_5$")
    a.set_title("Free Wilson fields in 3 + 1", loc="left", weight="bold", fontsize=11)
    a.legend(frameon=False, loc="lower left", fontsize=9, handlelength=2)
    eta = np.geomspace(.04, 1., 90)
    radius = np.array([heat_radius(x) for x in eta])
    threshold = .26574534001176
    b.axhline(1, color=ink, ls="--", lw=1)
    b.axvline(threshold, color=ink, lw=.9, ls=":")
    b.fill_between(eta, 1, radius, where=radius>=1, color="#e2f3ef", interpolate=True)
    b.plot(eta, radius, color=sea, lw=2.2)
    b.scatter([threshold], [1.], s=34, color=ink, zorder=3)
    b.text(.178, 1.77, "Bound pair", color=sea, ha="center", weight="bold")
    b.text(.53, .84, "No binding", color=ink, ha="center", weight="bold")
    b.text(threshold+.028, 1.05, r"$0.26574534\ldots$", fontsize=9)
    b.set(xlim=(0., 1.), ylim=(.54, 2.04), xlabel=r"Interplane hopping  $|t_\perp/t|$",
          ylabel="Largest threshold eigenvalue")
    b.set_title("Two-colour electric model", loc="left", weight="bold", fontsize=11)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(which="major", length=3)
        ax.tick_params(which="minor", length=0, labelbottom=False)
        ax.grid(axis="y", color="#dce4e6", lw=.6)
    fig.savefig(Path(__file__).with_name("dimension.png"), dpi=190)


if __name__ == "__main__":
    main()
