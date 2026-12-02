"""One-loop timelike electron polarization and its low-energy Taylor approximations."""
from pathlib import Path
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import beta


def below_threshold(z):
    """Subtracted polarization divided by alpha, 0 <= s/(4m^2) < 1."""
    value, _ = quad(lambda x: -x*(1-x)*math.log1p(-4*z*x*(1-x)), 0, 1)
    return 2*value/math.pi


def taylor(z, order):
    return sum((2/math.pi)*beta(n+2, n+2)*(4*z)**n/n for n in range(1, order+1))


def absorptive(z):
    result = np.zeros_like(z)
    above = z > 1
    result[above] = (1 + 1/(2*z[above]))*np.sqrt(1 - 1/z[above])/3
    return result


if __name__ == "__main__":
    z = np.linspace(0, 0.999, 220)
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.2), constrained_layout=True)
    ax, cut = axes
    ax.plot(z, [below_threshold(x) for x in z], color="black", label="one-loop integral", lw=2)
    for n, shade in [(1, "#377b9d"), (4, "#c56831"), (16, "#4c8066")]:
        ax.plot(z, taylor(z, n), label=f"through order {n}", color=shade)
    ax.set(ylabel=r"$\mathrm{Re}\,\widehat\Pi(s)/\alpha$", title="Below pair production")
    ax.legend(frameon=False, fontsize=8)
    zcut = np.linspace(0., 2., 401)
    cut.plot(zcut, absorptive(zcut), color="#8f4429", lw=2)
    cut.axvline(1, ls=":", lw=1, color="0.35")
    cut.set(ylabel=r"$\mathrm{Im}\,\widehat\Pi(s+i0)/\alpha$", title="Electron–positron cut")
    for a in axes:
        a.set_xlabel(r"$s/(4m_e^2)$")
        a.set_ylim(bottom=0)
    fig.savefig(Path(__file__).with_name("electron-threshold.png"), dpi=200)
