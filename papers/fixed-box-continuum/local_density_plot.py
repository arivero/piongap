"""Position of an equal-width density probe for two massless charge bands."""
from math import acos, pi, sqrt
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from local_density_exact import coverage_blocks

def constants():
    u2 = (1+sqrt(3))/4
    u3 = brentq(lambda u: 32*u**4-16*u**3+18*u**2-u-3, .44, .45)
    return {j: (acos(sqrt(u))/pi, u**j) for j, u in [(2, u2), (3, u3)]}


def main():
    fig, axes = plt.subplots(1, 2, figsize=(9., 3.38), layout='constrained')
    halfwidth = .05
    x = np.linspace(halfwidth, .5, 151)
    colors = ['#006868', '#a5411d', '#393084']
    for j, ax in zip((2, 3), axes):
        pos, cj = constants()[j]
        print("J, limiting position and coefficient:", j, pos, cj)
        data = np.array([list(map(float, coverage_blocks(pi*t, pi*halfwidth, j, dps=36)))
                         for t in x])
        beta = data.min(axis=1)
        print("grid maximum at centre/L, value:", x[beta.argmax()], beta.max())
        for h in range(j):
            ax.semilogy(x, data[:, h], ls='--', lw=1.5, color=colors[h],
                        label=f'{h+1} quantum' if not h else f'{h+1} quanta')
            ax.semilogy(x, np.where(data[:, h] == beta, beta, np.nan),
                        lw=3, color=colors[h])
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='y', color='#d7dfe3', lw=.6)
        ax.tick_params(length=0, pad=5)
        ax.set_title(f'Charge grades 1 to {j}', loc='left', fontsize=11, fontweight='bold')
        ax.set_xlabel('Interval midpoint / box length')
        ax.set_xticks([.05, .15, .25, .35, .45, .5])
        ax.set_xlim(.045,.509)
        ax.set_ylim([1e-9, .005] if j==2 else [1e-13,.00045])
        ax.legend(loc='lower left', ncols=j, frameon=False, handlelength=1.6, fontsize=8,
                  columnspacing=1.1)
    axes[0].set_ylabel('Smallest squared projection')
    fig.savefig(Path(__file__).with_name('local-density.png'), dpi=200)


if __name__ == '__main__':
    main()
