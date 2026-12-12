"""Scales and two diagnostics for the light open chain. Run after the certificates."""
from json import loads
from math import cos, exp, gamma, pi, sin, sqrt, tan
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from gauss_chain import dimension

HERE = Path(__file__).parent
MASSES = [.1, .05, .025]


def scales():
    p = 2*gamma(.1)/(sqrt(pi)*gamma(.6))*(pi*gamma(5/6)/gamma(1/6))**.6
    ratios = [2*sin(n*pi/10) for n in range(1, 5)]
    print("soliton prefactor", p, "breathers / soliton", ratios)
    print("breathers / first", [r/ratios[0] for r in ratios])
    print("threshold clearance", 2-2*cos(pi/10))
    print("vacuum derivative", .3*tan(pi/10))
    c = exp(np.euler_gamma)/2
    for d in [c, c/(2*pi)]:
        amplitude = 3*d/(2*pi*c)**(1/3)
        cb = p*amplitude**.6
        print("frozen colour", d, "amplitude", amplitude, "CB, C1", cb, cb*ratios[0])
    for m in MASSES:
        m1 = 1.9*m**.6
        print("m/g", m, "planning gL minimum", 8/m1,
              "g width for baryon", 5*pi*ratios[0]/m1)

    for n in (160, 384):
        print(n, "neutral dimension", dimension(n, n//2))
    # Minimum coefficient-envelope momentum over the interior support.
    for n in [6, 8, 10]:
        f = np.array({6: [1], 8: [1, 1], 10: [70, 99, 70]}[n])
        p = np.linalg.norm(np.diff(np.r_[0, f, 0]))/(2*np.linalg.norm(f))
        print("N", n, "a p_lap", p, "minimum", sin(pi/(2*(n//2-1))))


def figure():
    energy = loads((HERE/'results/light-chain.json').read_text())
    profiles = loads((HERE/'results/light-profiles.json').read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.0, 3.32), layout="constrained")
    colors = ['#006b70', '#a94611', '#403b87']
    for ax in (a, b):
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='y', color='#d7dfe3', lw=.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=6)
    for length, color, marker in zip([12, 10, 8], colors, 'os^'):
        sample, = [g for g in energy if g['sites'] == 10 and g['length'] == length]
        assert [p['mass'] for p in sample['results']] == MASSES
        ratios = np.array([p['ratio'] for p in sample['results']])
        a.errorbar(range(3), ratios.mean(axis=1), yerr=np.ptp(ratios, axis=1)/2,
                   lw=2, marker=marker, color=color, label=f'$gL={length}$')
    a.axhline(2*sin(pi/10), color='#485359', linestyle='--', lw=1.3)
    a.text(.03, .629, 'Bulk sine-Gordon limit', color='#485359', fontsize=9)
    a.set(xticks=range(3), xticklabels=MASSES, xlabel='Quark mass $m/g$',
          ylabel=r'Gap ratio $\Delta_0/\Delta_B$', ylim=(.585, 1.2))
    a.set_title('Ten sites at three lengths', loc='left', fontweight='bold', fontsize=11)
    a.legend(frameon=False, loc='upper right', ncols=3, fontsize=9, columnspacing=.9)
    for j, (m, color) in enumerate(zip(MASSES, ['#253955', '#237f99', '#d99932'])):
        sample, = [g for g in profiles if (g['sites'], g['length'], g['mass']) == (10, 12, m)]
        cells = np.array(sample['profiles'][0]['cell'])
        b.bar(np.arange(1, 6)+.25*(j-1), cells.mean(axis=1), width=.235,
              color=color, label=f'$m/g={m}$')
    b.set(xticks=range(1, 6), xlabel='Cell from left to right',
          ylabel='Excess baryon number', ylim=(0, .75))
    b.set_title('Lowest baryon at $gL=12$', loc='left', fontweight='bold', fontsize=11)
    b.legend(frameon=False, loc='upper left', fontsize=9)
    fig.savefig(HERE/'light-comparison.png', dpi=200)


if __name__ == '__main__':
    scales()
    figure()
