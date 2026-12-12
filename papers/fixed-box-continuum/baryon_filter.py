"""One-time, finite-range colour determinant on the massless free sea.

No diagonalization. Compare the direct site operator with the two
alias sums on small meshes. Use convolutions for much larger meshes.
"""
from pathlib import Path
from math import pi, sqrt
from itertools import product

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import eval_chebyt
from scipy.signal import fftconvolve

BASE = Path(__file__).parent
RHO = 3+sqrt(8.)
C2 = 6*sqrt(2)/pi**2


def weights(n, degree, level=0):
    """The desired grade is 3/2 + level, with level=0 or 1."""
    if n < 8 or n % 2 or level not in (0, 1) or degree < 0:
        raise ValueError("use even n >= 8, nonnegative degree, level 0 or 1")
    h = n//2
    z = 2*np.cos(pi*(np.arange(h)+.5)/(n+1))
    den = eval_chebyt(degree, 3.)
    u = (eval_chebyt(degree, 1+z)/den)**2
    v = (eval_chebyt(degree, 1-z)/den)**2
    pair = fftconvolve(v, v)
    # s_i - s_j - s_k = 3/2 + level, so i=j+k+2+level, zero-based.
    two = 3*np.dot(u[2+level:], pair[:h-2-level])
    # s_i+s_j+s_k = n+1 - (3/2 + level).
    three = np.dot(v, pair[n-2-level-np.arange(h)])
    target = u[0]**3 if level == 0 else 3*u[0]**2*u[1]
    return np.array([target, two, three])


def stencil(degree):
    """p(k)=sum_l a_l exp(ikl). Return a_l for -degree <= l <= degree."""
    m = 2*degree+1
    k = 2*pi*np.arange(m)/m
    values = eval_chebyt(degree, 1+2*np.sin(k))/eval_chebyt(degree, 3.)
    return np.arange(-degree, degree+1), np.fft.fftshift(np.fft.fft(values)/m)


def site_check(n, degree, level):
    m = n+1
    x = np.arange(2*m)
    r = 1.5+level
    s = np.arange(n//2)+.5
    k = pi*(.5-s/m)
    # Odd extension of the physical sine orbitals at both walls.
    offsets, a = stencil(degree)
    site = np.zeros((2*m, len(s)), complex)
    for l, w in zip(offsets, a):
        site += w*np.sin(np.outer(x+l, k))*sqrt(2/m)
    legs = 1j*sqrt(2*m)*np.exp(-.5j*pi*x[:, None])*site
    y = np.einsum('x,xi,xj,xk->ijk', np.exp(1j*pi*r*x/m)/(2*m), legs, legs, legs)
    total = s[:, None, None]+s[None, :, None]+s[None, None, :]
    pieces = np.array([np.sum(abs(y[mask])**2) for mask in
                       [total == r, (total != r) & (total != m-r), total == m-r]])
    np.testing.assert_allclose(pieces, weights(n, degree, level), atol=2e-12, rtol=2e-11)


def scaling(degree):
    """Continuum integral for the two-reflection sum divided by M^2.

    Tensor Gauss integration on 0<b,0<c,b+c<1/2. At large degree the
    normalization is divided out before integration.
    """
    from scipy.special import roots_legendre
    nodes, w = roots_legendre(max(100, 8*degree))
    a = (nodes[:, None]+1)/4
    b = a*(nodes[None, :]+1)/2
    den = eval_chebyt(degree, 3.)
    u = (eval_chebyt(degree, 1+2*np.cos(pi*a))/den)**2
    v1 = eval_chebyt(degree, 1-2*np.cos(pi*b))**2
    v2 = eval_chebyt(degree, 1-2*np.cos(pi*(a-b)))**2
    integral = np.sum(w[:, None]*w[None, :]*a*u*v1*v2)/8
    return 3*integral*degree*(RHO**degree/den)**4


def figure():
    fig, (a, b) = plt.subplots(1, 2, figsize=(9., 3.45), layout='constrained')
    sizes = 2**np.arange(4, 19)
    for ax in (a, b):
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(length=0, pad=5)
        ax.grid(axis='y', color='#d7dfe3', lw=.6)
    for d, color in zip([0, 1, 2, 3, 4], ['#899197','#923328','#bf661f','#126969','#273766']):
        values = np.array([weights(int(n), d) for n in sizes])
        a.semilogx(sizes, values[:, 0]/values.sum(axis=1), '.-', color=color,
                   base=2, label=f'{d}')
    a.set(xlabel='Sites', ylabel='Fraction on the lowest triple',
          xticks=2**np.arange(4, 19, 3), yticks=np.arange(0, 1.1, .2), ylim=(-.035, 1.055))
    for d, color in enumerate(['#62696e','#923328','#bf661f','#126969','#273766']):
        x, y = [(0, 0.06), (0, .94), (4, .79), (9, .84), (13, .90)][d]
        a.text(sizes[x], y, f'$D={d}$', color=color, fontsize=9, ha='center')
    a.set_title('Each fixed filter loses the pole', loc='left', fontsize=11, fontweight='bold')
    degrees = np.arange(1, 24)
    curve = np.array([scaling(int(d)) for d in degrees])
    b.plot(degrees, curve, 'o-', color='#126969', markersize=4, label='Continuum integral')
    b.axhline(C2, color='#923328', ls='--', label=r'$6\sqrt{2}/\pi^2$')
    b.set(xlabel='Filter degree $D$', ylabel=r'$D\rho^{4D}$ times two-reflection weight / $M^2$',
          xticks=[1, 5, 10, 15, 20], ylim=(.847, .98))
    b.legend(fontsize=9, frameon=False, loc='upper right')
    b.set_title('Leakage coefficient at large $M$', loc='left', fontsize=11, fontweight='bold')
    fig.savefig(BASE/'baryon-filter.png', dpi=200)


if __name__ == '__main__':
    for args in product((8, 10, 16, 24), range(6), (0, 1)):
        site_check(*args)
    print("sites degree target two three fraction")
    for n in (64, 1024, 16384, 262144):
        for d in (0, 1, 2, 3, 4):
            w = weights(n, d)
            print(n, d, *[f"{a:.9g}" for a in w], f"{w[0]/w.sum():.9g}")
    print("asymptote", C2)
    for d in (1, 2, 4, 8, 16, 32, 64):
        print(d, scaling(d))
    figure()
