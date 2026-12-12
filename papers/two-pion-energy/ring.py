"""Rigorous lowest-energy intervals on periodic U(1) rings.

The floating eigenvector and resolvent solve are guesses only. Integers
check a positive-vector lower bound and a Rayleigh upper bound. An
operator inequality includes every omitted electric flux. Energies have
the fixed sector rest mass subtracted, F=1. Use Python 3, SciPy, NumPy.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import cos, pi

import numpy as np
from scipy import sparse
from scipy.sparse import linalg


def gauss_basis(length, p, bound):
    masks = [sum(1 << x for x in occ) for occ in combinations(range(length), p)]
    return list(product(masks, masks, range(-bound, bound + 1)))


def diagonal(state, length):
    """Integer electric energy from Gauss's law with seam flux ell."""
    q, anti, ell = state
    energy, flux = 0, ell
    for x in range(length):
        flux += ((q >> x) & 1) - ((anti >> x) & 1)
        energy += flux**2
    assert flux == ell
    return energy


def moves(state, length):
    # Both species wrap with fermion sign (-1)^(p-1). The basis phase
    # (-1)^((p-1)*ell) cancels it for either flux direction.
    for species, charge in enumerate((1, -1)):
        mask = state[species]
        for x in range(length):
            if not (mask >> x) & 1:
                continue
            for sign in (-1, 1):
                y = (x + sign) % length
                if (mask >> y) & 1:
                    continue
                dest = list(state)
                dest[species] ^= (1 << x) | (1 << y)
                if abs(x - y) != 1:
                    dest[2] -= sign * charge
                yield tuple(dest)


def vector_guess(h):
    """Find a positive approximate lowest vector even at tiny tail weights."""
    dim = h.shape[0]
    energy = linalg.eigsh(h, k=1, which="SA", v0=np.ones(dim),
                          return_eigenvectors=False, tol=1e-13)[0]
    shift = energy - 1e-11
    v = linalg.spsolve((h - shift * sparse.eye(dim)).tocsc(), np.ones(dim))
    assert np.all(v > 0) and np.isfinite(v).all()
    # One common power-of-two denominator, no rational approximation error.
    return [int(x * 2.0**100) for x in v]


def enclose(length, p, t, bound=2):
    assert length >= 4 and length % 2 == 0 and p in (1, 2)
    assert bound >= 1 and isinstance(t, F) and 0 < 4*p*t < F(1, 2)
    states = gauss_basis(length, p, bound)
    indices = {s: i for i, s in enumerate(states)}
    energies = [diagonal(s, length) for s in states]
    rows = [[indices[y] for y in moves(s, length) if y in indices] for s in states]
    assert sum(e == 0 for e in energies) == len(list(combinations(range(length), p)))
    assert all(len(js) <= 4*p and all(i in rows[j] for j in js)
               for i, js in enumerate(rows))
    adjacency = sparse.csr_matrix(([1.0] * sum(map(len, rows)),
                                   ([i for i, js in enumerate(rows) for _ in js],
                                    [j for js in rows for j in js])),
                                  shape=(len(rows), len(rows)))
    h = sparse.diags(energies, format="csr") - float(t) * adjacency
    # Outside the seam cut QHQ >= (bound+1)^2 - 4 p t. At most two
    # outward jumps per row or column connect the two blocks.
    penalty = 4*t*t / ((bound+1)**2 - 4*p*t)
    boundary = [abs(ell) == bound for _, _, ell in states]
    low_guess = vector_guess(h - sparse.diags(np.array(boundary) * float(penalty)))
    high_guess = vector_guess(h)

    def action(i, v):
        return energies[i]*v[i] - t*sum(v[j] for j in rows[i])

    assert min(low_guess) > 0 and max(high_guess) > 0
    low = min(action(i, low_guess)/low_guess[i] - penalty*boundary[i]
              for i in range(len(rows)))
    high = (sum(x * action(i, high_guess) for i, x in enumerate(high_guess))
            / sum(x*x for x in high_guess))
    assert low <= high < 0
    return low, high


def decimal_outward(interval, digits=10):
    factor = 10**digits
    low, high = interval
    a = (low * factor).__floor__()
    b = (high * factor).__ceil__()
    return (f"[{a//factor}.{a%factor:0{digits}d}, "
            f"{b//factor}.{b%factor:0{digits}d}]")


def main():
    for length in (4, 6, 8):
        for t in (F(1, 100), F(1, 20)):
            e1, e2 = (enclose(length, p, t) for p in (1, 2))
            shift = e2[0] - 2*e1[1], e2[1] - 2*e1[0]
            assert shift[0] > 0 and shift[1] - shift[0] < F(1, 10**8)
            # This last comparison uses a floating cosine for illustration.
            leading = 4*float(t)**2 * (2 - 2*cos(pi/(length - 1)))
            print(f"L={length} t={str(t):>5}   shift {decimal_outward(shift)}"
                  f"   leading {leading:.12g}   ratio {float(sum(shift)/2)/leading:.7f}",
                  flush=True)


if __name__ == "__main__":
    main()
