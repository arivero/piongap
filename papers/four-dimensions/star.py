"""Same Wilson star and same mass term, varying only the third spin hop.

Rank is certified by reduction modulo 65537, with rational inputs.
Reuses the sparse bracket implementation of papers/pion-algebra.
"""

from fractions import Fraction
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pion-algebra"))
import check_algebra as alg  # noqa: E402


def system(eta):
    # First two axes are symmetric. Only the last one is antisymmetric.
    beta = np.kron(alg.X, np.eye(4, dtype=np.int64))
    h = np.kron(3*np.eye(4, dtype=np.int64), beta)
    for j, axis in enumerate((alg.X, alg.Z, alg.Y), 1):
        alpha = np.kron(alg.Y, np.kron(alg.ID, axis))
        factor = eta if j == 3 else Fraction(1)
        scale = factor.numerator*pow(factor.denominator, -1, alg.PRIME) % alg.PRIME
        spin = (scale * alg.I * alpha) % alg.PRIME
        e = alg.matrix_unit(4, 0, j)
        h -= np.kron(e + e.T, beta) + np.kron(e - e.T, spin)
    h %= alg.PRIME
    j0 = np.kron(alg.Z, np.kron(alg.I * alg.Y % alg.PRIME, alg.ID))
    j = np.kron(np.eye(4, dtype=np.int64), j0)
    sources = []
    for site in range(4):
        for f in alg.traceless(2):
            pion = np.kron(alg.matrix_unit(4, site, site),
                           np.kron(alg.Z, np.kron(f, alg.ID)))
            sources.extend((pion % alg.PRIME, (h @ pion - pion @ h) % alg.PRIME))
    return h, j, sources


def main():
    for eta in [Fraction(0), Fraction(1, 1000), Fraction(1, 4), Fraction(1)]:
        h, j, sources = system(eta)
        protected = all(not np.any((x @ j + j @ x.T) % alg.PRIME) for x in [h]+sources)
        assert protected == (eta == 0)
        if eta == 1:
            assert np.array_equal(h, alg.star(3, 2)[0])
        rank = alg.lie_rank(sources)
        expected = 528 if protected else 1023
        assert rank == expected
        print(f"eta = {str(eta):>6}   size 32   rank {rank}", flush=True)


if __name__ == "__main__":
    main()
