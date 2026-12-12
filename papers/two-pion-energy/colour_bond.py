"""Independent colour Gauss-law check of the exchange and source matrices.

On an open single link, gauge-fix to one, impose a global singlet and
use the left Casimir as the exact electric operator. Work in the extreme
flavour sector of p quarks u and p antiquarks d. No group quadrature.
"""

from itertools import combinations, product
from math import comb, sqrt

import numpy as np
from scipy import sparse


def apply(state, ops):
    """Apply creation (+1) and annihilation (-1), in action order."""
    sign = 1
    for bit, kind in ops:
        if bool(state & (1 << bit)) == (kind == 1):
            return state, 0
        if (state & ((1 << bit) - 1)).bit_count() % 2:
            sign *= -1
        state ^= 1 << bit
    return state, sign


class Bond:
    def __init__(self, c, pairs):
        self.c, self.p = c, pairs
        masks = [sum(1 << x for x in occ) for occ in combinations(range(2*c), pairs)]
        self.basis = [x | y << (2*c) for x, y in product(masks, repeat=2)]
        self.index = {state: n for n, state in enumerate(self.basis)}

    def generator(self, terms):
        out = sparse.dok_matrix((len(self.basis),)*2, dtype=float)
        for i, mask in enumerate(self.basis):
            for coeff, dest, src in terms:
                new, sign = apply(mask, [(src, -1), (dest, 1)])
                if sign:
                    out[self.index[new], i] += sign * coeff
        return out.tocsr()

    def casimir(self, sites, unitary):
        c = self.c
        total = trace = sparse.csr_matrix((len(self.basis),)*2)
        for a, b in product(range(c), repeat=2):
            # Fundamental and negative transpose on the antifundamental.
            op = self.generator([term for x in sites for term in [
                (1, c*x + a, c*x + b), (-1, c*(x+2) + b, c*(x+2) + a)]])
            total = total + op @ op.T
            if a == b:
                trace = trace + op
        if unitary:
            return total / c
        return (total - trace @ trace / c) / (c - 1/c)

    def hopping(self):
        return self.generator([(-1, n*self.c+a, (n ^ 1)*self.c+a)
                               for n in range(4) for a in range(self.c)])

    def trial(self, left):
        result = np.zeros(len(self.index))
        for l, r in product(combinations(range(self.c), left),
                            combinations(range(self.c), self.p - left)):
            state = 0
            phase = 1
            for i in list(l) + [self.c + a for a in r]:
                state, sign = apply(state, [(2*self.c+i, 1), (i, 1)])
                phase *= sign
            result[self.index[state]] = phase
        assert np.dot(result, result) == comb(self.c, left)*comb(self.c, self.p-left)
        return result / np.linalg.norm(result)

    def test(self, unitary=False):
        c, p = self.c, self.p
        occ = list(range(max(0, p-c), min(c, p)+1))
        v = np.column_stack([self.trial(j) for j in occ])
        electric = self.casimir([0], unitary).toarray()
        gauss = self.casimir([0, 1], unitary).toarray()
        h = self.hopping().toarray()
        # The null space of the sum is exactly global singlet and zero flux.
        vals, vecs = np.linalg.eigh(gauss + electric)
        zero = vecs[:, vals < 1e-8]
        extra = 2 if (p == 2 and c == 2 and not unitary) else 0
        assert zero.shape[1] == len(occ) + extra
        np.testing.assert_allclose(zero @ (zero.T @ v), v, atol=1e-12)
        np.testing.assert_allclose(gauss @ h @ v, 0, atol=1e-12)
        np.testing.assert_allclose(electric @ h @ v, h @ v, atol=1e-12)
        np.testing.assert_allclose(zero.T @ h @ v, 0, atol=1e-12)
        spin = np.diag([2*p - 4*i*(p-i)/c for i in occ])
        for k, i in enumerate(occ[:-1]):
            j = p - i
            spin[k, k+1] = spin[k+1, k] = 2/c * sqrt((i+1)*(c-i)*j*(c-j+1))
        np.testing.assert_allclose(v.T @ h @ h @ v, spin, atol=1e-12)
        # Is the pion span itself stable in the larger zero-flux space?
        outside = np.linalg.norm((zero @ zero.T - v @ v.T) @ h @ h @ v, ord=2)
        assert (outside > 1e-8) == bool(extra)
        if extra:
            order = np.eye(len(v))
            pairs = [-order[:, self.index[mask]] for mask in (0b11000011, 0b00111100)]
            all_five = np.column_stack((v[:, ::-1], *pairs))
            exchange = all_five.T @ h @ h @ all_five
            expected = [[4, 2, 0, 2, 2], [2, 2, 2, 2, 2], [0, 2, 4, 2, 2],
                        [2, 2, 2, 4, 0], [2, 2, 2, 0, 4]]
            np.testing.assert_allclose(exchange, expected, atol=1e-12)
            np.testing.assert_allclose(np.linalg.eigvalsh(exchange),
                                       [0, 0, 4, 4, 10], atol=1e-12)
        group = ("U" if unitary else "SU") + f"({c})"
        print(f"{group:5} p={p}  raw={len(v):3}  zero={len(occ)+extra}  "
              f"pionic={len(occ)}  coupling out={outside:.9f}")


if __name__ == "__main__":
    for rank, unitary_group in [(1, True), (2, False), (2, True), (3, False), (4, False)]:
        for pion_number in (1, 2):
            Bond(rank, pion_number).test(unitary_group)
