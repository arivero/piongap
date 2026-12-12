"""Exact lower ranks for the one-particle Lie algebras on Wilson stars.

Use the actual pion densities and their first commutators with the
one-body Hamiltonian.  A star has no loop, so its links can be gauged to
the identity.  A nonzero minor modulo p proves a complex lower bound.
This tests the local spin-flavour argument, not the gauge Hilbert space.
"""

from collections import deque
from itertools import product

import numpy as np


PRIME = 65537
I = 256  # i in F_65537
assert (I * I + 1) % PRIME == 0

X = np.array([[0, 1], [1, 0]], dtype=np.int64)
Y = np.array([[0, -I], [I, 0]], dtype=np.int64)
Z = np.diag([1, -1])
ID = np.eye(2, dtype=np.int64)


def matrix_unit(n, a, b):
    entry = np.zeros((n, n), dtype=np.int64)
    entry[a, b] = 1
    return entry


def traceless(flavours):
    for i, j in product(range(flavours), repeat=2):
        if i != j:
            yield matrix_unit(flavours, i, j)
    for i in range(flavours - 1):
        yield (matrix_unit(flavours, i, i)
               - matrix_unit(flavours, i + 1, i + 1))


def star(dimension, flavours, split=False, singlet=False):
    """One edge per axis at site zero. Spin ordering is rho, flavour, spin."""
    axes = [np.array([[-1]])] if dimension == 1 else [X, Z, Y][:dimension]
    spin = np.eye(len(axes[0]), dtype=np.int64)
    flavour = np.eye(flavours, dtype=np.int64)
    mass = 3 * flavour
    if split:
        mass[0, 0] += 1
        mass[1, 1] -= 1
    beta = np.kron(X, np.kron(flavour, spin))
    sites = dimension + 1
    h = np.kron(np.eye(sites, dtype=np.int64), np.kron(X, np.kron(mass, spin)))
    for j, axis in enumerate(axes, 1):
        alpha = np.kron(Y, np.kron(flavour, axis))
        edge = matrix_unit(sites, 0, j)
        h -= np.kron(edge, beta + I * alpha)
        h -= np.kron(edge.T, beta - I * alpha)
    h %= PRIME
    sources = []
    for site in range(sites):
        for generator in list(traceless(flavours)) + ([flavour] if singlet else []):
            pion = np.kron(matrix_unit(sites, site, site),
                           np.kron(Z, np.kron(generator, spin)))
            sources.extend((pion % PRIME, (h @ pion - pion @ h) % PRIME))
    return h, sources


def sparse(a):
    rows, cols = np.nonzero(a)
    return {(int(i), int(j)): int(a[i, j]) for i, j in zip(rows, cols)}


def left_right(a, size):
    rows = [[] for _ in range(size)]
    cols = [[] for _ in range(size)]
    for (i, j), val in a.items():
        rows[i].append((j, val))
        cols[j].append((i, val))
    return rows, cols


def bracket(action, a):
    """Sparse [generator, a]."""
    rows, cols = action
    out = {}
    for (i, j), val in a.items():
        for k, x in cols[i]:
            out[k, j] = out.get((k, j), 0) + val * x
        for k, x in rows[j]:
            out[i, k] = out.get((i, k), 0) - val * x
    return {entry: val % PRIME for entry, val in out.items() if val % PRIME}


def lie_rank(generators):
    size = len(generators[0])
    basis = {}
    work = deque()

    def insert(vector):
        while vector:
            pivot = min(vector)
            val = vector[pivot]
            if pivot not in basis:
                factor = pow(val, -1, PRIME)
                reduced = {key: (x * factor) % PRIME for key, x in vector.items()}
                basis[pivot] = reduced
                work.append(reduced)
                return
            for key, coeff in basis[pivot].items():
                x = (vector.get(key, 0) - val * coeff) % PRIME
                if x:
                    vector[key] = x
                else:
                    vector.pop(key, None)

    for matrix in generators:
        insert(sparse(matrix))
    actions = [left_right(vector, size) for vector in work]
    while work and len(basis) < size**2 - 1:
        vector = work.popleft()
        for action in actions:
            insert(bracket(action, vector))
    return len(basis)


def main():
    for d, f, split, singlet in [
        (1, 2, False, False), (2, 2, False, False), (3, 2, False, False),
        (1, 2, True, False), (2, 2, True, False),
        (1, 2, False, True), (2, 2, False, True),
        (1, 3, False, False), (2, 3, False, False),
    ]:
        h, generators = star(d, f, split, singlet)
        n = len(h)
        protected = f == 2 and d < 3 and not (split or singlet)
        if protected:
            spin = np.eye(1 if d == 1 else 2, dtype=np.int64)
            j = np.kron(np.eye(d + 1, dtype=np.int64),
                        np.kron(Z, np.kron(I * Y % PRIME, spin)))
            assert all(not np.any((a @ j + j @ a.T) % PRIME)
                       for a in [h] + generators)
        rank = lie_rank(generators)
        expected = n * (n + 1) // 2 if protected else n**2 - 1
        print(f"d={d} f={f} split={int(split)} singlet={int(singlet)} "
              f"size={n} rank={rank} expected={expected}", flush=True)
        assert rank == expected


if __name__ == "__main__":
    main()
