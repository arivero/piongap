"""Independent pion and diquark Wick contractions on the original complex basis.

The short test uses a Haar field and a fixed gauge transformation.
With --library, it also checks the first stored field of all 12 chains.
"""

import argparse
from itertools import permutations
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from pairs import MASS, Solver, data_sources, spin_basis, wilson


def sources():
    """Antisymmetric matrices on (u,d,ubar,dbar), without flavour rotations."""
    a, g5, _ = spin_basis()
    f = a @ g5
    assert np.all(f == f.T) and np.all(f @ f == np.eye(8))
    pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
             np.diag([1, -1])]
    result = np.zeros((5, 32, 32), dtype=complex)
    for i, sigma in enumerate(pauli):
        result[i, 16:, :16] = 1j * np.kron(sigma, g5)
    result[3, :8, 8:16] = 1j*f
    result[3, 16:24, 24:] = 1j*f
    result[4, :8, 8:16] = f
    result[4, 16:24, 24:] = -f
    return (result - result.transpose(0, 2, 1))/np.sqrt(2)


def contractions(g, labels):
    """Use fermion covariance and sum all cycles on ordered insertion slots."""
    v = sources()
    cov = np.zeros((4, 4, 32, 32), dtype=complex)
    for i, x in enumerate(labels):
        for j, y in enumerate(labels):
            both = np.kron(np.eye(2), g[x, :, y, :])
            cov[i, j, :16, 16:] = both
            cov[j, i, 16:, :16] = -both.T
    a = cov[:, :, None] @ v
    for i in range(4):
        assert np.max(abs(a[i, i].trace(axis1=1, axis2=2))) < 1e-12
    c2 = -0.5 * np.einsum("ijaxy,jibyx->ijab", a, a)
    c4 = np.empty((5, 5), complex)
    for first in range(5):
        for second in range(5):
            idx = [first, first, second, second]
            value = (c2[0, 1, first, first] * c2[2, 3, second, second]
                     + c2[0, 2, first, second] * c2[1, 3, first, second]
                     + c2[0, 3, first, second] * c2[1, 2, first, second])
            for i, j, k in permutations((1, 2, 3)):
                value -= 0.5*np.trace(a[0, i, idx[i]] @ a[i, j, idx[j]]
                                      @ a[j, k, idx[k]] @ a[k, 0, idx[0]])
            c4[first, second] = value
    return c2, c4


def check(solver, q):
    size = solver.volume
    u = wilson.matrices(q)
    matrix = wilson.dirac(u, solver.forward, solver.period, MASS)
    inv = np.linalg.inv(matrix).reshape(size, 8, size, 8)
    a, _, basis = spin_basis()
    s = inv.transpose(0, 2, 1, 3)
    np.testing.assert_allclose(s, a @ s.transpose(1, 0, 3, 2) @ a, atol=1e-13)
    _, _, real_g, norms = solver.solve(q)
    np.testing.assert_allclose(s, basis @ real_g @ basis.conj().T, atol=1e-13)
    error = np.zeros(2)
    for lag in range(1, solver.period//2+1):
        for axis in (1, 2, 3):
            i = (size-1) if axis == 1 else 3*lag
            j = solver.forward[i, axis]
            k = (i+27*lag) % size
            l = (j+27*lag) % size
            indices = [i, j, k, l]
            actual2, actual4 = contractions(inv, indices)
            expected2 = norms[np.ix_(indices, indices)][:, :, None, None] * np.eye(5)
            error[0] = max(error[0], np.max(abs(actual2-expected2)))

            def loop(x, y, z, w):
                h = lambda a, b: real_g[a, b] * solver.g5
                return np.trace(h(x, y) @ h(y, z) @ h(z, w) @ h(w, x))

            direct = norms[i, j]*norms[k, l]
            alternate = loop(i, k, j, l)
            off = direct - loop(i, j, k, l) - loop(i, j, l, k) + alternate
            traceless = norms[i, k]*norms[j, l] + norms[i, l]*norms[j, k] - 2*alternate
            expected4 = off + np.eye(5)*traceless
            error[1] = max(error[1], np.max(abs(actual4-expected4)))
            np.testing.assert_allclose(actual4, expected4, atol=1e-15, rtol=1e-10)
    assert np.max(error) < 1e-13
    return error, solver.pairs(real_g, norms)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        solver = Solver(6)
        rng = np.random.default_rng(51511)
        q = wilson.haar(rng, (solver.volume, 4))
        error, initial = check(solver, q)
        rotation = wilson.matrices(wilson.haar(rng, (solver.volume,)))
        links = rotation[:, None] @ wilson.matrices(q) @ wilson.dagger(rotation[solver.forward])
        field = np.stack([links[..., 0, 0].real, -links[..., 0, 1].imag,
                          links[..., 1, 0].real, -links[..., 0, 0].imag], axis=-1)
        err, transformed = check(solver, field)
        np.testing.assert_allclose(transformed, initial, atol=1e-15, rtol=1e-11)
        print("Haar and gauge-transformed field", np.maximum(error, err))
        if args.library:
            errors = []
            for name in data_sources():
                solver = Solver(int(name[3]))
                q = next(solver.links(args.library, name, 1))
                errors.append(check(solver, q)[0])
            print("Maximum errors on first archived fields", np.max(errors, axis=0))


if __name__ == "__main__":
    main()
