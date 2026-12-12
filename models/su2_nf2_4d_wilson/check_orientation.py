"""Check the signed five-point loop in the independent complex Nambu basis."""

from itertools import permutations
import numpy as np
from threadpoolctl import threadpool_limits

from check_pairs import sources
from orientation import oriented
from pairs import MASS, Solver, wilson


def direct(inv, indices):
    """Five distinct components have only length-five Wick cycles."""
    fields = sources()
    blocks = {}
    for i, x in enumerate(indices):
        for j, y in enumerate(indices):
            if i == j:
                continue
            cov = np.zeros((32, 32), complex)
            cov[:16, 16:] = np.kron(np.eye(2), inv[x, :, y, :])
            cov[16:, :16] = -np.kron(np.eye(2), inv[y, :, x, :].T)
            blocks[i, j] = cov @ fields[j]
    return -sum(np.trace(blocks[0, i] @ blocks[i, j] @ blocks[j, k] @
                         blocks[k, l] @ blocks[l, 0])
                for i, j, k, l in permutations(range(1, 5))) / 2


def check(solver, q):
    v = solver.volume
    matrix = wilson.dirac(wilson.matrices(q), solver.forward, solver.period, MASS)
    inv = np.linalg.inv(matrix).reshape(v, 8, v, 8)
    _, _, real_g, _ = solver.solve(q)
    measurements, errors = [], []
    for reflection in (False, True):
        s = oriented(solver, real_g, reflection)
        for i in [0, 3, 83, v-1]:
            points = [i, *solver.forward[i]]
            if reflection:
                points[-1] = solver.backward[i, 3]
            value = direct(inv, points)
            errors.append(abs(value-1j*s[i]))
            assert abs(value - 1j*s[i]) < 1e-19
        measurements.append(np.mean(s))
    print("Maximum complex signed-loop discrepancy", max(errors))
    return np.array(measurements)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        for period in (6, 8):
            solver = Solver(period)
            field = np.zeros((solver.volume, 4, 4))
            field[..., 0] = 1.
            free = check(solver, field)
            np.testing.assert_allclose(free[0], -free[1], rtol=1e-11, atol=1e-19)
            print(f"T={period}   free field {free}")
            check(solver, wilson.haar(np.random.default_rng(86427), (solver.volume, 4)))
