"""Independent 4-site dense Fock check of the double crossing.

Read one JSON output stream of tangent_crossing.py from stdin.
"""
import json
import sys

import numpy as np
from scipy import linalg, sparse

from fock_oracle import Fock


def dense(k):
    s = Fock(4, k)
    dim = len(s.codes)
    defects = []
    for code in s.codes:
        occ = [((code >> (3*i)) & 7).bit_count() for i in range(4)]
        defects.append(sum(x if i % 2 else 3-x for i, x in enumerate(occ)))
    mass = sparse.diags(defects)
    h = sum((s.bilinear(i, i+1) for i in range(3)), sparse.csr_matrix((dim, dim)))
    hop = h + h.T
    electric = s.hamiltonian - 2*mass - .25*hop
    return [(s.embedding.T @ b @ s.embedding).toarray()
            for b in (mass, electric, hop)]


def data(m, length, k, j):
    d, e, t = dense(k)
    a = length/4
    h = m*d + a/2*e + t/(2*a)
    ev, v = linalg.eigh(h)
    w = v[:, j]
    matrix = v.T @ (m*d) @ w
    # Second derivative with respect to log m by the complete reduced resolvent.
    curvature = matrix[j] + sum(2*g*g/(ev[j]-ev[i])
                                for i, g in enumerate(matrix) if i != j)
    return np.array([ev[j], matrix[j], w @ (a/2*e - t/(2*a)) @ w, curvature])


def check(record):
    m, length = record["mass"], record["length"]
    neutral = data(m, length, 2, 1)
    charged = data(m, length, 3, 0)
    vacuum = data(m, length, 2, 0)
    diff = charged-neutral
    gap = neutral-vacuum
    np.testing.assert_allclose(diff[:3], [0, 0, record["length_slope_difference"]],
                               rtol=0, atol=1e-8)
    np.testing.assert_allclose([gap[0], gap[1]/gap[0]],
                               [record["gap"], record["common_log_slope"]],
                               rtol=0, atol=1e-8)
    np.testing.assert_allclose(diff[3], record["log_mass_curvature"], rtol=2e-5)
    print("four-site Fock difference, mass and length derivatives, curvature", diff)


if __name__ == "__main__":
    rows = [json.loads(row) for row in sys.stdin if row.startswith("{")]
    check(next(r for r in rows if r["sites"] == 4))
