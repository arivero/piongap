"""Independent site-major colour Fock oracle for spectra and interacting-vacuum probes."""

import argparse
from itertools import combinations, product
import json

import numpy as np
from scipy import linalg, sparse

from gauss_chain import build_sector
from probes import charged_vectors, meson_vectors


def move(code, creation, annihilation):
    if not (code >> annihilation) & 1 or (code >> creation) & 1:
        return None
    a, b = sorted((creation, annihilation))
    between = (1 << b) - (1 << (a+1))
    return code ^ (1 << creation) ^ (1 << annihilation), (-1)**(code & between).bit_count()


def transfers(codes, moves, lookup=None):
    indices = {} if lookup is None else lookup
    rows, cols, values = [], [], []
    for j, code in enumerate(codes):
        for i, k in moves:
            action = move(code, i, k)
            if action is not None:
                target, sign = action
                row = indices.setdefault(target, len(indices)) if lookup is None else indices[target]
                rows.append(row)
                cols.append(j)
                values.append(sign)
    return sparse.csr_matrix((values, (rows, cols)), shape=(len(indices), len(codes)), dtype=float)


class Fock:
    def __init__(self, sites, k):
        masks = [sum(1 << (3*x) for x in occ) for occ in combinations(range(sites), k)]
        self.codes = [a + 2*b + 4*c for a, b, c in product(masks, repeat=3)]
        self.index = {code: j for j, code in enumerate(self.codes)}
        self.sites = sites
        self.k = k
        dim = len(self.codes)
        occupancies = {}
        defects = []
        for j, code in enumerate(self.codes):
            occ = tuple(((code >> (3*x)) & 7).bit_count() for x in range(sites))
            occupancies.setdefault(occ, []).append(j)
            defects.append(sum(n if x % 2 else 3-n for x, n in enumerate(occ)))
        # A zero-weight vector killed by both simple roots is a colour singlet.
        steps = [transfers(self.codes, [(3*x+c, 3*x+c+1) for x in range(sites)]) for c in (0, 1)]
        total = sum((step.T @ step for step in steps), sparse.csr_matrix((dim, dim)))
        er, ec, ev, cols = [], [], [], 0
        for subset in occupancies.values():
            idx = np.array(subset)
            e, v = linalg.eigh(total[idx][:, idx].toarray())
            null = v[:, e < 1.e-10]
            i, j = np.nonzero(null)
            er.extend(idx[i])
            ec.extend(j+cols)
            ev.extend(null[i, j])
            cols += null.shape[1]
        self.embedding = sparse.csr_matrix((ev, (er, ec)), shape=(dim, cols))
        electric = sparse.csr_matrix((dim, dim))
        for cut in range(1, sites):
            counts = np.array([[(code & sum(1 << (3*x+c) for x in range(cut))).bit_count()
                                for c in range(3)] for code in self.codes])
            diag = ((counts**2).sum(axis=1)-counts.sum(axis=1)**2/3)/2
            electric += sparse.diags(diag)
            for a, b in product(range(3), repeat=2):
                if a != b:
                    step = transfers(self.codes, [(3*x+a, 3*x+b) for x in range(cut)])
                    electric += (step.T @ step)/2
        hop = sum((self.bilinear(x, x+1) for x in range(sites-1)), sparse.csr_matrix((dim, dim)))
        self.hamiltonian = electric + sparse.diags(2*np.array(defects)) + .25*(hop+hop.T)
        physical_h = self.embedding.T @ self.hamiltonian @ self.embedding
        self.energy, self.modes = linalg.eigh(physical_h.toarray())

    def bilinear(self, x, y):
        return transfers(self.codes, [(3*x+c, 3*y+c) for c in range(3)], self.index)

    def probes(self, neutral, vacuum):
        n = self.sites
        if self.k == neutral.k:
            nearest = [self.bilinear(j, j+1) if j % 2 else self.bilinear(j+1, j) for j in range(n-1)]
            columns = [e @ vacuum for e in nearest]
            columns.extend(self.bilinear(o, e) @ vacuum for o in range(1, n, 2) for e in range(0, n, 2)
                           if abs(o-e) in (3, 5))
            columns.extend(op @ columns[j] for i, op in enumerate(nearest) for j in range(i+1))
            arr = np.column_stack(columns)
            arr -= np.outer(vacuum, vacuum @ arr)
        else:
            adding = self.k > neutral.k
            columns = []
            for x in range(1 if adding else 0, n, 2):
                local = np.zeros(len(self.codes))
                mask = 7 << (3*x)
                for j, code in enumerate(neutral.codes):
                    if code & mask == (0 if adding else mask):
                        sign = (-1)**(code & ((1 << (3*x))-1)).bit_count()
                        local[self.index[code ^ mask]] = sign*vacuum[j]
                columns.append(local)
                for y in (x-2, x+2):
                    if 0 <= y < n:
                        columns.append((self.bilinear(y, x) if adding else self.bilinear(x, y)) @ local)
            arr = np.column_stack(columns)
        return self.embedding.T @ arr


def check(sites):
    error, gram, correlator = 0., 0., 0.
    reference = Fock(sites, sites//2)
    source = build_sector(sites, sites//2)
    vacuum = reference.embedding @ reference.modes[:, 0]
    _, gt_modes = linalg.eigh(source.hamiltonian(2., 1., .25).toarray())
    gt_vacuum = gt_modes[:, 0]
    for k in range(sites+1):
        oracle = reference if k == sites//2 else Fock(sites, k)
        sector = source if k == sites//2 else build_sector(sites, k)
        energy, modes = linalg.eigh(sector.hamiltonian(2., 1., .25).toarray())
        error = max(error, float(abs(energy-oracle.energy).max()))
        if abs(k-sites//2) <= 1:
            x = oracle.modes.T @ oracle.probes(reference, vacuum)
            y = modes.T @ (meson_vectors(source, gt_vacuum, True) if k == sites//2
                           else charged_vectors(source, sector, gt_vacuum, True))
            gram = max(gram, float(abs(x.T @ x-y.T @ y).max()))
            correlator = max(correlator, float(abs(x.T @ (np.exp(-.4*oracle.energy)[:, None]*x)
                                                   - y.T @ (np.exp(-.4*energy)[:, None]*y)).max()))
    if max(error, gram, correlator) > 2.e-10:
        raise ArithmeticError("independent Fock oracle disagrees")
    return {"sites": sites, "all_sector_spectra_max_error": error, "probe_gram_max_error": gram,
            "probe_open_time_0.4_max_error": correlator}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", default=[2, 4, 6], choices=(2, 4, 6))
    print(json.dumps([check(n) for n in parser.parse_args().sites], indent=2))
