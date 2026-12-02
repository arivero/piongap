"""Certify the minimum bidirectional string radius using the vacuum and two source moments."""

import argparse
import json
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh

from gauss_chain import BITS, POPCOUNT, digits
from refinement_count import sqrt_upper
from twelve_site_angles import apply_string, edges
from twelve_site_frame import checked, positive, rational


COUNTS = {4: 3, 6: 8, 8: 12, 10: 21, 12: 27}  # Independent inertia certificates.
EDGE_GRID = 2**38
H_GRID = 2**27
MIX_GRID = 2**20
Q_GRID = 2**24
HQ_GRID = 2**21
CHUNK = 4096
CUTOFF = F(37, 5)


def upper(value, grid=10**9):
    return F(ceil(F(value)*grid), grid)


def norm_upper(v):
    # A nonnegative binary64 sum over fewer than 2^26 entries, and a square root.
    checked(len(v) < 2**26, 'norm length')
    return upper(np.linalg.norm(v)*(1+1e-8) + 1e-13, 10**12)


def diagonal(n, codes):
    """Return the exact integer 3n times the electric plus mass diagonal."""
    heights = np.zeros((len(codes), 3), dtype=np.int16)
    result = np.zeros(len(codes), dtype=np.int64)
    for x in range(n):
        digit = digits(codes, n, x)
        heights += BITS[digit]
        p, q = heights[:, 0]-heights[:, 1], heights[:, 1]-heights[:, 2]
        result += 4*(p*p+p*q+q*q+3*p+3*q)
        result += 6*n*(POPCOUNT[digit] if x % 2 else 3-POPCOUNT[digit])
    return result


def hamiltonian(n, codes, exterior_vector=None, grid=None):
    """Principal submatrix, with the entire one-hop exterior action when requested."""
    dtype = float if grid is None else np.int64
    size = len(codes)
    left = sparse.csr_matrix((size, size), dtype=dtype)
    outer_codes, outer_values = [], []
    signs = (1,) if exterior_vector is None else (-1, 1)
    scale = None if grid is None else n*grid//4
    for edge in range(n-1):
        for sign in signs:
            for src, dst, weight in edges(n, edge, sign, codes, scale):
                values = weight*n/16 if grid is None else weight
                rows = np.searchsorted(codes, dst)
                inside = (rows < size) & (codes[np.minimum(rows, size-1)] == dst)
                if sign == 1:
                    left += sparse.csr_matrix((values[inside], (rows[inside], src[inside])),
                                              shape=left.shape)
                if exterior_vector is not None:
                    coeff = values[~inside] if grid is None else values[~inside]/grid
                    outer_codes.append(dst[~inside])
                    outer_values.append(coeff*exterior_vector[src[~inside]])
    d = diagonal(n, codes)
    d = d/(3*n) if grid is None else (d*grid)//(3*n)
    block = left + left.T + sparse.diags(d, dtype=dtype)
    if exterior_vector is None:
        return block
    exterior, indices = np.unique(np.concatenate(outer_codes), return_inverse=True)
    return block, exterior, np.bincount(indices, weights=np.concatenate(outer_values))


def vacuum(n):
    # The unrounded adaptive solves only propose a finite-support vacuum witness.
    sea = sum(7 << (3*(n-1-i)) for i in range(0, n, 2))
    codes, vector, energy = np.array([sea]), np.ones(1), 0.
    for _ in range(36):
        keep = abs(vector) > 1e-10
        codes, vector = codes[keep], vector[keep]
        h, outside, rhs = hamiltonian(n, codes, vector)
        if np.hypot(linalg.norm(h@vector-energy*vector), linalg.norm(rhs)) < 3e-6:
            break
        next_v = -rhs/(diagonal(n, outside)/(3*n)-energy)
        take = abs(next_v) > 1.5e-10
        enlarged = np.union1d(codes, outside[take])
        start = np.zeros(len(enlarged))
        start[np.searchsorted(enlarged, codes)] = vector
        start[np.searchsorted(enlarged, outside[take])] = next_v[take]
        codes = enlarged
        del h
        h = hamiltonian(n, codes)
        e, v = eigsh(h, k=1, ncv=min(12, len(codes)), which='SA', v0=start, tol=5e-12)
        energy, vector = e[0], v[:, 0]
    else:
        raise ArithmeticError('the vacuum proposal did not converge')
    del h
    h, outside, rhs = hamiltonian(n, codes, vector, EDGE_GRID)
    center = F(round(float(energy)*EDGE_GRID), EDGE_GRID)
    inside = (h@vector)/EDGE_GRID-float(center)*vector
    checked(abs(np.linalg.norm(vector)-1) < 1e-10 and len(codes) < 2**23, 'vacuum norm')
    # Norms of this binary64 witness differ from one by < 1e-8. At most 34
    # terms per row/column and absolute row sums below 256 enter either action.
    residual = sqrt_upper(norm_upper(inside)**2 + norm_upper(rhs)**2) + F(1,10**9)
    second_floor = F(4)-F(3*(n-1)*n*n, 1024)
    checked(residual < F(1,10000) and second_floor-center > 3, 'isolated vacuum')
    ground_error = residual*F(100001,100000)
    chord = F(1,10**8) + F(1001,1000)*residual/(second_floor-center)
    return codes, vector, center, ground_error, chord, second_floor


def sources(n, codes, v, longest):
    keep = abs(v) > 3e-9
    lost_v = norm_upper(v[~keep])
    codes, v = codes[keep], v[keep]
    images, source_errors = [], []
    for odd in range(1, n, 2):
        for even in range(0, n, 2):
            if abs(odd-even) > longest:
                continue
            for x, y in ((odd, even), (even, odd)):
                dest, values = apply_string(n, x, y, (codes, v), EDGE_GRID)
                keep = abs(values) > 3e-9
                # The longest root has three bonds, hence at most four products
                # of three adjacent roots. The dyadic action error is < 1e-8.
                source_errors.append(F(1,10**8) + norm_upper(values[~keep]))
                images.append((dest[keep], values[keep]))
    rows = np.unique(np.concatenate([codes]+[dest for dest, _ in images]))
    raw = sparse.hstack([sparse.csc_matrix((values, np.searchsorted(rows,dest), [0,len(dest)]),
                                          shape=(len(rows),1)) for dest, values in images], format='csr')
    truncated_v = np.zeros(len(rows))
    truncated_v[np.searchsorted(rows,codes)] = v
    return rows, raw, truncated_v, lost_v, sqrt_upper(sum(e*e for e in source_errors))


def mixing(raw, v, h, count):
    # A small ridge discourages large coefficients in redundant weak columns.
    # These floating-point moments only select the witness B.
    c = np.asarray(raw.T@v)
    gram = (raw.T@raw).toarray() - (2-v@v)*np.outer(c,c)
    hv = (h@v)/H_GRID
    hraw = np.asarray(raw.T@hv)
    energy = ((raw.T@(h@raw)).toarray()/H_GRID - np.outer(c,hraw)
              - np.outer(hraw,c) + (v@hv)*np.outer(c,c))
    _, b = linalg.eigh(energy + 1e-6*np.eye(len(c)), gram, subset_by_index=[0,count-1])
    ints = np.rint(b*MIX_GRID).astype(np.int64)
    b = ints/MIX_GRID
    limit = ceil(linalg.svdvals(b)[0]) + 1
    checked(limit <= 512, 'mixing coefficient budget')
    gram_b = rational(ints.astype(object).T@ints.astype(object), MIX_GRID**2)
    positive(limit**2*np.eye(count,dtype=int)-gram_b)
    return b, limit


def distributed_trial(raw, v, b):
    """Construct an integer trial matrix, documenting its error against centered ZB."""
    dim, channels = raw.shape
    count = b.shape[1]
    checked(dim < 2**23 and channels <= 40 and count <= 27, 'rounding dimensions')
    # Block dot products keep the absolute error of <v,Z_j> below 1e-11.
    c = np.zeros(channels)
    for start in range(0,dim,CHUNK):
        sl = slice(start,start+CHUNK)
        c += raw[sl].T@v[sl]
    cb = c@b
    q = np.empty((dim,count), dtype=np.int32)
    for start in range(0,dim,CHUNK):
        sl = slice(start,start+CHUNK)
        block = raw[sl]@b - v[sl,None]*cb
        entries = np.rint(block*Q_GRID)
        checked(abs(entries).max() < 2**30, 'trial coordinate storage')
        q[sl] = entries.astype(np.int32)
    return q, norm_upper(cb)+F(1,10000)


def checked_grams(h, q):
    """Exact integer products for the trial Gram and rounded energy action."""
    dim, count = q.shape
    divisor = H_GRID*Q_GRID//HQ_GRID
    checked(256*H_GRID*int(abs(q).max())+divisor//2 < 2**63, 'integer matrix product range')
    gg = np.zeros((count,count), dtype=np.int64)
    kg = np.zeros_like(gg)
    ss = np.zeros_like(gg)
    for start in range(0,dim,CHUNK):
        sl = slice(start, start+CHUNK)
        a = q[sl].astype(float)
        w = ((h[sl]@q + divisor//2)//divisor).astype(float)
        for arr in (a, w):
            checked(np.einsum('ij,ij->j',arr,arr).max() < 2**51, 'exact dot-product range')
        ag = (a.T@a).astype(np.int64)
        wg = (w.T@w).astype(np.int64)
        checked(int(np.diag(gg).max())+int(np.diag(ag).max()) < 2**52 and
                int(np.diag(ss).max())+int(np.diag(wg).max()) < 2**52, 'Gram sum range')
        gg += ag
        ss += wg
        kg += (a.T@w).astype(np.int64)
    return rational(gg,Q_GRID**2), rational(kg+kg.T,2*Q_GRID*HQ_GRID)


def run(n):
    count = COUNTS[n]
    widths = next(k for k in range(1,n//2+1) if 2*k*(n-k) >= count)
    longest = 2*widths-1
    checked(longest <= 3, 'source commutator error budget')
    codes, v, center, ground_error, chord, floor = vacuum(n)
    rows, raw, v, lost, source_error = sources(n,codes,v,longest)
    chord += lost
    h = hamiltonian(n, rows, grid=H_GRID)
    b, bnorm = mixing(raw,v,h,count)
    q, cbnorm = distributed_trial(raw,v,b)
    del raw
    gram, energy = checked_grams(h,q)
    eye = np.eye(count,dtype=int)
    # Small rational pivots check both ends of the Gram matrix and the proposed
    # energy ceiling. Only rounding Hq is left in the energy form.
    positive(gram - F(999,1000)*eye)
    positive(F(1001,1000)*eye - gram)
    ritz = F(ceil(1000*linalg.eigvalsh(np.asarray(energy,float),np.asarray(gram,float))[-1])+1,1000)
    positive(ritz*gram-energy)
    round_size = isqrt(len(rows)*count)+1
    h_error = F(34,H_GRID) + F(1002,1000)*F(round_size,2*HQ_GRID)
    # A=(I-vv*) ZB. Its floating construction and the final quantization give q.
    # | ||v||^2-1 | <= 3e-8 + lost^2 because the discarded coordinates are orthogonal.
    q_error = F(round_size,2*Q_GRID)+F(1,10**6)
    norm_defect = F(3,10**8)+lost**2
    trial_error = (bnorm*(3*sqrt_upper(F(b.shape[0]))*chord + source_error)
                   + chord*(cbnorm+F(1002,1000)) + norm_defect*cbnorm + q_error)
    checked(trial_error < F(1,100), 'physical trial perturbation')
    # Full-spectrum bounds H >= E0 and H-E0 <= 200 for n<=12. Compare energy
    # norms of the exact source trial and q, then divide by the physical Gram floor.
    e0_low = center-ground_error
    q_energy = sqrt_upper((ritz+h_error-e0_low)*F(1001,1000))
    excitation = ((q_energy+sqrt_upper(F(200))*trial_error)/(F(999,1000)-trial_error))**2
    lower = (CUTOFF-excitation)/(CUTOFF-(floor-(center+ground_error)))
    checked(lower > 0, 'worst projection lower bound')
    return {'sites':n,'neutral_count':count,'longest_bond_distance':longest,
            'minimum_physical_radius':str(F(8*longest,n)),
            'shorter_source_columns':2*(widths-1)*(n-widths+1),'source_columns':b.shape[0],
            'vacuum_support':len(codes),'trial_support':len(rows),'vacuum_residual_radius':float(upper(ground_error)),
            'coefficient_norm_upper':bnorm,'trial_operator_error_upper':float(upper(trial_error)),
            'trial_excitation_upper':float(upper(excitation,1000)),
            'worst_squared_projection_lower':float(F(int(lower*1000),1000))}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sites', type=int, nargs='+', choices=tuple(COUNTS), default=list(COUNTS))
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    results = []
    for sites in args.sites:
        results.append(run(sites))
        args.output.write_text(json.dumps(results,indent=2)+'\n')
