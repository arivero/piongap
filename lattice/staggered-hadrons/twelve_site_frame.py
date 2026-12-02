"""Dyadic radius-four frame certificate, given a 27-dimensional neutral band at N=12."""
import argparse
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from twelve_site_angles import combine, core_hamiltonian, edges
from twelve_site_count import core_patterns


HGRID = 2**23
XGRID = 2**24
WORK = 2**34
YGRID = 2**23
WEIGHT = 2**24


def checked(condition, message):
    if not condition:
        raise ArithmeticError(message)


def gram(x):
    """Integer products in binary64, guarded by Cauchy on absolute column norms."""
    a = x.astype(float)
    checked(max(np.einsum("ij,ij->j", a, a)) < 2**52, "exact dot-product range")
    return (a.T @ a).astype(np.int64)


def rational(a, scale):
    return np.array([[F(int(z), scale) for z in row] for row in a], dtype=object)


def positive(a):
    """Positive pivots in a symmetric exact LDL elimination."""
    a = a.copy()
    for i in range(len(a)):
        checked(a[i, i] > 0, "positive definiteness")
        v = a[i+1:, i].copy()
        a[i+1:, i+1:] -= np.outer(v, v) / a[i, i]


def source(x, y, vector):
    """Exact dyadic sparse actions with a propagated Euclidean error radius."""
    c, v, err, bound = vector
    if abs(x-y) == 1:
        dst, vals = [], []
        for src, end, coeff in edges(12, min(x,y), 1 if x < y else -1, c, 4*WEIGHT):
            checked(3*int(abs(v).max(initial=0))*int(coeff.max(initial=0)) < 2**62,
                    "integer hopping product range")
            dst.append(end)
            vals.append(v[src]*coeff)
        end, p = combine(dst, vals)
        # Each adjacent root matrix has at most three entries per row and column,
        # exact operator norm at most three, and per-entry error below 1/WEIGHT.
        err = 3*err + 3*(bound+err)/WEIGHT + F(1+isqrt(len(end)), 2*WORK)
        return end, (p+WEIGHT//2)//WEIGHT, err, 3*bound
    z = (x+y)//2
    ab = source(x, z, source(z, y, vector))
    ba = source(z, y, source(x, z, vector))
    checked(int(abs(ab[1]).max(initial=0)) + int(abs(ba[1]).max(initial=0)) < 2**62,
            "integer commutator range")
    c, v = combine((ab[0], ba[0]), (ab[1], -ba[1]))
    # The commutator is one exact root generator E_xy, again of norm at most three.
    return c, v, ab[2]+ba[2], 3*bound


def check_frame(codes, x, gx):
    x0 = (codes, x[:, 0]*(WORK//XGRID), F(0), F(1001,1000))
    images, errs = [], []
    for odd in range(1,12,2):
        for even in range(0,12,2):
            if abs(odd-even) <= 5:
                c, v, err, _ = source(odd, even, x0)
                v = (v + WORK//(2*YGRID))//(WORK//YGRID)
                images.append((c,v))
                errs.append(err + F(isqrt(len(c))+1, 2*YGRID))
    checked(max(errs) < F(1,500), "source approximation")
    union = np.unique(np.concatenate([codes]+[c for c, v in images]))
    zs = sparse.hstack([sparse.csc_matrix((v, np.searchsorted(union,c), [0,len(c)]),
                                         shape=(len(union),1)) for c,v in images], format="csr")
    # Z collects raw trial columns. A = Z - x0 (x0* Z) is their approximate centering.
    gz = np.zeros((27,27), dtype=np.int64)
    for start in range(0,len(union),16384):
        part = gram(zs[start:start+16384].toarray())
        checked(int(np.diag(gz).max()) + int(np.diag(part).max()) < 2**52, "Gram sum range")
        gz += part
    zcore = zs[np.searchsorted(union,codes)].toarray().astype(float)
    mixed = (x.astype(float).T @ zcore).astype(np.int64)
    gz = rational(gz,YGRID**2)
    mixed = rational(mixed,XGRID*YGRID)
    b = mixed[0].copy()
    ga = gz - (2-gx[0,0])*np.outer(b,b)
    ma = mixed[1:] - np.outer(gx[1:,0], b)
    eye = np.eye(27, dtype=int)
    positive(36*eye-gz)                    # ||Z|| < 6.
    positive(ga - F(9,4)*eye)              # sigma_min(A) > 3/2.
    positive(ma.T@ma - F(9,10)*ga)         # sigma_min(X_exc* P_A as a frame) > sqrt(.90).
    return max(errs)


def certify():
    codes, d = (np.array(a) for a in core_patterns(250))
    h, shell = core_hamiltonian(codes, d)
    del shell
    e, v = eigsh(h, k=32, ncv=72, which="SA", tol=1e-11,
                 v0=np.random.default_rng(42).standard_normal(len(codes)))
    del h
    e, v = e[:28], v[:, :28]
    x = np.rint(v*XGRID).astype(np.int64)
    lam = np.rint(e*HGRID).astype(np.int64)
    checked(F(-390,100) < F(int(lam[0]),HGRID) < F(-389,100)
            and F(int(max(lam)),HGRID) < F(277,100), "Ritz energies")
    gx = rational(gram(x),XGRID**2)
    err = max(sum(abs(r)) for r in gx-np.eye(28,dtype=int))
    checked(err < F(1,10000), "Gram orthogonality witness")
    h,b=core_hamiltonian(codes,d,grid=HGRID)
    size = len(codes) + b.shape[0]
    rowsum = max(int(abs(h).sum(axis=1).max()), int(abs(b).sum(axis=1).max()))
    checked((rowsum + int(abs(lam).max()))*int(abs(x).max()) < 2**62, "Ritz product range")
    rounded = np.empty((size,28), dtype=np.int32, order='F')
    for j in range(28):
        r = np.r_[h@x[:,j]-lam[j]*x[:,j], b@x[:,j]]
        r = (r+XGRID//2)//XGRID
        checked(int(abs(r).max()) < 2**30, "residual storage range")
        rounded[:,j] = r
    gr = rational(gram(rounded), HGRID**2)
    del h,b,rounded
    positive(F(335,1000)**2*np.eye(28,dtype=int)-gr)
    checked(gr[0,0] < F(537,10000)**2, "vacuum residual")
    # Passing from rounded residuals to H X - X Lambda pays the rounding
    # Frobenius norm and a grid Hamiltonian error <= 34/HGRID in operator norm.
    extra = F(isqrt(28*size)+1,2*HGRID) + F(34,HGRID)*F(1001,1000)
    checked(F(335,1000)+extra < F(34,100), "Ritz residual budget")
    checked(F(537,10000)+F(isqrt(size)+1,2*HGRID)+F(34,HGRID)*F(1001,1000)
            < F(54,1000), "vacuum residual budget")
    srcerr = check_frame(codes,x,gx)
    return {"core_dimension": len(codes), "one_hop_exterior_size": size-len(codes),
            "ritz_operator_residual_upper": 0.34, "vacuum_residual_upper": 0.054,
            "raw_source_column_error_upper": int(-(-srcerr*10**6//1))/10**6,
            "gram_defect_upper": 0.0001, "raw_source_operator_norm_upper": 6,
            "centered_source_min_singular_lower": 1.5, "compressed_squared_overlap_lower": 0.9,
            "neutral_excitation_count_from_independent_certificate": 27,
            "least_squared_projection_lower": 0.18}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    a.output.write_text(json.dumps(certify(),indent=2)+"\n")
