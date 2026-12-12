"""Enclose folded and on-site residues at m=0, g=1, L=8.

Run folded_baryon.py first. Then
OPENBLAS_NUM_THREADS=1 python3 folded_bounds.py --output results/folded-bounds.json

Only the ordered energy bounds are inputs. Independent fixed-point rotations
act on integer ray witnesses. The small trigonometric coefficient calculation
uses mpmath interval arithmetic, with explicit grid membership checks.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import isqrt
from pathlib import Path

from mpmath import iv
import numpy as np

from gauss_chain import build_sector, raising_square, digits, POPCOUNT
from light_chain import decimal, maxabs, rows
from light_profiles import dot, vectors
from probes import baryon
from refinement_count import sqrt_upper

iv.dps = 60
BITS = 20
B = 1 << BITS
U = B*B
T = 2**43  # scale the input ray to norm in [T,2T)


def grid(x):
    q = round(float(x.mid)*U)
    if not abs(x*U-q) <= 1 or abs(q) >= 16*U:
        raise ArithmeticError("coefficient outside its dyadic enclosure")
    return q


def coefficients(c, s):
    """Polynomial interpolation of exp(theta*K) on spec(K) in i*{-3,...,3}."""
    even = [[-1080, 108, -8], [-390, 120, -10], [-30, 12, -2]]
    odd = [[1080, -216, 24], [390, -240, 30], [30, -24, 6]]
    cosines = [c, c*c-s*s, c*(c*c-3*s*s)]
    sines = [s, 2*c*s, s*(3*c*c-s*s)]
    def interpolate(matrix, values):
        return [grid(sum(a*b for a, b in zip(row, values))/720) for row in matrix]
    out = [U]*7
    out[1::2] = interpolate(odd, sines)
    out[2::2] = interpolate(even, [v-1 for v in cosines])
    if max(map(abs, out)) >= 4*U:
        raise ArithmeticError("unexpected rotation coefficient")
    return out


def sine(n, x, j):
    return iv.sqrt(iv.mpf(2)/(n+1))*iv.sin(iv.pi*x*j/(n+1))


def quadrature(n):
    points = 3*n//2+2
    for j in range(points//2+1):
        angle = 2*j*iv.pi/points
        f = []
        for x in range(1, n+1):
            trig = iv.cos if x % 2 else iv.sin
            f.append(sum(sine(n, x, k)*trig(angle*((n+1)/2-k))
                         for k in range(1, n+1))/iv.sqrt(n))
        # Same orbital phases as folded_baryon.py. Interpolate directly
        # from the cosines and sines, without computing inverse tangents.
        length = f[0]
        rotations = []
        for v in f[1:]:
            norm = iv.sqrt(length**2 + v**2)
            rotations.append(coefficients(v/norm, length/norm))
            length = norm
        scale = (1 if j == 0 or 2*j == points else 2)*n*iv.sqrt(n)/points
        yield rotations, [(grid(scale*iv.cos(r*angle)), grid(scale*iv.sin(r*angle)))
                          for r in (1.5, 2.5)]


@lru_cache(maxsize=None)
def weight(*args):
    num, den = raising_square(*args)
    result = isqrt(num*U**2//den)
    if result > 3*U or (num and result == 0):
        raise ArithmeticError("invalid raising weight")
    return result


def sector(n, b):
    s = build_sector(n, n//2+b, weight)
    rotations = []
    for edge in s.left_hops:
        k = (edge-edge.T).astype(np.int64)
        if rows(k) > 18*U or np.diff(k.indptr).max() > 6:
            raise ArithmeticError("unexpected rotation generator")
        hi, lo = k.copy(), k.copy()
        hi.data >>= BITS
        lo.data &= B-1
        rotations.append((hi, lo))
    s.left_hops.clear()
    parity = sum(POPCOUNT[digits(s.codes, n, x)] for x in range(1, n, 2)) % 4
    return s, rotations, parity


def product(a, x):
    """Exact floor of a*x/U via base-B limbs, for scalar integer a."""
    if abs(a) > 16*U or maxabs(x) >= 2**52:
        raise ArithmeticError("scalar multiplication outside safe range")
    ah, al = divmod(a, B)
    xh, xl = x >> BITS, x & (B-1)
    return ah*xh + ((ah*xl + al*xh + ((al*xl) >> BITS)) >> BITS)


def action(k, x):
    """Exact floor of K_grid*x/U. At most six terms per row,
    |K_grid| <= 3*U, |x| < 2^52. The high-high sum is <2^57.
    """
    if maxabs(x) >= 2**52:
        raise ArithmeticError("generator multiplication outside safe range")
    hi, lo = k
    xh, xl = x >> BITS, x & (B-1)
    return hi@xh + ((hi@xl + lo@xh + ((lo@xl) >> BITS)) >> BITS)


def rotate(k, coeff, x):
    y = product(coeff[-1], x)
    for a in coeff[-2::-1]:
        y = action(k, y) + product(a, x)
    return y


def rotation_error():
    """Error in units of initial input norm, assuming current norm <= twice it.

    Bound Horner steps on the current vector. ||K||<=3, generator error <=6/U,
    scalar error <=1/U and the two separate floors cost at most 2*1300/T
    because sqrt(2*dim) < 1300. Errors add between exact unitary rotations.
    """
    size = error = F(0)
    for _ in range(7):
        error = (3+F(6, U))*error + (6*size+2)/U + F(2600, T)
        size = 3*size+8
    return error


def phases(x, parity, inverse=False):
    """Real and imaginary parts, with exact powers of i."""
    sign = 1-2*(parity//2)
    a, b = x.T
    if inverse:
        return np.column_stack((sign*np.where(parity%2, b, a),
                                sign*np.where(parity%2, -a, b)))
    return np.column_stack((sign*np.where(parity%2, -b, a),
                            sign*np.where(parity%2, a, b)))


def images(n, x):
    s, ks, ps = sector(n, 0)
    t, kt, pt = sector(n, 1)
    if 2*max(len(s.codes), len(t.codes)) >= 1300**2 or maxabs(x) >= 2*T:
        raise ArithmeticError("unexpected input size")
    # x is a real ray witness. Insert a zero imaginary part.
    vin = phases(np.column_stack((x, np.zeros_like(x))), ps, inverse=True)
    outputs = [np.zeros(len(t.codes), dtype=np.int64) for _ in range(4)]
    for coeffs, weights in quadrature(n):
        y = vin
        for k, coeff in zip(ks, coeffs):
            y = rotate(k, [a*(-1)**j for j, a in enumerate(coeff)], y)
        if maxabs(y) >= 2**52:
            raise ArithmeticError("terminal determinant outside exact range")
        y = np.column_stack([baryon(s, t, n-1, col).astype(np.int64) for col in y.T])
        for k, coeff in zip(kt[::-1], coeffs[::-1]):
            y = rotate(k, coeff, y)
        y = phases(y, pt)
        if maxabs(y) >= 4*T:
            raise ArithmeticError("quadrature term too large")
        for out, (a, b) in zip(outputs, weights):
            out += product(a, y[:, 0]) + product(b, y[:, 1])
    # Matched real on-site weights, independently rounded.
    u = [sine(n, i, n//2) for i in range(1, n+1)]
    v = [sine(n, i, n//2-1) for i in range(1, n+1)]
    for out, f in zip(outputs[2:], ([a**3 for a in u], [a*a*b for a, b in zip(u, v)])):
        norm = sum(a*a for a in f)
        for i, value in enumerate(f):
            d = baryon(s, t, i, x).astype(np.int64)
            out += product(grid(value/norm), d)
    return outputs


def bound(n, entry):
    point = dict(mass=F(0), **entry['ordered_energy_bounds'])
    (x, nv, dv), = vectors(n, 8, 0, [point])[0]
    states = vectors(n, 8, 1, [point])[0]
    shift = 0
    while nv*4**shift < T**2:
        shift += 1
    if nv*4**shift >= 4*T**2:
        raise ArithmeticError("bad input normalization")
    y = images(n, x << shift)
    # Each D(v_theta) is a contraction and the absolute quadrature weights
    # sum to n^(3/2). Two real coefficients per quadrature point. Rounded
    # matrix actions are additional to the initial vacuum ray uncertainty.
    chain = (2*n-2)*rotation_error()
    if chain >= 1:
        raise ArithmeticError("unitary propagation failed")
    count = (3*n//2+2)//2+1
    folded_err = sqrt_upper(F(n**3))*(chain+sqrt_upper(2*dv**2)) + count*(F(4,U)+F(2600,T))
    site_err = 16*n*sqrt_upper(2*dv**2) + n*(F(1,U)+F(1300,T))
    result = dict(sites=n)
    for i, key in enumerate(['folded_3_2','folded_5_2','site_3_2','site_5_2']):
        # Floor back to the original input scale for exact dot products.
        z = y[i] >> shift
        error = (folded_err if i < 2 else site_err) + sqrt_upper(F(len(z),nv))
        nz = dot(z, z)
        intensity = F(nz, nv)
        length = sqrt_upper(intensity)
        if (length-F(1, 2**36)) <= error:
            raise ArithmeticError("zero image not excluded")
        low, high = (length-F(1, 2**36)-error)**2, (length+error)**2
        # The angle of the image ray changes by at most arcsin(error/||z||).
        xerr = sqrt_upper(error**2/intensity)
        fractions, residues = [], []
        for b, nb, db in states:
            share = F(dot(z, b)**2, nz*nb)
            lo, hi = max(0, share-xerr-db), min(1, share+xerr+db)
            fractions.append(decimal((lo, hi)))
            residues.append(decimal((low*lo, high*hi)))
        result[key] = dict(norm2=decimal((low, high)), fractions=fractions, weights=residues)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sites', type=int, nargs='+', choices=(4,6,8,10), default=[4,6,8,10])
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    path = Path(__file__).with_name('results') / 'folded-baryon.json'
    results = []
    for entry in json.loads(path.read_text(), parse_float=F):
        if entry['g'] == 1 and entry['sites'] in args.sites:
            if entry['length'] != 8:
                raise ArithmeticError("unexpected physical length")
            results.append(bound(entry['sites'], entry))
            args.output.write_text(json.dumps(results, indent=2)+'\n')
    if sorted(r['sites'] for r in results) != sorted(set(args.sites)):
        raise ArithmeticError("missing or duplicate ordered-level inputs")
