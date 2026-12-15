#!/usr/bin/env python3
"""Check the crossed contact, singlet projection and Hessian in neutron-current.md."""

from collections import defaultdict
from itertools import permutations

import sympy as sp


def epsilon():
    for a, b, c in permutations(range(3)):
        yield a, b, c, (-1)**((a > b) + (b > c) + (a > c))


# Signed one-based labels. Positive creates, negative annihilates.
u, d, ub, db, hb = ([k, k+1, k+2] for k in (1, 4, 7, 10, 14))
e = 13
Ddag = [[(s, (u[b], d[c])) for a, b, c, s in epsilon() if a == i]
        for i in range(3)]
A = [(s, (db[a], -d[c], -u[b])) for a, b, c, s in epsilon()]
B = [(1, (e, -ub[c], -d[c])) for c in range(3)]
cross = [(s, (e, u[b], -ub[c], -db[a])) for a, b, c, s in epsilon()]
vac = {0: 1}


def adjoint(op):
    return [(s, tuple(-k for k in reversed(word))) for s, word in op]


def add(*vectors):
    out = defaultdict(int)
    for v in vectors:
        for i, x in v.items():
            out[i] += x
    return {i: x for i, x in out.items() if x}


def apply(op, vector):
    out = defaultdict(int)
    for state, value in vector.items():
        for sign, word in op:
            bits, coeff = state, sign * value
            for k in reversed(word):
                mask = 1 << (abs(k)-1)
                if bool(bits & mask) == (k > 0):
                    break
                if (bits & (mask-1)).bit_count() % 2:
                    coeff = -coeff
                bits ^= mask
            else:
                out[bits] += coeff
    return {i: x for i, x in out.items() if x}


def inner(v, w):
    return sum(x * w.get(i, 0) for i, x in v.items())


def bracket(left, right, v):
    return add(apply(left, apply(right, v)), apply(right, apply(left, v)))


def check_car():
    Ad = adjoint(A)
    for i in range(1 << 13):
        v = {i: 1}
        assert not apply(A, apply(A, v))
        assert not apply(B, apply(B, v))
        assert not bracket(A, B, v)
        assert bracket(Ad, B, v) == apply(cross, v)
    for a in range(3):
        state = apply(Ddag[a], vac)
        target = apply([(1, (db[a],))], vac)
        assert inner(state, state) == 2 and not apply(B, state)
        assert apply(A, state) == add(target, target)
        assert apply(Ad, target) == state
    meson = apply([(1, (d[c], ub[c])) for c in range(3)], vac)
    lepton = apply([(1, (e,))], vac)
    assert inner(meson, meson) == 3 and not apply(A, meson)
    assert apply(B, meson) == add(lepton, lepton, lepton)
    assert apply(adjoint(B), lepton) == meson
    # A and B here omit 1/sqrt(2) and 1/sqrt(3), respectively.
    i = apply([(s, (db[a], ub[c], hb[b])) for a, b, c, s in epsilon()], vac)
    f = apply([(1, (e, u[b], hb[b])) for b in range(3)], vac)
    v = bracket(Ad, B, i)
    assert v == add(f, f)
    value = inner(f, v) / sp.sqrt(inner(i, i) * inner(f, f) * 2 * 3)
    assert value == 1/sp.sqrt(3)
    print("8192 Fock states: nilpotence and crossed CAR contact passed")
    print("both arrows have unit amplitude, singlet cross coefficient =", value)


def check_hessian():
    mu, md, ms, mn, me, y, h = sp.symbols("m_u m_d m_s m_nu m_e y h")
    pu, pd, ps, cu, cd, cs = (sp.symbols(name+"0:3") for name in
                              ("pu", "pd", "ps", "cu", "cd", "cs"))
    l0, lm, n, e_c = sp.symbols("L0 Lminus N E")
    x = pu + pd + ps + (n, e_c)
    z = cu + cd + cs + (l0, lm)
    w2 = mn*l0*n + me*lm*e_c + sum(
        mu*pu[i]*cu[i] + md*pd[i]*cd[i] + ms*ps[i]*cs[i] for i in range(3))
    w3 = y * sum((l0*pd[i] - lm*pu[i])*cd[i] for i in range(3)) + h*sum(
        s*cu[i]*cd[j]*cs[k] for i, j, k, s in epsilon())
    w = w2 + w3
    r = [sp.Rational(4, 3)]*9 + [2]*2 + [sp.Rational(2, 3)]*9 + [0]*2
    assert sp.expand(sum(a*t*w.diff(t) for a, t in zip(r, x+z)) - 2*w) == 0
    assert sp.expand(w - sum(t*w.diff(t) for t in x+z)/3 - w2/3) == 0
    H = sp.hessian(w, x+z)
    assert H[:11, :11] == sp.zeros(11)
    J = H[:11, 11:]
    expected = mn*me*(mu*ms)**3 * (md+y*l0)**3
    assert sp.expand(J.det() - expected) == 0
    # Full matrix determinant with all symbolic colour couplings retained.
    det = H.det(method="domain-ge")
    assert sp.expand(det + expected**2) == 0
    det0 = det.subs(l0, 0)
    b_n = sp.cancel((1-(1+y*l0/md)**6)/(mn*l0))
    assert b_n.is_polynomial(l0)
    assert sp.cancel(det/det0 + b_n*w.diff(n) - 1) == 0
    # The diagonal colour determinant vanishes even for distinct u and d fields.
    assert sp.expand(sum(s*cu[i]*cd[j]*cd[k] for i, j, k, s in epsilon())) == 0
    print("22-field Hessian, R charges, FZ polynomial and curl certificate passed")

    # A neutral meson relation with two roots, keeping the charged couplings.
    gamma, v, mixing = sp.symbols("gamma v z")
    w_alt = w - mn*l0*n + gamma*n*(l0**2-v**2) + mixing*l0*lm*e_c
    assert sp.expand(sum(a*t*w_alt.diff(t) for a, t in zip(r, x+z)) - 2*w_alt) == 0
    alt_hessian = sp.hessian(w_alt, x+z)
    det_alt = -(2*gamma*l0*(me+mixing*l0)*(mu*ms)**3*(md+y*l0)**3)**2
    # Swap the two 11-column blocks to avoid expanding irrelevant cubic terms.
    assert alt_hessian[:11, :11] == sp.zeros(11)
    jacobian = alt_hessian[:11, 11:]
    assert alt_hessian[11:, :11] == jacobian.T
    assert sp.expand(-jacobian.det()**2-det_alt) == 0
    # Interpolating inverse modulo W_N. Keep rational functions in parameters.
    inverse = sum((1+sign*l0/v)/(2*det_alt.subs(l0, sign*v)) for sign in (-1, 1))
    for sign in (-1, 1):
        assert sp.simplify((1-inverse*det_alt).subs(l0, sign*v)) == 0
    # Verify both coefficients of the single-fermion collision identity.
    dx, lam, dlam = sp.symbols("dX lambda_N d_lambda_N")
    primitive = (l0*dlam-2*lam*dx)/(2*gamma*v**2)
    w_n = w_alt.diff(n)
    dw_n = w_n.diff(l0)*dx
    assert sp.simplify(primitive.subs({lam: w_n, dlam: dw_n})-dx) == 0
    assert sp.simplify(2*l0*primitive - dlam/gamma
                       - (w_n*dlam-lam*dw_n)/(gamma**2*v**2)) == 0
    # The whole L_minus direction is flat at the plus root at this tuning.
    flat = {symbol: 0 for symbol in x+z if symbol not in (l0, lm)}
    flat.update({l0: v, me: -mixing*v})
    assert all(sp.expand(w_alt.diff(symbol).subs(flat)) == 0 for symbol in x+z)
    assert sp.simplify(det_alt.subs(flat)) == 0
    assert sp.simplify(det_alt.subs({l0: -v, me: -mixing*v})) != 0
    print("two-root Hessian, separated descent and electron flat direction passed")


if __name__ == "__main__":
    check_car()
    check_hessian()
