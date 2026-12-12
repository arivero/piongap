"""Independent Wick contractions for the six-flavour UV comparison.

The Euclidean time direction is last, as in YM.Massive.Target. The units
set v_4=1/(2*pi^2) to one. Every squared shear norm then loses v_4^2.
The angular-pair coefficient includes the compensating 1/v_4.
"""

from itertools import permutations, product

import sympy as sp

I, eye = sp.I, sp.eye
x = sp.Matrix([[0, 1], [1, 0]])
y = sp.Matrix([[0, -I], [I, 0]])
z = sp.diag(1, -1)
gamma = [sp.kronecker_product(x, eye(2))] + [
    sp.kronecker_product(y, a) for a in (x, y, z)]
pion = I * sp.kronecker_product(z, eye(2))
basis = [eye(4)[:, a] for a in range(4)]
ex, ey, _, time = basis
h, radius = sp.symbols("h radius", positive=True)
c = sp.symbols("c", positive=True)


def slash(v):
    return sum((a*m for a, m in zip(v, gamma)), sp.zeros(4))


def prop(v):
    return slash(v) / v.dot(v)**2


def loop(slots):
    # Each slot is (matrix, barred endpoint, unbarred endpoint).
    value = eye(4)
    for k, (matrix, _, endpoint) in enumerate(slots):
        nxt = slots[(k+1) % len(slots)][1]
        value *= matrix * prop(endpoint-nxt)
    return -c * value.trace()


def ps(x):
    return pion, x, x


def stress(a, b, delta, centre):
    # Differentiation gives -1/2 times bar psi gamma_a <->d_b psi.
    return gamma[a], centre+delta*basis[b]/2, centre-delta*basis[b]/2


def elementary():
    reflections = [-I * g * (-I*pion) for g in gamma]
    mat = sp.Matrix.vstack(*[
        sp.kronecker_product(g, eye(4)) + sp.kronecker_product(eye(4), g.T)
        for g in reflections])
    assert 16 - mat.rank() == 1
    assert all(g*pion + pion*g == sp.zeros(4) for g in reflections)
    abcd = [ps(t*time) for t in range(4)]
    pair = loop(abcd[:2])
    connected = loop(abcd) + loop(abcd[::-1])
    assert pair == 4*c
    assert sp.simplify(connected / pair**2 - 1/(54*c)) == 0
    print("P_ij P_ji P_ij P_ji, connected / adjacent products",
          sp.factor(connected / pair**2))


def stress_norms():
    s, t = sp.symbols("s t")
    d = [(0, 1), (1, 0)]
    corr = sum(loop([stress(i, a, s, time), stress(j, b, t, sp.zeros(4, 1))])
               for (i, a), (j, b) in product(d, repeat=2))
    fermion = sp.diff(corr, s).subs(s, 0).diff(t).subs(t, 0) / (4*c)
    # Opposite derivatives of the scalar Green function in units v_4=1.
    k = eye(4) - 4*time*time.T
    def ff(i, j, a, b):
        return ((j == b)*int(k[i, a]) - (j == a)*int(k[i, b])
                - (i == b)*int(k[j, a]) + (i == a)*int(k[j, b]))
    gluon = sum(ff(0, i, 0, j)*ff(1, i, 1, j) + ff(0, i, 1, j)*ff(1, i, 0, j)
                for i, j in product(range(4), repeat=2))
    assert fermion == 4 and gluon == 8
    fraction = sp.Rational(18*fermion, 18*fermion + 8*gluon)
    assert fraction == sp.Rational(9, 17)
    print("Dirac, Maxwell, fraction", fermion, gluon, fraction)


def cross_term():
    # Rotate to the two bisectors. Then T12 = (Bxx-Byy)/4.
    point = sp.zeros(4, 1)
    result = 0
    for a, b in product((0, 1), repeat=2):
        u = h*basis[a]/2
        fields = [ps(time+u), ps(time-u)]
        vertex = stress(b, b, radius, point)
        both = loop(fields+[vertex]) + loop(fields[::-1]+[vertex])
        # Two flavour orders, -2 for derivative, 1/4 for shear.
        result += (-1)**(a+b)*(-2)*2*sp.diff(both, radius).subs(radius, 0)/4
    return sp.factor(-h * h * result / 4)


def pair_gram():
    # Pair charges +- at each centre in either geometric order.
    result = 0
    for s, t, a, b in product((-1, 1), (-1, 1), (0, 1), (0, 1)):
        u, v = s*h*basis[a]/2, t*h*basis[b]/2
        p = [ps(time+u), ps(time-u), ps(v), ps(-v)]
        # Connected Wick contractions between two centred pair products
        # also include the crossed double two-cycle.
        value = loop([p[0], p[3]])*loop([p[1], p[2]])
        for i, j, k in permutations((1, 2, 3)):
            if j == 2:
                value += loop([p[0], p[i], p[j], p[k]])
        result += (-1)**(a+b)*value
    return sp.factor(result*h**4/16)


def fraction(h, colours=3, flavours=6):
    x = h*h
    d = ((1+x)**-1 + (1+x)**-2 + (1+x)**-3 + (1+x/2)**-4)/4
    d += colours*x*x/2 * (1+(1+x)**-6 - 2*(1+x/2)**-6)
    return colours*flavours/(colours*flavours+2*(colours**2-1))*(1+x/4)**-8/d


def main():
    elementary()
    stress_norms()
    m = cross_term()
    q = pair_gram()
    assert sp.simplify(m - 8*c*(1+h**2/4)**-4) == 0
    assert sp.limit(q, h, 0) == 8*c
    total = sp.Rational(9, 17) * (m**2/(8*c*q)).subs(c, 3)
    assert sp.cancel(total-fraction(h, sp.Integer(3))) == 0
    print("squared projection, small h", sp.series(total, h, 0, 6))
    for n in [1, 2, 4, 8, 16, 32]:
        print(f"h = 1/{n:<2d}   {float(total.subs(h,sp.Rational(1,n))):.12f}")
    # Running convention d/d log(mu^2), a_s=alpha_s/(2*pi).
    cf, nf = sp.Rational(4, 3), 6
    aq, ag = 4*cf/3, sp.Rational(nf, 3)
    mixing = sp.Matrix([[-aq, ag], [aq, -ag]])
    assert mixing * sp.Matrix([9, 8]) == sp.zeros(2, 1)
    assert sp.Matrix([[1, 1]]) * mixing == sp.zeros(1, 2)
    power = 2*(aq+ag) / 7
    assert power == sp.Rational(68, 63)
    for ratio in [1, 2, 4, 8]:
        print(f"kappa={ratio}   leading-log squared projection "
              f"{float(9/(9+8*sp.Integer(ratio)**(-2*power))):.12f}")


if __name__ == "__main__":
    main()
