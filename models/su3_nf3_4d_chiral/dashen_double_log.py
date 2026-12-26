"""SU(3) mixed one-loop logs in exponential coordinates. Run with SymPy.

Squared masses are in units of s sqrt(XY), with F0 and loop factors
stripped off. For the unretuned degenerate check the tree mass is one.
"""
from functools import lru_cache

from sympy import I, Matrix, Rational as R, diag, expand, sqrt, symbols, trace, zeros

COUPLINGS = g1, g2, g3, g4, g5, g6, g7, g8 = symbols("g1:9")
GAMMA = dict(zip(COUPLINGS, (R(3, 32), R(3, 16), 0, R(1, 8), R(3, 8),
                            R(11, 144), 0, R(5, 48))))
X, Y, Z, L, N = 0, 2, 4, 6, 7  # both real partners enter the loop


def tr(m):
    return expand(trace(m))


def modes(degenerate):
    fields = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        a = zeros(3)
        a[i, j] = 1
        fields.extend([a+a.T, I*(a.T-a)])
    if degenerate:
        x = diag(*([R(1, 2)]*3))
        fields.extend([diag(1, -1, 0), diag(1, 1, -2)/sqrt(3)])
    else:
        t = sqrt(3)
        x = diag(-1, 8-4*t, 8+4*t)
        fields.extend([diag(-4, 2+t, 2-t)/sqrt(15),
                       diag(2, 2*t-1, -2*t-1)/sqrt(15)])
    return x, fields


def mass(x, a):
    return tr(x*a*a)


def kin4(x, a):
    return expand(8*g4*tr(x)*tr(a*a) + 8*g5*mass(x, a))


def mass4(x, a):
    return expand(32*g6*tr(x)*mass(x, a) + 32*g7*tr(x*a)**2
                  + 16*g8*tr(x*a*x*a + x*x*a*a))


def polar(fn, a, b):
    return expand((fn(a+b)-fn(a)-fn(b))/2)


def words(a, b):
    return (a*a*b*b + b*b*a*a + (a*b+b*a)**2).expand()


def vertex(x, a, b):
    """Coefficients of a²b², (da)²b², a²(db)² and (da)²(db)²."""
    aa, bb, ab, ba = (m.expand() for m in (a*a, b*b, a*b, b*a))
    sym = ab+ba
    w = words(a, b)
    pot = tr(x*w)/24
    h = tr((ab-ba)**2)/48
    pot4 = g6*(4*tr(x)*tr(x*w)/3 + 4*(2*tr(x*aa)*tr(x*bb)+tr(x*sym)**2))
    pot4 += g7*R(16, 3)*(tr(x*a)*tr(x*(a*bb+b*sym))+tr(x*b)*tr(x*(b*aa+a*sym)))
    pot4 += 8*g8*(tr(x*x*w)/12 + (tr(x*a*x*(a*bb+b*sym))+tr(x*b*x*(b*aa+a*sym)))/3
                  + (2*tr(x*aa*x*bb)+tr(x*sym*x*sym))/4)

    def kinetic(a, b, aa, bb):
        d = (bb*a + a*bb - 2*b*a*b).expand()
        e = (bb*x + x*bb + 2*b*x*b).expand()
        return (g4*(16*h*tr(x)-2*tr(aa)*tr(x*bb))
                - g5*(tr(x*(a*d+d*a))/6 + tr(aa*e)/2))

    # Mixed Lorentz products average to (p.k)^2 = p^2 k^2 / 4.
    both = g1*(2*tr(aa)*tr(bb)+tr(ab)**2) + g2*(tr(aa)*tr(bb)/2+R(5, 2)*tr(ab)**2)
    both += g3*(2*tr(aa*bb)+tr(sym*sym)/4)
    return Matrix([pot, h, pot4, kinetic(a, b, aa, bb),
                   kinetic(b, a, bb, aa), both]).applyfunc(expand)


def run(degenerate=False):
    x, fields = modes(degenerate)
    light, heavy = fields[L], fields[N]

    def vals(f):
        return Matrix([f(a) for a in fields])

    m = vals(lambda a: mass(x, a))
    k = vals(lambda a: kin4(x, a))
    v = vals(lambda a: mass4(x, a))
    direct = v - m.multiply_elementwise(k)
    jac = Matrix([list((a*a).diagonal()) for a in fields]).applyfunc(expand)
    fixed = [X, Y, L]

    def retune(raw):
        dq = zeros(3, 1)
        if not degenerate:
            dq = (-jac[fixed, :].inv()*raw[fixed, :]).applyfunc(expand)
        return diag(*dq), (raw + jac*dq).applyfunc(expand)

    # Order-four local displacement and common-log displacement.
    dx, da = retune(direct)
    xl, al = -dx.subs(GAMMA)/2, -da.subs(GAMMA)/2
    mc = v + vals(lambda a: mass(dx, a))
    mcross = polar(lambda a: mass4(x, a)+mass(dx, a), light, heavy)
    assert polar(lambda a: kin4(x, a), light, heavy) == 0

    @lru_cache(None)
    def vertices(i, j):
        a, b = fields[i], fields[j]
        return (*vertex(x, a, b), tr(dx*words(a, b))/24)

    def sigma(i, p, dp=0):
        """One-loop common log and its local variation at external p²=p."""
        val = dval = 0
        for j, b in enumerate(m):
            pot, h, p4, h4, h4b, both, dpot = vertices(i, j)
            # Vary K^-1 M K^-1 and K^-1 M K^-1 M K^-1.
            ds = mc[j] - 2*b*k[j]
            dt = 2*b*mc[j] - 3*b*b*k[j]
            val += b*(pot+(p+b)*h)
            dval += ds*(pot+p*h) + dt*h + b*(dpot+dp*h+p4+p*h4+b*h4b+p*b*both)
        if mcross:
            cross = vertex(x, fields[i], light+heavy)
            for j in (L, N):
                cross -= Matrix(vertices(i, j)[:6])
            dval += mcross*(cross[0]+(p+m[L]+m[N])*cross[1])
        return expand(-2*val), expand(-2*dval)

    mixed = zeros(8, 1)
    for i, a in enumerate(fields):
        raw, mixed[i] = sigma(i, m[i], da[i])
        assert expand(raw+direct[i].subs(GAMMA)/2) == 0
        # Derivative of M4 - p² K4 in the common-log direction.
        dm4 = mass4(x+xl, a)-mass4(x, a)-mass4(xl, a)
        mixed[i] += dm4 - al[i]*k[i] - m[i]*kin4(xl, a)

    if not degenerate:
        assert (m[Z], m[L], m[N], al[Z], al[N]) == (16, 0, 20, -48, -132)
        assert tr(x*light**4) == -R(16, 75) and tr(x*light**3*heavy) == R(88, 75)
        assert mcross.subs(GAMMA) == 16
        fields.append(light+heavy)
        for i, j in ((L, N), (N, L)):
            p = m[i]
            so = (sigma(8, p)[0]-sigma(i, p)[0]-sigma(j, p)[0])/2
            so += polar(lambda a: mass(xl, a), light, heavy)
            assert expand(so) == -8
            mixed[i] -= 2*mcross*so/(m[j]-p)
        fields.pop()
    _, result = retune(mixed)
    d = -result.subs(GAMMA)/4
    if degenerate:
        assert d == Matrix.ones(8, 1)*R(27, 8)
        print("Equal-mass octet at fixed quark masses", d[0])
        return

    j = expand(result[N]-R(11, 4)*result[Z])
    assert [j.coeff(g) for g in COUPLINGS] == [
        -7744, -19360, 1936, 0, -12480, -30976, 242688, 105856]
    assert (d[Z], d[N]) == (R(13114, 3), R(218071, 18))
    assert j.subs(GAMMA) == -4*R(845, 9)
    print("J_Z =", result[Z])
    print("J_N =", result[N])
    print("J =", j)
    print("D_Z, D_N, D =", d[Z], d[N], d[N]-R(11, 4)*d[Z])

    # Example of an order-six analytic direction that survives the tuning.
    _, c = retune(vals(lambda a: 48*tr(x*x*(a*a*x+2*a*x*a+x*a*a))))
    assert c[N]-R(11, 4)*c[Z] == 278784
    print("tr(chi_+^3) response =", c[N]-R(11, 4)*c[Z])


if __name__ == "__main__":
    run(degenerate=True)
    run()
