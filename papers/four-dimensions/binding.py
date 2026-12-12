"""Critical interplane hopping for the leading SU(2) two-pair channel.

Rational enclosures use an elliptic expansion and Sylvester's criterion.
Optional independent quadrature uses the heat kernel, with no elliptic series.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import comb


def harmonic(n):
    return sum((F(1, k) for k in range(1, n+1)), F(0))


def coefficients(n):
    # g(4+4x) = [A(x) log(4/sqrt(2x)) + B(x)]/(2 pi).
    # w(x)=x(2+x)/(1+x)^2 is the complementary modulus squared.
    a = [F(0)]*(n+1)
    b = [F(0)]*(n+1)
    for k in range(n+1):
        scale = F(comb(2*k, k)**2, 16**k)
        constant = -2*(harmonic(2*k)-harmonic(k))
        for l in range(n-k+1):
            # Coefficient in (2+x)^k/(1+x)^(2k+1).
            v = sum(comb(k, j)*2**(k-j)*(-1)**(l-j)*comb(2*k+l-j, l-j)
                    for j in range(min(l, k)+1))
            a[k+l] += scale*v
            b[k+l] += scale*v*constant
    for j in range(n+1):
        for k in range(1, j+1):
            b[j] += a[j-k]*F((-1)**(k-1), k)*(1-F(1, 2**(k+1)))
    return a, b


def log_unit(t, n=32):
    # 1 <= t <= 2. Bound the positive atanh tail.
    assert 1 <= t <= 2
    z = (t-1)/(t+1)
    value = sum(2*z**(2*k+1)/(2*k+1) for k in range(n))
    tail = 2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return value, value+tail


def pi_bounds():
    def atan(k, n):
        return sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(n))
    return (16*atan(5, 24)-4*atan(239, 9),
            16*atan(5, 25)-4*atan(239, 8))


def mul(u, v):
    products = [a*b for a in u for b in v]
    return min(products), max(products)


def add(*args):
    return sum(a[0] for a in args), sum(a[1] for a in args)


def scale(x, u):
    return mul((x, x), u)


def sub(x, y):
    return add(x, scale(-1, y))


@lru_cache(maxsize=None)
def series(n):
    return coefficients(n)


def moments(w, n=44):
    assert F(1, 16) <= w <= F(2, 25)
    a, b = series(n)
    # log(4/sqrt(2w)) + log(2) = log(32/w)/2.
    big = scale(F(1, 2), add(scale(8, log_unit(F(2))), log_unit(1/(8*w))))
    assert big[1] < 4
    pi_lo, pi_hi = pi_bounds()
    ratio = 5*w
    tail = 32 * ratio**(n+1) / (1-ratio)
    # On |x|=1/5 the coefficient functions have moduli <=4 and <=16.
    # Work with exact expectations s^n for s = sin^2(theta/2).
    out = []
    for j in range(3):
        value = (F(0), F(0))
        for k in range(n+1):
            l = k+j
            m = F(comb(2*l, l), 4**l)
            c = b[k]-a[k]*(harmonic(2*l)-harmonic(l))
            value = add(value, scale(m*w**k, add(scale(a[k], big), (c, c))))
        value = mul(add(value, (-tail, tail)), (1/(2*pi_hi), 1/(2*pi_lo)))
        # Round outwards to keep subsequent rational products short.
        den = 10**20
        out.append((F((value[0]*den).__floor__(), den),
                    F((value[1]*den).__ceil__(), den)))
    s0, s1, s2 = out
    return s0, sub(scale(2, s0), scale(4, s1)), add(scale(4, s0), scale(-16, s1), scale(16, s2))


def minors(eta):
    w = eta**2
    z = 4+2*w
    g, v, vv = moments(w)
    point = lambda x: (x, x)
    h = add(scale(z, g), scale(-w, v), point(-1))
    hh = add(scale(z*z, g), scale(-2*z*w, v), scale(w*w, vv), point(-z))
    hv = sub(scale(z, v), scale(w, vv))
    a, b, d = (sub(point(3/z), g), sub(point(F(8)), hh), sub(point(4/w), vv))
    # Off-diagonal entries are -h, -v, -hv.
    minor = sub(mul(a, b), mul(h, h))
    det = add(mul(minor, d), scale(-2, mul(h, mul(v, hv))),
              scale(-1, mul(a, mul(hv, hv))), scale(-1, mul(b, mul(v, v))))
    return a, minor, det


def heat_radius(eta):
    import numpy as np
    from scipy.integrate import quad_vec
    from scipy.special import ive
    w = eta**2
    def integrand(s):
        # t=s^2/(1-s)^2 maps the entire half-line to a finite interval.
        t = (s / (1-s))**2
        if t > 1e8:
            # Large arguments of the scaled Bessel functions.
            def factors(a):
                q = np.arange(3)
                return (1-(4*q*q-1)/(16*a*t))/np.sqrt(4*np.pi*a*t)
        else:
            def factors(a):
                return ive(np.arange(3), 2*a*t)
        u0, u1, u2 = factors(1)
        z0, z1, z2 = factors(w)
        a = u0**2*z0
        b = 4*u1*u0*z0
        c = 2*u0**2*z1
        d = (4*(u0+u2)*u0 + 8*u1*u1)*z0
        e = 8*u1*u0*z1
        f = 2*u0**2*(z0+z2)
        return 2*s/(1-s)**3 * np.array([[a,b,c],[b,d,e],[c,e,f]])
    g = quad_vec(integrand, 0., 1., epsabs=2e-11, epsrel=2e-11)[0]
    p = np.sqrt([(4+2*w)/3, 1/8, w/4])
    return np.linalg.eigvalsh(g*np.outer(p, p))[-1]


def main():
    for num, sign in ((2657453400, -1), (2657453401, 1)):
        eta = F(num, 10**10)
        values = minors(eta)
        assert values[0][0] > 0 and values[1][0] > 0
        assert scale(sign, values[2])[0] > 0
        print(f"eta = {float(eta):.10f}, bounding leading minors")
        for lo, hi in values:
            print(f"   {float(lo): .14g} .. {float(hi): .14g}")
    for eta in (.1, .2, .26574, .26575, .5, 1):
        eig = heat_radius(eta)
        print(f"heat-kernel check eta={eta:.5f}: largest eigenvalue {eig:.10f}")
        assert (eig > 1) == (eta < .26574534)


if __name__ == "__main__":
    main()
