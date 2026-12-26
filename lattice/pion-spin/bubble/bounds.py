"""Directed interval checks of the spacelike propagator bounds. Uses mpmath."""
from mpmath import iv

iv.dps = 25


def H(a):
    # H(a) = integral_0^infty exp(-a*(exp(v)-1)) dv.
    # Monotone sums through v=11. For the upper tail bound use
    # exp(v) >= exp(11)*(1+v-11) from there on.
    width = iv.mpf(1)/500
    step = iv.exp(width)
    t = iv.mpf(1)
    right = iv.mpf(0)
    for _ in range(11*500):
        t *= step
        last = iv.exp(-a*(t-1))
        right += last
    lo = right*width
    hi = lo+(1-last)*width+last/(a*t)
    return iv.mpf([lo.a,hi.b])


def threshold(R, c, X, T=None):
    R,c,X = map(iv.mpf,(R,c,X))
    cost = X*(1-1/c) - H(1/X) + H(1/(c*R*X))/(R*c*c)
    if T is not None:
        cost -= R*X*(X+T)*iv.exp(-T/X)
    return cost/(16*iv.pi**2)


if __name__ == '__main__':
    a = threshold('.048','.97',600)
    b = threshold('.75','.99',10,130)
    print("Necessary F^2/m^2 for R=.048, c=.97:", a)
    print("Necessary F^2/m^2 for R=.75, s(130)>=.99:", b)
    assert a.a > iv.mpf('.25')
    assert b.a > iv.mpf('.00175')
