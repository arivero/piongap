"""Two-momentum inequality. Algebraic identities and outward interval checks."""
import sympy as sp
from mpmath import iv


def algebra():
    w, y, a = sp.symbols('w y a', positive=True)
    # The subtracted linear term has vanishing expectation after the first fit.
    residual = (1/(1+w*y)-1/(1+y)
                + y*(1+a)*(w-1)/((1+y)**2*(1+a*w)))
    rhs = y*(y-a)*(w-1)**2 / ((1+y)**2*(1+a*w)*(1+y*w))
    assert sp.cancel(residual-rhs) == 0

    X = sp.Symbol('X', positive=True)
    kernel = y*(1-y/X)/(1+y)**2
    assert sp.simplify(sp.integrate(kernel, (y,0,X)) - ((1+2/X)*sp.log(1+X)-2)) == 0

    S, d, x, t, u = sp.symbols('S d x t u', positive=True)
    alpha = d/(S-1)
    H = 1-d/S
    mu = 1-d/(S**2*H)
    A = ((1-alpha)/(1+x)+alpha/(S+x))/H
    assert sp.cancel(A.subs(x,0)-1) == 0
    assert sp.cancel(sp.diff(A,x).subs(x,0)+mu) == 0
    b0 = (mu+x/S)/(1+x/(S*H))
    assert sp.cancel((1/A-1)/x-b0) == 0
    gap = (b0.subs(x,t/mu)-b0.subs(x,u/mu))/mu
    factored = (u-t)*(mu-H)/(S*H*mu**2*(1+t/(mu*S*H))*(1+u/(mu*S*H)))
    assert sp.cancel(gap-factored) == 0


def finite():
    b = iv.mpf('0.99')
    h2 = (b/100)**2
    a, c = b, 2*b
    assert a*c > 1 and c/4 < 1
    eps = (1+c)**2/(c*(c-a))*a*c*iv.mpf('1.e-12')
    T, X = iv.mpf(240000), iv.mpf(200)
    delta = (1+9*T)**2/(9*T)*(eps+512*iv.pi**2*h2/T**2)
    assert 0 < delta and delta < 1
    H = (1+2/X)*iv.log(1+X)-2
    upper = (16*iv.pi**2*h2+delta*X/(1-delta)+eps*X**2+X*(T+X)*iv.exp(-T/X))/((1-X/T)*H)
    assert upper < iv.mpf('0.00687')
    print('D upper bound:', upper)


def sharp(power):
    S = iv.mpf(10)**power
    f = iv.mpf('0.1')
    d = 16*iv.pi**2*f**2/iv.log(S)
    H = 1-d/S
    mu = 1-d/(S**2*H)
    alpha = d/(S-1)
    cap = mu**2*(alpha*S*iv.log(S)-(1+d)*iv.log(1+d))/(16*iv.pi**2*H)
    assert 0 < cap and cap < f**2
    D = 1-1/((1+d)*H)

    def slope(x):
        return (mu+x/(mu*S))/(1+x/(mu*S*H))/mu

    t,u = 1,2
    # Stable factorization of mu-H keeps very small heavy-pole weights visible.
    delta = (u-t)*d*(1-1/(S*H))/(S**2*H*mu**2*(1+t/(mu*S*H))*(1+u/(mu*S*H)))
    e = u*delta/((1+u*slope(t))*(1+u*slope(u)))
    assert 0 < e and e < 1
    ratio = D*iv.log(1/e)/(32*iv.pi**2*f**2)
    print('S=10^%d, limiting-ratio comparison:' % power, ratio)
    return ratio


if __name__ == '__main__':
    iv.dps = 35
    algebra()
    finite()
    for power in (4,16,64,256,1024):
        last = sharp(power)
    assert iv.mpf('0.99') < last and last < iv.mpf('1.01')
