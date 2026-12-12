"""Exact scalar certificate for the massless SU(3) colour gap.

Only the Python standard library is needed. The quantities passed to
check() are (lambda, desired lower bound on the sea-complement energy).
"""
from fractions import Fraction as F
from math import isqrt


def trial():
    """Energy A+B*lambda of |f> - sum_k x_k sum_a (a^a_{-k})^2 |f>."""
    x = [F(1, n) for n in (9, 18, 40, 75, 135, 225, 360, 540)]
    norm, free, electric = F(1), F(0), F(0)
    for k, c in enumerate(x, 1):
        v = 4*k*(k+3)
        norm += v*c*c
        free += 2*k*v*c*c
        electric -= 2*c*F(v, 4*k*k)
        n = [36*m + 24*k*(k-m) if m < k else
             4*k*(k+3)**2 if m == k else 36*(2*k-m)
             for m in range(1, 2*k)]
        assert sum(n) == 4*k*v
        electric += c*c*sum(F(y, 2*m*m) for m, y in enumerate(n, 1))
        for i, b in enumerate(x[:k-1], 1):
            electric -= 12*c*b*F(i*i+3*min(i, k-i), (k-i)**2)
    return free/norm, electric/norm


def check(lam, target):
    """Positive Young weights specified backwards in the free grade."""
    J = 64
    scale = 10**7
    t = F(1, 25)

    def up(q):
        return F(-((-q*scale)//1), scale)

    # Above J use d_k=25/(sqrt(25+k^2)+k)^2 exactly. Only upper
    # bounds are needed when checking grades j<=J and the scalar sum.
    modes = range(1, J+1)
    stationary = {k: up(F(25*scale**2, (isqrt((25+k*k)*scale**2)+k*scale)**2))
                  for k in modes}
    tail = 1/(8*t*J**2)
    D = sum(stationary[k]/k for k in modes) + tail
    assert 1-2*lam*t > 0
    assert (1-2*lam*t)*(J+1) - lam*D >= target
    d = {j: stationary.copy() for j in range(2, J+1)}
    for j in range(J, 1, -1):
        cost = sum(d[j][k]/k for k in modes)+tail
        z = up(((target-j)/lam+cost)/(2*j))
        for k in range(1, j):
            allowance = 2-d[j][k]-4*k*k*z
            if j-2*k >= 2:
                assert allowance > 0
                d[j-2*k][k] = up(1/allowance)
                assert 1/d[j-2*k][k] <= allowance
            else:
                assert allowance >= 0
        assert j+lam*(2*j*z-cost) >= target


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O so the inequalities are checked")
    small, large = F(5, 2), F(363, 50)
    # pi > 3.14159
    assert 225 < large*F(314159, 100000)**3
    a, b = trial()
    assert a+small*b < 0 and a+large*b < -F(5087, 1000)
    check(small, F(201, 100))
    check(large, -F(308, 100))
    pi_lo, pi_hi = F(314159, 100000), F(314160, 100000)
    assert 49/pi_hi**3 > F(79, 50) and 144/pi_lo**3 < F(93, 20)
    assert 64/pi_hi**3 > F(2064, 1000) and 64/pi_lo**3 < F(2065, 1000)
    for lam, target, gap in [(F(79, 50), F(11, 4), F(3)),
                             (F(93, 20), F(3, 20), F(3)),
                             (F(2064, 1000), F(64, 25), F(3237, 1000)),
                             (F(2065, 1000), F(64, 25), F(3237, 1000))]:
        check(lam, target)
        assert target - (a+b*lam) > gap
    print("Colour gap / (pi/L) > 2 on (0,15], > 3 on [7,12], > 3.237 at gL=8.")
