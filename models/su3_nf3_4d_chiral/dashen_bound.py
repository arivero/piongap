"""Rational dual certificates on 1/16 <= s/s_max <= 1. Standard library only."""
from fractions import Fraction as Q
from math import comb, factorial, lcm

TERMS = ((1,0), (2,0), (2,1), (2,2), (3,0), (3,1), (3,2), (3,3))
W = Q(277258873, 100000000)
# The partial sum below bounds exp(W) from below.
assert sum(W**i / factorial(i) for i in range(24)) > 16


def verify(c, bound):
    degree = 64
    power = [Q(0)] * (degree+1)
    error = Q(0)
    # x = -log(s/s_max)/W. Expand each exponential about x = 0.
    for a, (n, k) in zip(c, TERMS):
        term = Q(a, 10**10) * (-W)**k
        for i in range(degree-k+1):
            power[i+k] += term
            term *= -n*W / (i+1)
        error += abs(term)
    bern = [sum(power[j]*comb(i,j)/comb(degree,j) for j in range(i+1))
            for i in range(degree+1)]
    cap = Q(c[3], 10**10*bound)-error
    assert cap > 0
    denominator = lcm(cap.denominator, *(v.denominator for v in bern))

    def enclose(b, threshold, depth=0):
        if max(map(abs,b)) < threshold:
            return 1
        assert depth < 24
        # de Casteljau at 1/2 with common denominator multiplied by 2**degree.
        left, right = [], []
        while b:
            left.append(b[0] << (len(b)-1))
            right.append(b[-1] << (len(b)-1))
            b = [v+w for v,w in zip(b,b[1:])]
        limit = threshold << degree
        return (enclose(left, limit, depth+1) +
                enclose(right[::-1], limit, depth+1))

    count = enclose([int(v*denominator) for v in bern],int(cap*denominator))
    print('gain >', bound, 'on', count, 'certified pieces')


if __name__ == '__main__':
    verify([-600692942380, 610692942380, -403858283824, 692141200394], 69)
    verify([-114798705236198, 65893883458941019, 24905745531027876, 3027889299033734,
            -65779074753704820, 40759279012407904, -10831873749550711,
            1429299771244821], 302780)
