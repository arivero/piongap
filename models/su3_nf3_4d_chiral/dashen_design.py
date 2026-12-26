"""Minimax linear measurement of the retuned double log. Requires mpmath."""
import mpmath as mp

mp.mp.dps = 60


def basis(degree):
    # y = log(s/s_max), observation F/(h s).
    return [(n, k) for n in range(1, degree // 2)
            for k in range(n + 1 if n > 1 else 1)]


def row(y, terms, derivative=False):
    return [mp.exp(n*y) * (n*y**k + (k*y**(k-1) if k else 0)
                           if derivative else y**k) for n, k in terms]


def design(degree, span):
    terms = basis(degree)
    size = len(terms)
    target = terms.index((2, 2))
    width = mp.log(span)
    def solve(nodes):
        mat = mp.matrix([row(x, terms) for x in nodes])
        alt = mp.matrix([(-1)**i for i in range(size)])
        rhs = mp.eye(size)[:, target]
        c = mp.lu_solve(mat, alt)
        weights = mp.lu_solve(mat.T, rhs)
        return c, weights

    def residual(*xs):
        c, _ = solve([-width, *xs, 0])
        return [mp.fdot(row(x, terms, True), c) for x in xs]

    # Continue in interval width, starting at polynomial Chebyshev points.
    for j in range(1, 21):
        width = mp.log(span) * j/20
        start = ([-width*(1+mp.cos(mp.pi*i/(size-1)))/2
                  for i in range(1, size-1)] if j == 1
                 else [x*j/(j-1) for x in interior])
        interior = list(mp.findroot(residual, tuple(start), tol=mp.mpf('1e-42')))
    nodes = [-width, *interior, mp.mpf(0)]
    # A saturated design may leave the lower part of the interval unused.
    def slope(x, c):
        return mp.fdot(row(x, terms, True), c)
    if slope(nodes[0], solve(nodes)[0]) > 0:
        def free(*xs):
            c, _ = solve([*xs, 0])
            return [slope(x, c) for x in xs]
        nodes = [*mp.findroot(free, tuple(nodes[:-1]), tol=mp.mpf('1e-42')), mp.mpf(0)]
        assert nodes[0] > -width
    assert all(x < y for x, y in zip(nodes, nodes[1:]))
    coeffs, weights = solve(nodes)
    assert slope(nodes[0], coeffs) < mp.mpf('1e-35')
    assert all(abs(slope(y, coeffs)) < mp.mpf('1e-35') for y in nodes[1:-1])
    assert slope(0, coeffs) < 0
    assert max(abs(mp.fdot(row(-width*i/1024, terms), coeffs))
               for i in range(1025)) < 1 + mp.mpf('1e-35')
    gain = mp.norm(weights, 1)
    assert abs(abs(coeffs[target])-gain) < mp.mpf('1e-42')
    equal = [-width*(size-1-i)/(size-1) for i in range(size)]
    baseline = mp.norm(solve(equal)[1], 1)
    # Check all columns independently, including annihilation of lower logs.
    for n, k in terms:
        response = mp.fsum(w*mp.exp(n*y)*y**k for w,y in zip(weights,nodes))
        assert abs(response-int((n,k) == (2,2))) < mp.mpf('1e-42')
    print(degree, span, 'gain', mp.nstr(gain, 12), 'geometric', mp.nstr(baseline, 12))
    for x, w in zip(nodes, weights):
        print('  ', mp.nstr(mp.exp(x), 14), mp.nstr(w, 14))
    return gain


if __name__ == '__main__':
    for ratio in (4, 8, 16, 32, 64):
        for order in (6, 8):
            design(order, ratio)
