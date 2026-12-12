"""Enclose spatial density coverage through oscillator grade three.

Requires python-flint. Run python3 local_density_bounds.py [--gram].
Each interval uses a Chebyshev trial inverse for |D| on the circle, a
uniform continuum residual bound, and Arb ball arithmetic. No oscillator
cutoff is applied to the sources. The measured band alone is finite.
"""
import argparse

from flint import arb, arb_mat, ctx


SHAPES = ('wall', 'centre', 'third')
DENOMINATORS = (2, 4, 8, 16, 128, 1024, 65536)


def projection(shape, delta, N=96):
    """Return a 3x3 list of Arb enclosures of the one-particle projection.

    Intervals in radians are [0,delta], pi/2 +/- delta, or pi/3 +/- delta.
    N is the number of first-kind interpolation nodes on the primary arc.
    """
    if N % 2 or N < 4:
        raise ValueError('use an even interpolation order of at least four')
    pi = arb.pi()
    delta = arb(delta)
    if not (delta > 0 and delta < pi/3):
        raise ValueError('delta outside the test range')
    theta = {'wall': arb(0), 'centre': pi/2, 'third': pi/3}[shape]
    wall = shape == 'wall'
    # Stereographic coordinate t=tan(theta/2)=c+h*x on the primary arc.
    # The wall case includes the reflected part in this same arc.
    a = ((theta-delta)/2).tan()
    b = ((theta+delta)/2).tan()
    c = (b+a)/2 if not wall else arb(0)
    h = (b-a)/2

    # The denominators 1 +/- i*t are bounded below by gap on the
    # Bernstein ellipse. The reflected-arc Cauchy transform is regular
    # there if Re(2*c/h+x) >= separation > 1.
    rho = 1+1/h
    major = (rho+1/rho)/2
    minor = (rho-1/rho)/2
    gap, top = 1-h*minor, 1+c+h*major
    if not (gap > 0 and rho > 1):
        raise ArithmeticError('ellipse reaches a pole')
    if not wall:
        separation = 2*c/h-major
        if not separation > 1:
            raise ArithmeticError('choose a smaller ellipse for this arc')

    def interpolation_error(bound):
        return 4*bound*rho**(1-N)/(rho-1)

    # In the wall case use the even subspace, and only the positive
    # half of the first-kind nodes. The remaining equations are identical.
    count = N//2 if wall else N
    modes = list(range(1, N+1, 2 if wall else 1))
    matrix, rhs, moments = [], [], []
    for j in range(count):
        angle = pi*(2*j+1)/(2*N)
        x = angle.cos()
        t = c+h*x
        z = (1-t*t)/(1+t*t)
        rhs.append([2*f/(1+t*t) for f in (z, 2*z*z-1, 4*z**3-3*z)])
        # D_t applied to h*sin(m acos x)/m is U_{m-1}(x) on this arc.
        u = [arb(1), 2*x]
        for _ in range(2, N):
            u.append(2*x*u[-1]-u[-2])
        if wall:
            matrix.append([u[m-1] for m in modes])
        else:
            y = 2*c/h+x
            s = (y*y-1).sqrt()
            w = -1/(y+s)
            matrix.append([u[m-1]+w**m/s for m in modes])
        # DCT coefficients A_j of f = A_0 + 2 sum A_j T_j give its
        # coefficient on U_{m-1} as A_{m-1} - A_{m+1}.
        moments.append([((angle*(m-1)).cos()
                         - ((angle*(m+1)).cos() if m+1 < N else 0))/count
                        for m in modes])
    rhs = arb_mat(rhs)
    coeff = arb_mat(matrix).solve(rhs)
    u = arb_mat(moments).transpose()*rhs
    error, moment_error = [], []
    for k in range(3):
        bound = 2*top**k/gap**(k+2)
        moment_error.append(interpolation_error(bound))
        tail = 0
        if not wall:
            tail = sum(abs(coeff[j, k])/separation**m
                       for j, m in enumerate(modes))/(separation**2-1).sqrt()
        error.append(interpolation_error(bound+tail))

    length = delta if wall else 2*delta
    cost = (1+b*b)/2/(1-length/pi)
    p = []
    for i in range(3):
        row = []
        for k in range(3):
            factor = arb((i+1)*(k+1)).sqrt()
            # Integrate the trial inverse against the interpolated source.
            value = h*h*factor/(2 if wall else 1)*sum(
                (u[j, i]+arb(0, moment_error[i]))*coeff[j, k]/m
                for j, m in enumerate(modes))
            # The exact inverse has L2 norm at most 1/(1-length/pi).
            # Convert the pointwise line residual back to the circle.
            value += arb(0, 2*factor*length/pi*cost*error[k])
            row.append(value)
        p.append(row)
    for i in range(3):
        for j in range(i):
            if not p[i][j].overlaps(p[j][i]):
                raise ArithmeticError('incompatible transpose enclosures')
            p[i][j] = p[j][i] = (p[i][j]+p[j][i])/2
    return p


def smallest(matrix):
    """Bisect the least eigenvalue of a known positive semidefinite block."""
    size = len(matrix)
    if size == 1:
        return matrix[0][0]
    lower = arb(0)
    upper = min(matrix[i][i].upper() for i in range(size))
    for _ in range(280):
        shift = (lower+upper)/2
        # Sylvester's criterion gives a lower bound if all leading
        # minors are positive. One negative minor gives an upper bound.
        for n in range(1, size+1):
            minor = arb_mat([[matrix[j][k]-(shift if j == k else 0)
                              for k in range(n)] for j in range(n)]).det()
            if minor < 0:
                upper = shift
                break
            if not minor > 0:
                return lower.union(upper)
        else:
            lower = shift
        if upper-lower < upper/10**30:
            break
    return lower.union(upper)


def blocks(p):
    """For each upper grade J, return the minima at particle counts 1..J."""
    a, b, c = p[0][0], p[0][1], p[1][1]
    cross = arb(2).sqrt()*a*b
    two = [[a*a, cross], [cross, a*c+b*b]]
    return [[a], [smallest([r[:2] for r in p[:2]]), a*a],
            [smallest(p), smallest(two), a**3]]


def compare_elliptic(shape, denominator, p, spectra):
    """Optional numerical cross-check, independent of all interval bounds."""
    import mpmath as mp
    import local_density_exact as exact

    def compare(interval, reference):
        if not interval.overlaps(arb(mp.nstr(reference, 160))):
            raise ArithmeticError(f'elliptic comparison failed: {interval}, {reference}')

    delta = mp.mpf(1)/denominator
    g = exact.gram(shape, delta, dps=170)
    for i in range(3):
        for k in range(3):
            compare(p[i][k], g[i, k])
    for j, values in enumerate(spectra, 1):
        reference = exact.coverage_blocks(shape, delta, j, dps=170)
        for x, y in zip(values, reference, strict=True):
            compare(x, y)


def run(shape, denominator, gram=False, compare=False):
    delta = arb(1)/denominator
    p = projection(shape, delta, 96 if denominator <= 4 else 56)
    print(f'{shape}  delta=1/{denominator}')
    if gram:
        for i in range(3):
            print(f'  P[{i+1},:] ', *(x.str(17) for x in p[i]))
    spectra = blocks(p)
    if compare:
        compare_elliptic(shape, denominator, p, spectra)
    for j, parts in enumerate(spectra, 1):
        power = {'wall': 4*j-2, 'centre': 4*j, 'third': 2*j}[shape]
        winner = min(range(j), key=lambda k: parts[k].upper())
        beta = parts[winner]
        if not (beta > 0 and beta < 1 and
                all(beta < x for k, x in enumerate(parts) if k != winner)):
            raise ArithmeticError('undecided particle block')
        if not beta.rad() < beta/10**18:
            raise ArithmeticError('increase interpolation order or working precision')
        print(f'  J={j} particles={winner+1} beta={beta.str(15)}'
              f' beta/delta^{power}={(beta/delta**power).str(15)}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gram', action='store_true', help='also print the Gram matrices')
    parser.add_argument('--compare', action='store_true',
                        help='check the independent elliptic formula with mpmath')
    args = parser.parse_args()
    ctx.prec = 400
    for name in SHAPES:
        for divisor in DENOMINATORS:
            run(name, divisor, args.gram, args.compare)
