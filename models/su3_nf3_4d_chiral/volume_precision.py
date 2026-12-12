"""Propagate a covariance of squared energies to the two volume contrasts.

The example is a design calculation, with no Monte Carlo observations.
The mass and F0 units can be chosen freely provided they are consistent.
"""
import numpy as np

ROW = np.array([-260., -15., 132., 243., -100.])/243
B = np.array([5., 10., 13., 14/3, 14.])
VOLUME = np.array([[1., 0., -1.], [0., 1., -1.]])
K95 = np.sqrt(-2*np.log(.05))  # radius of the 95% normal ellipse in 2D
W = np.array([1., -4., 4.])  # t, t/2, t/4


def design(t, weights, f0):
    """Input order is decreasing scale, j=4,5,6, then X,Y,Z,P,N."""
    scale = np.asarray(weights)*(4*np.pi*f0/np.asarray(t))**2
    return np.kron(scale, np.kron(VOLUME, ROW))


def project(t, weights, f0, masses_squared, cov):
    """For fitted, continuum squared poles. Include cross-volume covariance."""
    h = design(t, weights, f0)
    return h @ masses_squared, h @ cov @ h.T


def noise_caps(cov2, signal):
    """Max noise multiplier at each of the two allocated statistical budgets."""
    a, b = signal
    tests = np.array([[0., 1.], [1., -a/b]])
    radii = K95*np.sqrt(np.diag(tests @ cov2 @ tests.T))
    return np.abs([.05*b, .045*a])/radii


def forecast(x, weights, signal, common=0.):
    # Independent boxes and scales. Within each box a fraction 'common'
    # of the fractional squared-mass variance is a common scale error.
    # This reference covariance is constructed at leading order only.
    f0 = 1.
    t = x*(4*np.pi*f0)**2/14
    leading = np.kron(t, np.tile(B, 3))
    corr = (1-common)*np.eye(5)+common*np.ones((5, 5))
    cov = np.outer(leading, leading)*np.kron(np.eye(3*len(x)), corr)
    h = design(t, weights, f0)
    # Inject exactly the target differences into one pole per box, to
    # test order, shared subtraction, and normalization of the analysis.
    toy = leading.reshape(-1, 3, 5).copy()
    toy[:, :2, 3] += (t[:, None]/(4*np.pi*f0))**2*signal
    y, cov2 = project(t, weights, f0, toy.ravel(), cov)
    np.testing.assert_allclose(y, signal, atol=1e-10, rtol=0)
    np.testing.assert_allclose(h @ leading, 0, atol=1e-10)
    np.testing.assert_allclose(cov2/cov2[0, 0], [[1, .5], [.5, 1]], atol=1e-12)
    return noise_caps(cov2, signal)


def report(shifts):
    signal = VOLUME @ shifts
    a, b = signal
    r = a/b
    print("signals and ratio", a, b, r)
    print("systematic box per contrast", min(.05*abs(b), .045*abs(a)/(1+r)))
    print("LO norm", np.linalg.norm(B*ROW))
    x = .1*.5**np.arange(4)
    for start in range(2):
        u = x[start:start+3]
        np.testing.assert_allclose([W.sum(), W @ u, W @ (u*np.log(u))],
                                   [1., 0., 0.], atol=1e-15)
        print("scales", u, "sum abs(w) x^2", abs(W) @ u**2)
        for common in (0., .9):
            print("common", common, "fractional SD caps", forecast(u, W, signal, common))
    print("single x=.1", forecast(x[:1], [1.], signal))


if __name__ == "__main__":
    # Image shifts checked with positive_volumes.py --arb. Use the full
    # precision shifts from positive_volumes.py for the limiting ratio.
    report(np.array([-.04554982115939687, -.02176681810657630, -.00901996917724210]))
