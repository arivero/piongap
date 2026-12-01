"""Free Fourier and local gauge controls for the finite-box measurement."""

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from wilson import dagger, dirac, fermion_data, gamma_matrices, gauge_data, geometry, haar, hopping_action, matrices


def main():
    mass, period = .15, 4
    shape, forward, backward = geometry(2, period)
    gamma = gamma_matrices()
    eye = np.eye(4)
    for i in range(4):
        for j in range(4):
            np.testing.assert_allclose(gamma[i]@gamma[j]+gamma[j]@gamma[i], 2*(i==j)*eye)
    rng = np.random.default_rng(625300)
    u = matrices(haar(rng, (len(forward), 4)))
    g = matrices(haar(rng, (len(forward),)))
    rotated = g[:, None] @ u @ dagger(g[forward])
    dmat = dirac(u, forward, period, mass)
    g5 = np.kron(np.eye(len(forward)), np.kron(np.linalg.multi_dot(list(gamma)), np.eye(2)))
    np.testing.assert_allclose(g5@dmat@g5, dagger(dmat), atol=1e-12)
    for a, b in zip(fermion_data(u, forward, period, mass), fermion_data(rotated, forward, period, mass)):
        np.testing.assert_allclose(a, b, atol=2e-12)
    for a, b in zip(gauge_data(u, forward, period), gauge_data(rotated, forward, period)):
        np.testing.assert_allclose(a, b, atol=2e-12)
    # A single-link change in the action tests both orientations of all six staples.
    x, mu = 5, 2
    staple = np.zeros((2, 2), dtype=complex)
    for nu in range(4):
        if nu == mu:
            continue
        xm, xp, xb = forward[x, mu], forward[x, nu], backward[x, nu]
        staple += u[x, nu]@u[xp, mu]@dagger(u[xm, nu])
        staple += dagger(u[xb, nu])@u[xb, mu]@u[forward[xb, mu], nu]
    original = gauge_data(u, forward, period)[0]
    change = matrices(haar(rng, ())) - u[x, mu]
    u[x, mu] += change
    final = gauge_data(u, forward, period)[0]
    np.testing.assert_allclose((final-original)*6*len(forward), (change@dagger(staple)).trace().real/2,
                               atol=1e-12)

    volume = len(forward)
    identity = np.broadcast_to(np.eye(2, dtype=complex), (volume, 4, 2, 2))
    logweight, pion = fermion_data(identity, forward, period, mass)
    x = np.indices(shape).reshape(4, -1).T
    momenta = 2*np.pi*(x+np.array([.5, 0., 0., 0.]))/np.array(shape)
    sine = np.sin(momenta)
    real = mass+(1.-np.cos(momenta)).sum(axis=1)
    denom = real**2+(sine**2).sum(axis=1)
    expected_log = 8*np.log(denom).sum()-2*(8*volume)*np.log(4.+mass)
    np.testing.assert_allclose(logweight, expected_log, atol=2e-12)
    coefficients = (real[:, None, None]*eye - 1j*np.einsum('pi,iab->pab', sine, gamma))/denom[:, None, None]
    propagator = np.einsum('xp,pab->xab', np.exp(1j*x@momenta.T), coefficients)/volume
    expected_pion = 2.*(np.abs(propagator)**2).reshape(period, -1).sum(axis=1)
    np.testing.assert_allclose(pion, expected_pion, atol=2e-12)
    shape3, f3, _ = geometry(3, 6)
    links = matrices(haar(rng, (len(f3), 4)))
    kappa = .5/(4.+mass)
    h = 2.*(4.*sparse.eye(8*len(f3), format='csr') - sparse.csr_matrix(dirac(links, f3, 6, 0.)))
    h2 = h@h
    traces = h2.multiply(h.T).sum()*kappa**3/3. + h2.multiply(h2.T).sum()*kappa**4/4.
    h_exact = hopping_action(links, f3, gauge_data(links, f3, 6)[0], mass)
    np.testing.assert_allclose(-2.*traces, h_exact, atol=2e-12)
    x, mu = 5, 2
    old = links[x, mu].copy()
    linkstep = matrices(haar(rng, ())) - old
    x1, x2 = f3[x, mu], f3[f3[x, mu], mu]
    wind_change = (linkstep@links[x1, mu]@links[x2, mu]).trace().real/2.
    old_plaq = gauge_data(links, f3, 6)[0]
    links[x, mu] += linkstep
    new_plaq = gauge_data(links, f3, 6)[0]
    predicted = 64.*kappa**4*(new_plaq-old_plaq)*6.*len(f3)-128.*kappa**3*wind_change
    np.testing.assert_allclose(hopping_action(links, f3, new_plaq, mass)-h_exact, predicted, atol=2e-12)
    print('Free determinant/pion, gauge covariance, gamma5 Hermiticity, staples and hopping traces passed.')


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
