"""Four-dimensional SU(2) Wilson samples with exact two-flavour reweighting."""

import argparse
import ctypes
from pathlib import Path
import time

import numpy as np
from scipy.linalg.lapack import zgetrf, zgetri, zgetri_lwork
from threadpoolctl import threadpool_limits


def geometry(space, period):
    shape = (period, space, space, space)
    grid = np.arange(np.prod(shape), dtype=np.int32).reshape(shape)
    forward = np.stack([np.roll(grid, -1, axis=i).ravel() for i in range(4)], axis=1)
    backward = np.stack([np.roll(grid, 1, axis=i).ravel() for i in range(4)], axis=1)
    return shape, np.ascontiguousarray(forward), np.ascontiguousarray(backward)


def gamma_matrices():
    eye = np.eye(2, dtype=complex)
    zero = np.zeros_like(eye)
    pauli = (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]))
    gammas = [np.block([[zero, eye], [eye, zero]])]
    gammas.extend(np.block([[zero, -1j*s], [1j*s, zero]]) for s in pauli)
    return np.array(gammas)


def matrices(q):
    w, x, y, z = np.moveaxis(q, -1, 0)
    u = np.empty(q.shape[:-1] + (2, 2), dtype=complex)
    u[..., 0, 0], u[..., 0, 1] = w-1j*z, -y-1j*x
    u[..., 1, 0], u[..., 1, 1] = y-1j*x, w+1j*z
    return u


def dagger(a):
    return a.conj().swapaxes(-1, -2)


def haar(rng, shape):
    q = rng.normal(size=shape + (4,))
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def gauge_data(u, forward, period):
    v = len(u)
    traces, spatial = [], []
    for mu in range(4):
        for nu in range(mu+1, 4):
            loop = u[:, mu] @ u[forward[:, mu], nu] @ dagger(u[forward[:, nu], mu]) @ dagger(u[:, nu])
            plaq = loop.trace(axis1=-2, axis2=-1).real * .5
            traces.append(plaq.mean())
            if mu:
                spatial.append(plaq.reshape(period, -1).mean(axis=1))
    line = np.tile(np.eye(2, dtype=complex), (v//period, 1, 1))
    for links in u[:, 0].reshape(period, -1, 2, 2):
        line = line @ links
    return np.mean(traces), 1.-np.mean(spatial, axis=0), line.trace(axis1=1, axis2=2).real.mean()*.5


def hopping_action(u, forward, plaquette, mass):
    """Orders 3 and 4 of log(det M)^2 on a periodic spatial side of three."""
    kappa = .5/(4.+mass)
    windings = 0.
    for mu in (1, 2, 3):
        x1 = forward[:, mu]
        x2 = forward[x1, mu]
        cycle = u[:, mu] @ u[x1, mu] @ u[x2, mu]
        windings += cycle.trace(axis1=1, axis2=2).real.sum()/6.
    return 64.*kappa**4*6.*len(u)*plaquette - 128.*kappa**3*windings


def dirac(u, forward, period, mass):
    volume = len(u)
    indices = np.arange(volume)
    matrix = np.zeros((volume, 8, volume, 8), dtype=complex)
    matrix[indices, :, indices, :] = (mass+4.) * np.eye(8)
    for mu, gamma in enumerate(gamma_matrices()):
        sign = np.ones(volume)
        if mu == 0:
            sign[-volume//period:] = -1.
        hop = -.5 * u[:, mu] * sign[:, None, None]
        plus = np.einsum('ab,xij->xaibj', np.eye(4)-gamma, hop).reshape(volume, 8, 8)
        minus = np.einsum('ab,xij->xaibj', np.eye(4)+gamma, dagger(hop)).reshape(volume, 8, 8)
        matrix[indices, :, forward[:, mu], :] += plus
        matrix[forward[:, mu], :, indices, :] += minus
    return np.asfortranarray(matrix.reshape(volume*8, volume*8))


def fermion_data(u, forward, period, mass):
    volume = len(u)
    matrix = dirac(u, forward, period, mass)
    lu, pivots, info = zgetrf(matrix, overwrite_a=True)
    if info:
        raise ArithmeticError(f'Dirac LU failed at pivot {info}')
    logabsdet = np.log(np.abs(lu.diagonal())).sum()
    workspace, info = zgetri_lwork(8*volume)
    inverse, info = zgetri(lu, pivots, lwork=int(workspace.real), overwrite_lu=True)
    if info:
        raise ArithmeticError(f'Dirac inverse failed at pivot {info}')
    g = inverse.reshape(volume, 8, volume, 8)
    squares = sum(np.einsum('iajb,iajb->ij', part, part) for part in (g.real, g.imag))
    squared_slices = squares.reshape(period, -1, period, volume//period).sum(axis=(1, 3))
    times = np.arange(period)
    pion = np.array([squared_slices[(times+lag) % period, times].sum()/volume for lag in times])
    logweight = 2.*(logabsdet-len(inverse)*np.log(4.+mass))
    return logweight, pion


def seed_for(seed, index):
    return int(np.random.SeedSequence([seed, index]).generate_state(1, dtype=np.uint64)[0])


def update_function(library, forward, backward, beta, mass, tilt):
    lib = ctypes.CDLL(str(Path(library).resolve()))
    fn = lib.heatbath_hopping if tilt else lib.heatbath
    ptr = np.ctypeslib.ndpointer
    parameter_types = [ctypes.c_double, ctypes.c_double] if tilt else [ctypes.c_double]
    fn.argtypes = ([ptr(np.float64, flags='C_CONTIGUOUS'), ptr(np.int32, flags='C_CONTIGUOUS'),
                    ptr(np.int32, flags='C_CONTIGUOUS'), ctypes.c_int] + parameter_types
                   + [ctypes.c_int, ctypes.c_uint64])
    fn.restype = None
    kappa = .5/(4.+mass)
    parameters = [beta+tilt*64.*kappa**4, -tilt*128.*kappa**3] if tilt else [beta]
    def update(q, sweeps, seed):
        fn(q, forward, backward, len(q), *parameters, sweeps, seed)
    return update


def run(args):
    shape, forward, backward = geometry(args.space, args.period)
    tag = f'-hop{args.tilt:g}' if args.tilt else ''
    directory = Path(args.out) / f'L{args.space}T{args.period}-b{args.beta:g}-m{args.mass:g}{tag}-s{args.seed}-{args.start}'
    directory.mkdir(parents=True, exist_ok=True)
    update = update_function(args.library, forward, backward, args.beta, args.mass, args.tilt)
    completed = sorted(directory.glob('batch-*.npz'))
    first = len(completed)*args.batch
    if completed:
        with np.load(completed[-1]) as checkpoint:
            if (int(checkpoint['sweeps']) != args.sweeps or int(checkpoint['burn']) != args.burn
                    or len(checkpoint['logweight']) != args.batch):
                raise ValueError('incompatible checkpoint parameters')
            q = checkpoint['last_links'].copy()
    else:
        q = haar(np.random.default_rng(seed_for(args.seed, 0)), (len(forward), 4))
        if args.start == 'cold':
            q[:] = [1., 0., 0., 0.]
        if args.beta or args.tilt:
            update(q, args.burn, seed_for(args.seed, 1))
    start = time.monotonic()
    for i in range(first, args.samples, args.batch):
        if args.deadline_unix is not None and time.time() >= args.deadline_unix:
            break
        records = []
        for index in range(i, i+args.batch):
            seed = seed_for(args.seed, 2+index)
            if args.beta or args.tilt:
                update(q, args.sweeps, seed)
            else:
                q = haar(np.random.default_rng(seed), (len(forward), 4))
            u = matrices(q)
            plaq, glue, polyakov = gauge_data(u, forward, args.period)
            logweight, pion = fermion_data(u, forward, args.period, args.mass)
            logproposal = args.tilt*hopping_action(u, forward, plaq, args.mass) if args.tilt else 0.
            records.append((plaq, glue, polyakov, logweight, pion, logproposal))
        filename = directory / f'batch-{i//args.batch:06}.npz'
        tmp = filename.with_suffix('.partial.npz')
        columns = ('plaquette', 'glue', 'polyakov', 'logweight', 'pion', 'logproposal')
        np.savez_compressed(tmp, **dict(zip(columns, map(np.array, zip(*records)))), last_links=q,
                            burn=args.burn, sweeps=args.sweeps)
        tmp.replace(filename)
        print(f'{directory.name} n={i+args.batch} seconds={time.monotonic()-start:.1f}', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--space', type=int, default=3)
    p.add_argument('--period', type=int, required=True)
    p.add_argument('--beta', type=float, default=1.6)
    p.add_argument('--mass', type=float, default=.15)
    p.add_argument('--seed', type=int, required=True)
    p.add_argument('--start', choices=['cold', 'hot'], required=True)
    p.add_argument('--burn', type=int, default=300)
    p.add_argument('--sweeps', type=int, default=8)
    p.add_argument('--batch', type=int, default=16)
    p.add_argument('--samples', type=int, required=True)
    p.add_argument('--library', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--tilt', type=float, default=0., help='fraction of the order-4 hopping action in the proposal')
    p.add_argument('--deadline-unix', type=float, help='finish at a complete batch after this Unix timestamp')
    args = p.parse_args()
    if (args.mass <= 0 or args.beta < 0 or args.samples <= 0 or args.samples % args.batch
            or args.period < 4 or args.space < 2):
        p.error('requires positive mass, nonnegative beta, T>=4, L>=2 and complete positive batches')
    if args.tilt and (args.space != 3 or args.period <= 4 or not 0. < args.tilt <= 1.):
        p.error('the hopping proposal requires L=3, T>4, and 0<tilt<=1')
    with threadpool_limits(limits=1):
        run(args)
