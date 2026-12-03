"""Certify the six-site neutral band along the hopping path and its physical source overlaps."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, lcm
from pathlib import Path
import sys

import numpy as np
from scipy import linalg, sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lattice' / 'staggered-hadrons'))
from gauss_chain import build_sector, raising_square
from large_probes import low_modes
from probes import bilinear
from refinement_count import GRID, schur_inertia
from twelve_site_frame import checked, positive, rational

G = 2**36
V = 2**42
MIX = 2**32


def exact_action(matrix, vectors):
    """Apply an integral CSR matrix to a dense matrix of arbitrary-size integers."""
    mat = matrix.tocsr()
    result = np.zeros((mat.shape[0],vectors.shape[1]), dtype=object)
    for i in range(mat.shape[0]):
        start, stop = mat.indptr[i:i+2]
        if start != stop:
            entries = mat.data[start:stop].astype(object)
            result[i] = entries @ vectors[mat.indices[start:stop]]
    return result


def propose():
    @lru_cache(maxsize=None)
    def lower_root(cut, before, first, second, col):
        num, den = raising_square(cut, before, first, second, col)
        q = isqrt(num*G**2//den)
        checked(q < 2**52, 'exact root entry storage')
        return q

    sector = build_sector(6,3,lower_root)
    left = [edge.astype(np.int64) for edge in sector.left_hops]
    hops = sum(left, sparse.csr_matrix((980,980),dtype=np.int64))
    diagonal = (144*G*sector.defects.astype(np.int64)
                + 16*G*sector.three_casimir.astype(np.int64))
    h = sparse.diags(diagonal,dtype=np.int64,format='csr') + 27*(hops+hops.T)
    energy, vecs = low_modes(h.astype(float)/(72*G),10)
    x = np.rint(vecs[:,:9]*V).astype(np.int64).astype(object)
    lam = np.rint(energy[:9]*G).astype(np.int64).astype(object)
    mass = 2*sector.defects.astype(np.int64)
    electric_numerator = 2*sector.three_casimir.astype(np.int64)
    return left, h, x, lam, mass*GRID + (electric_numerator*GRID)//9


def check_path_count(left, diagonal):
    """Keep the eighth excitation and the next level apart over the entire interval."""
    roots = sum(left, sparse.csr_matrix((980,980),dtype=np.int64))
    s = F(37,5)
    free_shift = F(135,256)
    interpolation = F(15,128)
    clearance = F(1,25)
    comparison_energies = (s-free_shift-interpolation-clearance, s+interpolation+clearance)
    core = diagonal <= 91*GRID//10
    exterior = np.ones(np.count_nonzero(~core),dtype=bool)
    for step in range(25):
        rounded = roots.copy()
        rounded.data = (rounded.data*step)//(64*(G//GRID))
        # Odd-site parity gives the negative hopping needed by the Schur comparison.
        h = sparse.diags(diagonal,dtype=np.int64,format='csr') - (rounded + rounded.T)
        for energy in comparison_energies:
            center = round(energy*GRID)
            # At most 30 off-diagonal entries per row, each with a root rounding
            # error smaller than 1/G and a coupling rounding smaller than 1/GRID.
            drift = abs(energy-F(center,GRID)) + F(62,GRID)
            count, detail = schur_inertia(h,center,drift,core,exterior)
            checked(count == 9, f'path inertia at hopping {step}/64 and energy {energy}')
            checked(detail['schur_last_negative_upper'] < 0 and
                    detail['schur_first_positive_lower'] > 0, 'strict Schur bounds')


def check_modes(h, x, lam):
    # The exact hopping generator changes each root entry by < 1/G. Each
    # root has at most three entries per row/column and there are ten roots.
    checked(F(3,8)*30/G < F(12,G), 'Hamiltonian grid allowance')
    gx = rational(x.T@x,V**2)
    orthogonality = max(sum(abs(r)) for r in gx-np.eye(9,dtype=int))
    checked(orthogonality < F(1,10**9), 'near-isometric eigenspace witness')
    r = exact_action(h,x) - 72*x*lam[None,:]
    denom = 72*G*V
    for col in r.T:
        checked(F(int(col@col),denom**2) < F(1,2*10**8)**2, 'dyadic residual')
    checked(F(1,2*10**8) + F(12,G)*F(1001,1000) < F(1,10**8), 'physical column residual')
    centers = [F(int(j),G) for j in lam]
    checked(F(-43,100) < centers[0] < F(-42,100), 'vacuum center')
    checked(all(F(41,10) < e < F(47,10) for e in centers[1:6]), 'centers inside light interval')
    checked(all(F(62,10) < e < F(635,100) for e in centers[6:]), 'centers inside upper interval')
    # With absolute intervals (4,4.8), (6.1,6.45), complements have distances
    # at least .1. Projecting each cluster changes its witness by < 3e-7 in
    # operator norm, hence its rank is at least 5 or 3. The independent count
    # of eight excitations leaves these two clusters below the physical cutoff.
    # The free lower bound for the second physical eigenvalue is >3.47, so
    # the residual near -.425 belongs to the ground state. E0 + 7.4 > 6.97.
    # After the count, the next state above the vacuum lies in (4,4.8).
    # Vacuum chord < 1e-9 + sqrt(2)*1e-8/4 < 6e-9. For either spectral
    # band used below, all complementary energies lie at distance > .5
    # from every respective center. Thus ||(I-P) X|| < 2 sqrt(8)*1e-8.
    checked(F(1,10**9)+F(3,2)*F(1,10**8)/4 < F(6,10**9),'vacuum chord')


def centered_sources(left, x):
    vacuum = x[:,[0]]
    forward, reverse = [], []
    for i,edge in enumerate(left):
        f = edge.T if i%2==0 else edge
        forward.append(exact_action(f,vacuum)[:,0])
        reverse.append(exact_action(f.T,vacuum)[:,0])
    c, factor = F(-4,5), F(352,27)**2
    scale = lcm(c.denominator, factor.denominator)
    raw = [scale*w for w in forward]
    for i in (1,2,3):
        raw.append(-int(scale*factor)*reverse[i]+int(scale*c)*forward[i]
                   -scale*(forward[i-1]+forward[i+1]))
    raw = np.column_stack(raw)
    z = V**2*raw - vacuum @ (vacuum.T@raw)
    denom = scale*G*V**3
    checked(3*(factor+abs(c)+2)<520,'exact operator norms')
    # Each source operator changes by < 520/G under root rounding. Its
    # centered physical column changes by at most 520*delta + 521/G
    # + (1+||x0||)*delta*521, where delta is the vacuum chord.
    error_column = 520*F(6,10**9)+F(521,G)+F(201,100)*F(6,10**9)*521
    checked(3*error_column<F(1,10000),'total source error')
    return z,denom


def check_angle(x, z, zden, ratio, target):
    gx = rational(x.T@x,V**2)
    gz = rational(z.T@z,zden**2)
    xz = rational(x.T@z,V*zden)
    b = np.linalg.solve(gx.astype(float),xz.astype(float))
    ints = np.rint(b*MIX).astype(np.int64).astype(object)
    coeff = rational(ints,MIX)
    identity = np.eye(len(gz), dtype=int)
    positive(25*identity - coeff.T@coeff)
    positive(gz - F(8,5)**2*identity)
    defect = gz - xz.T@coeff - coeff.T@xz + coeff.T@gx@coeff
    positive(ratio**2 * gz-defect)
    # ||(1-P)Z a|| <= ratio||Za|| + 5e-7 ||a||. The true Y is
    # within 1e-4. Divide by ||Ya|| >= ||Za||-1e-4||a||.
    eps = F(1,10000)
    loss = (ratio + (eps+F(5,10**7))/F(8,5))/(1-eps/F(8,5))
    checked(1-loss**2 > target, 'physical worst projection')
    return gz


def measurements():
    sector = build_sector(6, 3)
    delta = 44/9
    for hopping in (1/32, 3/8):
        hamiltonian = sector.hamiltonian(2, 2/3, hopping)
        energies, modes = low_modes(hamiltonian, 10)
        vacuum = modes[:, 0]
        forward, reverse = [], []
        for i in range(5):
            even, odd = (i, i+1) if i % 2 == 0 else (i+1, i)
            for dest, src, columns in ((odd, even, forward), (even, odd, reverse)):
                column = bilinear(sector, dest, src, vacuum)
                columns.append(column - vacuum*(vacuum @ column))
        forward = np.column_stack(forward)
        reverse = np.column_stack(reverse)
        corrected = (-(delta/hopping)**2*reverse[:, 1:-1] - (4/5)*forward[:, 1:-1]
                     - forward[:, :-2] - forward[:, 2:])
        strengths = np.sum(corrected**2, axis=0)/3
        print(f't={hopping:g}, normalized strengths {strengths.round(6)}')
        if hopping == 3/8:
            for label, sources, group in (
                ('triplet', corrected, modes[:, 6:9]),
                ('eight states', np.column_stack([forward, corrected]), modes[:, 1:9]),
            ):
                trial, _ = linalg.qr(sources, mode='economic')
                least = linalg.svdvals(group.T @ trial)[-1]**2
                print(f'Measured {label} squared projection {least:.8f}')
            interval = energies[[6, 8]] - energies[0]
            print(f'Measured triplet excitation energies {interval[0]:.6f} to {interval[1]:.6f}.')


def main():
    left,h,x,lam,diagonal = propose()
    check_path_count(left,diagonal)
    check_modes(h,x,lam)
    z,zden = centered_sources(left,x)
    check_angle(x[:,1:],z,zden,F(67,1000),F(995,1000))
    gz = check_angle(x[:,6:],z[:,5:],zden,F(115,1000),F(986,1000))
    # Individually scaled corrected strengths are squared norms divided by 3.
    for value in gz.diagonal():
        checked(F(924,1000)+F(1,10000) < value/3 < F(9403,10000)-F(1,10000),
                'equal-time strengths')
    # The column error, <1e-4/3 by the calculation in centered_sources,
    # changes a strength divided by three by less than .0001 (||Zi||<2).
    print('Eight six-site neutral excitations over 0 <= t <= 3/8 with cutoff clearance >0.04.')
    print('At 3/8 the certified squared projection is >0.986 for the triplet, '
          '>0.995 for all eight, and normalized strengths in (0.9240,0.9403).')
    measurements()


if __name__ == '__main__':
    main()
