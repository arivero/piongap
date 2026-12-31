#!/usr/bin/env python3
"""Rest-frame N=2 test, baryon decay budgets and threshold slopes.

Run with Python 3 and SymPy. References, conventions and limitations are
in baryon-breaking.md. This calculation uses no fit to baryon or lepton data.
"""
from fractions import Fraction as F
from math import pi, sqrt
from sympy import Matrix, Rational, SparseMatrix, eye, kronecker_product, simplify, zeros
from sympy import sqrt as root


def create(i):
    """Exterior multiplication, mode order (up,+), (down,+), (up,-), (down,-)."""
    return SparseMatrix(16, 16, {
        (s | 1 << i, s): (-1)**((s & ((1 << i)-1)).bit_count())
        for s in range(16) if not (s >> i) & 1
    })


def norm2(x):
    return simplify((x.H*x)[0])


def su2(size):
    j = Rational(size-1, 2)
    plus = zeros(size)
    for i in range(1, size):
        plus[i-1, i] = root(i*(2*j+1-i))
    return Matrix.diag(*[j-i for i in range(size)]), plus


def total_casimir(z, up, z0, up0):
    kron = kronecker_product
    jz = kron(z0, eye(16)) + kron(eye(z0.rows), z)
    jp = kron(up0, eye(16)) + kron(eye(z0.rows), up)
    return jz*jz+(jp*jp.T+jp.T*jp)/2


def check_multiplets():
    c = [create(i) for i in range(4)]
    for i in range(4):
        for j in range(4):
            assert c[i]*c[j].T + c[j].T*c[i] == eye(16)*int(i == j)
            assert c[i]*c[j] + c[j]*c[i] == zeros(16)
    number = [x*x.T for x in c]
    level = sum(number, zeros(16))
    iz = (number[0]+number[1]-number[2]-number[3])/2
    jz = (number[0]-number[1]+number[2]-number[3])/2
    ip = c[0]*c[2].T+c[1]*c[3].T
    jp = c[0]*c[1].T+c[2]*c[3].T
    electric = iz+eye(16)-level/2
    for i in range(4):
        assert electric*c[i]-c[i]*electric == (-int(i >= 2))*c[i]
    vac = eye(16)[:, 0]
    pip, pim = c[0]*c[1]*vac, c[2]*c[3]*vac
    pi0 = ip*pim/root(2)
    assert ip*pi0 == root(2)*pip
    for x in (pip, pi0, pim):
        assert norm2(x) == 1 and norm2(jp*x) == norm2(jp.T*x) == 0
    q = c[0]
    for x in (pim, pi0, pip):
        assert norm2(q*x)+norm2(q.T*x) == 1
    assert [norm2(q*x) for x in (pim, pi0, pip)] == [1, Rational(1, 2), 0]
    assert [norm2(c[2]*x) for x in (pim, pi0, pip)] == [0, Rational(1, 2), 1]
    assert iz*q*pim == -q*pim/2 and iz*q*pi0 == q*pi0/2
    print("Clifford algebra and meson squared amplitudes (neutral charge): 1, 1/2, 0")

    # Wedge powers as (twice-spin, twice-isospin) irreps.
    wedge = [[(0, 0)], [(1, 1)], [(2, 0), (0, 2)], [(1, 1)], [(0, 0)]]

    def product(j0, i0, k):
        return [(s, f) for j, i in wedge[k]
                for s in range(abs(j-j0), j+j0+1, 2)
                for f in range(abs(i-i0), i+i0+1, 2)]

    options = []
    # The required singlet at level k fixes (j0,i0) to a summand of that level.
    for k in range(4):
        for j0, i0 in wedge[k]:
            if (2, 2) in product(j0, i0, k) and (1, 1) in product(j0, i0, k+1):
                options.append((16*(1+j0)*(1+i0), k, j0, i0))
    assert sorted(options) == [(48, 2, 0, 2), (48, 2, 2, 0),
                               (64, 1, 1, 1), (64, 3, 1, 1)]
    print("single irreps allowed by content (dimension, initial level, 2J0, 2I0):",
          sorted(options))

    # Couple the wedge triplet to either an isospin-one or spin-one Clifford base.
    up, mid, down = [eye(3)[:, i] for i in range(3)]
    spin_minus = c[1]*c[3]*vac
    spin_zero = jp*spin_minus/root(2)
    spin_plus = jp*spin_zero/root(2)
    kron = kronecker_product
    qq = kron(eye(3), q)
    triplet, singlet = su2(3), (zeros(3), zeros(3))
    for label, jr, ir, basis, dd in (
        ("isospin", singlet, triplet, (pim, pi0, pip), spin_minus),
        ("spin", triplet, singlet, (spin_minus, spin_zero, spin_plus), pim),
    ):
        j2 = total_casimir(jz, jp, *jr)
        i2 = total_casimir(iz, ip, *ir)
        low, zero, high = basis
        source = (kron(up, low)-kron(mid, zero)+kron(down, high))/root(3)
        polar = kron(down, dd)
        for casimir in (j2, i2):
            assert casimir*source == zeros(48, 1)
            assert casimir*polar == 2*polar
            assert casimir*qq*source == Rational(3, 4)*qq*source
        assert norm2(qq*source) == Rational(1, 2)
        out = qq*polar
        active, inert = (i2, j2) if label == "isospin" else (j2, i2)
        assert inert*out == Rational(3, 4)*out
        high_part = (active-Rational(3, 4)*eye(48))*out/3
        assert active*high_part == Rational(15, 4)*high_part
        assert norm2(out) == 1 and norm2(high_part) == Rational(1, 3)
        assert norm2(out-high_part) == Rational(2, 3)
        print(f"48-state {label} triplet base: ud=1/2, polarized dd=2/3 + 1/3")
    # Nonminimal escape: level 3 on a (1/2,1/2) base.
    # Couple each doublet to a singlet and choose the extreme state for dd.
    top = c[0]*c[1]*c[2]*c[3]*vac
    holes = [a.T*top for a in c]
    sing = sum((kron(eye(4)[:, a], holes[a]) for a in range(4)), zeros(64, 1))/2
    extreme = kron(eye(4)[:, 3], holes[0])
    qq = kron(eye(4), q)
    assert norm2(qq*sing) == Rational(1, 4) and norm2(qq*extreme) == 1
    for z, plus, isospin in ((jz, jp, False), (iz, ip, True)):
        r, s = su2(2)
        rr = (kron(r, eye(2)), kron(s, eye(2))) if isospin else (kron(eye(2), r), kron(eye(2), s))
        casimir = total_casimir(z, plus, *rr)
        assert casimir*sing == zeros(64, 1) and casimir*extreme == 2*extreme
    print("64-state level-3 escape: ud=1/4, polarized dd=1 and no extra final spin/isospin")


HBAR = 6.582119569e-25  # GeV s
YEAR = 365.25*86400
MN, MP, ML, MS = 0.9395654219, 0.93827208943, 1.115683, 1.192642
E, MU, TAU = 0.00051099895069, 0.1056583755, 1.77693
PI, PI0, K = 0.13957039, 0.1349768, 0.493677
MB, TB = 5.27941, 1.637e-12


def phase(m, x, y):
    assert m > x+y
    return sqrt((1-((x+y)/m)**2)*(1-((x-y)/m)**2))


def decay_bounds():
    # Partial lifetimes in seconds. Only the last row spends a total lifetime.
    channels = (
        ("n -> pi- e+", MN, PI, E, 5.3e33*YEAR),
        ("n -> pi- mu+", MN, PI, MU, 3.5e33*YEAR),
        ("n -> K- e+", MN, K, E, 1.7e31*YEAR),
        ("n -> pi0 nu", MN, PI0, 0, 1.4e33*YEAR),
        ("p -> pi0 e+", MP, PI0, E, 2.4e34*YEAR),
        ("p -> pi+ nu", MP, PI, 0, 3.5e32*YEAR),
        ("Lambda -> pi- e+", ML, PI, E, 2.617e-10/4e-7),
        ("Lambda -> pi- mu+", ML, PI, MU, 2.617e-10/6e-7),
        ("Lambda -> K- e+", ML, K, E, 2.617e-10/2e-6),
        ("Sigma0 -> pi- e+ (total only)", MS, PI, E, 7.4e-20),
    )
    print("channel | g_max | reduced overlap for sqrt(F)=m | unit overlap sqrt(F)_min [GeV]")
    for name, m, meson, lepton, time in channels:
        k = m*phase(m, meson, lepton)*(1+(lepton**2-meson**2)/m**2)/(32*pi)
        g = sqrt(HBAR/(k*time))
        a = g*m*m/abs(meson**2-lepton**2)
        print(f"{name:31s} {g:.6g}  {a:.6g}  {m/sqrt(a):.6g}")
    print("charged B lower bounds [GeV] under the full-row point coupling")
    for m in (0, MN, ML, MS):
        rates = [MB**5/(16*pi)*(1-(l/MB)**2)**2*phase(MB, l, m)
                 * (1-((l+m)/MB)**2) for l in (E, MU, TAU)]
        assert min(rates) == rates[-1] and min(rates) > 0
        floor = (min(rates)*TB/HBAR)**0.25
        if not m:
            assert abs(floor-3346.72) < .01
        print(f"mass={m:.6f}: sqrt(F) >= {floor:.3f}")


def thresholds():
    for nf in (3, 5, 6):
        b2, b1, bs = 6-nf, 9-nf, F(33-2*nf, 3)
        exponents = (F(b2, 9), F(b1-b2, 9), (bs-b1)/9, F(2*(nf-3), 27))
        assert sum(exponents) == 1
        print(f"Nf={nf}: powers on (UV scale, adjoint, soft, all heavy quarks):",
              *(str(x) for x in exponents))
    print("2+1 flavour lattice inputs in GeV, fixed RGI light quark masses")
    # Hu et al. arXiv:2411.18402v2, Table III, M and H_a with stat/sys errors.
    # H_a already contains the covariance of M and the sigma terms.
    for name, mass, residual, stat, sys in (
        ("N", .9376, .8434, .0217, .0087),
        ("Lambda", 1.1149, .9179, .0193, .0082),
        ("Sigma", 1.1783, .9252, .0163, .0068),
    ):
        a = residual/mass
        print(f"{name}: H_a/M={a:.6f}, separate log slopes {a/3:.6f}, "
              f"combined {2*a/3:.6f}, one-threshold mass response "
              f"{residual/3:.6f} +- {stat/3:.6f} +- {sys/3:.6f} GeV")
    # RQCD, arXiv:2211.03744, octet BChPT FV masses and sigma terms.
    for mass, light, strange in ((941.7, 43.9, 16), (1110, 28.2, 144), (1188.4, 25.9, 229)):
        print(f"RQCD one-threshold response: {(mass-light-strange)/(3*mass):.6f}")
    print("Hyperon to nucleon response ratios:", .9179/.8434, .9252/.8434)
    mbar = 2.4e18
    print("Supergravity checks:", MN**2/(sqrt(3)*mbar)*1e9, "eV,",
          sqrt(MN*sqrt(3)*mbar), "GeV")


if __name__ == "__main__":
    check_multiplets()
    decay_bounds()
    thresholds()
