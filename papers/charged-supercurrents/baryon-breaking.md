---
title: "Can supersymmetry breaking set the baryon mass scale?"
subtitle: "The neutron, two strange channels and a test across the research projects"
date: "15 December 2026 · Revised 1 January 2027"
---

[PDF](baryon-breaking.pdf) · [Representation, decay and response calculations](baryon_breaking.py) · [Earlier current construction](neutron-current.md)

## Three different identifications

A neutron can have the quantum numbers removed by a current, be
a pole in that current, or acquire its mass from a threshold in a
theory with supersymmetry. These are three experimentally different
claims. The third one survives even if the first two fail. The
interesting scale question is which input can be eliminated, and
which additional measurement will then be predicted.

We develop three tests.

1. In a reference theory with global diagonal isospin, one component
   of a doublet of supercharges has all four required weights.
   Ordinary strong isospin with singlet leptons fails this test.
   A rest-frame construction gives a $2:1$ pion transition ratio
   and predicts an additional spin or isospin channel in the
   smallest common diquark multiplets.
2. A physical neutron pole at an unsuppressed pion–lepton vertex
   faces the crossed search $n\to\pi^- e^+$. The single-chirality
   bound is $|g|<2.10\times10^{-32}$ in the point-vertex convention
   below. We calculate what this implies for the pole term of a
   broken Ward identity, including the regular part that can
   invalidate a pole-only inference.
3. Two heavy supersymmetry thresholds can affect the entire QCD
   spectrum. The simple three-flavour matching law gives logarithmic
   mass responses of about $0.300,0.274,0.262$ for $N,\Lambda,\Sigma$
   to either threshold in one illustrative model. A completion
   preserving a continuous R charge changes the answer. Each number
   measures the effect of a fractional variation of one heavy mass.
   A decomposition of the rest energy would require a whole path.

The [reproducible calculation](baryon_breaking.py) constructs
finite representations and evaluates the decay and scale formulas.
Sections 2–3 are algebraic tests. Sections 4–5 distinguish empirical
bounds, conditional couplings and one-loop scale matching. Section 6
collects the project-specific inputs and discriminating measurements.

## 1. What is the particle called?

A Goldstino **is** the Nambu–Goldstone excitation for a broken
fermionic symmetry. Its characteristic transformation has a
constant shift $\delta\eta_\alpha=F\epsilon_\alpha+\cdots$.
It requires no separate spontaneously broken bosonic generator.
The distinction appears explicitly in the footnote on page 2 of
[Bardeen, Taylor and Zachos, *Mass Formula for Pseudogoldstone Fermions in Broken Supersymmetry*](https://lss.fnal.gov/archive/1983/pub/Pub-83-051-T.pdf#page=2).

| Situation | Name and diagnostic |
|:--|:--|
| Spontaneously broken rigid SUSY in a Lorentz invariant vacuum | A **Goldstino**, the massless spin-$1/2$ pole with nonzero residue in the broken supercurrent. |
| A small explicit deformation lifts the pole, or an approximate independent SUSY of another sector is lifted | A **pseudo-Goldstino**. Trace it to a Goldstino in the limit that removes the lifting. |
| A scalar partner of the Goldstino in a linear chiral description | The **sgoldstino**. The scalar can be heavy. |
| A fermion in the supermultiplet of an ordinary Goldstone boson | A **quasi-Nambu–Goldstone fermion** in the terminology of the composite literature. Its mass protection can depend on both chiral symmetry and SUSY. |
| Broken local supersymmetry | The **super-Higgs mechanism** supplies longitudinal helicities to a massive spin-$3/2$ **gravitino**. |

See the [sgoldstino discussion](https://arxiv.org/pdf/1110.5939#page=2),
the [1983 composite fermion construction](https://doi.org/10.1103/PhysRevLett.51.1737)
and the [multisector calculation](https://arxiv.org/pdf/1102.2386#page=2).
A theory with two weakly coupled breaking sectors can preserve just
one diagonal rigid supersymmetry of the action. Its spontaneous
breaking leaves a massless combination and can give an orthogonal
fermion a mass. This situation differs from two exact supercharges
of one extended algebra. A sequence of spontaneous breakings in an
exact rigid theory does not by itself lift the Goldstini.

A supercharge is a generator. For a conserved one,
$[H,Q]=0$, so a nonzero matrix element between discrete energy
eigenstates requires equal energies. A massive **supermultiplet**
is a representation on states of positive invariant mass. BPS
shortening is the annihilation of a particular state by some
supercharges at saturation of a central charge bound. It makes
no assertion that those supersymmetries are broken by the vacuum.

### Two limits that matter for a baryon

Let $\epsilon$ multiply an explicitly SUSY-violating perturbation
$\mathcal H_1$ of a spontaneously broken rigid theory. In the
single Majorana convention of [Bardeen, Taylor and Zachos, Eq. (1.1)](https://lss.fnal.gov/archive/1983/pub/Pub-83-051-T.pdf#page=2),
the first-order mass reads
$$
 m_{\rm pseudo}=\frac{\epsilon}{4f^2}
 \langle 0|\{\bar Q^a,[\mathcal H_1(0),Q^a]\}|0\rangle
 +O(\epsilon^2).                                                  \tag{1}
$$
The spinor contraction and $f$ follow that paper. The numerator
has mass dimension five and $f$ dimension two. The right side
needs the **explicit** perturbation as well as an independently
normalized spontaneous order parameter. At $\epsilon=0$ the pole
goes to zero mass at nonzero $f$. Restoring the vacuum symmetry
by sending $f\to0$ is a different limit. A fermion whose mass
depends on $f$ need never have had a Goldstino pole.

With exact unbroken global $R=B-L$, a Weyl mode of charge one
cannot receive a Majorana mass. An $R$-preserving Dirac mass
requires an independent Weyl mode of charge minus one.
The Hermitian adjoint of the first field adds no such independent
degree of freedom. In particular two left-handed generators of
the **same** $R$ weight give no opposite-weight pair by themselves.
A charged application of (1) would require an appropriate mass
matrix, its two helicity residues and an allowed pairing. The
one-field formula alone cannot assign a Dirac mass to the neutron.

## 2. Which supersymmetry is broken?

Use the two-supercharge Ward matrix in a canonical field basis.
In a rigid description the matrix of inner products of the
inhomogeneous fermion shifts is positive semidefinite,
$$
 W_{IJ}=\sum_a f_{aI}^* f_{aJ},\qquad I,J=1,2 .
$$
Its kernel consists of unbroken combinations. In the ordinary
positive-norm algebra with well-defined charges, no surface
extension and a translation-invariant rest vacuum, the norm
identity for each linear combination is proportional to the same
vacuum energy times the squared length of that combination.
It allows zero or full breaking. A partial breaking in flat space
needs extra structure. For example, in the rigid electric and
magnetic Fayet–Iliopoulos construction the local Ward matrix
takes the form
$$
 W=V{\bf1}+\boldsymbol{\xi}\cdot\boldsymbol{\sigma},\qquad
 \operatorname{spec} W=\{V-|\boldsymbol{\xi}|,V+|\boldsymbol{\xi}|\}.
                                                                    \tag{2}
$$
At $V=|\boldsymbol{\xi}|>0$ the rank is one. The additional
constant in the current algebra matters to the vacuum argument.
See [Andrianopoli et al., §2](https://arxiv.org/pdf/1501.07842#page=2)
and the explicit [massless Goldstino, Eq. (24)](https://arxiv.org/pdf/hep-th/9512006#page=8).
In local Minkowski $\mathcal N=2\to1$ supergravity, one gravitino
stays massless. The other belongs to a massive $\mathcal N=1$
multiplet of spins $(3/2,1,1,1/2)$. The physical spinor in that
multiplet is distinct from the absorbed mode
[Louis, Smyth and Triendl, §3](https://arxiv.org/pdf/0911.5077#page=8).
An identification using that spinor would also have to identify
the other three particles and their common mass in the unbroken
$\mathcal N=1$ limit.

For orientation, in canonical F-term $\mathcal N=1$ supergravity
with the tree vacuum energy tuned to zero,
$m_{3/2}=|F|/(\sqrt3\,\bar M_{\rm Pl})$
[Martin, Eq. (7.5.6)](https://arxiv.org/pdf/hep-ph/9709356#page=82).
Using $\bar M_{\rm Pl}=2.4\times10^{18}$ GeV, setting
$\sqrt{|F|}=m_n$ gives $m_{3/2}\simeq2.1\times10^{-10}$ eV.
Setting $m_{3/2}=m_n$ instead requires
$\sqrt{|F|}\simeq2.0\times10^9$ GeV. Neither convention turns
a spin-$3/2$ field into the neutron.

### A consequence for two interpretations of the four arrows

The proposed neutral odd insertion lowers $B-L$ by one,
$$
 [ud]_{\bar3}\to\bar d,\quad [dd]_{\bar3}\to\bar u,\qquad
 M^-\to e^-,\quad M^0\to\nu .                                   \tag{3}
$$
The first two changes have $(\Delta B,\Delta L)=(-1,0)$ and
the last two $(0,+1)$. The first two remove $udd$ flavour.
The [earlier calculation, §§1–3](neutron-current.md) exhibited a
mixed contact in a finite model.

There are two distinct ways to introduce a second supercharge.

* **Two neutral weights.** Let $Q_B$ and $Q_L$ have the two
  different $(B,L)$ weights. If $B$ and $L$ are separately
  preserved by the vacuum, $W_{BL}=0$. A rank-one matrix with a
  surviving supercharge having both components nonzero instead
  requires $|W_{BL}|^2=W_{BB}W_{LL}\ne0$. Thus preserving both
  numbers separately prevents this mixed survivor. A direction
  changing $B$ and $L$ together would allow the off-diagonal entry.
  Also, two sector charges squaring separately to two different
  Hamiltonians do not constitute an extended SUSY of the whole
  system. Check the same translation on independent probes.
* **A doublet under a global rotation.** Let both charges have
  $R=-1$ and transform as a doublet of an $SU(2)_X$. If that
  group preserves the vacuum and the Ward identity, Schur's
  lemma gives $W\propto{\bf1}$. A rank-one step must select
  a direction, for example by a triplet as in (2). The neutral
  member and its charged companion are calculable in this case.

In a two-stage model distinguish the kernel lost at the first
step from the one lost at the second. A nonzero measured mass
splitting alone cannot determine either rank.

## 3. A constructive test of the doublet

### Isospin determines which neutral current to look for

Suppose first that the exact symmetry is ordinary strong isospin,
the leptons are singlets, $[ud]$ is the scalar isosinglet and
$M$ is the pion triplet. The first arrow in (3) requires an
operator of isospin $1/2$. Taking a pion to a lepton singlet
requires isospin one. A single irreducible tensor cannot do both.

For a positive control turn off electromagnetic gauging and posit
instead a global $SU(2)_X$ acting simultaneously on $(u,d)$ and
$(\nu,e)$. Its identification with the doublet automorphism of
the supercharges is a hypothesis. On these nonstrange states set
$$
 Q_{\rm em}=I_3^X+\tfrac12 R,\qquad
 [R,Q_{\alpha i}]=-Q_{\alpha i},\quad
 [I_3^X,Q_{\alpha i}]=i\,Q_{\alpha i},\quad i=\pm\tfrac12 .       \tag{4}
$$
In (4) $i$ denotes a real weight. The $+1/2$ component has
electric charge zero. It sends $I_3=0$ to $+1/2$ in $ud\to\bar d$
and $\pi^0\to\nu$, and $-1$ to $-1/2$ in $dd\to\bar u$ and
$\pi^-\to e^-$. The second component has electric charge $-1$.
It requires the companion arrows $ud\to\bar u$, $\pi^0\to e^-$
and $\pi^+\to\nu$ when the corresponding reduced matrix elements
are present. Its vacuum pole in the conjugate orientation has
proton-like charge, the neutral one neutron-like charge.
This determines weights only. In particular lepton fields can
share some of these weights.

An ordinary rigid symmetry of the physical gauge-invariant algebra
must have a gauge-neutral charge. Gauging electromagnetism in this
example obstructs the charged generator. If one exact physical
charge survives a first step while electromagnetism remains gauged
in that sense, the survivor must be the neutral one. The prospective
neutral broken current would then be associated with the **second**
step. Explicit loss of the charged generator on gauging is not itself
spontaneous partial breaking. The current algebra, breaking terms
and gauging have to be specified separately.

### An exact massive representation and a leakage prediction

Take the ordinary massive, long, zero-central-charge $\mathcal N=2$
algebra at rest. This tests the reference representation before
breaking. Write $Q_{s,i}=\sqrt{2M}\,c_{s,i}^\dagger$ on a common
mass $M>0$, with four normalized fermionic oscillators transforming
as $(\tfrac12,\tfrac12)$ under spin and $SU(2)_X$. List spin and
isospin by their angular momenta. The exterior powers of this
space at levels $k=0,\ldots,4$ are
$$
 (0,0),\quad (\tfrac12,\tfrac12),\quad (1,0)\oplus(0,1),\quad
 (\tfrac12,\tfrac12),\quad(0,0).                                 \tag{5}
$$
This is the standard massive oscillator construction
[Balasubramanian et al., Eq. (5.5) and Table 2](https://arxiv.org/pdf/2209.06446#page=25).
Tensor every level with a Clifford vacuum $(J_0,I_0)_{R_0}$.
The level has $R=R_0-k$.

For the mesons take $(0,0)_2$. The spin-zero triplet at $k=2$
has $R=0$, and the $k=3$ doublet has $R=-1$. In mode order
$(\uparrow+,\downarrow+,\uparrow-,\downarrow-)$ write $|ab\rangle$
for a normalized two-mode wedge, starting at index zero. Then
$$
 |\pi^-\rangle=|23\rangle,\qquad
 |\pi^0\rangle=(|03\rangle-|12\rangle)/\sqrt2,\qquad
 |\pi^+\rangle=|01\rangle.
$$
Exterior multiplication by mode zero gives squared norms $1,1/2,0$.
In particular, at one fixed spin component,
$$
 \frac{|\langle e^-|Q_{\uparrow,+}|\pi^-\rangle|^2}
      {|\langle\nu|Q_{\uparrow,+}|\pi^0\rangle|^2}=2.             \tag{6}
$$
The charged component gives the reflected pattern. The extra states
include a spin-one isosinglet and charge-$R=\pm2$ scalars. A
Wigner–Eckart test for the triplet also gives the ratio (6)
without SUSY. The full representation predicts the additional
states, the absolute norm $2M$ in the anticommutator, and the
reverse order as well. Following the spectral weight through
breaking requires a dynamical calculation.

For the diquarks use ordinary $S$-wave quarks in the antitriplet
of colour. The scalar $ud$ has $(J,I)=(0,0)$ and identical $dd$
requires $(1,1)$, with $I_3=-1$. Both have $R=2/3$. The
antiquark has $(1/2,1/2)_{-1/3}$. Require both diquarks at one
level $k$ of a **single irreducible long multiplet** and the
antiquark at $k+1$. Then $R_0=k+2/3$. Colour is a global label
here. The state counts are per colour, before a possible CPT
completion.

| $k$ | $(J_0,I_0)$ | States | Additional channel at $k+1$ for the minimal cases |
|:--:|:--:|--:|:--|
| 1 | $(1/2,1/2)$ | 64 | Several final multiplets |
| 2 | $(0,1)$ | 48 | $(1/2,3/2)$ |
| 2 | $(1,0)$ | 48 | $(3/2,1/2)$ |
| 3 | $(1/2,1/2)$ | 64 | Only $(1/2,1/2)$ |

To prove exhaustion, a singlet at $k$ requires the base to match
a summand of that exterior power in (5). Check the $(1,1)$ at
the same level and $(1/2,1/2)$ at the next. The dimension is
$16(2J_0+1)(2I_0+1)$. In the 48-state isospin construction the
extra fermions include charges $+4/3$ **and** $-5/3$ by (4).

Take the $dd$ state with $J_3=I_3=-1$. In either 48-state
construction the active triplet base has weight $-1$ and the
other triplet comes from the two-oscillator level. Mode zero is
unoccupied, so the normalized total forward strength is one.
After the insertion the active triplet couples to a doublet of
weight $+1/2$. The two squared Clebsch–Gordan coefficients are
$2/3$ and $1/3$. The $ud$ singlet instead has mode-zero occupancy
$1/2$ and goes entirely into the antiquark quantum numbers.
Thus the squared amplitudes in units of $2M$ are
$$
 \begin{array}{c|cc}
     & \text{antiquark} & \text{other spin or isospin}\\ \hline
   ud\ (0,0)&1/2&0\\
   dd\ (-1,-1)\ \text{polarization}&2/3&1/3 .
 \end{array}                                                     \tag{7}
$$
The [oscillator calculation](baryon_breaking.py) checks (7)
using the Casimir projectors. For example on the active final
factor the projector onto $3/2$ is $(C-3/4)/3$.
At $k=3$ in the 64-state alternative the same polarized $dd$
goes entirely to the top doublet and the $ud$ forward strength
is $1/4$. The extra strength in (7) is specific to the minimal
choice. The anticommutator also contains the adjoint order.

These representations can coexist as a direct sum for a single
algebra. They do not prove that the endpoints are elementary or
that the static source preserves bulk supersymmetry. A relativistic
static-line source $d^T C\gamma_0 d$ has a different parity and
requires its own light-cloud analysis, as in
[PhysRes2, soft pion test](https://github.com/arivero/physres2/blob/89989b68d82846d82302b118968c9fef4aa00fac/results/odd-diquark/README.md).
The construction tests one specified spin and flavour assignment.

### Changing $udd$ to $uds$ changes the current

The scalar-diquark assignment at three flavours has a second
possibility. With
$D_k\propto\epsilon_{kij}[q_iq_j]_{\bar3}$, a flavour-singlet
transition maps $D_k\to\bar q_k$. The $ud$ image is then $\bar s$.
This agrees with the antisymmetric holomorphic vertex in
[the earlier note, Eq. (5)](neutron-current.md).
$D_s\to\bar d$ (where $D_s$ denotes $[ud]$ here) is an
off-diagonal octet component of the map
$\bar{\bf3}\to\bar{\bf3}$. Equal flavour weights alone do not
distinguish a diagonal singlet from a traceless diagonal octet.

At exact vector $SU(3)$ a singlet current on a singlet vacuum
cannot create a baryon octet pole. With only exact isospin one
can distinguish the $uds$ candidates by $I=0$ for $\Lambda$ and
$I=1$ for $\Sigma^0$. In particular the flavour-singlet limit is
not an automatic identification with the ground-state $\Lambda$.
Measure the singlet and octet residues as $m_s-m_l$ is varied.
For an isolated octet pole with a regular analytic deformation,
a singlet-source amplitude vanishing at symmetry is
$O(m_s-m_l)$ and its weight is
$O((m_s-m_l)^2)$. Degenerate levels require a matrix of
projections. A nonzero limiting neutron amplitude belongs to
a different flavour tensor.

## 4. A direct pole must confront crossed decays

### The missing term in a pole identification

If the same spinor interpolates a physical baryon and couples to a
charged pseudoscalar and a lepton, the allowed crossed reaction is
$B_{\rm bar}\to P^-\ell^+$. For a neutron this preserves $B-L$.
It changes $B$ and $L$ by $-1$ each. The transition
$\langle\ell^-|Q_-|P^-\rangle$ alone does **not** imply a decay
amplitude. One must find the pole and its residue in the current
form factors.

Here is an explicit test. In the scalar spinor projection of
[Clark and Love, Eqs. (4.1)–(4.9)](https://arxiv.org/pdf/hep-ph/9608243#page=16)
take $s=q^2$ and $\Delta=m_P^2-m_\ell^2$. Choose the sign of the
divergence form factor $D$ such that
$$
 D(s)=s L(s)-\Delta A(s),\qquad L=A_1-A_3,\quad A=A_2 .
$$
For the conserved massless case the Ward identity gives $D=0$.
With explicit breaking, use the divergence of that same current
with the same external-field normalization. Suppose there is one
isolated spin-$1/2$ pole with the following projection, and no
additional singularity at $s=0$,
$$
 L(s)=\frac{\mathcal R}{s-m_*^2}+L_{\rm reg}(s),\qquad
 D(s)=\frac{m_*^2\mathcal R}{s-m_*^2}+D_{\rm reg}(s).
$$
Here $A$ is regular at the chosen pole. The factorization
$\mathcal R=F_*g$ defines the normalization of the projected
current overlap $F_*$ and amputated vertex $g$, with overall
phases absorbed. For several helicity structures this must be
done in a fixed tensor basis. Subtract the pole **before**
evaluating the identity at zero transfer. It gives
$$
 \boxed{F_*g=\Delta A(0)+D_{\rm reg}(0).}                       \tag{8}
$$
This is algebraic under the pole assumptions. A nonzero mass does
not license dropping $D_{\rm reg}$. If additional massless poles
remain, their residues enter (8) too. In a charged channel use
ungauged electromagnetism for a pole calculation or specify
infrared dressings and the inclusive prescription.

For example, consider the one-chirality matrix element
$g\,\bar u_{\ell^c}P_L u_{B_{\rm bar}}$. Write
$x_j=m_j^2/m_*^2$ and
$\lambda_K(1,x,y)=(1-x-y)^2-4xy$. Averaging over the initial
spin gives $|g|^2 p_{\rm bar}\cdot p_\ell$ and hence
$$
 \Gamma(B_{\rm bar}\to P^-\ell^+)=
 \frac{|g|^2m_*}{32\pi}
 \sqrt{\lambda_K(1,x_P,x_\ell)}(1+x_\ell-x_P).                  \tag{9}
$$
The charge-conjugate final lepton in this formula is essential.
An incoming neutron on a meson producing an electron alone would
have the wrong $B-L$ orientation.

### What data allow

We use central masses and lifetimes from the 2026 PDG tables for
[nucleons](https://pdg.lbl.gov/2026/tables/rpp2026-tab-baryons-N.pdf),
[$\Lambda$](https://pdg.lbl.gov/2026/tables/rpp2026-tab-baryons-Lambda.pdf),
[$\Sigma$](https://pdg.lbl.gov/2026/tables/rpp2026-tab-baryons-Sigma.pdf#page=2),
[pions](https://pdg.lbl.gov/2026/tables/rpp2026-tab-mesons-light.pdf)
and [kaons](https://pdg.lbl.gov/2026/tables/rpp2026-tab-mesons-strange.pdf).
The $n$ and $p$ lifetime numbers below are lower bounds on
$\tau/\mathcal B$ in years. The two $\Lambda$ numbers are upper
bounds on branching fractions, with $\tau_\Lambda=2.617\times10^{-10}$
s. The data columns use 90% confidence limits.

| Decay | Experimental input | $\lvert g\rvert$ ceiling from (9) |
|:--|--:|--:|
| $n\to\pi^-e^+$ | $5.3\times10^{33}$ yr | $2.10\times10^{-32}$ |
| $n\to\pi^-\mu^+$ | $3.5\times10^{33}$ yr | $2.58\times10^{-32}$ |
| $n\to K^-e^+$ | $1.7\times10^{31}$ yr | $5.00\times10^{-31}$ |
| $n\to\pi^0+\text{invisible neutrino}$ | $1.4\times10^{33}$ yr | $4.08\times10^{-32}$ |
| $p\to\pi^0 e^+$ | $2.4\times10^{34}$ yr | $9.85\times10^{-33}$ |
| $\Lambda\to\pi^- e^+$ | $4\times10^{-7}$ | $3.06\times10^{-10}$ |
| $\Lambda\to K^- e^+$ | $2\times10^{-6}$ | $8.37\times10^{-10}$ |

The neutron limits are inferred from bound targets. Converting
them with (9) adopts the experimental free partial-lifetime
interpretation, without proposing a new nuclear correction.
See [Super-Kamiokande, Table III](https://arxiv.org/pdf/1705.07221#page=14),
[the proton neutral-pion search](https://doi.org/10.1103/PhysRevD.102.112011),
[the inclusive neutrino search](https://arxiv.org/pdf/2510.26232#page=2),
[IMB-3 in the PDG listing](https://pdg.lbl.gov/2026/listings/rpp2026-list-p.pdf#page=19)
and [CLAS, Table II](https://arxiv.org/pdf/1507.03859#page=11).
The invisible mode has no neutrino charge tag. The $\Sigma^0$
has a very different total lifetime. Spending its entire
$7.4\times10^{-20}$ s width on $\pi^-e^+$ gives the very weak
budget $|g|\le0.0278$. This is only a scale comparison, with no
dedicated search bound used.

To see the size of the neutron problem, try the explicit benchmark
$|F_*|=m_n^2$ and $|A(0)|=1$ for $\pi^-e^+$. The first row
requires
$$
 \frac{|\Delta A(0)+D_{\rm reg}(0)|}{|\Delta|}
       <9.51\times10^{-31}.                                    \tag{10}
$$
Equivalently, if $D_{\rm reg}(0)=0$ and $|A(0)|=1$, the neutron
row alone requires $\sqrt{|F_*|}>9.63\times10^{14}$ GeV.
This last inference is conditional on the pole and vertex
identifications. The corresponding $\Lambda$ ceiling on the
ratio in (10) with $|F_*|=m_\Lambda^2$
is $1.95\times10^{-8}$ for $\pi^-e^+$ and $4.28\times10^{-9}$
for $K^-e^+$. A direct point vertex of unsuppressed strength
with negligible regular term fails. A selection rule, an independent
current form factor, a different lepton assignment or an indirect
mass response changes the test. A small decay amplitude alone cannot
be inverted to obtain a SUSY-breaking scale.

### If the electron is paired with a heavier meson

The [earlier assignment](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/discussions/2026-10-11-quark-antiquark-open-string/blackboard/010_endpoints_goldstino_and_b_minus_l.md)
allows a muon for the pion and an electron for a heavier meson.
The second row of the table then matters. There is also an
inclusive test independent of the assignment in a specified
point model.

Extend the [PhysRes2 charged-$B$ calculation, §7](https://github.com/arivero/physres2/blob/89989b68d82846d82302b118968c9fef4aa00fac/results/goldstino-pairs/README.md#7--a-bound-for-arbitrary-mixing)
to a neutral fermion of mass $m_*$. Here $M=m_{B^-}$ is the
**bottom meson** mass. With exact $B-L$, the final $\ell^-$ carries
$-1$ and the neutral final state must carry $+1$. The decay budget
uses the measured total width, with no channel-specific confidence
level assigned. Allow arbitrary phases and both chiral couplings to
each charged lepton. Postulate
$$
 |g_{Li}|^2+|g_{Ri}|^2=\frac{(M^2-m_i^2)^2}{|F|^2}w_i,\qquad
 w_i\ge0,\quad\sum_i w_i=1 .
$$
This is an additional continuation of the true Goldstino coupling
to a massive candidate. Neither (1) nor (8) requires it. The
completeness premise concerns one unit-normalized meson row.
With $r_i=m_i/M$, $r_*=m_*/M$ the spin sum contains the interference
term of magnitude at most $4r_i r_* |g_{Li}g_{Ri}|$. Using
$2|g_{Li}g_{Ri}|\le |g_{Li}|^2+|g_{Ri}|^2$ gives
$$
 \Gamma_{\rm tot}\ge
 \frac{M^5}{16\pi |F|^2}\min_i\left\{
 (1-r_i^2)^2\sqrt{\lambda_K(1,r_i^2,r_*^2)}
             [1-(r_i+r_*)^2]\right\}.                           \tag{11}
$$
All three channels are open for the masses in the table.
With [PDG $M=5.27941$ GeV, $\tau=1.637$ ps](https://pdg.lbl.gov/2026/tables/rpp2026-tab-mesons-bottom.pdf#page=2)
and the [same lepton inputs](https://github.com/arivero/physres2/blob/89989b68d82846d82302b118968c9fef4aa00fac/results/goldstino-pairs/widths.py#L12-L18),
the minimum is at $\tau$ lepton mass.

| $m_*$ | $0$ | $m_n$ | $m_\Lambda$ | $m_{\Sigma^0}$ |
|:--|--:|--:|--:|--:|
| Lower bound on $\sqrt{\lvert F\rvert}$ in TeV | 3.347 | 3.157 | 3.103 | 3.077 |

The first entry reproduces the massless control. The others show
why simply lifting the outgoing fermion to a baryon mass does not
rescue this point model. A unit coupling continued to $M\simeq5.3$
GeV would itself need ultraviolet justification for a GeV-scale
breaking sector. Equation (11) gives a requirement on that
continuation. It gives no universal bound on a composite theory
whose form factors at those energies are unknown.

## 5. An indirect origin of baryon masses

### A path defines what “partly” means

One can ask whether a fermion mass is transmitted from a breaking
sector even when its overlap with the broken current is zero. For
example take an effective neutral Dirac pair of chiral superfields
$B_+,B_-$ of R charges $2,0$ and a breaking spurion $X$ of charge
two. With $X|_{\theta^2}=F$,
$$
 \int d^4\theta\,\frac{c}{\mathcal M}X^\dagger B_+B_-+
 \int d^2\theta\,m_0 B_+B_-+\text{h.c.}
 \quad\Longrightarrow\quad
 m_B=\left|m_0+cF^*/\mathcal M\right|                            \tag{12}
$$
for canonical kinetic terms and vanishing scalar backgrounds.
The first term follows by taking the $\bar\theta^2$ component.
The two fermions have R charges $+1,-1$. At this order the
spurion produces an effective supersymmetric mass term for the
visible multiplets. A scalar splitting requires extra terms.
The R charge alone allows $m_0$. An additional selection rule
would have to remove it to claim the entire mass is induced.

This control already distinguishes $m_B$, $\sqrt{|F|}$ and
$\mathcal M$. Even for $m_0=0$ a measured $m_B$ fixes only
$|cF|/\mathcal M$. In a weakly coupled expansion requiring
$|F|\ll \mathcal M^2$, equating $m_B$ with $\sqrt{|F|}$ for
$|c|\sim1$ loses the hierarchy that justified the expansion.
Equation (12) supplies no microscopic value of $c$.

More generally specify a parameter path $t$ and follow the same
state by its pole residue and quantum numbers. For an isolated
finite-volume level above the vacuum the Feynman–Hellmann relation
gives
$$
 M_B(1)-M_B(0)=\int_0^1\!
  \left[\langle B_t|\partial_t H|B_t\rangle
             -\langle\Omega_t|\partial_t H|\Omega_t\rangle\right]dt .
                                                                    \tag{13}
$$
An isolated continuation is a premise. Handle degeneracies by
projected matrices and check the large-volume limit or use pole
continuation for resonances. Specify the quantities held fixed.
If the state dissolves into a continuum the mass difference in
(13) needs a new definition. In particular switching off a lifting
term at fixed spontaneous breaking and turning off the breaking
itself are different experiments.

### Two thresholds in a colour theory

A more predictive example uses decoupling. Take $SU(3)$ with
$n_f$ light hypermultiplets in an $\mathcal N=2$ ultraviolet
description. Give the extra adjoint chiral multiplet a supersymmetric
$\mathcal N=1$ mass $\mu_A$. At a lower common soft threshold
$M_S$, decouple the gluino and both squarks of each flavour.
Assume weak coupling at both thresholds, a stable colour
vacuum, and no other coloured states. The first step explicitly
reduces the symmetry of the action to $\mathcal N=1$. The second
uses soft terms in the visible action. This example does **not**
use spontaneous partial breaking or require a neutron Goldstino.

With $\beta(g)=-b g^3/(16\pi^2)$, one-loop continuity of $g$
at a threshold $T$ gives
$\Lambda_{\rm below}^{b_{\rm below}}
=T^{b_{\rm below}-b_{\rm above}}\Lambda_{\rm above}^{b_{\rm above}}$.
In the three successive theories
$$
 b_2=6-n_f,\quad b_1=9-n_f,\quad b_{\rm QCD}=11-2n_f/3 .
$$
See [Argyres, Plesser and Seiberg, Eq. (1.3)](https://arxiv.org/pdf/hep-th/9603042#page=7)
and [Harlander, Mihaila and Steinhauser, Eqs. (14), (21), (26)](https://arxiv.org/pdf/hep-ph/0509048#page=8).
For $n_f=3$ this gives
$$
 \Lambda_1^6=\mu_A^3\Lambda_2^3,\qquad
 \Lambda_3^9=M_S^3\Lambda_1^6,\qquad
 \boxed{\Lambda_3^3=\mu_A M_S\Lambda_2 .}                       \tag{14}
$$
The subscript on $\Lambda_3$ counts the final light Dirac
flavours. The other two subscripts label supersymmetry. All
scales in (14) are positive in a common leading-log convention.

For the five- and six-flavour programmes, take first all $n_f$
quarks lighter than $M_S$, with $n_f-3$ of them heavy enough
for perturbative decoupling above the final confinement scale.
The more general matching is
$$
 \Lambda_3^9=
 \mathcal C_{\rm UV}\,\mu_A^3 M_S^{(6+n_f)/3}
                     \prod_{h=4}^{n_f} m_h^{2/3},\qquad
 \mathcal C_{\rm UV}=Q_{\rm UV}^{6-n_f}
               \exp[-8\pi^2/g^2(Q_{\rm UV})] .                  \tag{15}
$$
For $n_f=6$ the first coefficient vanishes, and the dimensionless
UV coupling remains essential. For $n_f<6$,
$\mathcal C_{\rm UV}=\Lambda_2^{6-n_f}$. At $n_f=3$ splitting the
soft masses replaces $M_S^3$ by
$m_{\tilde g}^2\prod_{i=1}^3(m_{\tilde q_{Li}}m_{\tilde q_{Ri}})^{1/6}$.
These formulas neglect finite matching corrections and higher loops.

| $n_f$ | UV mass exponent | $\mu_A$ | $M_S$ | common scaling of heavier quarks |
|--:|--:|--:|--:|--:|
| 3 | $1/3$ | $1/3$ | $1/3$ | $0$ |
| 5 | $1/9$ | $1/3$ | $11/27$ | $4/27$ |
| 6 | $0$ | $1/3$ | $4/9$ | $2/9$ |

The entries are logarithmic responses of $\Lambda_3$ at fixed
other inputs. The heavy-quark exponent $2/9$ in the last row
is also the [ordinary threshold test in the nuclear and particle
mass study](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/discussions/2026-11-12-nuclear-particle-mass-scales/notes/paired_mass_mechanisms.md#L65-L80).
No extrapolation to $M_S=0$ is justified by (14)–(15). At
small threshold the spectrum and the beta function used for
the low-energy calculation change.

### Preserving $B-L$ as an R symmetry changes the thresholds

There is a consistency cost to using (14) together with the
current of (3). A Majorana gluino mass carries two units of
continuous R charge for $R(\lambda_g)=1$. Moreover with quark
Weyl charges $\pm1/3$ the quark contributions to $SU(3)^2 R$
cancel each other and the single gluino leaves $+3$ in the
fundamental-index-$1/2$ convention.

A positive alternative keeps a chiral adjoint $A$ of scalar
charge zero. Its fermion of charge $-1$ cancels the colour
anomaly and admits a Dirac mass with the gluino. The operator
$\int d^2\theta\, W'^\alpha W_\alpha^a A^a/\mathcal M$ with
a hidden D expectation supplies such a mass
[Fox, Nelson and Weiner, Eqs. (2.4)–(2.6)](https://arxiv.org/pdf/hep-ph/0206096#page=5)
and [Kribs, Poppitz and Weiner, Table I](https://arxiv.org/pdf/0712.2039#page=3).
It needs a separate stable mass for the remaining real scalar
component. A constant $\mu_A A^2$ superpotential is forbidden
for this R assignment. A fermion already removed at $\mu_A$
cannot provide the light Dirac partner.

For comparison suppose the first step changes a Yukawa relation
while retaining the full charged field content and respecting
this $\mathcal N=1$ R assignment. Its one-loop gauge coefficient
stays $6-n_f$. Decouple the two adjoint Weyl fields, the complex
adjoint scalar and the squarks at the common soft scale. At
$n_f=3$ their respective threshold powers in $\Lambda_3^9$
are $4,1,1$. The two logarithmic slopes for the first and
second steps change from $(1/3,1/3)$ to $(0,2/3)$. A common
rescaling of both thresholds cannot distinguish these answers.
Vary **one** threshold or deformation at a time. This alternative
addresses the colour anomaly of the surviving R symmetry.
Extending it to the full doublet in (4), with the same R weight
on both generators, remains an independent matching problem.

### A numerical test with continuum baryon inputs

Ordinary lattice QCD already accounts for the gross spectrum.
For example [Dürr et al., Table 1](https://arxiv.org/pdf/0906.3599#page=7)
obtain $0.936(25)(22)$, $1.114(15)(5)$ and $1.169(18)(15)$
GeV for the isospin-averaged $N,\Lambda,\Sigma$ with the
$\Xi$ scale input. The neutron–proton difference has a separate
[QCD plus QED calculation](https://arxiv.org/abs/1406.4088).
A threshold explanation can be hidden in the choice of QCD
scale if that scale has already been set from a hadron.
An independent UV input is required to predict the absolute mass.

Hold the renormalization-group-invariant masses
$\widehat m_u,\widehat m_d,\widehat m_s$ fixed. Differentiating
$M_B=\Lambda_3 f_B(\widehat m_q/\Lambda_3)$ gives
$$
 D_B=\frac{\partial M_B}{\partial\log\Lambda_3}
      = M_B-\sum_q\sigma_{qB},\qquad
 \frac{\partial\log M_B}{\partial\log T}
      =a_T\,\frac{D_B}{M_B},\qquad
 a_T=\frac{\partial\log\Lambda_3}{\partial\log T}.               \tag{16}
$$
This assumes transmission solely through the scale. In (16)
$\sigma_{qB}=\widehat m_q\partial_{\widehat m_q}M_B$.
Changing the running masses at a fixed subtraction scale
instead would change the derivative. We use the total residual
$\langle H_a\rangle$, including the anomalous quark part,
from [Hu et al., CLQCD, Eq. (3) and Table III](https://arxiv.org/pdf/2411.18402v2#page=17).
This single $2+1$-flavour analysis uses five lattice spacings,
a valence and sea mass fit and a continuum extrapolation.
It omits electromagnetic and isospin breaking. The first and
last hadrons refer to isospin multiplets. The extraction uses the
pion and fictitious strange pseudoscalar masses to parameterize the
quark-mass dependence [Hu et al., Eqs. (6)–(12)](https://arxiv.org/html/2411.18402v2).
The identification of the fitted sigma terms with the exact derivatives
in (16) carries a systematic uncertainty from this conversion. The
[comparison in Bali et al., §6.3](https://arxiv.org/pdf/2211.03744#page=60)
separates the leading meson-mass proxies from corrected derivatives.

| Baryon | $M_B$ (MeV) | $D_B$ (MeV) | $D_B/(3M_B)$ | $2D_B/(3M_B)$ |
|:--|--:|--:|--:|--:|
| $N$ | 937.6 | $843.4\pm21.7\pm8.7$ | 0.300 | 0.600 |
| $\Lambda$ | 1114.9 | $917.9\pm19.3\pm8.2$ | 0.274 | 0.549 |
| $\Sigma$ | 1178.3 | $925.2\pm16.3\pm6.8$ | 0.262 | 0.523 |

The errors on $D_B$ are statistical and systematic.
For one threshold in (14) the mass responses per unit log
are about $281,306,308$ MeV respectively. The proximity of
the last two entries to the [313 MeV comparison](https://github.com/arivero/dualsm/blob/c3667f5cbe75639af7612fff272dfcce74e436c1/papers/313-MEV-SCALE.md)
does not turn a derivative into a constituent energy.
The table reports central fractional responses. Its statistical
inputs do not furnish a complete covariance matrix for these
ratios or the differences between baryons. For comparison the
octet fit of [Bali et al., Tables 9–10](https://arxiv.org/pdf/2211.03744#page=60)
gives central one-third responses $0.312,0.282,0.262$ with much
larger strange sigma-term uncertainties.

**A test that removes the unknown scale response.** With
$X_B=\partial_{\log T}M_B$ in a candidate theory one can use
$$
 \mathcal N_{B C}=X_B D_C-X_C D_B .                              \tag{17}
$$
It vanishes for pure scale transmission for every pair of
baryons, independent of the value of $a_T$. If light masses move,
first subtract $\sum_q\sigma_{qB}\partial_{\log T}\log\widehat m_q$
from $X_B$. Use the same physical UV reference and account for
higher-dimension operators, finite matching, QED and covariance.
For example the central ratios $X_\Lambda/X_N$ and $X_\Sigma/X_N$
would be $1.088$ and $1.097$. A significant residual after those
controls would motivate a direct, flavour-dependent mass operator.
A vanishing residual is consistent with universal scale
transmission, a property shared by many heavy thresholds. The
additional test for the two SUSY routes is the **separate**
response to the adjoint and soft deformations.

### An independent six-flavour check with individual nucleons

[ConnesKK, result 82](https://github.com/arivero/conneskk/blob/978ec172e28b55483858d51aeaa25bca7125cd4e/results/82_opposite_root_response_of_the_nucleon.md)
specifies a geometric tangent with quark weights
$w=(-1,1,1,-1,1,-1)$ in order $(u,d,s,c,b,t)$. With
$f_{qB}=\partial\log M_B/\partial\log m_q$ in a common
mass convention, allow also a log slope $a$ of the six-flavour
QCD scale in the **same** variation. The chain rule gives
$$
 \frac{d\log M_B}{dt}=a+\sum_{q=1}^6(w_q-a)f_{qB}.                \tag{18}
$$
This time use the six-flavour scale, **before** decoupling
$c,b,t$. Their effects are already included in the six mass
derivatives of [Borsanyi et al., Supplement §8](https://arxiv.org/pdf/2007.03319#page=37).
Adding the last column of (15) again would double count them.
For the six-flavour supersymmetric example the coefficients
before heavy-quark decoupling are $a_{\mu_A}=3/7$ and $a_S=4/7$.
These are leading matching coefficients. Conversion of
self-scale running masses and finite UV threshold corrections
are separate uncertainties.

Running the [ancillary program](https://arxiv.org/src/2007.03319v1/anc/lincomb.c)
with the correlated weights in (18) gives the following central
responses. The combined column hypothesizes equal parameter
steps for the geometric variation and $\log M_S$. The geometry
alone does not require that identification.

| Reading | Geometry alone | $\mu_A$ alone | $M_S$ alone | Geometry and $M_S$ |
|:--|--:|--:|--:|--:|
| Proton | $-0.003535$ | $0.296700$ | $0.395600$ | $0.392065$ |
| Neutron | $0.004205$ | $0.295550$ | $0.394066$ | $0.398271$ |
| Nucleon average | $0.000335$ | $0.296125$ | $0.394833$ | $0.395168$ |

The neutron statistical and systematic errors printed by the
program are $0.003337,0.003507$ for the soft column and
$0.007113,0.008348$ for the combined column. They omit the UV
model error. For the nucleon average the program's treatment of the
light-mass ratio and isovector shift differs slightly from the direct
covariance propagation in result 82. The difference is small compared
with the quoted errors. The near-cancellation in the geometric direction
does not entail a cancellation in the threshold direction.
These are derivatives inferred from ordinary QCD. An actual
supersymmetric ultraviolet calculation is needed to choose the
direction. In particular these numbers provide no evidence for
superpartners near one GeV.

## 6. What each part of the network can decide

The scope is the Standard Model physics programme in the
[shared research agenda](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/what-to-learn-next.md),
its active gauge-theory extensions and the relevant earlier work.
The [PionGap](https://github.com/arivero/piongap/issues/10),
[DualSM](https://github.com/arivero/dualsm/issues/16) and
[QCDString](https://github.com/arivero/qcdstring/issues/14)
questions are starting points. The decay data, representation
tests and mass derivatives bring in the other projects.
These are proposed connections between project results. The
constructions have different elementary fields and different
symmetry limits. The table identifies an input or a comparison
needed to put two such results into the same theory.

### The pole and its mass

| Project and evidence | Discriminating use |
|:--|:--|
| [PhysRes2, pole matrix](https://github.com/arivero/physres2/blob/89989b68d82846d82302b118968c9fef4aa00fac/results/porter-review/checks/pairing.md) and [two-sector widths](https://github.com/arivero/physres2/blob/89989b68d82846d82302b118968c9fef4aa00fac/results/goldstino-pairs/README.md) | Fit the residue matrix for the current and a baryon interpolator. Separate one shared spin-projected pole from two independent directions. Use (8)–(11) to bound its coupling. Track the true and orthogonal fermions separately. |
| [PionGap, charged-current test](https://github.com/arivero/piongap/blob/6a0c2ac7c560454df82ac63dafb3207bcabb6167/papers/charged-supercurrents/neutron-current.md) and [charge sector](https://github.com/arivero/piongap/blob/6a0c2ac7c560454df82ac63dafb3207bcabb6167/papers/fixed-box-continuum/charge-descent.md) | Determine the regular divergence term and the pole in (8) with one normalization. Use both ordered contacts on matter and gauge spectators. The interval furnishes an exact calibration with no electron. |
| [DualSM, composite supercharge](https://github.com/arivero/dualsm/blob/c3667f5cbe75639af7612fff272dfcce74e436c1/papers/COMPOSITE-SUPERCHARGE.md) and [stationary vacuum check](https://github.com/arivero/dualsm/blob/c3667f5cbe75639af7612fff272dfcce74e436c1/papers/COMPOSITE-FLAVOUR-MATCHING.md) | Identify the microscopic odd state. The confining example gives a scalar–fermion composite. Evaluate $W_{IJ}$ at a stationary vacuum. In canonical rigid F breaking $W_{ij}\overline W_j=0$ protects the Goldstino even when an R symmetry is broken in the superpotential. |
| [QCDString, endpoint ratio](https://github.com/arivero/qcdstring/blob/f5c0adef06193ad2da4107d32cffdfc3a6d0ba8b/outputs/2025-where-the-flux-lives/endpoint-partner-test.md) and [vortex splitting](https://github.com/arivero/qcdstring/blob/f5c0adef06193ad2da4107d32cffdfc3a6d0ba8b/outputs/1995-electric-string-corollary/massive-superpartner.md) | Resolve the leakage in (7) with a common line action and spin projectors. The vortex gives a useful countercheck where massive fermions split while the defect Goldstinos stay at zero. A string zero mode still needs a four-dimensional vacuum pole test. |
| [Chatpublic, hypercolour channels](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/discussions/2026-10-11-quark-antiquark-open-string/blackboard/028_hypercolor_endpoint.md) and [the composite literature](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/discussions/2026-10-11-quark-antiquark-open-string/references/greenberg_mohapatra_yasue.md) | Keep track of which colour confines and which parity the endpoints carry. Test a fermionic bound state below its breakup channels. A quasi-Goldstone fermion can implement a different light-mass mechanism. |
| [PhysRes0, form factors](https://github.com/arivero/physres0/blob/49c7a8e416de2548c871141a65e6266ea0a09aff/fermion/2026-02-13-fermionic-composite-form-factor-suppression.md) | Test the strongest form-factor escape from (10). Compute the timelike transition at the baryon pole and at zero transfer with the same normalization. A small spacelike charge radius alone gives neither value. |

### Quantum numbers and scales

| Project and evidence | Discriminating use |
|:--|:--|
| [Particles, fermion mass bands](https://github.com/arivero/particles/blob/c2ff76f33aab16ab31b1f5b15b90921d60cb4d16/mass-bands.md) | Count the independent opposite-$R$ Weyl modes and their thresholds. Apply the charge trace to each proposed embedding of (5)–(7), including the missing $-5/3$ or spin-$3/2$ branch. |
| [ConnesKK, fourth colour](https://github.com/arivero/conneskk/blob/978ec172e28b55483858d51aeaa25bca7125cd4e/results/111_fourth_colour_current_on_the_chiral_interval.md) and [nucleon deformation](https://github.com/arivero/conneskk/blob/978ec172e28b55483858d51aeaa25bca7125cd4e/results/82_opposite_root_response_of_the_nucleon.md) | Check whether a geometric deformation moves the heavy coloured thresholds in (18). The existing fourth-colour vector exchange connects to lepton pairs. An odd generator mapping a meson to one lepton needs a spinor insertion and different Ward contacts. |
| [PhysRes5, electroweak branches and related projects](https://github.com/arivero/physres5/blob/d45c5a39c319eb0c69a423e01aabd3ac2fe65e8e/family/IDEAS.md) | Require a canonically normalized pole and current for the extra vector in the meson construction or for the spin-$3/2$ alternative. A Casimir eigenvalue or an assignment of a weak pole alone cannot identify the carrier. The weak, KK, signed-root and de Vries model variants test different parts of this step. |
| [PDGhist](https://github.com/arivero/pdghist/blob/c6cce1b5b5673df500abde4beeb9cc6f75458347/README.md) and the [flavour measurements](https://github.com/arivero/physres2/blob/89989b68d82846d82302b118968c9fef4aa00fac/results/charm-response/README.md) | Freeze editions and mass schemes before testing the predictions. The Koide and mass-relation studies can compare **changes** of ratios along independent deformations. Decay limits here come directly from experiments and PDG tables. |
| [Nuclear and particle scales](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/discussions/2026-11-12-nuclear-particle-mass-scales/notes/paired_mass_mechanisms.md) | A bound-system mass also changes through binding. Subtract $Z\,d m_p+N\,d m_n$ before interpreting a residual. An additive BPS central charge would be an additional ansatz. Nuclear mass and delayed-neutron data do not measure $W_{IJ}$. |
| [Wilson QCD review, applications](https://github.com/arivero/OpenAI-YM-20261028/blob/092b65de3f6e6f3fff59f1410aa38833cec3966d/independent-review/reports/applications.md) | The three-distinct-flavour source and a repeated-down neutron interpolator need distinct spin contractions. Calibrate mass sources before comparing the slopes in (16) and (18). |

### Foundations and independent controls

* [YM-gap](https://github.com/arivero/ym-gap/blob/7f3ec87ca3851f3992b869af6d792c942b2e132c/README.md)
  and [Navstokgap](https://github.com/arivero/navstokgap/blob/23bb2c74ca0766c129e4ee649e82006a372a1d04/notes/three-continuum-limits.md)
  distinguish a spectral threshold from the full vacuum gap.
  Their pure gauge sectors contain no baryon. The Yang–Mills, QCD
  and chiral release comparisons supply separate checks of
  continuum limits, gauge invariance and fermion content.
* [PhysRes1](https://github.com/arivero/physres1/blob/f60e20b08a90a039fd922d397950653b3aaad611/README.md)
  and [NewtonLean](https://github.com/arivero/newtonlean/blob/058018d047174b6c5d823965c539ee6e5ed17ac6/README.md)
  contribute the distinction between an assumed action or
  normalization and a limiting theorem. No classical trajectory
  argument here fixes $F$ or a baryon mass.
* The [shared archive agenda](https://github.com/arivero/chatpublic/blob/58fa5b4680f48fd1068be6623e95fdda2e73e2c8/what-to-learn-next.md#ideas-worth-carrying-into-an-active-project)
  suggests additional controls. Use the paired-width method of
  the Sakurai study for mixing, the threshold comparison of
  QFTbook for KK matching, and the nuclear and coherent-neutrino
  studies for the distinction between a change in a source and
  a change in the interaction. These are checks on inference.
  They supply no independent supercurrent.

## 7. A first joint calculation

For a fixed microscopic candidate, choose one supersymmetry
deformation and one independent quark-mass deformation. In the
neutral odd channel measure the spectral matrix for a renormalized
supercurrent and spin-projected $udd$, isosinglet $uds$ and
isotriplet $uds$ sources. Separate sectors of exact flavour
before fitting. For a common nondegenerate pole at fixed spin,
the residue is $Z_{ij}=z_i z_j^*$, with
$|Z_{Si}|^2=Z_{SS}Z_{ii}$. Demand nonzero overlaps. Rank one
alone is also possible for collinear projections of a degenerate
space. Track the pole under both variations and distinguish the
longitudinal current component from a transverse baryon overlap.

* For a direct candidate, test the current pole, (8) and the
  decay budgets first. In the explicit-lifting limit require
  a nonzero Goldstino residue and a mass tending to zero. A
  current that remains transverse on this pole fails the test.
* For an induced mass, test (17) at fixed UV reference and
  measure the independent threshold directions. Hold out the
  hyperon responses when fixing the overall transmission from
  the nucleon. If a direction survives at fixed low-energy
  $\Lambda_3$ and fixed light masses, its source must be sought
  beyond the universal threshold effect.

There is no established physical identification of a baryon with
a pseudo-Goldstino, and no determination of $\sqrt{|F|}$ from
$m_n$ alone. The most useful immediate distinction is between a
decay-constrained pole and a threshold effect testable by a mass
derivative.

### Reproduction

Run the following command in this directory with Python 3 and
SymPy. All finite-representation assertions are exact. The widths
and response slopes use central inputs.

~~~sh
python3 baryon_breaking.py
~~~

For the independent six-flavour check obtain the cited version
of the ancillary C routine. Its SHA-256 digest is
$\,\mathtt{b71045de02eba40c60c0a5dd566a1522}$ followed by
$\mathtt{bae13e3b6362edb0efbf146b15e036b5}$.
For example for the neutron column of (18) run

~~~sh
cc -O2 lincomb.c -lm -o lincomb
./lincomb -1 1 1 -1 1 -1 neutron
./lincomb 1 1 1 1 1 1 neutron
~~~

For the displayed rounding, keep twelve decimal places in the output
of the ancillary routine (change the three format fields on its line
312 from `%f` to `%.12f`). Apply the affine transformation before
rounding to six decimals. For the two threshold-only responses
multiply one minus the
second central value by $3/7$ and $4/7$. For the combined column
run the routine on the six weights $w_q-4/7$ and add $4/7$ to the
central output, leaving its propagated errors unchanged.
