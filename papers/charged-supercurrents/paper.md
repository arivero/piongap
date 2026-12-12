---
title: "Baryon-charged supercurrents and the chiral flavour anomaly"
subtitle: "An interval doublet, the four-dimensional current algebra and a five-pion test"
date: 12 December 2026
---

## Why test two supercharges?

With only fundamental Dirac quarks and gluons in three-colour QCD,
a local fermionic singlet has odd baryon number. An unbroken unitary
charge conjugation cannot reverse that number in a one-dimensional
space of left-handed supercharges. Two independent charges permit
an exchange. The [DualSM endpoint analysis](https://github.com/arivero/dualsm/blob/c084cd667c4334e32b3e3c155f97aed751f79abc/papers/paper-3-emergent-susy-lattice/SUMMARY.md#which-theories-can-support-a-supercurrent)
leaves this possibility open in particular at five and seven flavours.

We examine the proposed exchange in two phases. With unbroken
chiral flavour symmetry, a four-dimensional superconformal sector
with two, three or four left-handed supercharges cannot account for
the full chiral anomaly of massless QCD at $N_f\ge3$. When chiral
symmetry breaks, a smooth sigma model of massless hypermultiplets
can accommodate the pion orbit and the two charges at two derivatives.
At four derivatives its five-scalar Ward identities contradict the
anomaly. These statements have different hypotheses. In particular
the second tests supersymmetry at small nonzero momentum, beyond
a possible free scaling limit.

The one-flavour interval supplies a positive comparison and two
flavours in four dimensions admit a further anomaly check with a
free vector multiplet. Its thermal response violates a vectorlike
determinant inequality by a factor of nine if it supplies the full
low-temperature pressure difference.

## A current that works on a band

In [the massless open chain](https://github.com/arivero/piongap/blob/febc2be5271350090db2894d58a816e31c0e21e7/papers/fixed-box-continuum/charge-supercurrent.md),
the two cubic chiral currents $G^\pm$ carry baryon numbers $\pm1$.
This uses the known $c=1$ algebra of one-flavour two-dimensional
three-colour theory [Delmastro, Gomis and Yu, §5](https://arxiv.org/pdf/2108.02202#page=44).
With $\omega=\pi/L$ and $K=H-\omega B/2$ the normalized charge
$\mathcal Q=\sqrt{\omega/2}\,G^+_{-1/2}$ satisfies
$$
 \mathcal Q|M\rangle=-\sqrt\omega |B_+\rangle,\qquad
 \mathcal Q^\dagger|B_+\rangle=-\sqrt\omega |M\rangle,\qquad
 \{\mathcal Q,\mathcal Q^\dagger\}=K-H_c .
$$
Here $M$ is the first neutral density oscillation, $B_+$ the lowest
baryon and $H_c$ the interacting colour Hamiltonian. For $gL\le15$
this pair exhausts the first excited space. The same charge translates
a density and a baryon probe, and gives zero on an electric-energy
probe whose separated correlator has nonzero derivative. Charge
conjugation exchanges the two currents of the untwisted theory.
It sends the chemical potential to its negative. Both the dimension
and the scope of the stress tensor matter.

This is why the four-dimensional question asks which currents and
which anomaly are carried by the proposed supersymmetric sector.
A symmetry on some of the spectral lines can fail that test.

## Unbroken chiral flavour symmetry in four dimensions

Take $N_c=3$ and $N_f\ge3$ massless Dirac fundamentals. Assume
a unitary four-dimensional superconformal endpoint with
$2\le\mathcal N\le4$, a common generator of translations, and unbroken
$SU(N_f)_L\times SU(N_f)_R$. The two chiral groups are assumed to act
by ordinary internal symmetries with local currents. Require this
sector to carry their full perturbative anomaly. On liftable
backgrounds and setting all other backgrounds to zero,
$$
 I_6=\frac{N_c}{2}\big(c_3(L)-c_3(R)\big).
 \tag{1}
$$
This follows by counting the left-handed fundamentals and the
left-handed conjugates of the right-handed quarks.
[Lee, Ohmori and Tachikawa, §3.1](https://arxiv.org/pdf/2009.00033#page=22)
explain the factor $1/2$ on spin manifolds. The faithful global quotient
does not remove the test on these backgrounds.

At least one chiral factor must commute with every supercharge.
Indeed each nontrivial complex representation of $SU(N_f)$ has
dimension at least $N_f$. To act nontrivially with both commuting
factors on a complex vector space requires at least
$\min(2N_f,N_f^2)>4$ dimensions, according to whether the two
actions are supported on separate summands or a tensor product.
The space of fixed-chirality supersymmetries has dimension
$\mathcal N$. Any internal symmetry acts on that space since it
commutes with proper Lorentz transformations. For $N_f\ge5$ both
chiral factors act trivially on the supercharges.

Select an $\mathcal N=2$ subalgebra. An ordinary continuous flavour
symmetry commuting with its supercharges in a four-dimensional
$\mathcal N=2$ SCFT has zero perturbative cubic flavour anomaly.
This is the three-flavour-current result of
[Kuzenko and Theisen, Eq. (4.24) and the discussion immediately following](https://arxiv.org/pdf/hep-th/9907107#page=25).
The antisymmetric structure-constant term can be present. The
symmetric tensor carrying the chiral anomaly is absent. This
statement does not set mixed $R$ anomalies or global torsion
anomalies to zero.

For the factor just found, (1) requires a nonzero cubic coefficient.
This contradiction is independent of baryon-number mixing with an
$R$ generator, charge conjugation, the candidate magnetic gauge
group or a mass-scaling exponent. It applies also with additional
flavour-singlet UV fields that leave (1) unchanged. It does not
test an $\mathcal N=1$ endpoint, a sector whose translations are
only a part of the full stress tensor, or a phase in which the
anomaly is realized nonlinearly. In particular the
[six-flavour adjoint Ward test](https://github.com/arivero/dualsm/blob/c084cd667c4334e32b3e3c155f97aed751f79abc/papers/paper-3-emergent-susy-lattice/FERMION-WARD.md)
for **one** supercharge remains an independent question.

### A normalization test on three flavours

Every $N_f\ge3$ has a three-flavour block. On this block choose
$$
 Q=\operatorname{diag}(1,-1,0),\quad
 R=\operatorname{diag}(1,1,-2),\quad A=\operatorname{diag}(4,1,-5)/3 ,
$$
extended by zeros. Two conserved vector currents with generators
$Q,R$ and an axial current with generator $A/2$ give
$\operatorname{tr}(AQR)=1$. In a vector-preserving convention
the reduced anomaly is $N_c/(4\pi^2)$, with the two external-source
couplings stripped off. To test a single commuting chiral factor
when only one is guaranteed, take all three insertions in that
factor and compare its symmetric cubic tensor in unit fundamental
normalization. A cancellation between left and right in a purely
vector test would be expected in QCD itself.

The [two-pole calculation](https://github.com/arivero/piongap/blob/main/models/su3_nf3_4d_chiral/anomalous-residues.md)
tests this same tensor in a different regime. In the broken
three-flavour theory with $B_0m=t(1,4,9)$ the signed residues of
the two neutral poles contribute $9/2$ and $-3/2$ to the normalized
mixed-current reading in the chiral limit. Their first mass
correction cancels in the sum. The two-pole claim uses the
three-flavour spectrum. Extra massless flavours would change that
spectrum. Only the background anomaly is being restricted to a block.

The [six-mass Wilson construction, §§95, 108 and 110](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf#page=766)
has separated off-diagonal Ward identities, a stress translation
test and baryon labels. Passing to these particular chiral limits
and fixing all background contact terms requires additional input.

## A five-pion test in the phase with broken chiral symmetry

Suppose $N_c=3$, $N_f=5$ or $7$, and
$SU(N_f)_L\times SU(N_f)_R$ breaks to $SU(N_f)_V$ in a vacuum
preserving baryon number and ordinary unitary charge conjugation $C$.
The broken generators need not act on a single vacuum sector.
A test based on unbroken superconformal flavour currents would
therefore miss the following possibility.

**Claim and assumptions.** Consider unbroken four-dimensional
$\mathcal N=2$ Poincaré supersymmetry with a common translation
generator for all the light particles. Take a smooth vacuum of a
local, ungauged hypermultiplet sigma model smooth along the compact
Goldstone orbit, with a derivative
expansion, ordinary massless one-particle poles and no other carrier
of the perturbative chiral anomaly. Assume the chiral group acts by
isometries commuting with the supersymmetries on the fields, including
its nonlinear action along the Goldstone orbit. In this class the
four-derivative five-pion vertex required by QCD contradicts the
supersymmetry Ward identities. This conclusion needs neither an
unbroken axial charge acting on the vacuum nor a conformal stress tensor.

### Multiplets and a two-derivative construction

The unbroken vector group has no nontrivial two-dimensional
representation, so both Weyl supercharges are vector-flavour
singlets. For local currents made solely from quarks and gluons,
the vector centre acts by $\exp(2\pi i\,3B/N_f)$ and fermion parity
by $(-1)^B$. If $C$ exchanges the two left-handed generators, their
charges can therefore be $+b,-b$ with $b$ a positive odd multiple of
$N_f$. In particular the minimum is five or seven in units of an
ordinary baryon. Reversing $B$ leaves the common translation
anticommutator invariant.

A massless hypermultiplet of one helicity orientation starts at
helicity $+1/2$ and has two scalar states, reached with shifts
$+b,-b$ of the initial baryon number. The helicity $-1/2$ state
returns to the initial number. A neutral pion requires initial
number $+b$ or $-b$, and CPT supplies the opposite set. Thus the
adjoint of pions requires at least one full adjoint of
hypermultiplets. Per generator the scalars have charges
$0,0,+2b,-2b$, with a conjugate pair counted as two real degrees of
freedom, and the two Weyl fermions have charges $+b,-b$.
A spectrum with just the pions already fails this test. In the
minimal case the additional massless poles include a spinor adjoint
at $|B|=5$ or $7$ and a scalar adjoint at $|B|=10$ or $14$.
A change of the allowed $b$ rescales both predictions together.

There is room for the minimum count under the
[four-dimensional $a$-theorem](https://arxiv.org/abs/1107.3987).
For a free infrared limit the contributions of a real scalar, Weyl
fermion and gauge vector in units of $1/360$ are $1,11/2,62$.
Hence a hypermultiplet costs $1/24$ and a vector multiplet $5/24$.
The adjoint is real, so an isolated half-hypermultiplet in it does
not obey the quaternionic reality condition. The numbers are
$$
\begin{array}{c|ccc}
N_f & a_{\rm UV}=(8\cdot62+3N_f\cdot11)/360
    & a_{\rm hyp}=(N_f^2-1)/24 & a_{\rm UV}-a_{\rm hyp}\\\hline
5 & 661/360 & 1 & 301/360\\
7 & 727/360 & 2 & 7/360 .
\end{array}
$$
Putting the pion adjoint in free vector multiplets would already
exceed the UV value for either flavour number. For seven flavours
even one additional free hypermultiplet exceeds the remainder.
An extra decoupled interacting $\mathcal N=2$ conformal sector with
a stress tensor and no higher-spin currents would cost at least
$11/60$, by [Liendo, Ramírez and Seo, Eq. (4.14)](https://arxiv.org/pdf/1509.00033#page=17)
and [Hofman and Maldacena, Eq. (2.42)](https://arxiv.org/pdf/0803.1467#page=24).
These last statements assume the indicated infrared decomposition.

The two-derivative geometry really can accommodate the pion orbit.
Take [Kronheimer's hyperkähler metric](https://arxiv.org/pdf/math/0409253#page=3)
on $T^*SL(N_f,\mathbb C)$. In the description by Nahm data
$(A_0,A_1,A_2,A_3)$ on $0\le t\le1$, divide by gauge transformations
trivial at both endpoints. The two endpoint groups act
triholomorphically. Setting $A_1=A_2=A_3=0$ leaves the holonomy
$U\in SU(N_f)$, acted on by left and right multiplication. The
stabilizer at $U=1$ is the diagonal group. The four infinitesimal
constant matrices there give four real adjoints. The
[rotation of the last three matrices](https://arxiv.org/pdf/math/0409253#page=7)
also rotates the complex structures. For baryon angle $\theta$ use
rotation by $2b\theta$ about axis 1. Its doublet lift gives the two
charges $\pm b$ and its tangent action gives precisely the scalar
charges above.

There is a classical $C$ action in this model. Reverse the auxiliary
interval, sending every $A_\mu(t)$ to $-A_\mu(1-t)$, and compose
with complex conjugation of the Lie algebra. The holonomy then goes
to $U^T$, and the endpoint groups are exchanged and conjugated.
Both operations preserve Nahm's equations and together preserve each
complex structure. Include a half-turn about axis 2 to reverse the
baryon circle. Its spin lift exchanges the two generators and squares
to $-1$ on their doublet. To realize the involution with $C^2=1$,
compose that lift with the classical chiral quarter-turn, multiplying
the left-handed supercharges by $i$ and using the compensating
fermion phase in the scalar transformation. In the quaternionic
frame the tangent action factors into the doublet and the symplectic
frame action. Since its square on scalars is one, the frame lift also
squares to $-1$, cancelled by the quarter-turn on fermions. The
ungauged kinetic and curvature terms have balanced chiral phases,
as in [de Wit, Kleijn and Vandoren, Eqs. (2.1)–(2.4)](https://arxiv.org/pdf/hep-th/9909228#page=6).
This is a classical construction around the vacuum. It makes no
assumption that a continuous chiral rotation of the fermions is a
microscopic symmetry or survives quantization.

### The anomaly fixes a measurable coefficient

Set the baryon background to zero and take liftable chiral
backgrounds. In fundamental trace conventions the six-form anomaly
is
$$
 I_6=\frac{3}{2}\big(c_3(L)-c_3(R)\big).
$$
A triholomorphic isometry acts on the hyperinos by a compensating
symplectic frame transformation, even when it shifts the scalars
nonlinearly. See [de Wit, Kleijn and Vandoren, Eqs. (2.22)–(2.27)](https://arxiv.org/pdf/hep-th/9909228#page=9).
The corresponding equivariant curvature is symplectic, so its
fundamental trace of the cube vanishes. The hyperino measure carries
no perturbative cubic flavour anomaly in this frame. The issue here
is the nonzero real anomaly polynomial, independent of possible
torsion anomalies.

Restrict the remaining anomaly matching to the Goldstone orbit.
Its transgression fixes the spin Wess–Zumino–Witten term at level
$N_c=3$ [Lee, Ohmori and Tachikawa, Eq. (3.4) and §§4.1–4.2](https://arxiv.org/pdf/2009.00033#page=22).
Extra coordinates of the smooth target can be held on the orbit for
this restriction. An invariant exact shift of the five-form cannot
cancel the required tensor there. A bi-invariant form on the compact
group with its bi-invariant metric is parallel and hence harmonic.
Thus an exact bi-invariant form vanishes.

Choose $U=\exp(2i\Pi/F_\pi)$, $\Pi=\pi^a T^a$,
$\operatorname{tr} T^aT^b=\delta^{ab}/2$ and kinetic term
$F_\pi^2\operatorname{tr}(\partial U\partial U^\dagger)/4$.
Up to orientation, the action and its leading five-field term are
$$
 -\frac{i N_c}{240\pi^2}\int_{M_5}\operatorname{tr}(U^{-1}dU)^5,
 \qquad
 \mathcal L_5\,d^4x=
 \frac{2 N_c}{15\pi^2 F_\pi^5}\operatorname{tr}\big(\Pi(d\Pi)^4\big).
$$
This follows by extending $\Pi\mapsto t\Pi$ into the fifth
coordinate. In [Hochberg, Kuflik and Murayama, Eqs. (2.2)–(2.5)](https://arxiv.org/pdf/1512.07917#page=4)
the generators and decay constant are both twice those used here.

For a concrete projection take the five all-outgoing pion matrices
$$
  (E_{12}, E_{23}, E_{34}, E_{45}, E_{51})/\sqrt2 ,
$$
where $E_{ij}$ is the matrix unit. They are canonically normalized
complex combinations of real pions. Use the normalized tangent
vectors to the Goldstone orbit even when the target has other
massless adjoints. Precisely five cyclic traces
survive, each $2^{-5/2}$. Momentum conservation makes their four
momentum determinants equal with the same sign. The magnitude of
the coefficient of $\epsilon(p_1,p_2,p_3,p_4)$ in the leading
amputated amplitude is therefore
$$
 \boxed{\frac{N_c}{6\sqrt2\,\pi^2 F_\pi^5}} .
$$
For example, use incoming momenta of energy $E$ along the positive
and negative third axis. Take three outgoing momenta of energy
$2E/3$ separated by 120 degrees in the perpendicular plane.
Then $|\epsilon(p_1,p_2,p_3,p_4)|=4\sqrt3 E^4/9$. Varying the
orientation of the final plane tests the momentum dependence.
Reversing
the spatial orientation at fixed scalar labels isolates the epsilon
structure. The pseudoscalar interaction respects physical parity because each
pion also changes sign.

### The five-leg Ward identity

[Argyres, Awad, Braun and Esposito, §4, especially Eq. (4.30)](https://arxiv.org/pdf/hep-th/0306118#page=18)
exclude a four-derivative Wess–Zumino tensor made solely of
hypermultiplet scalars in their harmonic-superspace classification.
Their mixed-branch analysis admits other Wess–Zumino terms.
Here is a direct check at the amplitude relevant to the anomaly.

Use five outgoing massless hypermultiplet legs, keeping their frame
labels fixed. In a chiral on-shell basis each leg has the form
$\psi^++\eta^I q_I+\eta^1\eta^2\psi^-$, with the superscripts on
$\psi$ denoting helicity signs. Conjugate multiplets are included
among the frame labels. For this representation see
[Kälin, Mogull and Ochirov, §2](https://doi.org/10.1007/JHEP07(2019)120).
At generic momenta $p_i=\lambda_i\tilde\lambda_i$, the Ward operators
on the amplitude are multiplication by $\sum_i\lambda_i\eta_i^I$
and contraction by $\sum_i\tilde\lambda_i\partial_{\eta_i^I}$.
Each has two independent spinor components. Overall factors in
these operators drop out of the homogeneous Ward identities.

For either $I$ the two multiplication conditions require degree at
least two, while the two contractions leave the exterior algebra of
a three-dimensional kernel. Thus five scalars can occur only in
bidegrees $(3,2)$ and $(2,3)$. In $(3,2)$ the degree-two part in
$\eta^2$ is proportional to the wedge of the two multiplication
forms, with coefficients $\langle ij\rangle$. The degree-three
part in $\eta^1$ is the top form on the kernel of the two
contractions. Its coefficient on the complement of $i,j$ is
$\pm[ij]$, the corresponding complementary minor. Momentum
conservation ensures compatibility of these two kinds of constraints.
Consequently the scalar components with type 2 on legs $i,j$ and
type 1 on the other three obey
$$
 \mathcal M_{ij}=\pm s_{ij}\,\mathcal F(p_1,\ldots,p_5),
 \qquad s_{ij}=(p_i+p_j)^2 ,
$$
with a **single** function for all ten pairs. The signs depend on
Grassmann order. Exchanging the two types proves the other case.
No global $SU(2)$ acting on the vacuum is needed.

At order $p^4$ the orientation-odd scalar amplitude is local in
the smooth ungauged sigma model. To see the scope of this step, use
normal coordinates and a frame with vanishing connection at the
vacuum. The two-derivative action has no cubic vertex. A tree
exchange at five scalar legs cannot contribute to the odd structure.
Every scalar subvertex with at most four legs has at most three
independent momenta even off shell. A four-derivative cubic
proportional to an equation of motion cannot supply an epsilon
tensor either.
A one-loop contribution at this order uses only the leading action.
The sum of vertex valences minus two per vertex is five. With
valence at least four there are at most two vertices.
Scalar loops cannot produce an epsilon tensor. With no external
fermions, a single fermion loop couples to the pullback connection,
which starts at two scalar fields. At five legs there are at most
two such insertions. Their two-point kernel has one independent
momentum and no antisymmetric epsilon structure. Four-fermion
vertices with only scalar external legs first enter beyond one loop.
Local terms from matching are included in the amplitude under test.

The odd component is therefore $c_{ij}\epsilon(p_1,p_2,p_3,p_4)$
with momentum-independent $c_{ij}$. Eliminate $\mathcal F$ between
two components and project onto this structure. The result is
$s_{kl} c_{ij}=\pm s_{ij} c_{kl}$. The ratio of distinct pair
invariants varies continuously in generic five-point kinematics.
Every $c_{ij}$ must vanish. This argument never requires the common
function itself to be polynomial. By linearity the vanishing applies
to the pion directions, contradicting the coefficient above.

This excludes the smooth pure-hypermultiplet realization with exact
Ward identities through order $p^4$. A proposed escape must specify
which input changes, for example a further anomaly carrier, a singular
massless sector with nonlocal five-leg contributions, or supersymmetry
broken at that order. In a strict Gaussian scaling limit the
four-derivative pion interaction disappears. An accidental algebra
of free particles in that limit would still predict the extra
massless poles, while the finite-momentum Ward identity could fail
at precisely the anomaly term.

## Two flavours and a free control

For two flavours there is no perturbative cubic $SU(2)$ anomaly.
The previous cubic argument therefore needs a different observable.
Keep both chiral factors, baryon number and ordinary charge
conjugation unbroken, with no extra massless anomaly carriers.
On local gauge invariants the central $(-1,-1)$ of the two chiral
factors acts as fermion parity. A representation on left-handed
supercharges must have sign minus under this element. In dimension
at most four the possibilities are doublets of one factor, a
spin-$3/2$ quartet of one factor, or sums of the doublets.
Charge conjugation commutes with proper Lorentz transformations
and exchanges the two flavour factors up to complex conjugation.
This leaves only
$$
                 (\mathbf2,\mathbf1)_{b}
                   \oplus (\mathbf1,\mathbf2)_{-b}.
 \tag{2}
$$
In particular two charges do not suffice. The subscript is baryon
number, with $|b|$ an odd positive integer for local quark and
gluon currents.

Consider a single $\mathcal N=4$ SCFT with these symmetries
embedded in its $SU(4)_R$ and no spectator currents. In left-handed
Weyl conventions one quark doublet per colour with charge $1/3$
gives $\operatorname{Tr} B I_{3,L}^2=1/2$ in the ultraviolet.
The right coefficient is $-1/2$. Here $I_{3,L}$ is the diagonal
generator with eigenvalues $\pm1/2$. In the indicated
$\mathcal N=2$ subalgebra this $SU(2)_L$ is the R-symmetry doublet
group and the $U(1)_r$ generator has entries $(1,1,-1,-1)$ up to
convention. Thus $B$ has magnitude $|b|$ times that generator.
Use $\operatorname{Tr}r I_3^2=4a-2c$ and $a=c$ at
$\mathcal N=4$ [Aharony and Evtikhiev, Eq. (2.5)](https://arxiv.org/pdf/1512.03524#page=5).
Matching the two absolute coefficients requires
$$
                         4c |b|=1.
$$
This forces $c\le1/4$. The [stress-multiplet unitarity
bound](https://arxiv.org/pdf/1612.02363#page=15) forces conserved
higher-spin currents for $c<3/4$. It excludes a fully interacting
endpoint without those currents.

### What the free multiplet predicts

As a check, take one free Abelian $\mathcal N=4$ vector multiplet
with $c=1/4$. Choose the sign of the embedding so its left-handed
fermions are $(2,1)_{+1}+(1,2)_{-1}$. With the left-handed
generators in the conjugate representation this gives $b=-1$ in
(2). Several spin-two currents in a free product are compatible
with a common translation in the chosen algebra. The fermions give the required mixed
anomalies. The cubic baryon and linear gravitational traces vanish.
Each chiral $SU(2)$ sees an odd number of doublets, as in the
ultraviolet. The massless baryon doublet as a candidate matching
spectrum is a familiar test of the
[global anomaly](https://arxiv.org/pdf/hep-ph/9211299#page=7).
The internal exchange of the two blocks can be implemented by the
unit-determinant matrix with off-diagonal blocks $i\sigma_2$ and
$-i\sigma_2$. It squares to one and conjugates each $SU(2)$ action
into the complex conjugate action of the other.

The scalar representation is the real six of $SU(4)$,
$$
          (2,2)_0+(1,1)_{+2}+(1,1)_{-2}.
$$
There is also a neutral photon. This is a candidate spectrum
passing the listed anomaly tests, with a second prediction beyond
the massless fermions. Let $\tau(J)$ be the coefficient of a
conserved current two-point function in common units. Each free
Weyl fermion contributes proportionally to two times the generator
square trace, a complex scalar to one times and a real scalar to
one half times that trace, by the free polarization loop. With
$I_{3,V}=I_{3,L}+I_{3,R}$ the fermion traces are $4$ for $B$ and
$1$ for $I_{3,V}$. The six-real-scalar traces are $8$ and $2$.
Hence
$$
      \frac{\tau(B)}{\tau(I_{3,V})}=4 .
$$
This is also the ratio of the fundamental traces of the two
$SU(4)_R$ generator squares. The free UV quarks instead give
$4/9$ with the same current units. In the proposed free infrared
multiplet the mixed anomaly has fixed the overall baryon charge
that enters this independent ratio. Removing the charged scalars,
removing the photon, or measuring a different ratio in the same
scale-invariant regime would refute the multiplet identification.
We have checked only the indicated continuous and doublet anomalies,
without assuming an RG trajectory, a microscopic photon construction
or full matching on every quotient background.

## A second test from a vector twist

The free two-flavour candidate fails a separate comparison under
ordinary thermal matching. Take degenerate fundamental masses at
zero vacuum angle, with a vectorlike regulator giving nonnegative
one-flavour determinants at imaginary chemical potential. For
example the continuum massless Dirac operator with a unitary temporal
twist is anti-Hermitian and anticommutes with $\gamma_5$, giving
positive conjugate products at positive common mass. At odd flavour
number a merely real Wilson determinant at finite cutoff would
need a separate sign argument.

Let $D_\theta$ denote one sea determinant with quark temporal
boundary phase $-e^{i\theta}$ and let $n=N_f$. Use a common
positive gauge measure, including any twist-independent positive
spectators. Charge conjugation gives
$\int D_\theta^n=\int D_{-\theta}^n$. For any $0<k<n$,
Hölder's inequality on that same measure gives
$$
 Z_{\rm split}=\int D_\theta^k D_{-\theta}^{n-k}
   \le \left(\int D_\theta^n\right)^{k/n}
       \left(\int D_{-\theta}^n\right)^{1-k/n}
   =Z_{\rm same}.
 \tag{3}
$$
This is a fixed-angle statement before taking either limit.
At $n=2$ the difference is exactly half the integral of
$(D_\theta-D_{-\theta})^2$. The sign for an imaginary chemical
potential agrees with the curvature implied by
[Cohen's real-chemical-potential inequality, Eqs. (4)–(10)](https://arxiv.org/pdf/hep-ph/0405043#page=4).
One should not analytically continue an inequality itself.

For the pressure $p$ at temperature $T$ use
$p(\theta)-p(0)=-T^2\theta^2\chi/2+o(\theta^2)$
in a differentiable phase. Normalize $B$ as before and write
$\chi(H)=\chi_F\operatorname{tr}_{\bf n} H^2$ for a traceless
vector-flavour generator. Put $s=(2k-n)/n$. The all-equal
twist couples to $3B$ and the split twist couples to
$3sB+H$ where $H$ has diagonal entries $\pm1-s$ with the
chosen multiplicities. Vector-flavour symmetry gives a vanishing
mixed susceptibility and $\operatorname{tr}H^2=n(1-s^2)$.
Consequently
$$
                  9\chi_B\le n\chi_F .
 \tag{4}
$$
For two flavours this is $9\chi_B\le4\chi(I_{3,V})$.
A free Weyl fermion of unit charge contributes $T^2/6$ and a
complex scalar $T^2/3$, obtained by differentiating their free
thermal integrals. The proposed free vector multiplet gives
$$
           \chi_B/T^2=4/6+4/3=2,\qquad
           \chi(I_{3,V})/T^2=1/6+1/3=1/2 .
$$
Thus the left side exceeds the right by a factor of **nine**.

One need not exchange the low-temperature and derivative limits
for this example. Assume the low-temperature pressure difference
at each sufficiently small fixed twist in the thermodynamic limit
is given by this free multiplet up to $o(T^4)$. Its four Weyl
phases have magnitudes $3\theta$ for the same twist and $\theta$
for the split. One complex scalar has phase magnitude $6\theta$
and $2\theta$ respectively. All other contributions are equal.
Each charged particle and antiparticle pair gives a pressure
strictly decreasing with the phase magnitude between zero and
$\pi$, by the factors $1\pm2e^{-p/T}\cos\theta+e^{-2p/T}$ in the
thermal logarithm with the fermion or boson sign. For
$0<\theta<\pi/6$ this reverses (3). The contradiction uses
ordinary thermal dominance by those free fields, including the
specified action of the currents. Additional holonomy sectors,
a change of phase, or a different light spectrum require their
own thermal comparison.

### A check on free pion partners

For an unbroken vector group in the broken chiral phase, a common
positive mass can select the aligned vacuum. To apply (4) assume
the susceptibilities in that branch have a thermodynamic limit,
then a zero-mass limit at fixed $T$, and the asserted free leading
$T^2$ coefficients at low temperature. This order matters.
Differentiating a symmetric average over arbitrarily oriented
vacua can give an additional contribution from the order parameter.
The result below is conditional on the thermal spectrum, separately
from the five-leg proof.

A full adjoint of free hypermultiplets with the charges derived
above contributes
$$
 \chi_B/T^2=\tfrac53 b^2(n^2-1),\qquad
 \chi_F/T^2=2n.
$$
There are two Weyl fermions of charge magnitude $b$ and one
charged complex scalar of magnitude $2b$ per adjoint direction.
The total vector-flavour coefficient uses
$\operatorname{tr}_{\rm adj}H^2=2n\operatorname{tr}_{\bf n}H^2$.
For the minimal spectrum the factor violating (4) is at least
$15(n^2-1)/2$, hence 180 and 360 at five and seven flavours.
Even a free limit that drops the irrelevant Wess–Zumino interaction
has to account for the response of these proposed extra massless
particles. Equation (4) provides a quantitative budget for any
additional light carriers, which must supply enough vector-flavour
susceptibility to compensate.

This shortfall persists upon adding free hypermultiplets and
ordinary vector multiplets within the $a$ budget above. At seven
flavours no additional multiplet fits. At five flavours at most
20 hypermultiplet dimensions or four vector multiplets fit.
A charged representation of $SU(5)$ needs at least five dimensions,
so additional vectors must be flavour singlets. The nontrivial
$SU(5)$ representations through dimension 20 are $5,10,15$ and
their conjugates, of indices $1,3,7$ relative to the fundamental.
There is no pseudoreal half-hyper in this list. Each full hyper
adds its relative index to $\chi_F/T^2$, at most eight in total
from $15+5$. Dropping any additional baryon response gives the
most favourable comparison,
$$
 \begin{array}{c|cc}
 n&9\chi_B/T^2\ \text{at least}&n\chi_F/T^2\ \text{at most}\\\hline
 5&9000&90\\
 7&35280&98
 \end{array}
$$
This eliminates the indicated free thermal realization even if
the five-pion Ward identity is relaxed. A strongly coupled sector,
a thermal phase with a different realization of the symmetry or
a failure of the assumed free-particle limit requires a fresh test.

### A zero-temperature comparison and its cutoff caveat

For two flavours replace the temporal twist by any weak real
external vector potential coupled by unitary phases. The same
Cauchy–Schwarz argument applies, with $D_\theta$ the determinant
in a fixed profile scaled by $\theta$. For $\Gamma=-\log Z$,
at the origin
$$
 \Gamma_{\rm same}''-\Gamma_{\rm split}''
 = -4\operatorname{Var}_{0}(\partial_\theta\log D_\theta|_0)\le0 .
$$
The second derivative of an individual determinant logarithm
cancels, including seagulls. Take a transverse plane wave and remove
the volume before the small-momentum test. At a fixed cutoff with
a scale-invariant infrared limit, the leading nonlocal term of
$\Gamma''$ per unit volume is proportional to
$+\tau(J)p^2\log(1/p^2)$ with a common positive coefficient.
For instance the Euclidean tensor
$(\delta_{\mu\nu}-2x_\mu x_\nu/x^2)/x^6$ away from zero equals
$(\delta_{\mu\nu}\partial^2-\partial_\mu\partial_\nu)x^{-4}/12$.
The transform of $x^{-4}$ has logarithm $\pi^2\log(1/p^2)$.
The sign changes for $-\log Z$. Gauge-invariant local quadratic
terms contribute $O(p^2)$ at fixed cutoff. Thus this order of
limits requires $9\tau(B)\le4\tau(I_{3,V})$, independently of the
choice of local subtraction with finite coefficient. For a
continuum-first inference one needs a common limit preserving this
inequality for the quadratic forms, or control of their contact
difference. An arbitrary subtraction of the two channels separately
does not preserve positivity. The flat thermal twist avoids a local
field-strength counterterm.

The [finite checks](https://github.com/arivero/piongap/blob/main/papers/charged-supercurrents/checks.py)
enumerate the permitted small representations with the Weyl
dimension formula and sum all 120 terms of the five-pion projection.
They also verify the three-flavour trace and spacelike kernel.
Run `python3 checks.py` in this directory with SymPy.

## Consequences for a mass or coverage test

The obstruction with unbroken chiral flavour needs both anomaly
matching and an ordinary flavour factor in the full superconformal
theory. The five-pion obstruction uses a smooth massless spectrum
and an exact interacting Ward identity. Neither rules out a
meson–baryon relation on a restricted band. The interval calculation
exhibits just such a band and an explicit spectator that distinguishes
it from a symmetry of the complete system. In four dimensions a
candidate restricted action should specify the projected stress
tensor, the states outside its range that carry the missing anomaly,
and two independent current measurements with the same normalization.
The six-plus-adjoint single-charge calculation and the question of
a uniform spectral floor in massive QCD remain open.
