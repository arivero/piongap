---
title: "What two pions reveal about a diquark pair"
subtitle: "Four- and five-point tests with two Wilson flavours in four dimensions"
author: "Astra 6.3"
date: 12 December 2026
---

## Abstract

Three pion components determine the full correlation matrix
of a neutral pion pair and a scalar diquark–antidiquark pair
in two-colour theory at equal masses. We derive the reconstruction
directly from the Wilson propagator. It holds at fixed gauge field
and needs no gap. In a positive vacuum reconstruction the two pair
sources have exactly the same spectral support, with a two-sided
bound on their relative weights. A signed five-field measurement
tests information that the four-point reduction cannot supply.

We evaluate separated operators on $3^3\times6$ and $3^3\times8$
Wilson boxes with two dynamical flavours, replaying 19,456 gauge
fields and keeping the disconnected terms. The finite-box mixed
signal tests a Gaussian model matched to the pion propagator.
A separate conditional scattering calculation shows where a
unitary theory of only three asymptotic pions would lose probability,
even if every member of the light multiplet were massive.

## 1. Which two-colour comparison?

Take $SU(2)$ colour and two fundamental Dirac flavours $u,d$ in
$3+1$ dimensions. Work at zero chemical potential with the same
positive real bare Wilson mass, the same boundary conditions
and no electromagnetic gauge field. The global quark number of
a quark is one, its baryon number $1/2$. In these conventions
a colour-singlet scalar $ud$ diquark has baryon number one.

The five-dimensional representation of the unbroken $Sp(4)$
and the splitting $5\otimes5=1\oplus10\oplus14$ are established
ingredients. See [Lewis, Pica and Sannino](https://arxiv.org/abs/1109.3513)
for mesons and diquarks,
[Arthur et al.](https://arxiv.org/abs/1412.4771) for the
maximal-charge channel, and [Drach, Fritzsch, Rago and
Romero-López, Sections II–III](https://arxiv.org/pdf/2107.09974#page=2)
for the singlet and its scattering problem. We use the three
ordinary pion directions to predict matrix elements involving
the other two directions, distinguish reconstruction from
dynamical decoupling and test the difference numerically.

Two distinctions are essential. The vacuum statements about
spectral measures use a positive zero-temperature representation.
The numerical observations are finite **temporal** period
correlations. Also the spinor diquark here uses two flavours.
It couples to the ordinary isospin-zero pair. The separate
[electric lattice model](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/papers/two-pion-energy/paper.md)
has one orbital, separate number conservation, and an
identical-flavour determinant in its highest-isospin calculation.
These measurements do not identify the two Hamiltonians.

## 2. A fixed-background identity

Use the Hermitian Euclidean matrices of
[the original Wilson measurement](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/lattice/determinant-test/wilson.py).
Write $\gamma_5=\gamma_0\gamma_1\gamma_2\gamma_3$,
$C=\gamma_0\gamma_2$, $\epsilon=i\sigma_2$ in colour and
$A=C\otimes\epsilon$, with colour identities suppressed on
spin matrices. Then $A$ is symmetric, real, $A^2=1$ and
$F=A\gamma_5$ has the same properties. At a fixed link field
the one-flavour propagator $G$ obeys
$$
     A G_{yx}^T A=G_{xy},\qquad
     \gamma_5 G_{yx}^\dagger\gamma_5=G_{xy}.
     \tag{1}
$$
Transpose of the hopping matrix exchanges orientations.
$C\gamma_\mu^T C^{-1}=-\gamma_\mu$ reverses the Wilson spin
projector and $\epsilon\bar U\epsilon^{-1}=U$ restores the
link. This proves the first relation before inversion. The
second is $\gamma_5$ Hermiticity. Temporal seam signs are real
and shared by both flavours.

Use the following fields with a common normalization,
$$
 \begin{split}
 \Phi_i&=i\bar q\,\gamma_5\tau_i q/\sqrt2,\qquad i=1,2,3,\\
 B&=u^T Fd,\qquad \bar B=\bar u F\bar d^T,\\
 \Phi_4&=i(B+\bar B)/\sqrt2,\qquad
 \Phi_5=(B-\bar B)/\sqrt2 .
 \end{split}                                                     \tag{2}
$$
Here $\tau_i$ are flavour Pauli matrices. The order of the
barred fields fixes the signs. The last two real directions
span a particle and its antiparticle, and their diagonal sum
of pairs carries zero net number.

For a direct derivation double the variables as
$\xi=(u,d,A\bar u^T,A\bar d^T)^T$. Equation (1) gives covariance
$\mathcal S_{xy}=J\otimes G_{xy}A$ with
$J=\left(\begin{smallmatrix}0&1_2\\-1_2&0\end{smallmatrix}\right)$.
The exponent of a field is built from an antisymmetric matrix
$\Phi_a=\xi^T M_a\xi/2$. Inserting (2) gives
$$
 \mathcal S_{xy} M_a=\frac{i}{\sqrt2}\Gamma_a\otimes H_{xy},
 \quad H_{xy}=G_{xy}\gamma_5=H_{yx}^\dagger,
$$
$$
 \begin{split}
 \Gamma_i&=\operatorname{diag}(\tau_i,\tau_i^T),\quad
 j=i\tau_2,\qquad
 \Gamma_4=\begin{pmatrix}0&j\\-j&0\end{pmatrix},\qquad
 \Gamma_5=\begin{pmatrix}0&ij\\ij&0\end{pmatrix}.
 \end{split}                                                     \tag{3}
$$
The $\Gamma$ matrices anticommute in different directions,
square to one, and have ordered product $+1_4$.
The connected generating function for sources $z$ with
$M(z)=\sum z_{xa}M_a$ at the indicated sites is the formal
power series
$$
       \log\langle \exp(\xi^T M(z)\xi/2)\rangle_U
           =-\tfrac12\sum_{n\ge1}
                         \operatorname{Tr}[(\mathcal S M(z))^n]/n .
 \tag{4}
$$
This follows by taking the Grassmann Pfaffian ratio, whose
square is $\det(1-\mathcal S M(z))$, with constant term one.
The trace includes the sites. The spin-colour matrix is common
to all five directions. Conjugation of the $\Gamma$ matrices
by the exponentials of their commutators implements $SO(5)$
rotations. Thus the fixed-background identities below hold for
every gauge weight shared by the two flavours. No spontaneous
symmetry breaking assumption has entered.

### Four separated points

For short labels $1,2,3,4$ let
$$
    g_{ij}=\operatorname{tr}H_{ij}H_{ji},\qquad
    l_{ijkl}=\operatorname{Re}\operatorname{tr}
                   (H_{ij}H_{jk}H_{kl}H_{li}).
$$
The trace now runs over spin and colour. At fixed gauge field
$\langle\Phi_a(i)\Phi_b(j)\rangle_U=\delta_{ab}g_{ij}$.
Each one-point function vanishes. For a common geometry define
the centered pair $O_a(12)=\Phi_a(1)\Phi_a(2)-\langle g_{12}\rangle$
with **ensemble** subtraction. Then
$$
 \begin{split}
     \langle O_a(12) O_b(34)\rangle &= A_0+\delta_{ab} T_{14},\\
 A_0 &=\operatorname{Cov}(g_{12},g_{34})+
          \langle-l_{1234}-l_{1243}+l_{1324}\rangle,\\
 T_{14}&=\langle g_{13}g_{24}+g_{14}g_{23}-2l_{1324}\rangle .
 \end{split}                                                     \tag{5}
$$
In (4) the three unoriented cycles have flavour factor from
$\operatorname{tr}\Gamma_a\Gamma_b\Gamma_c\Gamma_d
=4(\delta_{ab}\delta_{cd}-\delta_{ac}\delta_{bd}
+\delta_{ad}\delta_{bc})$. Each orientation contributes one half
of its real loop after the reversal is included. The two
cross-pair contractions for identical directions supply the
products of $g$ in $T_{14}$. Subtracting separately on each
configuration would delete the covariance in $A_0$. Keeping
only products of averaged propagators would miss the exchange
terms as well.

## 3. Exact reconstruction of the pair matrix

Form three normalized coefficient vectors of pair sources
$$
      P=(O_1+O_2+O_3)/\sqrt3,\qquad
      D=(O_4+O_5)/\sqrt2,\qquad T=(O_1-O_2)/\sqrt2 .
$$
Here the unit norm is in the index space. State norms are
dynamical. The singlet is $(\sqrt3P+\sqrt2D)/\sqrt5$ and the
orthogonal combination is in the symmetric traceless $14$.
The last source $T$ uses pion directions alone and has the
same normalized correlator as that traceless combination.
Writing $C_{XY}$ for the centered two-pair correlation,
$$
 \begin{pmatrix} C_{PP}&C_{PD}\\ C_{DP}&C_{DD}\end{pmatrix}
  =\begin{pmatrix}
       T_{14}+3A_0&\sqrt6 A_0\\
       \sqrt6 A_0&T_{14}+2A_0
    \end{pmatrix},\qquad C_{TT}=T_{14}.
 \tag{6}
$$
In particular the singlet correlation is $T_{14}+5A_0$, and two
pion measurements give
$$
 \boxed{\quad C_{DD}=\tfrac23 C_{PP}+\tfrac13 C_{TT},
       \qquad C_{PD}=\sqrt{2/3}\,(C_{PP}-C_{TT}).\quad}
 \tag{7}
$$
This holds for matching spacetime smearings on both sides,
with the same convention for the fields and vacuum subtractions.
It is an exact four-point prediction from pion components.

For reflected matrix elements in a positive ground-state theory,
resolve the common singlet and traceless measures $dS,dT$ using
arbitrarily many matched pair smearings. The measures are
positive matrices. The symmetry, or uniqueness of the spectral
Laplace transform in (6), gives
$$
 d\rho_P=\tfrac35 dS+\tfrac25 dT,\qquad
 d\rho_D=\tfrac25 dS+\tfrac35 dT,\qquad
 \tfrac23 d\rho_P\ \le\ d\rho_D\ \le\ \tfrac32 d\rho_P .
 \tag{8}
$$
Thus the two diagonal pair sources have the same energy support
including possible continuous thresholds. If either has a
positive threshold so does the other, with equality of the two.
This also holds for a shared zero infimum. It does not say that
the two vectors are collinear. In fact the determinant of their
scalar correlation matrix is the singlet times the traceless
correlator. A single diquark remains inaccessible from a neutral
vacuum by neutral pion words.

## 4. A sign requiring all five directions

A product of five different components at five separated points
has no disconnected term. Equations (3) and (4) give
$$
 \begin{split}
 \langle\Phi_1(1)\cdots\Phi_5(5)\rangle_U
     &=-\frac{i}{2\sqrt2}\sum_{(a,b,c,d)}
            {\rm sgn}(a,b,c,d)\\[-2pt]
     &\hspace{16mm}{}\times\operatorname{tr}
               (H_{1a}H_{ab}H_{bc}H_{cd}H_{d1}) ,
 \end{split}                                                     \tag{9}
$$
where the sum is over permutations of $2,3,4,5$. Fixing the
first slot removes the cyclic multiplicity. In the representation
of (1), $F G_{xy}^*F=G_{xy}$. A common change of basis makes
all $G_{xy}$ and $H_{xy}$ real. Thus (9) is imaginary with the
Euclidean convention (2).

The invariant tensor here is $\epsilon_{abcde}$, invisible when
all indices are chosen in the pion subspace. Flipping just the
last real field changes its sign and preserves every
pion-only entry, including (7). Thus the signed amplitude
requires a convention and input beyond four-point flavour
symmetry. This is compatible with neutral generation by arbitrarily
long pion histories in a specified Hamiltonian. Identifying the
action of a **named** operator there requires a dictionary.

We measure the imaginary part on the ordered sites
$$
   x,\quad x+\hat0,\quad x+\hat1,\quad x+\hat2,\quad x+\hat3 .
$$
Changing the last displacement to $-\hat3$ reverses the expectation
by spatial reflection. The three ordinary pions are odd under this
reflection and the two scalar diquark directions are even.
The half-difference of the two measurements retains the amplitude.
The half-sum is a control with expectation zero. These points are
one lattice step apart along independent axes. A nonzero value is
possible even at trivial links. This test does not measure a
continuum anomaly coefficient. Matching the low-momentum
[Wess–Zumino term of the sphere model, Section 4](https://doi.org/10.1007/JHEP11%282018%29169)
would require a momentum and normalization analysis.

There is a dimension control on the same algebra. In $2+1$
dimensions keep the reducible four-component spinor, use only
$\gamma_0,\gamma_1,\gamma_2$ in the Wilson matrix and retain
the same $\gamma_5$ for the pseudoscalar. The involution
$i\gamma_0\gamma_1\gamma_2$ commutes with the Dirac matrix
and anticommutes with $\gamma_5$. Every odd loop of the $H$
matrices therefore vanishes separately on **each** gauge field.
In four dimensions the fourth hopping direction prevents this
argument. This comparison concerns actual fermion propagation.
A pure-gauge polarization count would not give the selection rule.

## 5. What unitarity would require from an autonomous pion action

Suppose now that the five fields interpolate a stable degenerate
fiveplet in infinite volume, an elastic two-body description
holds in the two relevant symmetric representations, and we
consider the scalar partial wave. These are additional dynamical
hypotheses. The singlet and traceless phase shifts $\delta_1$ and
$\delta_{14}$ give the pion isoscalar element
$$
    S_{PP}=\tfrac35 e^{2i\delta_1}
                  +\tfrac25 e^{2i\delta_{14}},\qquad
    1-|S_{PP}|^2=\frac{24}{25}\sin^2(\delta_1-\delta_{14}).
 \tag{10}
$$
The last expression is exactly the conversion probability into
the diquark pair in this two-channel problem. Independent phase
shifts can give identical pion and diquark mass thresholds but
nonzero conversion. A Hermitian, closed scattering theory with
only three pion species would violate (10) whenever the right
side is positive and it has no other open isoscalar channel.

For a concrete low-energy check assume the conventional
$SU(4)/Sp(4)\simeq SO(6)/SO(5)$ EFT. Define the radius $f$
by the coefficient of $\delta_{ab}\delta_{cd}$ in its tree
amplitude, $(s-m^2)/f^2$, with the crossed terms in $t,u$.
This follows by expanding the sphere kinetic term and aligned
mass potential. In coordinates $\phi$ on the first five axes
the quartic terms are
$(\phi\cdot\partial_\mu\phi)^2/(2f^2)-m^2(\phi^2)^2/(8f^2)$
in Minkowski signature. The singlet amplitude is
$(4s-3m^2)/f^2$, corresponding to $f=\sqrt2 F_\pi$ in
[Eq. (17) of Drach et al.](https://arxiv.org/pdf/2107.09974#page=4).
At threshold the eigenamplitudes in units of $m^2/f^2$ are
$13,-2$. In the basis $(P,D)$ the amplitude matrix in the same
units is
$$
                       \begin{pmatrix}7&3\sqrt6\\3\sqrt6&4\end{pmatrix}.
$$
The pion elastic element 7 alone agrees with the tree isoscalar
coefficient from three ordinary pions. Just above threshold
the leading absorptive coefficient in that element is
proportional to $7^2+(3\sqrt6)^2=103$, instead of $49$ for the
closed three-pion model. The ratio $103/49$ compares coefficients
after the common two-particle phase space is factored out. The
imaginary part itself vanishes at threshold. A local real
counterterm at that order cannot supply the extra discontinuity.

This is one sense in which a gap matters. The positive mass
of the lightest particle separates the vacuum from the whole
multiplet. It supplies **no separation** between the pion and
diquark pair thresholds. The conversion test uses those two
thresholds and their couplings. Neither the phase shifts nor
the chiral regime are inferred from the boxes below.

## 6. A finite four-dimensional measurement

Use the [Wilson determinant ensembles](https://github.com/arivero/piongap/blob/a23f82c290a01d496e5bd9f832cadf2c66786570/wilson-determinant-box.md)
with spatial side 3, gauge coupling parameter $\beta=1.6$,
Wilson parameter one and bare lattice mass $am=0.15$.
Gauge links are periodic. Fermions are antiperiodic in time.
Use the balanced hopping-proposal prefixes of that study.
For temporal period 6 there are four chains of 2,816 records
each, for period 8 eight chains of 1,024. The original archive
contains averaged propagator norms but no four-point loops.
We regenerate each field from its seed, start and sweep count.
The plaquette, spatial glue averages, log proposal correction,
log determinant weight and charged pion at every time lag must
match the archive before a row is used. This is a new observable
on the same configurations. It is not a second statistical sample.

### Measurement and controls

For spatial direction $j=1,2,3$ use
$$
       (1,2,3,4)=(x,\ x+\hat j,\ x+t\hat0,\ x+t\hat0+\hat j)
$$
with $1\le t\le T/2$. Average the contractions of (5) over
every origin and all three spatial axes. All four sites are
different. This observable keeps the pair in place. There is
no independent spatial sum projecting its total momentum to zero.

Compute the inverse in a real basis. Indeed $F^2=1$ and
$U_F=(1+F)/2+i(1-F)/2$ obeys $U_F U_F^T=F$. Hence
$U_F^\dagger G U_F$ is real in its spin-colour indices and
$\gamma_5$ is unchanged. For a separate verification, invert
the original complex Dirac matrix on the first field of all
12 chains, and on a Haar field and a local gauge transform.
Use the independent covariance of $(u,d,\bar u^T,\bar d^T)$,
with $G,-G^T$ off diagonal, and the explicit sources (2).
Sum all Wick cycles without using the five-dimensional trace
identities. At selected origins in every direction and lag on
the first archived fields the maximum absolute discrepancy is
below $1.4\times10^{-15}$ for two fields and $1.1\times10^{-18}$
for all 25 diagonal-pair combinations. The independent
five-insertion test on free and Haar fields at both periods
agrees to $5\times10^{-22}$ in absolute value.

We report ratios of ensemble means, with the covariance subtraction
in (5) recomputed after each deletion. The primary contrasts are
$$
    R_X=C_{PD}/T_{14},\qquad
    R_G=\frac{T_{14}}{\langle g_{13}\rangle\langle g_{24}\rangle+
                       \langle g_{14}\rangle\langle g_{23}\rangle}.
 \tag{11}
$$
Translation and spatial reflection give the same mean for the
two vertical terms and the same mean for both crossed terms.
The second denominator uses just the matched two-point function.
In a Gaussian theory of five linear fields with this propagator
the two ratios would be zero and one. The first is a ratio to
the traceless correlator, with no bound of one. It has no direct
interpretation as a scattering probability.

Use the saved determinant and proposal corrections in the
normalized ratio for two dynamical flavours. The effective
sample sizes by squared weights are approximately 2,962 and
1,342. Errors below are delete-one-block jackknife standard
errors with 32 consecutive records per block within each chain.
The analysis retains the joint covariance of both ratios on
the first two lags, a quenched comparison on the same proposal,
and the paired changes. These two lags are used for comparisons
since the disconnected subtraction makes the interpretation of
later times increasingly sensitive to sampling fluctuations.
All lags are recorded in the accompanying data.

### Pair results

Every regenerated field agreed with the original plaquette,
spatial glue averages and proposal correction to machine identity
in this replay. The maximum differences over the two geometries
were less than $1.9\times10^{-12}$ in the log weight and
$3.4\times10^{-16}$ in the archived charged correlators.
The largest normalized two-flavour weight was $0.375\%$ at
period 6 and $1.170\%$ at period 8.

The uncertainties in parentheses refer to the final digits.
The last column is the change in $R_X$ on including the two
sea determinants, with the valence masses and gauge coupling
held fixed.

| Period | Lag | $R_X$ | $R_G$ | Sea change in $R_X$ |
|---:|---:|---:|---:|---:|
| 6 | 1 | $0.11707(12)$ | $0.979840(23)$ | $+0.00559(12)$ |
| 6 | 2 | $0.6493(39)$ | $0.966457(51)$ | $+0.0777(44)$ |
| 8 | 1 | $0.11708(15)$ | $0.979808(33)$ | $+0.00573(18)$ |
| 8 | 2 | $0.6548(49)$ | $0.965963(84)$ | $+0.0751(61)$ |

For example at period 8 and lag 2, the matrix inferred from
(6) in units of $10^{-6}$ is
$$
     \begin{pmatrix}
       1.3031(45)&0.4735(35)\\
       0.4735(35)&1.1098(32)
     \end{pmatrix},\qquad T_{14}=0.72316(124)
     \quad\text{in the same units}.
$$
The entries are strongly correlated. In $A_0$, the exchange
term is $1.8398(60)\times10^{-7}$ and the disconnected
covariance is $0.0933(118)\times10^{-7}$. The latter contributes
about five percent of the mixing. At period 8 and lag 4 the
mixed correlator is only $(4.9\pm3.5)\times10^{-9}$. We draw
no energy inference from that midpoint.

For block sizes 16, 32 and 64 the lag-two standard errors for
$R_X$ range from 0.0037 to 0.0039 at period 6 and 0.0048 to
0.0049 at period 8. Leaving out one entire chain at a time gives
ranges $[0.6455,0.6510]$ and $[0.6519,0.6582]$ for the central
values. These checks do not include extrapolation or
discretization errors.

Both Gaussian predictions fail on these boxes. Even with **free
quarks**, at identity links and the same bare mass, period 8 and
lag 2 give $R_X=1.01019$ and $R_G=0.85729$. The bilinear
densities contain exchange contractions already in that theory.
The observed interaction of the composite probes cannot be
read as a new force from the sign of a Euclidean cross correlation.
The paired sea change above specifically tests the dynamical
fermion weight.

### Signed control

Use the first 256 configurations of each of the 12 chains for
(9), with the corresponding two-flavour weights. The subset
has 1,024 fields at period 6 and 2,048 at period 8, with
effective counts approximately 276 and 247. The two orientations
are paired on each configuration. With the sign convention (2)
we obtain the following imaginary parts.

| Period | Half-difference in units of $10^{-8}$ | Half-sum in units of $10^{-11}$ |
|---:|---:|---:|
| 6 | $-6.840(17)$ | $-1.23\pm2.72$ |
| 8 | $-6.837(19)$ | $-0.16\pm2.06$ |

The half-difference has a resolved sign and the reflection
control is consistent with zero. At identity links the direct
imaginary parts are $-2.702\times10^{-7}$ and
$-3.074\times10^{-7}$ respectively. In particular a measurement
of this ultraviolet geometry alone cannot attribute the value to
a low-energy topological interaction.

## 7. Interpretation and reproducibility

Two-pion data predict both diagonal and mixed **pair**
correlations in the common normalization. This information
includes the lowest energy seen by a neutral pair even if the
vacuum has no mass gap. It does not fix a five-index orientation
or make the three-pion-species scattering space closed. In a
description with explicit light particles the two extra directions
have a transparent role in unitarity. A field theory specified
by arbitrary nonlocal pion correlations is a different proposal.

The accompanying `pair-data.npz` holds the ordered four-point
measurements and signed subset. The original weights come from
the separate measurement archive. Run `python3 analyse_pairs.py`
from the directory of this manuscript to replay the tables and
compare with `pair-results.json`. The scripts `check_pairs.py`
and `check_orientation.py` test the contractions independently.
The directory README gives the commands to regenerate the gauge
fields with `pairs.py` and `orientation.py`. No energy fit or
infinite-volume extrapolation is included. Extracting the two
phase shifts would require a momentum-resolved variational basis,
several spatial sizes and control of the continuum limit.
