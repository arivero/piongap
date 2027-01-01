---
title: "Which states do hadronic operators miss?"
subtitle: "A spectral coverage test in finite-volume lattice gauge theory"
date: "3 December 2026 · Updated 22 December 2026"
---

## Abstract

A spectrum extracted from interpolating fields can omit an entire low-energy sector. We give a finite-volume certificate combining three Euclidean correlation matrices with an independent bound on the unobserved part of the spectrum. In an open one-dimensional staggered $SU(3)$ gauge theory we ask how far the ends of a meson operator have to be separated to cover a specified band. On a ten-site chain of physical length eight, strings with at most three bonds provide 16 columns for 21 measured neutral levels. Five bonds suffice, with measured least squared projection 0.977710. Adding the adjoint strings at the shorter endpoints already gives 0.984338. On five fixed-length refinements independent sign and variational tests certify 3, 8, 12, 21 and 27 neutral excitations. Using the interacting vacuum and two source moments, we determine the minimum physical radius for the two orientations on each mesh. The sharp common radius is $12/5$, with worst squared projection above 0.09 on all five. At twelve sites the minimum is two. The shorter forward sources miss at least seven independent dimensions there, and adding their adjoints gives a certified lower bound of 0.134. A common time average raises the bound above 0.99 on all five meshes. A corresponding extension of the baryon operators gives 0.933452. In a separate fixed-coupling series, integer Schur-complement certificates give exactly $2N-1$ excitations below 7.4 at every tested size up to $N=40$ sites. We exhibit a volume-dependent crossing between baryon and neutral levels, and a trace test sensitive to a state invisible in every trial correlator. These results identify a specific missing estimate for a hadronic comparison with four-dimensional massive QCD.

## 1. From an observed state to a lower bound

A positive-time two-point function measures the spectral distribution of the state created by its source. In a finite spatial box it can have a clean, positive exponential decay rate even when a lower level has exactly zero overlap. In particular every product of baryon-number-zero meson densities acting on a baryon-number-zero vacuum lies in that sector. A measurement of its long-time decay cannot determine a competing baryon threshold. A less obvious difficulty arises inside a single charge sector. Every eigenvector in a chosen list can have visible overlap and yet some *linear combination* can have very small projection onto the tested space. Resolving an energy and bounding an entire band are different inverse problems. Generalized eigenvalue analyses quantify convergence of the levels visible in a correlation matrix. Here we ask for a uniform statement about the subspace that the matrix covers. [Blossier et al., *On the generalized eigenvalue method for energies and matrix elements in lattice field theory*](https://arxiv.org/abs/0902.1265)

We start in the physical, gauge-invariant Hilbert space. Matching a hadronic effective theory to this space involves both an approximate time evolution and enough states on which that evolution has been tested. A simple example isolates the second requirement. Take a theory whose trial matrices are known at every time. Adjoin a state of energy $\delta>0$ orthogonal to the vacuum and to every trial column. All the trial matrices retain their values as $\delta$ tends to zero. A physical trace distinguishes the theories because the new state contributes $e^{-s\delta}$ to it. Below, that observation becomes an inequality. We then compare the inequality with a direct state count in a gauge model.

## 2. A finite-time coverage certificate

Subtract the vacuum energy. Let $H\ge0$, let $P_0$ project onto the full ground space, and set $S=1_{(0,E_\ast)}(H)$ on its orthogonal complement. Choose $\ell>0$, $T=e^{-\ell H}$ and $q_\ast =e^{-\ell E_\ast}$. Let $V$ be the matrix of the vacuum-subtracted trial columns. Discard exact null combinations, set $G=V^\ast V$ and $W=VG^{-1/2}$. With $P=WW^\ast$, define the least squared projection

$$
 \alpha=\inf_{u\in\mathrm{ran}\,S,\ \|u\|=1}\|W^*u\|^2 .
$$

For a nonempty finite-dimensional band this is the smallest eigenvalue of $U^\ast P U$, where $U$ is *any* orthonormal basis for the band. It is independent of basis rotations on either side. An invertible rescaling of the original fields, including finite multiplicative field normalization, leaves their span fixed.

**Proposition.** Suppose a self-adjoint trial transfer $T_h$ satisfies $T_h\le q_h I$ and $\|TW-WT_h\|\le r$. A positive lower bound $\alpha$ gives

$$
 \|T|_{(\ker H)^\perp}\|\le\min\{1,\max(q_*,q_h+r/\sqrt\alpha)\}.
 \tag{1}
$$

With $T_h=W^\ast TW$, three matrices $C_j=V^\ast T^jV$, $j=0,1,2$, determine both inputs:

$$
 M=G^{-1/2}C_1G^{-1/2},\qquad q_h=\lambda_{\max}(M),\qquad
 r^2=\lambda_{\max}(G^{-1/2}C_2G^{-1/2}-M^2).
$$

*Proof.* Write $R=TW-WT_h$. For $b>\max(q_h,q_\ast)$ let $J$ include the range of $1_{[b,1]}(T)$ on the vacuum complement and $D=J^\ast TJ$. For $X=W^\ast J$ one has $XD-T_h X=R^\ast J$. Integrating $e^{sT_h}R^\ast J e^{-sD}$ for $s\ge0$ gives $X$ and $\|X\|\le r/(b-q_h)$. If the range is nonempty, it belongs to the low band and $\|X\|\ge\sqrt\alpha$. Taking $b$ down to the claimed bound proves (1). For compression, the residual Gram operator is $W^\ast T(I-P)TW$, which yields the displayed expression. An estimate below one in (1) gives a positive finite-box energy in units $-\ell^{-1}\log\|T\|$ on the complement.

**A second route to $\alpha$.** Suppose $Z(s)=\mathrm{Tr}\,e^{-sH}$ exists and is evaluated independently in the same Hilbert space. With $C(s)=V^\ast e^{-sH}V$ set

$$
 D(s)=Z(s)-\dim\ker H-\mathrm{tr}\big(G^{-1} C(s)\big).
$$

On the vacuum complement put $Q=I-P$. Spectral calculus gives $Q S Q\le e^{sE_\ast}Qe^{-sH}Q$, whose right-hand trace is $e^{sE_\ast}D(s)$. Consequently $\alpha\ge1-e^{sE_\ast}D(s)$. The estimate is useful if the missed heat trace is below $e^{-sE_\ast}$. Even a highly accurate vacuum correlator cannot supply the trace contribution of a sector on which all its matrix elements vanish. With sampled data, joint uncertainty in the trace and the subtractions matters, as does a lower bound for the smallest retained eigenvalue of $G$. [Detailed certificate and a number-conserving gauge Hamiltonian](https://github.com/arivero/piongap/blob/caf8316/spectral-matching.md)

**A count and two moments of the same sources.** Suppose the band has
independently established dimension $d>0$, and $b<E_\ast$ is a lower
bound on the excitation energies. One may always take $b=0$.
Choose a $d$-dimensional subspace $M$ of the trial span. If its
largest Rayleigh quotient is $r<E_\ast$, then

$$
 \alpha\ \ge\ \frac{E_*-r}{E_*-b} . \tag{2}
$$

Indeed $H\ge bS+E_\ast (I-S)$ on the vacuum complement. Every unit
$x\in M$ therefore has $\|Sx\|^2\ge(E_\ast -r)/(E_\ast -b)$. The map from
$M$ to the band and its adjoint have the same least singular value
because both spaces have dimension $d$. Projecting a band vector
onto the larger trial span can only increase its squared projection.
The two source moments $V^\ast V$ and $V^\ast HV$ suffice to check $r$.
The independent count is essential for reversing the projection.

There is also a test entirely at two Euclidean times. Let $\theta_d$
be the $d$-th largest generalized eigenvalue of $C(\ell)$ relative to
$C(0)$ after removing null directions. On the vacuum complement,
$e^{-\ell H}\le e^{-\ell E_\ast} I+(e^{-\ell b}-e^{-\ell E_\ast})S$.
Compressing to the trial span and taking the $d$-th eigenvalue gives

$$
 \alpha\ \ge\ \frac{\theta_d-e^{-\ell E_*}}
                         {e^{-\ell b}-e^{-\ell E_*}} . \tag{3}
$$

The variational witness for (2) also gives $\theta_d\ge e^{-\ell r}$
by Jensen's inequality in the spectral measure of each unit vector
in $M$. A strict energy margin thus implies a positive two-time test
at any fixed $\ell>0$. Both estimates are independent of the number
of trial columns and the volume once their spectral inputs are fixed.
The precision needed for a linear combination of noisy correlators
still depends on its coefficients.

## 3. An open colour chain and its sources

Take an even number $N$ of staggered sites, three colours, one species, open boundaries and zero exterior electric flux. Use $\mathrm{tr}(T^aT^b)=\delta^{ab}/2$, local charges $q_x^a=c_x^\dagger T^a c_x$, and impose the global singlet constraint. After axial gauge fixing the Hamiltonian is

$$
 H=K\sum_{j=0}^{N-2}\Big(\sum_{x\le j}q_x\Big)^2
 +m\left[\sum_{x\ {\rm even}}(3-n_x)+\sum_{x\ {\rm odd}}n_x\right]
 +t\sum_{x=0}^{N-2}(c_{x+1}^\dagger c_x+c_x^\dagger c_{x+1}).
$$

The electric term keeps the actual intermediate colour Casimir on every cut. The total occupation is $3(N/2+B)$ with integer baryon number $B$. The physical space can be enumerated by interlacing colour shapes. At each mass the trial operators act on the interacting vacuum. The hopping term can create particle–hole pairs relative to the filled even sublattice. With one species, the neutral density is a flavour singlet. The four-dimensional two-flavour isovector pion is a target for applying the method in another model. [Hamiltonian and independent colour-Fock comparison](https://github.com/arivero/piongap/tree/caf8316/lattice/staggered-hadrons) · [Kadam, Raychowdhury and Stryker on the $SU(3)$ physical basis](https://arxiv.org/abs/2212.04490)

For every even-to-odd pair use one directed bilinear with the straight colour transporter between the two sites. Subtract its vacuum component after applying it. If the longest allowed string has $2q-1$ bonds, the number of columns is

$$
 \sum_{j=1}^q \big[N-(2j-1)\big]=q(N-q).
 \tag{4}
$$

Each two-endpoint operator occurs once. If a sector has more states below $E_\ast$ than this number, a band vector orthogonal to all the columns exists by dimension. Conversely, having enough columns is compatible with linear dependence or with a very small least projection. We therefore compute the smallest eigenvalue directly when (4) permits coverage. The same test applies to a site-local baryon made by contracting three quarks with the colour tensor. Moving one or more quarks to another site with the specified colour transport enlarges that trial family.

## 4. How the required radius changes

Set the cell length $L=Na$, the fermion mass to $m=2$, the electric coefficient to $K=a/2$ and $|t|=1/(2a)$. Energies below are vacuum-subtracted in the same units. The following spectra and least squared projections are numerical sparse-eigensolver results at cutoff $E_\ast =7.4$.

| $N$ | $L$ | Sector | Measured states | Smaller trial space | Enlarged trial space | Least squared projection after enlargement |
|---:|---:|:---:|---:|:---|:---|---:|
| 8 | 8 | $B=0$ | 12 | 7 one-bond columns | 12 through three bonds | 0.993463 |
| 10 | 8 | $B=0$ | 21 | 16 through three bonds | 21 through five bonds | 0.977710 |
| 10 | 12 | $B=0$ | 16 | 9 one-bond columns | 16 through three bonds | 0.996590 |
| 10 | 8 | $B=1$ | 9 | 5 local baryons | 13 local and split baryons | 0.933452 |

At $N=10,L=8$, going on to seven bonds gives 24 neutral columns and least squared projection 0.997374. At the same geometry the larger neutral band below 11 has 145 measured states. Even all possible strings in the family (4) supply only 25 columns. New operator types, including multihadron sources, become necessary as the window is raised. An independent small-box implementation constructs colour singlets in the full fermion Fock representation and compares both eigenvalues and trial Gram matrices. This checks an implementation error that a small residual computed in an erroneous reduced Hamiltonian could miss. [Neutral data](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/fixed-length-10.json) · [Baryon data](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/charged-range.json) · [Independent representation](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/independent-fock.json)

An independent failure occurs when the lightest sector changes. At $N=10,L=12$, scanning the mass gives two sign changes of $E_{B=1,0}-E_{B=0,1}$. Their respective numerical brackets are $[0.037109,0.037598]$ and $[0.534179,0.534669]$. A meson-only analysis misses the lightest of these two sector thresholds between the crossings. At length eight the scan finds the baryon above the neutral excitation throughout $0\le m\le2$. The sector eigenvalues are Lipschitz in $m$ by the min–max principle. The staggered mass defect ranges over $[0,3N]$ in the neutral sector and $[3,3N-3]$ at $B=1$. Thus $3N-3$ bounds the Lipschitz constant of the difference. Applied to the two endpoints of each adaptive length-eight interval, this leaves a smallest positive margin of 0.001186 at ten sites. The index identification here uses numerical eigenvalues. [Scan and bracket data](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/crossings-10.json)

![Difference of the first baryon energy and first excited neutral energy at ten sites. Energies share one vacuum subtraction. Points are stored mass-scan readings, lines connect them, and vertical dotted lines mark the two brackets at length twelve.](sector-ordering.png)

### Fixed physical radius and both endpoint orientations

A spatial range and an operator span can be varied separately. Keep
$L=8$, $E_\ast =7.4$, $m=2$, $K=a/2$ and $t=1/(2a)$ throughout. On each
refinement include every odd distance $d$ with $ad\le R$. The forward
source is $E_{oe}=\sum_c c^\dagger_{oc}c_{ec}$ with the straight
transporter understood, and its adjoint is $E_{eo}$. Both act on the
*same interacting vacuum* and are centered after insertion. The
adjoint annihilates the bare filled even sublattice. With hopping, the
vacuum has particle–hole components on which it acts. Including both
orientations is equivalent over the complex numbers to measuring the
Hermitian sum and the Hermitian current $i(E_{oe}-E_{eo})$.

The table gives the least squared projection of the whole neutral
excited band. The state counts are certified independently below.
The projections use numerical eigenvectors of the full singlet
Hamiltonian and a QR factorization of the sources followed by a
singular-value decomposition. Zeros forced by too few columns are
exact. Each bond count is the largest permitted odd distance in
lattice units. At eight sites the two radius caps select the same
strings.

| Sites | Neutral count | Bonds at $R=3,4$ | $R=3$ forward | $R=3$ both | $R=4$ forward | $R=4$ both |
|---:|---:|:---:|---:|---:|---:|---:|
| 4 | 3 | 1, 1 | 0.999017 | 0.999072 | 0.999017 | 0.999072 |
| 6 | 8 | 1, 3 | 0 | 0.996331 | 0.997751 | 0.998489 |
| 8 | 12 | 3, 3 | 0.993463 | 0.998383 | 0.993463 | 0.998383 |
| 10 | 21 | 3, 5 | 0 | 0.984338 | 0.977710 | 0.997651 |

At ten sites 16 forward sources of radius at most three miss at
least five independent directions. At precisely those endpoints the
adjoints raise the measured least projection to 0.984338, above the
0.977710 obtained by extending just the forward sources to radius
four. The smallest singular value of the 32 raw columns is
$4.30\times10^{-4}$. The adjoint directions are weak in the raw
source normalization, so the accuracy needed to resolve their span
matters for correlation data. The count alone could not have predicted
their measured overlap. [Full-sector projections and singular values](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/results/fixed-radius.json)

### The minimum physical radius for both string orientations

For odd bond distances through $2q-1$, the two orientations provide
at most $2q(N-q)$ independent columns by (4). On each mesh choose
the first $q$ at which that number reaches the independently counted
band dimension. Any smaller radius misses a band direction. To prove
sufficiency at the candidate radius, we bound the two moments in (2)
on a subspace with precisely as many directions as the band. The
energy ceiling covers every linear combination in this subspace.
The resulting projection bounds refer to the exact band and to the
sources on the interacting vacuum.

| Sites | Band dimension | Minimum radius | Source columns | Trial excitation upper bound | Worst squared projection lower bound |
|---:|---:|:---:|---:|---:|---:|
| 4  | 3  | $2$    | 6  | 5.400 | 0.582 |
| 6  | 8  | $4/3$  | 10 | 6.808 | 0.169 |
| 8  | 12 | $1$    | 14 | 6.230 | 0.323 |
| 10 | 21 | $12/5$ | 32 | 7.042 | 0.094 |
| 12 | 27 | $2$    | 40 | 6.845 | 0.134 |

**The sharp common radius for these five meshes is $12/5$.** At ten
sites every smaller radius allows at most eighteen bidirectional
one-bond columns for 21 states. At twelve sites lowering the radius
below two leaves at most 22 for 27. The first three meshes already
cover their bands with the two orientations on single bonds. At the
minimum radii of the last four meshes, the forward-only sources
miss at least three, five, five and seven dimensions, respectively.
The additional orientation recovers every dimension at those same
endpoints.

On the [six next meshes](../../lattice/staggered-hadrons/radius-moments.md#six-finer-meshes-require-both-more-states-and-more-columns), the bidirectional one-link projection has a kernel of dimension at least $14,18,22,26,30,32$, respectively, for $N=14,16,\ldots,24$. These are lower counts. At fixed physical length compact resolvent and spectral convergence eventually remove the dimension obstruction, leaving the size of the least overlap open.

At twelve sites the forty raw columns include weak, nearly dependent directions.
Only 27 independent combinations are needed. Their mixing matrix has
certified norm below 38. The vacuum residual computed on its full
one-hop exterior and interior is below $2.4\times10^{-6}$. The
resulting error in the whole 27-column trial matrix is below 0.0015.
Integer Gram and energy products, together with the free particle–hole
floor and the independent count, give the last row of the table.
Only the vacuum and its source images enter these moment bounds.
At the common Euclidean time $\ell=0.1$, (3) gives a lower bound
above 0.05 on every mesh. Integrating the exponential over the two
energy intervals bounds their ratio from below by
$e^{-\ell(E_\ast -b)}(E_\ast -r)/(E_\ast -b)$. The certified excitation floors
have $b>2.9$, and every energy-moment lower bound in the table exceeds 0.09.
[Vacuum, moment and arithmetic bounds](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/radius-moments.md) · [Recorded certificates](https://github.com/arivero/piongap/blob/main/lattice/staggered-hadrons/results/radius-moments.json)

### What physical time averaging can recover

Consider the vacuum complement and average *every* trial column with
the same physical profile, giving $g_r(H)V$ with
$g_r(E)=\int_{1/2}^1 e^{-ruE}\,du$ in units $\hbar=1$.
Let $E_-$ be the highest band energy and $E_+>E_-$ the first energy
above it. Write $\alpha_r$ for the least squared projection on the
new trial space. The band projection of the columns has exactly the
same rank as before: $Sg_r(H)V=g_r(H)|_{\mathrm{ran}\,S}\,SV$,
and the left factor on the band is invertible. In particular any
dimension deficit survives this common time average.

If $\alpha>0$, the quantitative result improves with the suppression of the exterior according to

$$
 \alpha_r \ge
 \left[1+\frac{1-\alpha}{\alpha}
      \left(\frac{g_r(E_+)}{g_r(E_-)}\right)^2\right]^{-1}.
$$

Indeed, the projection from the trial space onto the band has
smallest surjective singular value $\sqrt\alpha$. Every band vector
$y$ therefore has a trial lift with projection $y$ and outside
component of norm at most $\sqrt{\alpha^{-1}-1}\,\|y\|$. To lift a
unit band vector $x$ after smearing, first lift
$y=g_r(H)|_{\mathrm{ran}\,S}^{-1}x$, then apply $g_r(H)$. Its outside
component has norm at most
$\sqrt{\alpha^{-1}-1}\,g_r(E_+)/g_r(E_-)$. The minimum-norm lift
gives the claimed bound. The ratio is at most
$\exp[-r(E_+-E_-)/2]$. Thus time averaging can improve a family that
already sees the band. At the common radius $12/5$, the variational witnesses give
$E_+-E_-\ge7.4-7.042>0.35$ and $\alpha>0.09$ on all five meshes.
The same physical average with $r=20$ (times ten to twenty) gives
$\alpha_{20}\ge[1+(1/0.09-1)e^{-7}]^{-1}>0.99$ on each mesh. The
same time profile can be evaluated for the centered stress trace in a
selected four-dimensional pure-gauge Wilson vacuum. There it gives a
small transfer quotient while suppressing the normalized weight in
every fixed low-energy interval as $r$ shrinks. The quantity measured
in the chain is the worst projection across all states in a band.
[Time-averaged stress trace and its energy distribution](https://github.com/arivero/navstokgap/blob/8f29bd6140f498112b7c35844978b38f3aa3fc33/notes/mass-gap-obligations-lattice.md#a-physical-time-average-of-the-centered-stress-trace)

## 5. Counting the unseen states independently

A different calculation fixes the lattice couplings at $m=2$, $K=1$, $|t|=1/4$ as $N$ varies. It encloses ordered eigenvalues and the vacuum energy. Split a baryon sector into a low electric-and-mass core and its complement, with Hamiltonian blocks $A,B^\ast,B,C$. Choose a switch energy $\lambda_s$ below a certified exterior floor $\beta$. For $\lambda\le\lambda_s$ the exact reduced problem has the Schur term $B^\ast (C-\lambda)^{-1}B$, bounded above by $B^\ast B/(\beta-\lambda_s)$. The core by itself gives variational upper eigenvalues. The reduced lower matrix, together with the switch cutoff, gives lower eigenvalues for the corresponding low indices by the min–max principle or Schur inertia. Nearest-neighbor hopping makes the one-hop exterior sufficient to form $B^\ast B$. This is an inequality on the full complement, including the couplings within it.

The calculation bounds rounding errors in core and reduced matrices. Floating-point eigenvectors propose witnesses. The verifier rounds them to integer coordinates, bounds their Gram error and residual with integer products, and expands the eigenvalue intervals accordingly. Sector floors bound the discarded charges. The count is accepted only when the upper and lower numbers of levels below the *vacuum-subtracted* cutoff agree. The reported global gap interval likewise uses both ends of the ground-state enclosure.

| Sites | All-sector singlet dimension or count | Excitations below 7.4 | Global gap interval |
|---:|:---|---:|:---|
| 4 | 92 states | 7 | $[5.341167,5.341312]$ |
| 8 | 58,202 states | 15 | $[5.340174,5.341757]$ |
| 12 | 67,329,992 states | 23 | $[5.333578,5.343392]$ |
| 24 | 429,600,060,173,571,952 states | 47 | $[5.339610,5.341620]$ |
| 26 | 20,616,682,170,931,488,704 states | 51 | $[5.339189,5.341704]$ |
| 40 | 18,596,055,885,560,437,500,207,978,342,572 states | 79 | $[5.325909,5.343976]$ |

At 16 sites the counts are 31 below 7.4 and 203 below 11. The one-stage reduction above encloses the 24-site gap in $[5.140254,5.354970]$; at 26 sites the same settings leave the neutral count, *including the vacuum*, between 26 and 49 in the narrow window. The rows from 24 sites on use two stages. A Schur complement on the paths with $3H_0>64$ is bounded through a floor for $H$ on those paths and a row-sum bound on the one-hop coupling, and an exact inertia count around the low-energy coordinates follows. At 26 sites this gives 25 neutral levels and 13 levels in each sector $B=\pm1$. At 28, 32 and 36 sites the counts are 55, 63 and 71. The count is $2N-1$ at every tested size, so the ambiguity at 26 sites came from the one-stage reduction. These enclosures concern fixed bare parameters. The measured overlaps in Section 4 use $K=a/2$ and $t=1/(2a)$ and have a different error analysis. [Certificate implementation](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/certified_bands.py) · [24-site one-stage witnesses](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/certified-one-hadron-large.json) · [Two-stage implementation](https://github.com/arivero/piongap/blob/f87a6c4/lattice/staggered-hadrons/two_stage_bands.py) · [Two-stage witnesses](https://github.com/arivero/piongap/blob/f87a6c4/lattice/staggered-hadrons/results/two-stage-bands.json)

### An independent count on the fixed-length trajectory

The signs used here come from the full neutral Hamiltonian on the
same lattices as the radius test. Conjugation by the parity of the
odd-sublattice occupation makes its off-diagonal entries nonpositive.
Round its diagonal and the square roots in the hopping coefficients
to a dyadic matrix. Maximum absolute row sums bound the operator
rounding error. The residual of a rounded vacuum vector encloses
one eigenvalue. The free staggered second-level floor, obtained by
dropping the nonnegative electric term and requiring a particle–hole
excitation, identifies that eigenvalue as the vacuum.

Split the dyadic matrix into a small core $A$, exterior $C$ and
off-diagonal block $-B$, at a shift $z$ equal to the vacuum energy
plus $37/5$ within its enclosure. The exterior has a positive
integer comparison vector $w$ with $(C-z)w\ge\delta w$. Conjugation
by $\mathrm{diag}(w)$ and the row-sum bound for matrices with
nonpositive off-diagonals give $C-z\ge\delta I$ in spectrum.
The inertia of the full shifted problem is then determined by
$A-z-B^\ast (C-z)^{-1}B$. To bound this small matrix, propose solutions
$Y$ to $(C-z)Y=B$ on a larger shell, extend them by zero, and form
$D=B-(C-z)Y$ over the *full* exterior. The identity

$$
 B^*(C-z)^{-1}B=B^*Y+Y^*D+D^*(C-z)^{-1}D
$$

bounds the last term by $\|D\|^2/\delta$. All residuals, shifts from
vacuum and Hamiltonian uncertainty, and core eigenvalue enclosures
are included in the integer witness test.

At ten sites this leaves a 71-dimensional sign test for a neutral
Hilbert space of dimension 731,808. The last negative Schur
eigenvalue is at most $-0.686337$ and the first positive one is at
least $0.774336$ with outward rounding. These are margins in the
Schur test. The vacuum lies in $[-2.220488,-2.220297]$ and the
inertia gives 22 levels below the shifted threshold, including the
vacuum. The identical procedure at four, six and eight sites gives
the counts in the preceding table. [Count witnesses on the refinement trajectory](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/results/refinement-count.json) · [Integer and exterior comparisons](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/refinement_count.py)

### Exactly 27 excitations at twelve sites

At $N=12$ the neutral singlet dimension is 24,293,412. Take the
24,460 interlacing paths with diagonal energy at most $179/9$.
Let $X$ contain 28 rounded Ritz vectors supported on those paths.
After allowing for entry rounding, positive strict diagonal dominance
of $X^\ast (185139/65536-H)X$ proves that every nonzero vector in their
span has Rayleigh quotient below $185139/65536$. This upper bound
on the ordered energy holds in the full Hilbert space.

An independent vacuum lower bound follows by dropping the positive
electric term. The free sea has energy
$3\sum_{j=1}^6(2-\sqrt{4+(3\cos(j\pi/13)/2)^2})$.
The sum of the six squared cosines is $11/4$. Concavity of the
square root gives $E_0\ge 18(2-\sqrt{161/32})>-4.38$. Since
$185139/65536+4.38<7.4$, at least 27 neutral excitations are in
the band. A variational vacuum upper bound below $-3.8865$ places
$E_0+7.4$ below the rational switch $z=225/64$.
[Variational lower count and integer margins](https://github.com/arivero/piongap/blob/0d54e46dcc1d68e3259cdcd583e1ed2b4e68b7e6/lattice/staggered-hadrons/results/twelve-site-count.json)

For the upper count, retain the 838,262 paths with diagonal energy
at most $270/9$. On its complement the diagonal is at least $271/9$.
Keep a fraction $1-\eta$ of that diagonal, drop the remaining
nonnegative electric energy and bound the hopping plus staggered
mass $2\eta$ by its free sea energy. The same cosine sum gives the
following lower bound on the exterior for $\eta=1/12$:

$$
 (1-\eta)271/9 + 18\left(2\eta-\sqrt{4\eta^2+33/32}\right)>12.
$$

Write $B_+$ for an entrywise upper bound on the absolute couplings
from the retained paths to their one-hop exterior. At the switch,
the far Schur term is bounded above in quadratic form by the
diagonal of row sums of $B_+^\ast B_+/(12-z)$. Indeed take absolute
values of each quadratic term and use $2|u_i u_j|\le
|u_i|^2+|u_j|^2$. Subtract that diagonal and the entry-rounding
allowance from the retained Hamiltonian. This gives a lower
comparison matrix for the sign test at $z$.

In this matrix the 103 paths with $9H_{\rm diag}\le82$ form the
inner core. The componentwise positive-vector test bounds the
remaining shifted block below by $1/16$. The exact residual
comparison for the final 103-dimensional Schur matrix leaves its
first positive eigenvalue at least 0.018189 and exactly 28 negative
eigenvalues. Therefore the full Hamiltonian has at most 28 levels
below $z$, including the vacuum. Together the two strict witnesses
give **exactly 27 neutral excitations below 7.4**. The first excluded
energy is at least $225/64$ before vacuum subtraction.

[Two-stage Schur certificate](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/twelve_site_schur.py)

A second upper count comes from the free orbitals. Let $F$ span the
free sea and its 36 one-particle–one-hole colour singlets, let $L$ be
the free energy matrix on those columns, and write $V$ for the
electric energy. The free two-pair floor exceeds $\mu=3.772$.
A sharper vacuum trial puts the desired absolute threshold below
$s=3.504$. With $D=\mu I-L$ and $\delta=\mu-s$, one has
$H-s\ge \delta+V-FDF^\ast$. A Schur complement reduces its negative
index to that of $D^{-1}-F^\ast (\delta+V)^{-1}F$. This matrix has
size 37. Averaging the electric energy of the two diagonal colour
generators over global colour rotations recovers the full Casimir
after multiplying by four. The inverse-compression inequality
therefore bounds the resolvent from above by a colour-occupation
sum. Replacing that bound by the exact electric resolvent in 225
finite occupation blocks gives nine positive directions in the
37-dimensional comparison. This leaves at most 28 energies below
$s$, including the vacuum. The Slater-minor and rounding estimates
are given with the comparison.
[Independent free-fermion count](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/free-comparison.md)


At $R=3$ there are only 20 forward columns, so at least seven
dimensions of the exact band are missed. At $R=4$ there are 27.
To test how informative a square trial matrix would be, enlarge
the diagonal-energy subspace used to compute the vacuum and the
band. Each bilinear acts on the zero-extended approximate vacuum
through the full intermediate space. Components outside the
subspace are retained when computing the trial Gram matrix.
The following least squared projections refer to the 27 excited
Ritz vectors found below the cutoff in each row.

| Core states | First excluded Ritz excitation | $R=3$ both | $R=4$ forward | $R=4$ both |
|---:|---:|---:|---:|---:|
| 96,331 | 7.48568 | 0.952854 | 0.938998 | 0.994970 |
| 209,293 | 7.44018 | 0.945937 | 0.935513 | 0.996815 |
| 446,117 | 7.43967 | 0.952270 | 0.935059 | 0.997132 |

The last excluded-mode residual is 0.36545 in the full neutral
Hamiltonian, compared with a distance of 0.03967 from the cutoff
using the Ritz vacuum. The sign certificate settles the index that
the residual alone leaves uncertain. It makes the two forward
families qualitatively different. Radius three has a dimension
deficit of seven, while radius four has exactly as many columns as
there are states in the band. The values in the table describe the
computed Ritz subspaces. [Twelve-site angles and full-space residuals](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/results/twelve-site-angles.json)

A separate dyadic calculation proves **$\alpha>0.18$ for the exact
radius-four forward family**. It compares all 28 approximate
eigenvectors, including the vacuum, with the full Hamiltonian. Their
joint residual has operator norm below 0.34 and the vacuum residual
is below 0.054. The independent count isolates the complementary
spectrum. A Sylvester estimate bounds the change in the band
projection, while the vacuum estimate bounds the change in all 27
source columns. Integer Gram products for their full string images
then give the positive lower bound.
[Whole-band angle proof](https://github.com/arivero/piongap/blob/37ec27bf0149326b42290bd656fbf0027c356563/lattice/staggered-hadrons/twelve-site-frame.md)

The energy margins also quantify the time average of Section 4.
They give $E_+-E_->225/64-185139/65536>0.69$. With $r=10$ in the
chain's physical units, averaging each directed radius-four
source over times five to ten therefore gives

$$
 \alpha_{10}>[1+(1/0.18-1)e^{-6.9}]^{-1}>0.99.
$$

This bound concerns the span after propagation. It assumes access to
the propagated columns with their actual normalization. The same
average preserves the dimension deficit of the forward sources at radius three. At twelve sites the distinct endpoints selected at radius three already occur at radius two. The lower bound of 0.134 for both orientations there also gives $\alpha_{10}>0.99$ on this twelve-site chain.

## 6. A trace that detects an exactly invisible level

A soluble two-link spatial $SU(2)$ Wilson circle tests the premise behind the trace method. The physical single-slice functions are class functions of the holonomy, with one character per spin. Take boundary trials even under the centre. They miss the spin-half excitation exactly, and all open matrices agree with those of the centre-even theory. Closing the Euclidean cylinder with the full periodic trace counts the half-integer characters. Combining that trace with one propagated boundary trial gives the quantitative bound $a_t\Delta>0.2067478$, while the exact full answer lies between 0.2067498 and 0.2067499. The centre-even gap alone is approximately 0.550129. The winding excitation here shows how the independent observable corrects a false identification of the first state.

The closed trace represents a cost as well as a source of information. In $M$ independent copies an excitation of one factor has at least $M$ placements at fixed energy. Its contribution to the missed heat trace can grow as $M e^{-s\Delta}$ at fixed time $s$. Even a constant true gap can therefore require increasing Euclidean time or a better resolved set of sectors to certify it by this method. [Character expansion, boundary trials and trace bound](https://github.com/arivero/chatpublic/blob/f99c6d0/discussions/2026-11-27-fixed-time-yang-mills-gap/open-slab-heat-trace.md)

## 7. The four-dimensional question

The constructive six-flavour Wilson-QCD endpoint provides calibrated density fields, axial identities, a baryon field and a selected reconstruction on one specified sequence. It uses six distinct positive fitted quark masses. The data identify interpolators and transfer moments. To apply (1) one must control the residual and the least projection, or bound an invisible complement, along that same sequence at fixed physical scales and as the box grows. A positive fitted mass or a finite matrix of measured pion poles cannot supply either uniform estimate. The four-dimensional two-flavour isospin theory, a two-colour theory with diquark baryons, and a theory with an unbroken photon have different conserved sectors. A Coulomb photon alone places the full infinite-volume threshold at zero. A charged or flavour-resolved matter threshold is still a meaningful, different observable. [Massive-QCD endpoint](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean) · [Normalized release fields](https://github.com/arivero/piongap/blob/caf8316/openai-wilson-interface.md)

On the five fixed-length meshes the first spatial radius allowed by the bidirectional source count already covers the band. The jump in the minimum radius between eight and ten sites occurs when the band outgrows the two orientations on single bonds. A continuum statement would require control on every sufficiently fine mesh. For increasing volumes, (2) also requires a variational energy margin relative to the spectral floors. If the highest band energy approaches the cutoff, this estimate can vanish even for exact trial states. The verified boxes all have length eight. In four dimensions both the count or complement estimate and the physical operator overlaps must refer to the same reconstruction.
