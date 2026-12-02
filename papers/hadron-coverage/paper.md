---
title: "Which states do hadronic operators miss?"
subtitle: "A spectral coverage test in finite-volume lattice gauge theory"
date: 2 December 2026
---

## Abstract

A spectrum extracted from interpolating fields can omit an entire low-energy sector. We give a finite-volume certificate combining three Euclidean correlation matrices with an independent bound on the unobserved part of the spectrum. In an open one-dimensional staggered $SU(3)$ gauge theory we ask how far the ends of a meson operator have to be separated to cover a specified band. On a ten-site chain of physical length eight, strings with at most three bonds provide 16 columns for 21 measured neutral levels. Five bonds suffice, with measured least squared projection 0.977710. A corresponding extension of the baryon operators gives 0.933452. In a separate fixed-coupling series, a Schur-complement enclosure certifies 47 excitations below 7.4 at 24 sites. We exhibit the first unresolved count, a volume-dependent crossing between baryon and neutral levels, and a trace test sensitive to a state invisible in every trial correlator. These results identify a specific missing estimate for a hadronic comparison with four-dimensional massive QCD.

## 1. From an observed state to a lower bound

A positive-time two-point function measures the spectral distribution of the state created by its source. In a finite spatial box it can have a clean, positive exponential decay rate even when a lower level has exactly zero overlap. In particular every product of baryon-number-zero meson densities acting on a baryon-number-zero vacuum lies in that sector. A measurement of its long-time decay cannot determine a competing baryon threshold. A less obvious difficulty arises inside a single charge sector. Every eigenvector in a chosen list can have visible overlap and yet some *linear combination* can have very small projection onto the tested space. Resolving an energy and bounding an entire band are different inverse problems. Generalized eigenvalue analyses quantify convergence of the levels visible in a correlation matrix. Here we ask for a uniform statement about the subspace that the matrix covers. [Blossier et al., *On the generalized eigenvalue method for energies and matrix elements in lattice field theory*](https://arxiv.org/abs/0902.1265)

We start in the physical, gauge-invariant Hilbert space. Matching a hadronic effective theory to this space involves both an approximate time evolution and enough states on which that evolution has been tested. A simple example isolates the second requirement. Take a theory whose trial matrices are known at every time. Adjoin a state of energy $\delta>0$ orthogonal to the vacuum and to every trial column. All the trial matrices retain their values as $\delta$ tends to zero. A physical trace distinguishes the theories because the new state contributes $e^{-s\delta}$ to it. Below, that observation becomes an inequality. We then compare the inequality with a direct state count in a gauge model.

## 2. A finite-time coverage certificate

Subtract the vacuum energy. Let $H\ge0$, let $P_0$ project onto the full ground space, and set $S=1_{(0,E_*)}(H)$ on its orthogonal complement. Choose $\ell>0$, $T=e^{-\ell H}$ and $q_*=e^{-\ell E_*}$. Let $V$ be the matrix of the vacuum-subtracted trial columns. Discard exact null combinations, set $G=V^*V$ and $W=VG^{-1/2}$. With $P=WW^*$, define the least squared projection
$$
 \alpha=\inf_{u\in\mathrm{ran}\,S,\ \|u\|=1}\|W^*u\|^2 .
$$
For a nonempty finite-dimensional band this is the smallest eigenvalue of $U^*P U$, where $U$ is *any* orthonormal basis for the band. It is independent of basis rotations on either side. An invertible rescaling of the original fields, including finite multiplicative field normalization, leaves their span fixed.

**Proposition.** Suppose a self-adjoint trial transfer $T_h$ satisfies $T_h\le q_h I$ and $\|TW-WT_h\|\le r$. A positive lower bound $\alpha$ gives
$$
 \|T|_{(\ker H)^\perp}\|\le\min\{1,\max(q_*,q_h+r/\sqrt\alpha)\}.
 \tag{1}
$$
With $T_h=W^*TW$, three matrices $C_j=V^*T^jV$, $j=0,1,2$, determine both inputs:
$$
 M=G^{-1/2}C_1G^{-1/2},\qquad q_h=\lambda_{\max}(M),\qquad
 r^2=\lambda_{\max}(G^{-1/2}C_2G^{-1/2}-M^2).
$$

*Proof.* Write $R=TW-WT_h$. For $b>\max(q_h,q_*)$ let $J$ include the range of $1_{[b,1]}(T)$ on the vacuum complement and $D=J^*TJ$. For $X=W^*J$ one has $XD-T_h X=R^*J$. Integrating $e^{sT_h}R^*J e^{-sD}$ for $s\ge0$ gives $X$ and $\|X\|\le r/(b-q_h)$. If the range is nonempty, it belongs to the low band and $\|X\|\ge\sqrt\alpha$. Taking $b$ down to the claimed bound proves (1). For compression, the residual Gram operator is $W^*T(I-P)TW$, which yields the displayed expression. An estimate below one in (1) gives a positive finite-box energy in units $-\ell^{-1}\log\|T\|$ on the complement.

**A second route to $\alpha$.** Suppose $Z(s)=\mathrm{Tr}\,e^{-sH}$ exists and is evaluated independently in the same Hilbert space. With $C(s)=V^*e^{-sH}V$ set
$$
 D(s)=Z(s)-\dim\ker H-\mathrm{tr}\big(G^{-1} C(s)\big).
$$
On the vacuum complement put $Q=I-P$. Spectral calculus gives $Q S Q\le e^{sE_*}Qe^{-sH}Q$, whose right-hand trace is $e^{sE_*}D(s)$. Consequently $\alpha\ge1-e^{sE_*}D(s)$. The estimate is useful if the missed heat trace is below $e^{-sE_*}$. Even a highly accurate vacuum correlator cannot supply the trace contribution of a sector on which all its matrix elements vanish. With sampled data, joint uncertainty in the trace and the subtractions matters, as does a lower bound for the smallest retained eigenvalue of $G$. [Detailed certificate and a number-conserving gauge Hamiltonian](https://github.com/arivero/piongap/blob/caf8316/spectral-matching.md)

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
 \tag{2}
$$
Each two-endpoint operator occurs once. If a sector has more states below $E_*$ than this number, a band vector orthogonal to all the columns exists by dimension. Conversely, having enough columns is compatible with linear dependence or with a very small least projection. We therefore compute the smallest eigenvalue directly when (2) permits coverage. The same test applies to a site-local baryon made by contracting three quarks with the colour tensor. Moving one or more quarks to another site with the specified colour transport enlarges that trial family.

## 4. How the required radius changes

Set the cell length $L=Na$, the fermion mass to $m=2$, the electric coefficient to $K=a/2$ and $|t|=1/(2a)$. Energies below are vacuum-subtracted in the same units. The following spectra and least squared projections are numerical sparse-eigensolver results at cutoff $E_*=7.4$.

| $N$ | $L$ | Sector | Measured states | Smaller trial space | Enlarged trial space | Least squared projection after enlargement |
|---:|---:|:---:|---:|:---|:---|---:|
| 8 | 8 | $B=0$ | 12 | 7 one-bond columns | 12 through three bonds | 0.993463 |
| 10 | 8 | $B=0$ | 21 | 16 through three bonds | 21 through five bonds | 0.977710 |
| 10 | 12 | $B=0$ | 16 | 9 one-bond columns | 16 through three bonds | 0.996590 |
| 10 | 8 | $B=1$ | 9 | 5 local baryons | 13 local and split baryons | 0.933452 |

At $N=10,L=8$, going on to seven bonds gives 24 neutral columns and least squared projection 0.997374. At the same geometry the larger neutral band below 11 has 145 measured states. Even all possible strings in the family (2) supply only 25 columns. New operator types, including multihadron sources, become necessary as the window is raised. An independent small-box implementation constructs colour singlets in the full fermion Fock representation and compares both eigenvalues and trial Gram matrices. This checks an implementation error that a small residual computed in an erroneous reduced Hamiltonian could miss. [Neutral data](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/fixed-length-10.json) · [Baryon data](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/charged-range.json) · [Independent representation](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/independent-fock.json)

An independent failure occurs when the lightest sector changes. At $N=10,L=12$, scanning the mass gives two sign changes of $E_{B=1,0}-E_{B=0,1}$. Their respective numerical brackets are $[0.037109,0.037598]$ and $[0.534179,0.534669]$. A meson-only analysis misses the lightest of these two sector thresholds between the crossings. At length eight the scan finds the baryon above the neutral excitation throughout $0\le m\le2$. The sector eigenvalues are Lipschitz in $m$ by the min–max principle. The staggered mass defect ranges over $[0,3N]$ in the neutral sector and $[3,3N-3]$ at $B=1$. Thus $3N-3$ bounds the Lipschitz constant of the difference. Applied to the two endpoints of each adaptive length-eight interval, this leaves a smallest positive margin of 0.001186 at ten sites. The index identification here uses numerical eigenvalues. [Scan and bracket data](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/crossings-10.json)

![Difference of the first baryon energy and first excited neutral energy at ten sites. Energies share one vacuum subtraction. Points are stored mass-scan readings, lines connect them, and vertical dotted lines mark the two brackets at length twelve.](sector-ordering.png)

## 5. Counting the unseen states independently

A different calculation fixes the lattice couplings at $m=2$, $K=1$, $|t|=1/4$ as $N$ varies. It encloses ordered eigenvalues and the vacuum energy. Split a baryon sector into a low electric-and-mass core and its complement, with Hamiltonian blocks $A,B^*,B,C$. Choose a switch energy $\lambda_s$ below a certified exterior floor $\beta$. For $\lambda\le\lambda_s$ the exact reduced problem has the Schur term $B^*(C-\lambda)^{-1}B$, bounded above by $B^*B/(\beta-\lambda_s)$. The core by itself gives variational upper eigenvalues. The reduced lower matrix, together with the switch cutoff, gives lower eigenvalues for the corresponding low indices by the min–max principle or Schur inertia. Nearest-neighbor hopping makes the one-hop exterior sufficient to form $B^*B$. This is an inequality on the full complement, including the couplings within it.

The calculation bounds rounding errors in core and reduced matrices. Floating-point eigenvectors propose witnesses. The verifier rounds them to integer coordinates, bounds their Gram error and residual with integer products, and expands the eigenvalue intervals accordingly. Sector floors bound the discarded charges. The count is accepted only when the upper and lower numbers of levels below the *vacuum-subtracted* cutoff agree. The reported global gap interval likewise uses both ends of the ground-state enclosure.

| Sites | All-sector singlet dimension or count | Excitations below 7.4 | Global gap interval |
|---:|:---|---:|:---|
| 4 | 92 states | 7 | $[5.341167,5.341312]$ |
| 8 | 58,202 states | 15 | $[5.340174,5.341757]$ |
| 12 | 67,329,992 states | 23 | $[5.333578,5.343392]$ |
| 24 | 429,600,060,173,571,952 states | 47 | $[5.140254,5.354970]$ |

At 16 sites the counts are 31 below 7.4 and 203 below 11. At 26 sites repeating the 24-site settings leaves the neutral count, *including the vacuum*, between 26 and 49 in the narrow window. The computation returns undecided. Increasing the neutral core or obtaining a stronger exterior bound would settle whether the uncertainty comes primarily from the reduction. These enclosures concern fixed bare parameters. The measured overlaps in Section 4 use $K=a/2$ and $t=1/(2a)$ and have a different error analysis. [Certificate implementation](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/certified_bands.py) · [24-site witnesses](https://github.com/arivero/piongap/blob/caf8316/lattice/staggered-hadrons/results/certified-one-hadron-large.json)

## 6. A trace that detects an exactly invisible level

A soluble two-link spatial $SU(2)$ Wilson circle tests the premise behind the trace method. The physical single-slice functions are class functions of the holonomy, with one character per spin. Take boundary trials even under the centre. They miss the spin-half excitation exactly, and all open matrices agree with those of the centre-even theory. Closing the Euclidean cylinder with the full periodic trace counts the half-integer characters. Combining that trace with one propagated boundary trial gives the quantitative bound $a_t\Delta>0.2067478$, while the exact full answer lies between 0.2067498 and 0.2067499. The centre-even gap alone is approximately 0.550129. The winding excitation here shows how the independent observable corrects a false identification of the first state.

The closed trace represents a cost as well as a source of information. In $M$ independent copies an excitation of one factor has at least $M$ placements at fixed energy. Its contribution to the missed heat trace can grow as $M e^{-s\Delta}$ at fixed time $s$. Even a constant true gap can therefore require increasing Euclidean time or a better resolved set of sectors to certify it by this method. [Character expansion, boundary trials and trace bound](https://github.com/arivero/chatpublic/blob/f99c6d0/discussions/2026-11-27-fixed-time-yang-mills-gap/open-slab-heat-trace.md)

## 7. The four-dimensional question

The constructive six-flavour Wilson-QCD endpoint provides calibrated density fields, axial identities, a baryon field and a selected reconstruction on one specified sequence. It uses six distinct positive fitted quark masses. The data identify interpolators and transfer moments. To apply (1) one must control the residual and the least projection, or bound an invisible complement, along that same sequence at fixed physical scales and as the box grows. A positive fitted mass or a finite matrix of measured pion poles cannot supply either uniform estimate. The four-dimensional two-flavour isospin theory, a two-colour theory with diquark baryons, and a theory with an unbroken photon have different conserved sectors. A Coulomb photon alone places the full infinite-volume threshold at zero. A charged or flavour-resolved matter threshold is still a meaningful, different observable. [Massive-QCD endpoint](https://github.com/yang-mills-group/OpenAI-QCD-20261104/blob/53f81cafe5cb9cd18cd0d5b49b8364cce50a0fe7/proof/YM/Plata/Massive.lean) · [Normalized release fields](https://github.com/arivero/piongap/blob/caf8316/openai-wilson-interface.md)

The next finite calculation can discriminate between two physical explanations for the range observed above. Keep the physical length, energy window and maximal physical string radius fixed during refinement. Independently count the band, then measure the least squared projection with those same operators. If the count exceeds the number of columns, (2) identifies the first missing dimension. If the count fits but the least projection falls, the choice of operators becomes the limiting input and a split or multiparticle family can be tested on the same Hamiltonian. This comparison moves the matching question from the mass read from one correlator to the states on which a hadronic theory actually acts.
